# -*- coding: utf-8 -*-
"""Closed-loop Design-for-Spec parametric optimizer for superconducting qubit layouts.

Connects a parametric layout builder (e.g. ``build_design(variant='sim', overrides=...)``),
an optional automatic DRC gate (e.g. ``chip_drc_engine.check_design``), and any physics
evaluator (circuit model, surrogate, or Q3D/HFSS solver) to hit targets such as
``(E_C, g, J, f_p, f_r, kappa_p)``.

Methods supported:
  * ``'newton'``: Bounded finite-difference Levenberg-Marquardt / damped Gauss-Newton
    (fast quadratic/superlinear convergence for smooth physics models & final EM polish).
  * ``'bayesian'``: Gaussian Process surrogate (Matérn-5/2 kernel) with Expected Improvement
    (EI) acquisition and Latin Hypercube initial design (sample-efficient global search for
    expensive EM runs).
  * ``'hybrid'``: Bayesian global exploration followed by damped-Newton local polish.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
import math
from pathlib import Path
from typing import Callable

import numpy as np
from scipy.optimize import least_squares
from scipy.special import erf


@dataclass(frozen=True)
class ParamSpec:
    name: str
    low: float
    high: float
    initial: float
    step: float | None = None  # optional relative FD step for Newton


@dataclass(frozen=True)
class TargetSpec:
    name: str
    target: float
    tolerance: float  # absolute tolerance defining unit residual & success
    weight: float = 1.0


@dataclass
class OptimizationResult:
    method: str
    success: bool
    best_params: dict[str, float]
    best_metrics: dict[str, float]
    best_loss: float
    drc_passed: bool
    evaluations: int
    history: list[dict] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)

    def save_json(self, path: str | Path) -> Path:
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(self.to_dict(), indent=2), encoding='utf-8')
        return out


def _residual_vector(metrics: dict[str, float], targets: list[TargetSpec]) -> np.ndarray:
    return np.array(
        [t.weight * (float(metrics[t.name]) - t.target) / max(t.tolerance, 1e-12) for t in targets],
        dtype=float,
    )


def _norm_to_dict(u: np.ndarray, params: list[ParamSpec]) -> dict[str, float]:
    return {p.name: float(p.low + float(u[i]) * (p.high - p.low)) for i, p in enumerate(params)}


def _dict_to_norm(d: dict[str, float], params: list[ParamSpec]) -> np.ndarray:
    return np.array(
        [(float(d[p.name]) - p.low) / max(p.high - p.low, 1e-12) for p in params],
        dtype=float,
    )


def _lhs(n_samples: int, dim: int, rng: np.random.Generator) -> np.ndarray:
    out = np.empty((n_samples, dim), dtype=float)
    for j in range(dim):
        perm = rng.permutation(n_samples)
        out[:, j] = (perm + rng.random(n_samples)) / n_samples
    return out


def _matern52(X1: np.ndarray, X2: np.ndarray, length_scale: float) -> np.ndarray:
    sq = np.sum((X1[:, None, :] - X2[None, :, :]) ** 2, axis=-1)
    r = np.sqrt(np.maximum(sq, 0.0)) * math.sqrt(5.0) / max(length_scale, 1e-9)
    return (1.0 + r + (r * r) / 3.0) * np.exp(-r)


def _gp_predict(X_train: np.ndarray, y_train: np.ndarray, X_cand: np.ndarray,
                length_scale: float = 0.35, noise: float = 1e-6) -> tuple[np.ndarray, np.ndarray]:
    y_mean = float(np.mean(y_train))
    y_std = max(float(np.std(y_train)), 1e-9)
    y_n = (y_train - y_mean) / y_std
    K = _matern52(X_train, X_train, length_scale) + noise * np.eye(len(X_train))
    Ks = _matern52(X_cand, X_train, length_scale)
    Kss_diag = np.ones(len(X_cand), dtype=float)
    L = np.linalg.cholesky(K + 1e-8 * np.eye(len(X_train)))
    alpha = np.linalg.solve(L.T, np.linalg.solve(L, y_n))
    mu_n = Ks @ alpha
    v = np.linalg.solve(L, Ks.T)
    var_n = np.maximum(Kss_diag - np.sum(v * v, axis=0), 1e-12)
    return y_mean + y_std * mu_n, y_std * np.sqrt(var_n)


def _expected_improvement(mu: np.ndarray, sigma: np.ndarray, y_best: float, xi: float = 0.01) -> np.ndarray:
    imp = y_best - mu - xi
    z = imp / np.maximum(sigma, 1e-12)
    phi = np.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
    Phi = 0.5 * (1.0 + erf(z / math.sqrt(2.0)))
    return np.maximum(imp * Phi + sigma * phi, 0.0)


def _wrap_eval(
    params: list[ParamSpec],
    targets: list[TargetSpec],
    evaluator: Callable[[dict[str, float], object | None], dict[str, float]],
    builder: Callable[[dict[str, float]], object] | None,
    drc_fn: Callable[[object], bool] | None,
    drc_penalty: float,
    history: list[dict],
):
    best = {'loss': float('inf'), 'params': None, 'metrics': None, 'drc_passed': False}

    def eval_dict(p_dict: dict[str, float]) -> tuple[np.ndarray, float, dict[str, float], bool]:
        design = builder(p_dict) if builder is not None else None
        drc_ok = bool(drc_fn(design)) if (drc_fn is not None and design is not None) else True
        metrics = evaluator(p_dict, design)
        res = _residual_vector(metrics, targets)
        loss = float(np.sum(res * res))
        if not drc_ok:
            res = res + np.sign(np.where(res == 0, 1.0, res)) * drc_penalty
            loss += drc_penalty * drc_penalty * len(targets)
        rec = {
            'eval': len(history) + 1,
            'params': dict(p_dict),
            'metrics': {k: float(v) for k, v in metrics.items()},
            'loss': loss,
            'drc_passed': drc_ok,
        }
        history.append(rec)
        if loss < best['loss']:
            best.update(loss=loss, params=dict(p_dict), metrics=dict(metrics), drc_passed=drc_ok)
        return res, loss, metrics, drc_ok

    return eval_dict, best


def _all_within_tol(metrics: dict[str, float], targets: list[TargetSpec]) -> bool:
    return all(abs(float(metrics[t.name]) - t.target) <= t.tolerance for t in targets)


def damped_newton_optimize(
    params: list[ParamSpec],
    targets: list[TargetSpec],
    evaluator: Callable[[dict[str, float], object | None], dict[str, float]],
    *,
    builder: Callable[[dict[str, float]], object] | None = None,
    drc_fn: Callable[[object], bool] | None = None,
    drc_penalty: float = 50.0,
    max_nfev: int = 40,
    diff_step: float = 1e-3,
    history: list[dict] | None = None,
) -> OptimizationResult:
    """Bounded damped Gauss-Newton / Trust-Region Reflective optimization."""
    hist = [] if history is None else history
    eval_dict, best = _wrap_eval(params, targets, evaluator, builder, drc_fn, drc_penalty, hist)
    u0 = np.clip(_dict_to_norm({p.name: p.initial for p in params}, params), 0.0, 1.0)
    steps = np.array([diff_step if p.step is None else float(p.step) for p in params], dtype=float)

    def fun(u):
        res, _, _, _ = eval_dict(_norm_to_dict(u, params))
        return res

    least_squares(fun, u0, bounds=(0.0, 1.0), method='trf', diff_step=steps, max_nfev=max_nfev,
                  ftol=1e-10, xtol=1e-8, gtol=1e-10)
    ok = best['drc_passed'] and _all_within_tol(best['metrics'], targets)
    return OptimizationResult(
        method='newton',
        success=ok,
        best_params=best['params'],
        best_metrics=best['metrics'],
        best_loss=best['loss'],
        drc_passed=best['drc_passed'],
        evaluations=len(hist),
        history=hist,
    )


def bayesian_optimize(
    params: list[ParamSpec],
    targets: list[TargetSpec],
    evaluator: Callable[[dict[str, float], object | None], dict[str, float]],
    *,
    builder: Callable[[dict[str, float]], object] | None = None,
    drc_fn: Callable[[object], bool] | None = None,
    drc_penalty: float = 50.0,
    n_init: int = 6,
    n_iter: int = 18,
    n_candidates: int = 512,
    seed: int = 0,
    history: list[dict] | None = None,
) -> OptimizationResult:
    """Global surrogate-assisted Bayesian optimization (Matérn-5/2 GP + Expected Improvement)."""
    hist = [] if history is None else history
    eval_dict, best = _wrap_eval(params, targets, evaluator, builder, drc_fn, drc_penalty, hist)
    rng = np.random.default_rng(seed)
    dim = len(params)

    X_list, y_list = [], []
    init_u = _lhs(max(1, n_init), dim, rng)
    # Seed the first sample at the user's nominal initial point
    init_u[0] = np.clip(_dict_to_norm({p.name: p.initial for p in params}, params), 0.0, 1.0)
    for u in init_u:
        _, loss, _, _ = eval_dict(_norm_to_dict(u, params))
        X_list.append(u)
        y_list.append(math.log1p(max(loss, 0.0)))

    for _ in range(n_iter):
        if best['drc_passed'] and _all_within_tol(best['metrics'], targets):
            break
        X_arr = np.asarray(X_list, dtype=float)
        y_arr = np.asarray(y_list, dtype=float)
        cand = rng.random((n_candidates, dim))
        mu, sigma = _gp_predict(X_arr, y_arr, cand)
        ei = _expected_improvement(mu, sigma, float(np.min(y_arr)))
        u_next = cand[int(np.argmax(ei))]
        _, loss, _, _ = eval_dict(_norm_to_dict(u_next, params))
        X_list.append(u_next)
        y_list.append(math.log1p(max(loss, 0.0)))

    ok = best['drc_passed'] and _all_within_tol(best['metrics'], targets)
    return OptimizationResult(
        method='bayesian',
        success=ok,
        best_params=best['params'],
        best_metrics=best['metrics'],
        best_loss=best['loss'],
        drc_passed=best['drc_passed'],
        evaluations=len(hist),
        history=hist,
    )


def closed_loop_optimize(
    params: list[ParamSpec],
    targets: list[TargetSpec],
    evaluator: Callable[[dict[str, float], object | None], dict[str, float]],
    *,
    method: str = 'hybrid',
    builder: Callable[[dict[str, float]], object] | None = None,
    drc_fn: Callable[[object], bool] | None = None,
    drc_penalty: float = 50.0,
    n_init: int = 6,
    n_iter: int = 12,
    max_nfev: int = 30,
    seed: int = 0,
    run_log_path: str | Path | None = None,
) -> OptimizationResult:
    """Unified Design-for-Spec closed-loop optimizer (``'newton' | 'bayesian' | 'hybrid'``)."""
    hist: list[dict] = []
    if method == 'newton':
        res = damped_newton_optimize(params, targets, evaluator, builder=builder, drc_fn=drc_fn,
                                     drc_penalty=drc_penalty, max_nfev=max_nfev, history=hist)
    elif method == 'bayesian':
        res = bayesian_optimize(params, targets, evaluator, builder=builder, drc_fn=drc_fn,
                                drc_penalty=drc_penalty, n_init=n_init, n_iter=n_iter, seed=seed, history=hist)
    elif method == 'hybrid':
        bo = bayesian_optimize(params, targets, evaluator, builder=builder, drc_fn=drc_fn,
                               drc_penalty=drc_penalty, n_init=n_init, n_iter=n_iter, seed=seed, history=hist)
        if bo.success:
            res = bo
        else:
            polished_specs = [
                ParamSpec(p.name, p.low, p.high, bo.best_params[p.name], p.step) for p in params
            ]
            nr = damped_newton_optimize(polished_specs, targets, evaluator, builder=builder, drc_fn=drc_fn,
                                        drc_penalty=drc_penalty, max_nfev=max_nfev, history=hist)
            best_is_nr = nr.best_loss <= bo.best_loss
            res = OptimizationResult(
                method='hybrid',
                success=(nr.success if best_is_nr else bo.success),
                best_params=(nr.best_params if best_is_nr else bo.best_params),
                best_metrics=(nr.best_metrics if best_is_nr else bo.best_metrics),
                best_loss=(nr.best_loss if best_is_nr else bo.best_loss),
                drc_passed=(nr.drc_passed if best_is_nr else bo.drc_passed),
                evaluations=len(hist),
                history=hist,
            )
    else:
        raise ValueError(f"Unknown method {method!r}; expected 'newton', 'bayesian', or 'hybrid'")

    if run_log_path is not None:
        res.save_json(run_log_path)
    return res
