"""Minimal 3D cryogenic (vacuum) steady-state heat-conduction FEM.

- Bodies are meshed independently with gmsh (P1 tetrahedra), each with its own DOFs.
- Bulk conductivity k(T) = k0 * T**n per body (Cu: n=1 Wiedemann-Franz, Si: n=3 phonons).
- Interfaces couple a node of body A to the containing triangle of body B (barycentric
  weights, lumped area of A).  Each interface is a series stack of layers, each with an
  areal conductance h = a * T**n (Kapitza: n=3, GE bulk: n=2, pressed metal contact: n=1).
  The integrated (exact) flux q = a/(n+1) * (Th**(n+1) - Tc**(n+1)) is used per layer and the
  stack is solved per node, so large temperature drops stay exact.
- A contact to a fixed-temperature bath (mixing-chamber plate) uses the same stack law.
- Full Newton on the nonlinear system, sparse direct solve (scipy).
All geometry is converted from mm to m.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

# ---------------------------------------------------------------- meshing


@dataclass
class Body:
    name: str
    k0: float
    n: float
    xyz: np.ndarray                 # (N,3) m
    tets: np.ndarray                # (E,4) local node ids
    surfaces: list = field(default_factory=list)   # dicts: tris, z_mm, nz, planar
    offset: int = 0
    c0: float = 0.0                 # volumetric heat capacity C = c0 * T**cn  (J/m^3/K)
    cn: float = 1.0


def mesh_body(name, k0, n, step_path=None, box_mm=None, size_coarse=1.0, size_fine=None,
              fine_box_mm=None, builder=None, c0=0.0, cn=1.0):
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(name)
    if builder is not None:
        builder(gmsh.model.occ)
    elif step_path is not None:
        gmsh.model.occ.importShapes(str(step_path))
    else:
        x0, y0, z0, dx, dy, dz = box_mm
        gmsh.model.occ.addBox(x0, y0, z0, dx, dy, dz)
    gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", size_coarse)
    gmsh.option.setNumber("Mesh.MeshSizeMin", min(size_coarse, size_fine or size_coarse) * 0.05)
    if size_fine is not None and fine_box_mm is not None:
        f = gmsh.model.mesh.field.add("Box")
        x0, x1, y0, y1, z0, z1 = fine_box_mm
        for k, v in dict(VIn=size_fine, VOut=size_coarse, XMin=x0, XMax=x1, YMin=y0, YMax=y1,
                         ZMin=z0, ZMax=z1, Thickness=2.0).items():
            gmsh.model.mesh.field.setNumber(f, k, v)
        gmsh.model.mesh.field.setAsBackgroundMesh(f)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10)  # HXT
    gmsh.model.mesh.generate(3)

    tags, coords, _ = gmsh.model.mesh.getNodes()
    tag2i = np.full(int(tags.max()) + 1, -1, dtype=np.int64)
    tag2i[tags.astype(np.int64)] = np.arange(len(tags))
    xyz = coords.reshape(-1, 3) * 1e-3
    tets = []
    for _, s in gmsh.model.getEntities(3):
        et, _, en = gmsh.model.mesh.getElements(3, s)
        for t, nn in zip(et, en):
            if t == 4:
                tets.append(tag2i[np.asarray(nn, dtype=np.int64)].reshape(-1, 4))
    tets = np.vstack(tets)
    surfaces = []
    for _, s in gmsh.model.getEntities(2):
        x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(2, s)
        et, _, en = gmsh.model.mesh.getElements(2, s)
        tris = np.vstack([tag2i[np.asarray(nn, dtype=np.int64)].reshape(-1, 3)
                          for t, nn in zip(et, en) if t == 2])
        planar = abs(z1 - z0) < 1e-6
        nz = round(gmsh.model.getNormal(s, [0.5, 0.5])[2]) if planar else 0
        surfaces.append(dict(tag=s, tris=tris, z_mm=round(z0, 4) if planar else None, nz=nz))
    gmsh.finalize()
    # drop orphan nodes (geometry points not in any tet)
    used = np.unique(tets)
    remap = np.full(len(xyz), -1, dtype=np.int64)
    remap[used] = np.arange(len(used))
    xyz = xyz[used]
    tets = remap[tets]
    for s in surfaces:
        s["tris"] = remap[s["tris"]]
    return Body(name, k0, n, xyz, tets, surfaces, c0=c0, cn=cn)


def plane_tris(body: Body, z_mm: float, nz: int):
    tr = [s["tris"] for s in body.surfaces
          if s["z_mm"] is not None and abs(s["z_mm"] - z_mm) < 1e-3 and s["nz"] == nz]
    if not tr:
        raise ValueError(f"{body.name}: no planar face at z={z_mm} mm, nz={nz}")
    return np.vstack(tr)


def tri_area(xyz, tris):
    a, b, c = xyz[tris[:, 0]], xyz[tris[:, 1]], xyz[tris[:, 2]]
    return 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)


def lumped_nodal_area(xyz, tris):
    A = tri_area(xyz, tris)
    nodes = np.unique(tris)
    acc = np.zeros(len(xyz))
    np.add.at(acc, tris.ravel(), np.repeat(A / 3.0, 3))
    return nodes, acc[nodes]


def locate_xy(pts_xy, xyzB, trisB, k=16):
    """For each xy point find a containing triangle of B (projected on xy) and barycentric weights."""
    P = xyzB[trisB][:, :, :2]                        # (T,3,2)
    cen = P.mean(axis=1)
    tree = cKDTree(cen)
    _, cand = tree.query(pts_xy, k=min(k, len(cen)))
    found = np.full(len(pts_xy), -1)
    W = np.zeros((len(pts_xy), 3))
    for j in range(cand.shape[1]):
        todo = found < 0
        if not todo.any():
            break
        t = cand[todo, j]
        a, b, c = P[t, 0], P[t, 1], P[t, 2]
        p = pts_xy[todo]
        v0, v1, v2 = b - a, c - a, p - a
        den = v0[:, 0] * v1[:, 1] - v1[:, 0] * v0[:, 1]
        l1 = (v2[:, 0] * v1[:, 1] - v1[:, 0] * v2[:, 1]) / den
        l2 = (v0[:, 0] * v2[:, 1] - v2[:, 0] * v0[:, 1]) / den
        l0 = 1 - l1 - l2
        ok = (l0 >= -1e-9) & (l1 >= -1e-9) & (l2 >= -1e-9)
        idx = np.flatnonzero(todo)[ok]
        found[idx] = t[ok]
        W[idx] = np.c_[l0, l1, l2][ok]
    return found, W

# ---------------------------------------------------------------- interface laws


def _layer_dT(Tc, q, a, n):
    """Temperature rise across one layer h=a*T^n carrying flux q from cold side Tc."""
    m = n + 1.0
    x = q * m / (a * Tc ** m)
    Th = Tc * np.exp(np.log1p(x) / m)
    return Th


def stack_flux(T1, T2, layers):
    """Flux per area from T1 to T2 through series layers [(a, n), ...] and its partials.
    Layers are ordered from the T1 side to the T2 side; the law is symmetric in direction
    except for layer order, which only matters through the nonlinearity (handled exactly)."""
    T1 = np.asarray(T1, float)
    T2 = np.asarray(T2, float)
    s = np.where(T1 >= T2, 1.0, -1.0)
    hot = np.maximum(T1, T2)
    cold = np.minimum(T1, T2)
    # cold-side layer order: if T1 is hot, cold side is T2 -> traverse layers reversed
    dT = hot - cold
    qmax = np.full_like(hot, np.inf)
    for a, n in layers:
        m = n + 1.0
        qj = a / m * cold ** m * np.expm1(m * np.log1p(dT / cold))
        qmax = np.minimum(qmax, qj)
    lo = np.zeros_like(hot)
    hi = qmax.copy()

    def rise(q, s_):
        T = cold.copy()
        order = layers[::-1]
        out = np.empty_like(T)
        # per-node order depends on s: s>0 -> heat flows 1->2, cold side = layer[-1]
        T_a = T.copy()
        for a, n in order:
            T_a = _layer_dT(T_a, q, a, n)
        T_b = T.copy()
        for a, n in layers:
            T_b = _layer_dT(T_b, q, a, n)
        out = np.where(s_ > 0, T_a, T_b)
        return out

    for _ in range(90):
        mid = 0.5 * (lo + hi)
        over = rise(mid, s) > hot
        hi = np.where(over, mid, hi)
        lo = np.where(over, lo, mid)
    qh = 0.5 * (lo + hi)
    # partials by chain rule along the stack from the cold side
    P = np.ones_like(hot)
    Q = np.zeros_like(hot)
    T = cold.copy()
    for order_sign in (1,):
        Ta = cold.copy(); Pa = np.ones_like(hot); Qa = np.zeros_like(hot)
        for a, n in layers[::-1]:
            Tn = _layer_dT(Ta, qh, a, n)
            r = (Ta / Tn) ** n
            Pa, Qa = r * Pa, r * Qa + 1.0 / (a * Tn ** n)
            Ta = Tn
        Tb = cold.copy(); Pb = np.ones_like(hot); Qb = np.zeros_like(hot)
        for a, n in layers:
            Tn = _layer_dT(Tb, qh, a, n)
            r = (Tb / Tn) ** n
            Pb, Qb = r * Pb, r * Qb + 1.0 / (a * Tn ** n)
            Tb = Tn
        P = np.where(s > 0, Pa, Pb)
        Q = np.where(s > 0, Qa, Qb)
    q = s * qh
    dq_dT1 = np.where(s > 0, 1.0 / Q, P / Q)
    dq_dT2 = np.where(s > 0, -P / Q, -1.0 / Q)
    return q, dq_dT1, dq_dT2

# ---------------------------------------------------------------- tabulated materials


class LogTable:
    """Piecewise power law through (T, y) points (log-log linear), power-law extrapolation at both ends."""

    def __init__(self, T, y):
        self.lT = np.log(np.asarray(T, float))
        self.ly = np.log(np.asarray(y, float))
        self.sl = np.diff(self.ly) / np.diff(self.lT)

    def __call__(self, T):
        lt = np.log(T)
        i = np.clip(np.searchsorted(self.lT, lt) - 1, 0, len(self.sl) - 1)
        return np.exp(self.ly[i] + self.sl[i] * (lt - self.lT[i]))

    def with_slope(self, T):
        lt = np.log(T)
        i = np.clip(np.searchsorted(self.lT, lt) - 1, 0, len(self.sl) - 1)
        y = np.exp(self.ly[i] + self.sl[i] * (lt - self.lT[i]))
        return y, y * self.sl[i] / T


class MaterialTable:
    """k(T) [W/m/K] and volumetric C(T) [J/m^3/K] tables; enthalpy H(T) = int_0^T C dT'."""

    def __init__(self, Tk, k, TC, C):
        self.k = LogTable(Tk, k)
        self.C = LogTable(TC, C)
        g = np.geomspace(1e-4, 1e3, 6000)
        Cg = self.C(g)
        s0 = self.C.sl[0]
        H0 = Cg[0] * g[0] / (s0 + 1.0)
        self._g = g
        self._H = H0 + np.r_[0.0, np.cumsum(0.5 * (Cg[1:] + Cg[:-1]) * np.diff(g))]

    def H(self, T):
        return np.interp(T, self._g, self._H)


# ---------------------------------------------------------------- model


class Model:
    def __init__(self, bodies):
        self.bodies = bodies
        off = 0
        for b in bodies:
            b.offset = off
            off += len(b.xyz)
        self.N = off
        self.contacts = []   # dict(ia, ib(3), w(3), A, layers, name)
        self.baths = []      # dict(ia, A, layers, Tbath, name)
        self.f = np.zeros(self.N)
        self.tables = {}     # body name -> MaterialTable (overrides the power laws)
        self._prep_elements()

    def set_tables(self, tables):
        self.tables = dict(tables)

    def body(self, name):
        return next(b for b in self.bodies if b.name == name)

    def _prep_elements(self):
        self.el = []
        for b in self.bodies:
            X = b.xyz[b.tets]                                     # (E,4,3)
            M = np.concatenate([np.ones((len(X), 4, 1)), X], axis=2)
            Minv = np.linalg.inv(M)
            G = Minv[:, 1:, :]                                    # (E,3,4)
            vol = np.abs(np.linalg.det(M)) / 6.0
            Kl = vol[:, None, None] * np.einsum("eik,eil->ekl", G, G)
            gid = b.tets + b.offset
            self.el.append(dict(body=b, gid=gid, Kl=Kl, vol=vol))
        self.Vn = np.zeros(self.N)
        self.c0 = np.zeros(self.N)
        self.cn = np.ones(self.N)
        for e in self.el:
            np.add.at(self.Vn, e["gid"].ravel(), np.repeat(e["vol"] / 4.0, 4))
            b = e["body"]
            self.c0[b.offset:b.offset + len(b.xyz)] = b.c0
            self.cn[b.offset:b.offset + len(b.xyz)] = b.cn

    # -- interfaces
    def add_contact(self, name, A_body, A_z, A_nz, B_body, B_z, B_nz, layers, xy_filter=None):
        """xy_filter(x_mm, y_mm) -> bool mask keeps only part of the A face (e.g. corner islands)."""
        bA, bB = self.body(A_body), self.body(B_body)
        trisA = plane_tris(bA, A_z, A_nz)
        if xy_filter is not None:
            cen = bA.xyz[trisA].mean(axis=1) * 1e3
            trisA = trisA[xy_filter(cen[:, 0], cen[:, 1])]
        trisB = plane_tris(bB, B_z, B_nz)
        nodes, area = lumped_nodal_area(bA.xyz, trisA)
        tri, W = locate_xy(bA.xyz[nodes, :2], bB.xyz, trisB)
        ok = tri >= 0
        c = dict(name=name, ia=nodes[ok] + bA.offset, ib=trisB[tri[ok]] + bB.offset, w=W[ok],
                 A=area[ok], layers=layers, area_total=float(area[ok].sum()))
        self.contacts.append(c)
        return c

    def overlap_area(self, A_body, A_z, A_nz, B_body, B_z, B_nz):
        bA, bB = self.body(A_body), self.body(B_body)
        nodes, area = lumped_nodal_area(bA.xyz, plane_tris(bA, A_z, A_nz))
        tri, _ = locate_xy(bA.xyz[nodes, :2], bB.xyz, plane_tris(bB, B_z, B_nz))
        return float(area[tri >= 0].sum())

    def add_bath(self, name, body, z, nz, layers, Tbath, xy_filter=None):
        """Contact from a planar face of `body` to a fixed-temperature bath.
        xy_filter(x_mm, y_mm) -> bool mask keeps only part of the face (e.g. clip pads)."""
        b = self.body(body)
        tris = plane_tris(b, z, nz)
        if xy_filter is not None:
            cen = b.xyz[tris].mean(axis=1) * 1e3
            tris = tris[xy_filter(cen[:, 0], cen[:, 1])]
        nodes, area = lumped_nodal_area(b.xyz, tris)
        c = dict(name=name, ia=nodes + b.offset, A=area, layers=layers, Tbath=Tbath,
                 area_total=float(area.sum()))
        self.baths.append(c)
        return c

    def set_layers(self, name, layers):
        for c in self.contacts + self.baths:
            if c["name"] == name:
                c["layers"] = layers

    # -- loads
    def clear_loads(self):
        self.f[:] = 0.0

    def add_surface_power(self, body, tris_local, P):
        b = self.body(body)
        A = tri_area(b.xyz, tris_local)
        np.add.at(self.f, (tris_local + b.offset).ravel(), np.repeat(P * A / A.sum() / 3.0, 3))

    # -- solve
    def residual_jacobian(self, T):
        rows, cols, vals = [], [], []
        R = -self.f.copy()
        for e in self.el:
            b, gid, Kl = e["body"], e["gid"], e["Kl"]
            Te = T[gid]
            Tm = Te.mean(axis=1)
            if b.name in self.tables:
                k, dk = self.tables[b.name].k.with_slope(Tm)
            else:
                k = b.k0 * Tm ** b.n
                dk = b.k0 * b.n * Tm ** (b.n - 1)
            KT = np.einsum("ekl,el->ek", Kl, Te)
            np.add.at(R, gid.ravel(), (k[:, None] * KT).ravel())
            J = k[:, None, None] * Kl + (dk / 4.0)[:, None, None] * KT[:, :, None]
            rows.append(np.repeat(gid, 4, axis=1).ravel())
            cols.append(np.tile(gid, (1, 4)).ravel())
            vals.append(J.ravel())
        for c in self.contacts:
            ia, ib, w, A = c["ia"], c["ib"], c["w"], c["A"]
            Tb = (T[ib] * w).sum(axis=1)
            q, d1, d2 = stack_flux(T[ia], Tb, c["layers"])
            np.add.at(R, ia, A * q)
            np.add.at(R, ib.ravel(), (-w * (A * q)[:, None]).ravel())
            # d(R_a)/dTa, d(R_a)/dTbj, d(R_bj)/dTa, d(R_bj)/dTbk
            rows += [ia, np.repeat(ia, 3), ib.ravel(), np.repeat(ib, 3, axis=1).ravel()]
            cols += [ia, ib.ravel(), np.repeat(ia, 3), np.tile(ib, (1, 3)).ravel()]
            vals += [A * d1, (A[:, None] * d2[:, None] * w).ravel(),
                     (-w * (A * d1)[:, None]).ravel(),
                     (-(w[:, :, None] * w[:, None, :]) * (A * d2)[:, None, None]).ravel()]
        for c in self.baths:
            ia, A = c["ia"], c["A"]
            q, d1, _ = stack_flux(T[ia], np.full(len(ia), c["Tbath"]), c["layers"])
            np.add.at(R, ia, A * q)
            rows.append(ia); cols.append(ia); vals.append(A * d1)
        J = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(self.N, self.N)).tocsc()
        return R, J

    def solve(self, T0, tol=1e-10, maxit=60, verbose=False):
        T = T0.copy()
        for it in range(maxit):
            R, J = self.residual_jacobian(T)
            dT = spla.spsolve(J, -R)
            # damping: keep T positive and limit relative change
            lim = np.min(np.where(dT < 0, -0.5 * T / np.minimum(dT, -1e-300), np.inf))
            alpha = min(1.0, lim)
            T = T + alpha * dT
            rel = np.max(np.abs(alpha * dT) / T)
            if verbose:
                print(f"    newton {it}: alpha={alpha:.3f} max|dT|/T={rel:.2e}")
            if rel < tol:
                return T, it + 1
        raise RuntimeError(f"Newton did not converge (last rel={rel:.2e})")

    def enthalpy(self, T):
        H = self.Vn * self.c0 * T ** (self.cn + 1.0) / (self.cn + 1.0)
        for b in self.bodies:
            if b.name in self.tables:
                sl = slice(b.offset, b.offset + len(b.xyz))
                H[sl] = self.Vn[sl] * self.tables[b.name].H(T[sl])
        return H

    def heat_capacity(self, T):
        C = self.Vn * self.c0 * T ** self.cn
        for b in self.bodies:
            if b.name in self.tables:
                sl = slice(b.offset, b.offset + len(b.xyz))
                C[sl] = self.Vn[sl] * self.tables[b.name].C(T[sl])
        return C

    def solve_transient(self, T0, times, tol=1e-8, maxit=40, load_fn=None, callback=None, bath_fn=None):
        """Implicit Euler with exact enthalpy H(T) (energy conserving).
        times: increasing array with times[0] = start. load_fn(t) -> nodal load vector (else self.f).
        Exact Newton; each linear solve is GMRES preconditioned by an LU factorization that is
        reused across iterations and time steps and refreshed only when GMRES struggles.
        Returns the array of fields (len(times), N)."""
        T = T0.copy()
        out = [T.copy()]
        f_static = self.f.copy()
        lu = None
        self.n_factor = 0
        for i in range(1, len(times)):
            dt = times[i] - times[i - 1]
            if load_fn is not None:
                self.f = load_fn(times[i])
            if bath_fn is not None:
                for c in self.baths:
                    c["Tbath"] = bath_fn(times[i])
            H_old = self.enthalpy(T)
            Tn = T.copy()
            for it in range(maxit):
                R, J = self.residual_jacobian(Tn)
                R = R + (self.enthalpy(Tn) - H_old) / dt
                J = (J + sp.diags(self.heat_capacity(Tn) / dt)).tocsc()
                dT = None
                if lu is not None:
                    M = spla.LinearOperator(J.shape, lu.solve)
                    nits = [0]
                    x, info = spla.gmres(J, -R, M=M, tol=1e-11, atol=0.0, restart=40, maxiter=1,
                                         callback=lambda r: nits.__setitem__(0, nits[0] + 1),
                                         callback_type="pr_norm")
                    if info == 0:
                        dT = x
                    if info != 0 or nits[0] > 25:
                        lu = None          # refresh for the next solve
                if dT is None:
                    lu = spla.splu(J, permc_spec="COLAMD")
                    self.n_factor += 1
                    dT = lu.solve(-R)
                lim = np.min(np.where(dT < 0, -0.5 * Tn / np.minimum(dT, -1e-300), np.inf))
                alpha = min(1.0, lim)
                Tn = Tn + alpha * dT
                if np.max(np.abs(alpha * dT) / Tn) < tol:
                    break
            else:
                print(f"    warning: step {i} (t={times[i]:.3g} s) hit maxit")
            T = Tn
            out.append(T.copy())
            if callback:
                callback(i, times[i], T)
        self.f = f_static
        return np.array(out)

    def bath_power(self, T):
        out = {}
        for c in self.baths:
            q, _, _ = stack_flux(T[c["ia"]], np.full(len(c["ia"]), c["Tbath"]), c["layers"])
            out[c["name"]] = float((c["A"] * q).sum())
        return out
