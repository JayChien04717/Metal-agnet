"""Join the SQUID ground landings to the ground plane before a Q3D / HFSS solve.

qiskit-metal draws 'squid_ground_<component>' as its own sheet. When it touches or overlaps 'ground_main_plane', Q3D sees two
overlapping nets and stops at once; over COM this appears only as Analyze error -2147352567 / -2147024349.
(AEDT message: "Net 'squid_ground_TC' and Net 'ground_main_plane' overlap.")

Usage: call ``join_squid_grounds(lom.sim.renderer)`` before ``lom.sim.run(...)``.
"""


def join_squid_grounds(renderer, prefix='squid_ground_', ground='ground_main_plane'):
    subtract = renderer.subtract_from_ground

    def subtract_and_join(*args, **kwargs):
        out = subtract(*args, **kwargs)
        names = [n for n in list(renderer.assign_perfE) if str(n).startswith(prefix)]
        if names:
            renderer.modeler.unite([ground, *names])
            for n in names:
                renderer.assign_perfE.remove(n)
        print('joined to ground:', names, flush=True)
        return out

    renderer.subtract_from_ground = subtract_and_join
