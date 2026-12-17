"""Energy drift benchmark: dual-panel animated GIFs + convergence plot."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import PillowWriter
import os
from copy import deepcopy

from cases.elliptic import Elliptic
from Trail import Trail

G = 1
T_FINAL    = 20
GIF_DT     = 0.01
STEP_SIZES = [0.001, 0.005, 0.01, 0.02, 0.05]
TRAIL_LEN  = 120
GIF_FRAMES = 300           # target number of GIF frames
OUTPUT_DIR = 'solutions/energy_benchmark'

_COLORS  = {'RK4': '#e74c3c', 'VelocityVerlet': '#3498db',
            'Leapfrog': '#2ecc71', 'Verlet': '#f39c12'}
_MARKERS = {'RK4': 'o',       'VelocityVerlet': 's',
            'Leapfrog': '^',   'Verlet': 'D'}


# ── helpers ───────────────────────────────────────────────────────────────────

def _accel(r1, r2, m2):
    diff = r1 - r2
    return -G * m2 / np.linalg.norm(diff)**3 * diff


def _energy(objects):
    KE = sum(0.5 * o.m * float(np.dot(o.v, o.v)) for o in objects)
    n  = len(objects)
    PE = sum(
        -G * objects[i].m * objects[j].m / np.linalg.norm(objects[i].r - objects[j].r)
        for i in range(n) for j in range(i + 1, n)
    )
    return KE + PE


def _snapshot(objects):
    return [o.r[0] for o in objects], [o.r[1] for o in objects]


# ── dual runners: return (energies_array, position_frames) ───────────────────

def _dual_rk4(init_objects, dt, n_steps):
    objects = deepcopy(init_objects)
    energies, frames = [], []
    for _ in range(n_steps):
        energies.append(_energy(objects))
        frames.append(_snapshot(objects))
        updates = {}
        for ob in objects:
            a1 = sum(_accel(ob.r, o.r, o.m) for o in objects if o is not ob)
            k1 = dt * a1;  l1 = dt * ob.v
            a2 = sum(_accel(ob.r + 0.5*l1, o.r, o.m) for o in objects if o is not ob)
            k2 = dt * a2;  l2 = dt * (ob.v + 0.5*k1)
            a3 = sum(_accel(ob.r + 0.5*l2, o.r, o.m) for o in objects if o is not ob)
            k3 = dt * a3;  l3 = dt * (ob.v + 0.5*k2)
            a4 = sum(_accel(ob.r + l3,     o.r, o.m) for o in objects if o is not ob)
            k4 = dt * a4;  l4 = dt * (ob.v + k3)
            updates[id(ob)] = (
                ob.r + (l1 + 2*l2 + 2*l3 + l4) / 6,
                ob.v + (k1 + 2*k2 + 2*k3 + k4) / 6,
            )
        for ob in objects:
            ob.r, ob.v = updates[id(ob)]
    return np.array(energies), frames


def _dual_velocity_verlet(init_objects, dt, n_steps):
    objects = deepcopy(init_objects)
    energies, frames = [], []
    for _ in range(n_steps):
        energies.append(_energy(objects))
        frames.append(_snapshot(objects))
        ur = {}
        for ob in objects:
            a = sum(_accel(ob.r, o.r, o.m) for o in objects if o is not ob)
            ur[id(ob)] = ob.r + ob.v * dt + 0.5 * a * dt**2
        uv = {}
        for ob in objects:
            a_old = sum(_accel(ob.r,         o.r,       o.m) for o in objects if o is not ob)
            a_new = sum(_accel(ur[id(ob)], ur[id(o)], o.m) for o in objects if o is not ob)
            uv[id(ob)] = ob.v + 0.5 * (a_old + a_new) * dt
        for ob in objects:
            ob.r = ur[id(ob)]
            ob.v = uv[id(ob)]
    return np.array(energies), frames


def _dual_leapfrog(init_objects, dt, n_steps):
    """Kick-then-drift (symplectic Euler), matching Leapfrog.py."""
    objects = deepcopy(init_objects)
    energies, frames = [], []
    for _ in range(n_steps):
        energies.append(_energy(objects))
        frames.append(_snapshot(objects))
        uv = {}
        for ob in objects:
            a = sum(_accel(ob.r, o.r, o.m) for o in objects if o is not ob)
            uv[id(ob)] = ob.v + a * dt
        for ob in objects:
            ob.v = uv[id(ob)]
        for ob in objects:
            ob.r = ob.r + ob.v * dt
    return np.array(energies), frames


def _dual_verlet(init_objects, dt, n_steps):
    """Position Verlet; uses backward-difference velocity for the energy curve."""
    objects = deepcopy(init_objects)
    n_obj   = len(objects)
    masses  = [o.m for o in objects]
    for ob in objects:
        a0 = sum(_accel(ob.r, o.r, o.m) for o in objects if o is not ob)
        ob.prev_r = ob.r - ob.v * dt + 0.5 * a0 * dt**2
    energies, frames = [], []
    for _ in range(n_steps):
        frames.append(_snapshot(objects))
        KE = sum(
            0.5 * masses[i] * float(np.dot(
                (objects[i].r - objects[i].prev_r) / dt,
                (objects[i].r - objects[i].prev_r) / dt,
            ))
            for i in range(n_obj)
        )
        PE = sum(
            -G * masses[i] * masses[j] / np.linalg.norm(objects[i].r - objects[j].r)
            for i in range(n_obj) for j in range(i + 1, n_obj)
        )
        energies.append(KE + PE)
        new_pos = []
        for ob in objects:
            a = sum(_accel(ob.r, o.r, o.m) for o in objects if o is not ob)
            new_pos.append(2 * ob.r - ob.prev_r + a * dt**2)
        for i, ob in enumerate(objects):
            ob.prev_r = ob.r
            ob.r      = new_pos[i]
    return np.array(energies), frames


_DUAL_RUNNERS = {
    'RK4':            _dual_rk4,
    'VelocityVerlet': _dual_velocity_verlet,
    'Leapfrog':       _dual_leapfrog,
    'Verlet':         _dual_verlet,
}


# ── pure energy runners (convergence plot) ────────────────────────────────────
# RK4 / VelocityVerlet / Leapfrog reuse their dual runners (frames discarded).
# Verlet gets central-difference velocity for more accurate convergence data.

def _run_rk4(o, dt, n):            return _dual_rk4(o, dt, n)[0]
def _run_velocity_verlet(o, dt, n): return _dual_velocity_verlet(o, dt, n)[0]
def _run_leapfrog(o, dt, n):        return _dual_leapfrog(o, dt, n)[0]


def _run_verlet(init_objects, dt, n_steps):
    """Central-difference velocity estimate for accurate convergence measurement."""
    objects = deepcopy(init_objects)
    n_obj   = len(objects)
    masses  = [o.m for o in objects]
    for ob in objects:
        a0 = sum(_accel(ob.r, o.r, o.m) for o in objects if o is not ob)
        ob.prev_r = ob.r - ob.v * dt + 0.5 * a0 * dt**2
    positions = [
        [ob.prev_r.copy() for ob in objects],
        [ob.r.copy()      for ob in objects],
    ]
    for _ in range(n_steps):
        new_pos = []
        for ob in objects:
            a = sum(_accel(ob.r, o.r, o.m) for o in objects if o is not ob)
            new_pos.append(2 * ob.r - ob.prev_r + a * dt**2)
        for i, ob in enumerate(objects):
            ob.prev_r = ob.r
            ob.r      = new_pos[i]
        positions.append([ob.r.copy() for ob in objects])
    energies = np.zeros(n_steps)
    for s in range(n_steps):
        v = [(positions[s+2][i] - positions[s][i]) / (2*dt) for i in range(n_obj)]
        KE = sum(0.5 * masses[i] * float(np.dot(v[i], v[i])) for i in range(n_obj))
        PE = sum(
            -G * masses[i] * masses[j] / np.linalg.norm(positions[s+1][i] - positions[s+1][j])
            for i in range(n_obj) for j in range(i+1, n_obj)
        )
        energies[s] = KE + PE
    return energies


_RUNNERS = {
    'RK4':            _run_rk4,
    'VelocityVerlet': _run_velocity_verlet,
    'Leapfrog':       _run_leapfrog,
    'Verlet':         _run_verlet,
}


# ── GIF creation ──────────────────────────────────────────────────────────────

def _make_dual_gif(method, energies, frames, case, dt):
    n     = len(frames)
    t_arr = np.linspace(0, dt * n, n)
    n_obj = len(frames[0][0])

    skip    = max(1, n // GIF_FRAMES)
    indices = list(range(0, n, skip))

    fig, (ax_sim, ax_en) = plt.subplots(1, 2, figsize=(12, 5))
    fig.suptitle(
        f'{case.get_name()} — {method}  ($\\Delta t = {dt}$)',
        fontsize=13, fontweight='bold',
    )

    # ── left: simulation ──────────────────────────────────────────────────────
    xlims = case.get_xlims()
    ylims = case.get_ylims()
    ax_sim.set_xlim(xlims[0], xlims[1])
    ax_sim.set_ylim(ylims[0], ylims[1])
    ax_sim.set_aspect('equal')
    ax_sim.grid(True, alpha=0.3)
    ax_sim.set_title('Simulation', fontsize=11)
    ax_sim.set_xlabel('$x$')
    ax_sim.set_ylabel('$y$')

    cmap        = plt.cm.tab10
    dots        = [ax_sim.plot([], [], 'o',  color=cmap(i/10), markersize=7)[0]             for i in range(n_obj)]
    trail_lines = [ax_sim.plot([], [], '-',  color=cmap(i/10), alpha=0.5, linewidth=0.9)[0] for i in range(n_obj)]
    trails      = [Trail(TRAIL_LEN) for _ in range(n_obj)]

    # ── right: energy ─────────────────────────────────────────────────────────
    E0   = energies[0]
    Emin = energies.min()
    Emax = energies.max()
    span = max(Emax - Emin, abs(E0) * 1e-3)
    ax_en.set_xlim(0, t_arr[-1])
    ax_en.set_ylim(Emin - span * 0.15, Emax + span * 0.15)
    ax_en.set_xlabel('Time')
    ax_en.set_ylabel('$E$')
    ax_en.set_title('Total Mechanical Energy', fontsize=11)
    ax_en.axhline(E0, color='gray', linestyle='--', linewidth=0.8, alpha=0.6, label='$E_0$')
    ax_en.legend(fontsize=9, loc='upper right')
    ax_en.grid(True, alpha=0.3)
    ax_en.ticklabel_format(style='sci', axis='y', scilimits=(-3, 3))

    e_line, = ax_en.plot([], [], color=_COLORS[method], linewidth=1.2)
    e_dot,  = ax_en.plot([], [], 'o', color=_COLORS[method], markersize=4)

    plt.tight_layout()

    out_dir  = f'{OUTPUT_DIR}/{method}'
    out_path = f'{out_dir}/{case.get_name()}_energy_{dt}.gif'
    os.makedirs(out_dir, exist_ok=True)

    writer = PillowWriter(fps=15)
    with writer.saving(fig, out_path, 100):
        for idx in indices:
            xs, ys = frames[idx]
            for i in range(n_obj):
                dots[i].set_data([xs[i]], [ys[i]])
                xt, yt = trails[i].update_trail(xs[i], ys[i])
                trail_lines[i].set_data(xt, yt)

            t_cur = t_arr[:idx + 1]
            e_cur = energies[:idx + 1]
            e_line.set_data(t_cur, e_cur)
            e_dot.set_data([t_cur[-1]], [e_cur[-1]])

            writer.grab_frame()

    plt.close(fig)
    print(f'    {out_path}')


# ── convergence plot ──────────────────────────────────────────────────────────

def _plot_convergence(results):
    fig, ax = plt.subplots(figsize=(8, 6))
    dt_arr = np.array(STEP_SIZES)

    for method in _RUNNERS:
        max_drifts = [
            np.max(np.abs((e - e[0]) / abs(e[0])))
            for e in results[method]
        ]
        ax.loglog(dt_arr, max_drifts,
                  marker=_MARKERS[method], color=_COLORS[method],
                  label=method, linewidth=1.5, markersize=7)

    rk4_d = [np.max(np.abs((e - e[0]) / abs(e[0]))) for e in results['RK4']]
    vv_d  = [np.max(np.abs((e - e[0]) / abs(e[0]))) for e in results['VelocityVerlet']]
    c4 = rk4_d[2] / STEP_SIZES[2]**4
    c2 = vv_d[2]  / STEP_SIZES[2]**2
    ax.loglog(dt_arr, c4 * dt_arr**4, 'k:',  alpha=0.45, label=r'$O(\Delta t^4)$')
    ax.loglog(dt_arr, c2 * dt_arr**2, 'k--', alpha=0.45, label=r'$O(\Delta t^2)$')

    ax.set_xlabel(r'Step size $\Delta t$', fontsize=12)
    ax.set_ylabel(r'$\max\,\left|\,(E - E_0)\,/\,E_0\,\right|$', fontsize=12)
    ax.set_title('Energy Error Convergence — Elliptic Orbit', fontsize=13)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3, which='both')
    plt.tight_layout()
    out = f'{OUTPUT_DIR}/energy_drift_convergence.png'
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f'    {out}')


# ── public entry point ────────────────────────────────────────────────────────

def run_energy_benchmark():
    case         = Elliptic()
    init_objects = case.get_objects()
    n_steps      = int(T_FINAL / GIF_DT)

    # Dual-panel GIFs — one per method
    for method, runner in _DUAL_RUNNERS.items():
        print(f'  {method}: simulating...')
        energies, frames = runner(init_objects, GIF_DT, n_steps)
        print(f'  {method}: writing GIF...')
        _make_dual_gif(method, energies, frames, case, GIF_DT)

    # Convergence data across all step sizes
    print('  Computing convergence data...')
    results = {m: [] for m in _RUNNERS}
    for method, runner in _RUNNERS.items():
        for dt in STEP_SIZES:
            n = int(T_FINAL / dt)
            results[method].append(runner(init_objects, dt, n))
    _plot_convergence(results)
