#!/usr/bin/env python3
"""Run every experiment in the report and regenerate figures/, results/ and the README tables.

    python experiments/run_all.py           # full study (a few minutes)
    python experiments/run_all.py --quick   # smoke test used by CI
"""

import argparse
import json
import os
import re
import sys
import time
from dataclasses import replace

import numpy as np
from scipy.optimize import minimize

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from scipy.linalg import expm  # noqa: E402

from qcontrol import Transmon, mhz, propagate, x_gate_target, avg_gate_fidelity, leakage  # noqa: E402
from qcontrol.fidelity import channel_fidelity  # noqa: E402
from qcontrol.lindblad import propagate_channel  # noqa: E402
from qcontrol.pulses import gaussian, drag  # noqa: E402
from qcontrol import grape  # noqa: E402

# ----------------------------------------------------------------------------- parameters
P = {
    'alpha_MHz': -200.0,      # transmon anharmonicity
    'dt_ns': 0.5,             # 2 GS/s arbitrary waveform generator, zero-order hold
    'omega_max_MHz': 200.0,   # maximum Rabi frequency per quadrature
    'T1_us': 50.0,
    'T2_us': 30.0,
    'robust_scales': [0.98, 1.0, 1.02],
    'robust_detunings_MHz': [-1.0, 0.0, 1.0],
}
MODEL = Transmon(alpha=mhz(P['alpha_MHz']))
X = x_gate_target()
DT = P['dt_ns']
OMAX = mhz(P['omega_max_MHz'])
FLOOR = 1e-12  # errors below this are numerically zero; shown at this level on log plots
COLORS = {'Gaussian': '#8892a6', 'DRAG': '#f5a524', 'DRAG + detuning': '#e4572e',
          'GRAPE': '#1e9bff', 'Robust GRAPE': '#22c55e'}

plt.rcParams.update({'figure.dpi': 120, 'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.3,
                     'axes.spines.top': False, 'axes.spines.right': False})


def err(U):
    return max(1 - avg_gate_fidelity(U, X), 0.0)


def detuned(df, base=MODEL):
    """Model seen by a drive shifted by df from its nominal frequency."""
    return replace(base, delta=base.delta - df)


# ----------------------------------------------------------------------------- pulse families
def gaussian_pulse(T):
    ox, oy, dt = gaussian(T, DT)
    return dict(ox=ox, oy=oy, dt=dt, df=0.0)


def drag_pulse(T, with_detuning):
    """Calibrate DRAG the way a lab would: tune beta (and optionally the drive frequency)."""
    def e(beta, df):
        return err(propagate(detuned(df), *drag(T, DT, MODEL.alpha, beta=beta)))
    betas = np.linspace(-0.5, 2.0, 126)
    beta = float(min(betas, key=lambda b: e(b, 0.0)))
    df = 0.0
    if with_detuning:
        r = minimize(lambda p: np.log10(e(p[0], p[1]) + 1e-16), [beta, 0.0], method='Nelder-Mead',
                     options={'xatol': 1e-7, 'fatol': 1e-7, 'maxiter': 3000})
        beta, df = float(r.x[0]), float(r.x[1])
    ox, oy, dt = drag(T, DT, MODEL.alpha, beta=beta)
    return dict(ox=ox, oy=oy, dt=dt, df=df, beta=beta)


def grape_pulse(T, restarts, seed=0, ensemble=None, init=None):
    """Best of several GRAPE runs: warm starts from DRAG and Gaussian, plus random smooth starts."""
    rng = np.random.default_rng(seed)
    n = max(1, int(round(T / DT)))
    inits = []
    if init is not None:
        inits.append(init)
    if ensemble is not None:
        restarts = 0  # robust runs are 9x more expensive: start from the given and DRAG pulses only
    d = drag_pulse(T, with_detuning=False)
    inits += [(d['ox'], d['oy']), gaussian(T, DT)[:2]]
    t = np.linspace(0, 1, n)
    for _ in range(restarts):
        k = rng.integers(1, 4, size=2)
        ph = rng.uniform(0, 2 * np.pi, size=2)
        inits.append((0.5 * OMAX * np.sin(np.pi * t) * np.cos(k[0] * np.pi * t + ph[0]),
                      0.5 * OMAX * np.sin(np.pi * t) * np.cos(k[1] * np.pi * t + ph[1])))
    best = None
    for init_ in inits:
        r = grape.optimize(MODEL, X, T, DT, OMAX, init=init_, ensemble=ensemble, maxiter=1500)
        if best is None or r.infidelity < best.infidelity:
            best = r
        if best.infidelity < 1e-14 and ensemble is None:
            break
    return dict(ox=best.ox, oy=best.oy, dt=best.dt, df=0.0, iterations=best.iterations)


def unitary_of(p, base=MODEL, scale=1.0, extra_df=0.0):
    return propagate(detuned(p['df'] + extra_df, base), p['ox'], p['oy'], p['dt'], scale=scale)


def noisy_error(p):
    ch = propagate_channel(detuned(p['df']), p['ox'], p['oy'], p['dt'],
                           T1=P['T1_us'] * 1e3, T2=P['T2_us'] * 1e3)
    return max(1 - channel_fidelity(ch, X, MODEL.levels), 0.0)


# ----------------------------------------------------------------------------- experiments
def exp_drag_beta(T=10.0):
    betas = np.linspace(-0.25, 1.75, 81)
    rows = []
    for b in betas:
        U = propagate(MODEL, *drag(T, DT, MODEL.alpha, beta=b))
        rows.append((b, err(U), leakage(MODEL, U)))
    rows = np.array(rows)
    b_err = float(rows[np.argmin(rows[:, 1]), 0])
    b_leak = float(rows[np.argmin(rows[:, 2]), 0])

    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.semilogy(rows[:, 0], rows[:, 1], color=COLORS['DRAG'], lw=2, label='gate error')
    ax.semilogy(rows[:, 0], np.maximum(rows[:, 2], FLOOR), color='#6c5ce7', lw=2, ls='--', label='leakage to |2⟩')
    ax.axvline(b_err, color=COLORS['DRAG'], lw=1, alpha=0.6)
    ax.axvline(b_leak, color='#6c5ce7', lw=1, alpha=0.6)
    ax.set_xlabel('DRAG coefficient β   (Ω_y = −β Ω̇_x / α)')
    ax.set_ylabel('error')
    ax.set_title(f'DRAG calibration, {T:g} ns X gate')
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, 'figures', 'fig1_drag_beta.png'))
    plt.close(fig)
    return {'duration_ns': T, 'beta_min_error': b_err, 'beta_min_leakage': b_leak,
            'error_at_beta_min_error': float(rows[:, 1].min()), 'leakage_at_beta_min_leakage': float(rows[:, 2].min())}


def exp_duration(durations, restarts):
    out = {k: [] for k in ('Gaussian', 'DRAG', 'DRAG + detuning', 'GRAPE')}
    pulses = {}
    for T in durations:
        t0 = time.time()
        fams = {
            'Gaussian': gaussian_pulse(T),
            'DRAG': drag_pulse(T, False),
            'DRAG + detuning': drag_pulse(T, True),
            'GRAPE': grape_pulse(T, restarts),
        }
        for name, p in fams.items():
            U = unitary_of(p)
            out[name].append({'T': T, 'error': err(U), 'leakage': leakage(MODEL, U),
                              'error_with_decoherence': noisy_error(p),
                              **({'beta': p['beta']} if 'beta' in p else {}),
                              **({'detuning_MHz': p['df'] / (2 * np.pi) * 1e3} if p['df'] else {})})
        pulses[T] = fams
        print(f'  T={T:>4} ns  ' + '  '.join(f"{k}: {out[k][-1]['error']:.1e}" for k in out)
              + f'  ({time.time() - t0:.1f}s)', flush=True)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))
    for name, rows in out.items():
        T = [r['T'] for r in rows]
        a1.semilogy(T, [max(r['error'], FLOOR) for r in rows], 'o-', color=COLORS[name], label=name, lw=2, ms=4)
        a2.semilogy(T, [max(r['leakage'], FLOOR) for r in rows], 'o-', color=COLORS[name], label=name, lw=2, ms=4)
    a1.axhline(1e-4, color='k', lw=0.8, ls=':')
    a1.text(durations[-1], 1.3e-4, '10⁻⁴', ha='right', fontsize=8)
    a1.set(xlabel='gate duration (ns)', ylabel='gate error  1 − F', title='Coherent gate error (no decoherence)')
    a2.set(xlabel='gate duration (ns)', ylabel='population leaked to |2⟩', title='Leakage')
    a1.set_ylim(FLOOR / 2, 1)
    a2.set_ylim(FLOOR / 2, 1)
    a1.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, 'figures', 'fig2_error_vs_duration.png'))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4))
    for name, rows in out.items():
        T = [r['T'] for r in rows]
        ax.semilogy(T, [r['error_with_decoherence'] for r in rows], 'o-', color=COLORS[name], label=name, lw=2, ms=4)
    Ts = np.linspace(durations[0], durations[-1], 200)
    T1, T2 = P['T1_us'] * 1e3, P['T2_us'] * 1e3
    # first-order error of simply waiting for T under T1/T2 (checked in tests/test_physics.py)
    ax.semilogy(Ts, Ts / (6 * T1) + Ts / (3 * T2), color='k', lw=1, ls='--',
                label='decoherence limit  T/(6T₁) + T/(3T₂)')
    ax.set(xlabel='gate duration (ns)', ylabel='gate error  1 − F',
           title=f"With decoherence (T₁ = {P['T1_us']:g} µs, T₂ = {P['T2_us']:g} µs)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, 'figures', 'fig4_decoherence.png'))
    plt.close(fig)
    return out, pulses


def exp_pulses(fams, T):
    fig, axes = plt.subplots(2, 2, figsize=(11, 6), sharex=True)
    for col, name in enumerate(('DRAG + detuning', 'GRAPE')):
        p = fams[name]
        t = np.arange(len(p['ox']) + 1) * p['dt']
        ax = axes[0, col]
        ax.step(t, np.append(p['ox'], p['ox'][-1]) / (2 * np.pi) * 1e3, where='post', color=COLORS[name], lw=2, label='Ω_x (in phase)')
        ax.step(t, np.append(p['oy'], p['oy'][-1]) / (2 * np.pi) * 1e3, where='post', color='#6c5ce7', lw=2, label='Ω_y (quadrature)')
        ax.axhline(P['omega_max_MHz'], color='k', lw=0.7, ls=':')
        ax.axhline(-P['omega_max_MHz'], color='k', lw=0.7, ls=':')
        ax.set(title=f'{name} pulse, {T:g} ns', ylabel='Rabi frequency / 2π (MHz)')
        ax.legend(fontsize=8)
        # populations for input |0>, sampled finely inside each slice
        m = detuned(p['df'])
        psi = np.array([1, 0, 0], complex)
        ts, pops = [0.0], [np.abs(psi) ** 2]
        sub = 10
        for k, (x, y) in enumerate(zip(p['ox'], p['oy'])):
            step = expm(-1j * p['dt'] / sub * m.hamiltonian(x, y))
            for j in range(sub):
                psi = step @ psi
                ts.append((k + (j + 1) / sub) * p['dt'])
                pops.append(np.abs(psi) ** 2)
        pops = np.array(pops)
        ax = axes[1, col]
        for lvl, c in zip(range(3), ('#8892a6', '#1e9bff', '#e4572e')):
            ax.plot(ts, pops[:, lvl], color=c, lw=2, label=f'|{lvl}⟩')
        ax.set(xlabel='time (ns)', ylabel='population (start in |0⟩)')
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, 'figures', 'fig3_pulses.png'))
    plt.close(fig)


def robust_ensemble():
    return [(sc, mhz(d)) for sc in P['robust_scales'] for d in P['robust_detunings_MHz']]


AMP_RANGE = np.linspace(-0.05, 0.05, 41)
DET_RANGE = np.linspace(-3, 3, 41)


def worst_case(p, amp=0.02, det=1.0):
    """Worst error over amplitude errors within +-amp and frequency drifts within +-det MHz."""
    ea = max(err(unitary_of(p, scale=1 + a)) for a in np.linspace(-amp, amp, 9))
    ed = max(err(unitary_of(p, extra_df=-mhz(d))) for d in np.linspace(-det, det, 9))
    return max(ea, ed)


def exp_robustness(durations, detail_T, restarts):
    ens = robust_ensemble()
    sweep = {k: [] for k in ('DRAG + detuning', 'GRAPE', 'Robust GRAPE')}
    detail = None
    for T in durations:
        t0 = time.time()
        fams = {'DRAG + detuning': drag_pulse(T, True), 'GRAPE': grape_pulse(T, restarts)}
        fams['Robust GRAPE'] = grape_pulse(T, restarts, ensemble=ens, init=(fams['GRAPE']['ox'], fams['GRAPE']['oy']))
        for k, p in fams.items():
            sweep[k].append({'T': T, 'nominal_error': err(unitary_of(p)), 'worst_error': worst_case(p)})
        if T == detail_T:
            detail = fams
        print(f'  T={T:>4} ns  ' + '  '.join(f"{k}: {sweep[k][-1]['worst_error']:.1e}" for k in sweep)
              + f'  ({time.time() - t0:.1f}s)', flush=True)

    fig, (a0, a1, a2) = plt.subplots(1, 3, figsize=(15, 4))
    for k, rows in sweep.items():
        a0.semilogy([r['T'] for r in rows], [max(r['worst_error'], FLOOR) for r in rows], 'o-', color=COLORS[k], lw=2, label=k)
    a0.set(xlabel='gate duration (ns)', ylabel='worst-case gate error',
           title='Worst case over ±2 % amplitude, ±1 MHz frequency')
    a0.legend()
    res = {}
    for name, p in detail.items():
        ea = [err(unitary_of(p, scale=1 + a)) for a in AMP_RANGE]
        ed = [err(unitary_of(p, extra_df=-mhz(d))) for d in DET_RANGE]
        a1.semilogy(AMP_RANGE * 100, np.maximum(ea, FLOOR), color=COLORS[name], lw=2, label=name)
        a2.semilogy(DET_RANGE, np.maximum(ed, FLOOR), color=COLORS[name], lw=2, label=name)
        i2 = np.abs(AMP_RANGE) <= 0.02 + 1e-12
        j1 = np.abs(DET_RANGE) <= 1 + 1e-12
        res[name] = {
            'nominal_error': err(unitary_of(p)),
            'worst_error_amp_pm2pct': float(np.max(np.array(ea)[i2])),
            'worst_error_amp_pm5pct': float(np.max(ea)),
            'worst_error_detuning_pm1MHz': float(np.max(np.array(ed)[j1])),
            'worst_error_detuning_pm3MHz': float(np.max(ed)),
        }
    for a in (a1, a2):
        a.axvspan(-2 if a is a1 else -1, 2 if a is a1 else 1, color='#22c55e', alpha=0.07)
        a.set_ylim(FLOOR / 2, 1)
    a1.set(xlabel='amplitude miscalibration (%)', ylabel='gate error', title=f'Amplitude error, {detail_T:g} ns gate')
    a2.set(xlabel='qubit frequency drift (MHz)', ylabel='gate error', title=f'Frequency drift, {detail_T:g} ns gate')
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, 'figures', 'fig5_robustness.png'))
    plt.close(fig)
    return sweep, res


def exp_speed_limit(grid, restarts, threshold=1e-4):
    rows = []
    for T in grid:
        p = grape_pulse(T, restarts, seed=1)
        rows.append({'T': T, 'error': err(unitary_of(p))})
    ok = [r['T'] for r in rows if r['error'] < threshold]
    return {'threshold': threshold, 'grid': rows, 'min_duration_ns': min(ok) if ok else None}


# ----------------------------------------------------------------------------- report tables
def fmt(x):
    if x is None:
        return '–'
    if x < FLOOR:
        return '< 10⁻¹²'
    m, e = f'{x:.1e}'.split('e')
    return f'{m} × 10<sup>{int(e)}</sup>'


def tables(summary):
    d = summary['duration']
    lines = ['**Coherent gate error** (no decoherence), X gate, 2 GS/s, |Ω| ≤ 200 MHz:', '',
             '| Duration | Gaussian | DRAG | DRAG + detuning | GRAPE |', '|---:|---:|---:|---:|---:|']
    for i, row in enumerate(d['Gaussian']):
        lines.append(f"| {row['T']:g} ns | " + ' | '.join(fmt(d[k][i]['error']) for k in ('Gaussian', 'DRAG', 'DRAG + detuning', 'GRAPE')) + ' |')
    lines += ['', f"**With decoherence** (T₁ = {P['T1_us']:g} µs, T₂ = {P['T2_us']:g} µs): best duration and error per method:", '',
              '| Method | Best duration | Error |', '|---|---:|---:|']
    for k in ('Gaussian', 'DRAG', 'DRAG + detuning', 'GRAPE'):
        best = min(d[k], key=lambda r: r['error_with_decoherence'])
        lines.append(f"| {k} | {best['T']:g} ns | {fmt(best['error_with_decoherence'])} |")
    sw = summary['robustness_sweep']
    lines += ['', '**Robustness vs duration**: worst-case error over ±2 % amplitude and ±1 MHz frequency error:', '',
              '| Duration | DRAG + detuning | GRAPE | Robust GRAPE |', '|---:|---:|---:|---:|']
    for i, row in enumerate(sw['GRAPE']):
        lines.append(f"| {row['T']:g} ns | " + ' | '.join(fmt(sw[k][i]['worst_error']) for k in ('DRAG + detuning', 'GRAPE', 'Robust GRAPE')) + ' |')
    r = summary['robustness']
    lines += ['', f"**Robustness detail** ({summary['robustness_duration_ns']:g} ns gate): worst-case error over each range:", '',
              '| Method | Nominal | Amplitude ±2 % | Amplitude ±5 % | Frequency ±1 MHz | Frequency ±3 MHz |', '|---|---:|---:|---:|---:|---:|']
    for k, v in r.items():
        lines.append(f"| {k} | {fmt(v['nominal_error'])} | {fmt(v['worst_error_amp_pm2pct'])} | {fmt(v['worst_error_amp_pm5pct'])} | "
                     f"{fmt(v['worst_error_detuning_pm1MHz'])} | {fmt(v['worst_error_detuning_pm3MHz'])} |")
    b = summary['drag_beta']
    q = summary['speed_limit']
    lines += ['', f"**DRAG calibration** at {b['duration_ns']:g} ns: lowest gate error at β = {b['beta_min_error']:.2f}, "
              f"lowest leakage at β = {b['beta_min_leakage']:.2f}.",
              '', f"**Speed limit**: the shortest duration on the grid where GRAPE reaches error < 10⁻⁴ is "
              f"**{q['min_duration_ns']:g} ns** (" + ', '.join(f"{g['T']:g} ns → {fmt(g['error'])}" for g in q['grid']) + ').']
    return '\n'.join(lines)


def update_readme(md):
    path = os.path.join(ROOT, 'README.md')
    if not os.path.exists(path):
        return
    s = open(path, encoding='utf-8').read()
    new = re.sub(r'(<!-- RESULTS:START -->).*?(<!-- RESULTS:END -->)', lambda m: f'{m.group(1)}\n{md}\n{m.group(2)}', s, flags=re.S)
    open(path, 'w', encoding='utf-8').write(new)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--quick', action='store_true')
    args = ap.parse_args()
    os.makedirs(os.path.join(ROOT, 'figures'), exist_ok=True)
    os.makedirs(os.path.join(ROOT, 'results'), exist_ok=True)
    restarts = 1 if args.quick else 4
    durations = [4, 6, 10] if args.quick else [3, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 40]
    t0 = time.time()
    summary = {'parameters': P}
    print('DRAG beta scan')
    summary['drag_beta'] = exp_drag_beta()
    print('error vs duration')
    summary['duration'], pulses = exp_duration(durations, restarts)
    show_T = 6 if 6 in pulses else durations[0]
    exp_pulses(pulses[show_T], show_T)
    print('robustness')
    rob_T = [8, 12] if args.quick else [6, 8, 10, 12, 14, 16, 20]
    summary['robustness_duration_ns'] = float(rob_T[-1] if args.quick else 16)
    summary['robustness_sweep'], summary['robustness'] = exp_robustness(rob_T, summary['robustness_duration_ns'], restarts)
    print('speed limit')
    grid = [4.0, 5.0] if args.quick else [3.5, 4.0, 4.5, 5.0, 5.5, 6.0]
    summary['speed_limit'] = exp_speed_limit(grid, restarts)
    summary['runtime_s'] = round(time.time() - t0, 1)
    with open(os.path.join(ROOT, 'results', 'quick.json' if args.quick else 'summary.json'), 'w') as f:
        json.dump(summary, f, indent=2)
    md = tables(summary)
    if not args.quick:
        with open(os.path.join(ROOT, 'results', 'tables.md'), 'w', encoding='utf-8') as f:
            f.write(md + '\n')
        update_readme(md)
    print(md)
    print(f'done in {summary["runtime_s"]} s')


if __name__ == '__main__':
    main()
