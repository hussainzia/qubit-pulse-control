"""GRAPE (Khaneja et al. 2005): gradient ascent on piecewise-constant pulse amplitudes.

The gradient of each slice propagator is exact (Frechet derivative of the matrix
exponential), not the usual first-order approximation, so L-BFGS-B converges cleanly.

Robust GRAPE: maximise the mean fidelity over an ensemble of (amplitude scale, detuning)
samples, which trades a little peak fidelity for tolerance to calibration errors.
"""

from dataclasses import dataclass, replace

import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.optimize import minimize

from .fidelity import D, qubit_block


@dataclass
class GrapeResult:
    ox: np.ndarray
    oy: np.ndarray
    dt: float
    infidelity: float
    iterations: int


def _fidelity_and_grad(model, u, n, dt, target, scale):
    ox, oy = u[:n], u[n:]
    Hx, Hy = model.Hx, model.Hy
    steps, dsteps = [], []
    for x, y in zip(ox, oy):
        A = -1j * dt * model.hamiltonian(x, y, scale)
        Ux, dUx = expm_frechet(A, -1j * dt * scale * Hx)
        _, dUy = expm_frechet(A, -1j * dt * scale * Hy)
        steps.append(Ux)
        dsteps.append((dUx, dUy))
    # forward products R[k] = U_{k-1} ... U_0, backward L[k] = U_{n-1} ... U_{k+1}
    R = [np.eye(model.levels, dtype=complex)]
    for U in steps:
        R.append(U @ R[-1])
    Lb = [np.eye(model.levels, dtype=complex)]
    for U in reversed(steps):
        Lb.append(Lb[-1] @ U)
    Lb = Lb[::-1][1:]  # Lb[k] = product of steps after k

    U = R[-1]
    tdag = target.conj().T
    M = tdag @ qubit_block(U)
    trM = np.trace(M)
    F = (np.trace(M @ M.conj().T).real + abs(trM) ** 2) / (D * (D + 1))
    grad = np.empty(2 * n)
    for k in range(n):
        for j, dUk in enumerate(dsteps[k]):
            dM = tdag @ qubit_block(Lb[k] @ dUk @ R[k])
            dF = 2 * np.trace(dM @ M.conj().T).real + 2 * (np.conj(trM) * np.trace(dM)).real
            grad[j * n + k] = dF / (D * (D + 1))
    return F, grad


def optimize(model, target, duration, dt, omega_max, init=None, ensemble=None,
             smoothness=0.0, maxiter=500, tol=1e-12):
    """Find piecewise-constant (Omega_x, Omega_y) with |Omega| <= omega_max.

    ensemble: list of (amplitude_scale, detuning) pairs to average over (robust GRAPE).
    smoothness: weight of sum (u_{k+1} - u_k)^2, keeping pulses friendly to real electronics.
    """
    n = max(1, int(round(duration / dt)))
    dt = duration / n
    ensemble = ensemble or [(1.0, model.delta)]
    models = [(s, replace(model, delta=d)) for s, d in ensemble]
    u0 = np.zeros(2 * n) if init is None else np.concatenate(init)
    calls = {'n': 0}

    def cost(u):
        calls['n'] += 1
        total, grad = 0.0, np.zeros_like(u)
        for s, m in models:
            F, g = _fidelity_and_grad(m, u, n, dt, target, s)
            total += 1 - F
            grad -= g
        total /= len(models)
        grad /= len(models)
        if smoothness:
            for part in (slice(0, n), slice(n, 2 * n)):
                v = u[part]
                diff = np.diff(v)
                total += smoothness * np.sum(diff ** 2)
                gs = np.zeros_like(v)
                gs[:-1] -= 2 * smoothness * diff
                gs[1:] += 2 * smoothness * diff
                grad[part] += gs
        return total, grad

    res = minimize(cost, u0, jac=True, method='L-BFGS-B',
                   bounds=[(-omega_max, omega_max)] * (2 * n),
                   options={'maxiter': maxiter, 'ftol': tol, 'gtol': 1e-12})
    u = res.x
    infid = np.mean([1 - _fidelity_and_grad(m, u, n, dt, target, s)[0] for s, m in models])
    return GrapeResult(u[:n], u[n:], dt, float(infid), res.nit)


def unitary(model, result, scale=1.0):
    U = np.eye(model.levels, dtype=complex)
    for x, y in zip(result.ox, result.oy):
        U = expm(-1j * result.dt * model.hamiltonian(x, y, scale)) @ U
    return U
