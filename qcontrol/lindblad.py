"""Open-system propagation (Lindblad master equation) with T1 relaxation and pure dephasing.

    drho/dt = -i[H, rho] + sum_k ( C_k rho C_k^dag - 1/2 {C_k^dag C_k, rho} )

    C_1 = sqrt(1/T1) a                     energy relaxation (|2> decays twice as fast as |1>)
    C_2 = sqrt(2 gamma_phi) n,  gamma_phi = 1/T2 - 1/(2 T1)      pure dephasing

Density matrices are vectorised column-wise, so vec(A rho B) = (B^T kron A) vec(rho).
"""

import numpy as np
from scipy.linalg import expm


def collapse_ops(model, T1, T2):
    if T2 > 2 * T1:
        raise ValueError('T2 cannot exceed 2*T1')
    ops = []
    if np.isfinite(T1):
        ops.append(np.sqrt(1 / T1) * model.a)
    gamma_phi = (1 / T2 if np.isfinite(T2) else 0.0) - (1 / (2 * T1) if np.isfinite(T1) else 0.0)
    if gamma_phi > 0:
        ops.append(np.sqrt(2 * gamma_phi) * model.n)
    return ops


def liouvillian(H, ops):
    d = H.shape[0]
    eye = np.eye(d)
    L = -1j * (np.kron(eye, H) - np.kron(H.T, eye))
    for C in ops:
        CdC = C.conj().T @ C
        L += np.kron(C.conj(), C) - 0.5 * np.kron(eye, CdC) - 0.5 * np.kron(CdC.T, eye)
    return L


def propagate_channel(model, ox, oy, dt, T1, T2, scale=1.0):
    """Return the channel as a function rho -> rho' for piecewise-constant controls."""
    ops = collapse_ops(model, T1, T2)
    d = model.levels
    S = np.eye(d * d, dtype=complex)
    for x, y in zip(ox, oy):
        S = expm(dt * liouvillian(model.hamiltonian(x, y, scale), ops)) @ S

    def channel(rho):
        return (S @ rho.reshape(-1, order='F')).reshape(d, d, order='F')
    return channel
