"""Average gate fidelity, with leakage, for unitaries and for noisy channels.

Unitary case (Pedersen, Moller & Molmer 2007), with M = U_target^dag (P U P) restricted to the
qubit block and d = 2:

    F = (Tr(M M^dag) + |Tr M|^2) / (d (d + 1))

Leakage shows up because P U P is no longer unitary, so Tr(M M^dag) < d.

Channel case, using the Pauli basis {sigma_j} of the qubit block. Nielsen's (2002) formula

    F = (sum_j Tr(U sigma_j^dag U^dag E(sigma_j)) + d^2) / (d^2 (d + 1))

assumes E is trace preserving. With leakage the projected map P E(.) P loses trace, and the
d^2 term must become d * Tr(P E(I) P). (Average |<psi|A_k|psi>|^2 over Kraus operators A_k:
sum_k Tr(A_k A_k^dag) = Tr(P E(I) P), and sum_k |Tr A_k|^2 = (1/d) sum_j Tr(...).) Using the
textbook form here overestimates fidelity; the tests caught exactly that. With this form a
unitary channel reproduces the unitary formula above to machine precision.
"""

import numpy as np

D = 2
PAULIS = [np.eye(2, dtype=complex), np.array([[0, 1], [1, 0]], complex),
          np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]


def qubit_block(U):
    return U[:2, :2]


def avg_gate_fidelity(U, target):
    M = target.conj().T @ qubit_block(U)
    return float((np.trace(M @ M.conj().T).real + abs(np.trace(M)) ** 2) / (D * (D + 1)))


def channel_fidelity(channel, target, levels):
    """`channel(rho_full)` maps a levels x levels density matrix to another one."""
    total = 0.0
    kept = 0.0  # Tr(P E(I) P): how much population stays in the qubit subspace, times d
    for s in PAULIS:
        full = np.zeros((levels, levels), complex)
        full[:2, :2] = s
        out = channel(full)[:2, :2]
        total += np.trace(target @ s.conj().T @ target.conj().T @ out).real
        if s is PAULIS[0]:
            kept = np.trace(out).real
    return float((total + D * kept) / (D ** 2 * (D + 1)))
