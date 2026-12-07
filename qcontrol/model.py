"""Transmon model: a weakly anharmonic oscillator truncated to three levels.

Units: time in ns, angular frequencies in rad/ns (2*pi * GHz).

In the frame rotating at the drive frequency, with the rotating-wave approximation,

    H(t) = delta * n + (alpha / 2) * n (n - 1)
           + (Omega_x(t) / 2) (a + a^dag) + (Omega_y(t) / 2) i (a^dag - a)

where n = a^dag a, delta = omega_01 - omega_drive and alpha = omega_12 - omega_01 < 0 is the
anharmonicity. Level |2> is what makes fast gates hard: the drive that flips |0> <-> |1>
also pushes population up to |2> ("leakage"), and only |alpha| separates the two transitions.
"""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import expm

TWO_PI = 2 * np.pi


def mhz(f):
    """Frequency in MHz -> angular frequency in rad/ns."""
    return TWO_PI * f * 1e-3


def lowering(levels=3):
    return np.diag(np.sqrt(np.arange(1, levels)), k=1).astype(complex)


@dataclass(frozen=True)
class Transmon:
    alpha: float = mhz(-200.0)   # anharmonicity, rad/ns
    delta: float = 0.0           # qubit - drive detuning, rad/ns
    levels: int = 3

    @property
    def a(self):
        return lowering(self.levels)

    @property
    def n(self):
        return np.diag(np.arange(self.levels)).astype(complex)

    @property
    def H0(self):
        k = np.arange(self.levels)
        return np.diag(self.delta * k + 0.5 * self.alpha * k * (k - 1)).astype(complex)

    @property
    def Hx(self):
        a = self.a
        return 0.5 * (a + a.conj().T)

    @property
    def Hy(self):
        a = self.a
        return 0.5j * (a.conj().T - a)

    def hamiltonian(self, ox, oy, scale=1.0):
        """H for one time slice. `scale` models an amplitude miscalibration."""
        return self.H0 + scale * (ox * self.Hx + oy * self.Hy)

    @property
    def P(self):
        """Projector onto the computational subspace {|0>, |1>}."""
        p = np.zeros((self.levels, self.levels), complex)
        p[0, 0] = p[1, 1] = 1
        return p


def propagate(model, ox, oy, dt, scale=1.0):
    """Unitary for piecewise-constant controls ox[k], oy[k] held for dt each."""
    U = np.eye(model.levels, dtype=complex)
    for x, y in zip(ox, oy):
        U = expm(-1j * dt * model.hamiltonian(x, y, scale)) @ U
    return U


def x_gate_target():
    """Ideal pi rotation about x on the qubit: exp(-i pi/2 sigma_x)."""
    return np.array([[0, -1j], [-1j, 0]])


def leakage(model, U):
    """Average population left outside {|0>,|1>} for inputs spread over the qubit subspace."""
    return 0.5 * sum(np.sum(np.abs(U[2:, k]) ** 2) for k in (0, 1))
