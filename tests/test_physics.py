"""Physics sanity checks. If any of these fail, no result in the report can be trusted."""

import numpy as np
import pytest
from scipy.linalg import expm

from qcontrol import Transmon, mhz, propagate, x_gate_target, avg_gate_fidelity, leakage
from qcontrol.fidelity import channel_fidelity
from qcontrol.lindblad import propagate_channel
from qcontrol.pulses import gaussian, drag
from qcontrol import grape

X = x_gate_target()


def two_level():
    return Transmon(alpha=mhz(-200), levels=2)


def test_square_pi_pulse_is_an_x_gate_on_a_two_level_qubit():
    m = two_level()
    T = 10.0
    ox = np.full(100, np.pi / T)
    U = propagate(m, ox, np.zeros(100), T / 100)
    assert avg_gate_fidelity(U, X) == pytest.approx(1.0, abs=1e-12)


def test_rabi_oscillation_matches_analytic_formula():
    m = two_level()
    omega = mhz(25)
    for t in (3.0, 7.0, 13.0):
        U = expm(-1j * t * m.hamiltonian(omega, 0.0))
        assert abs(U[1, 0]) ** 2 == pytest.approx(np.sin(omega * t / 2) ** 2, abs=1e-12)


def test_detuned_rabi_has_reduced_amplitude():
    m = Transmon(alpha=mhz(-200), delta=mhz(10), levels=2)
    omega = mhz(10)
    gen = np.hypot(omega, m.delta)
    t = 17.0
    U = expm(-1j * t * m.hamiltonian(omega, 0.0))
    assert abs(U[1, 0]) ** 2 == pytest.approx((omega / gen) ** 2 * np.sin(gen * t / 2) ** 2, abs=1e-12)


def test_gaussian_pi_pulse_is_perfect_without_level_2():
    ox, oy, dt = gaussian(10.0, 0.1)
    assert ox.sum() * dt == pytest.approx(np.pi)
    U = propagate(two_level(), ox, oy, dt)
    assert 1 - avg_gate_fidelity(U, X) < 1e-12


def test_propagators_are_unitary():
    m = Transmon()
    ox, oy, dt = drag(6.0, 0.05, m.alpha, beta=0.7)
    U = propagate(m, ox, oy, dt)
    assert np.allclose(U.conj().T @ U, np.eye(3), atol=1e-12)


def test_level_2_causes_leakage_and_drag_reduces_it():
    m = Transmon()
    T = 6.0
    U_g = propagate(m, *gaussian(T, 0.05))
    U_d = propagate(m, *drag(T, 0.05, m.alpha, beta=1.0))
    assert leakage(m, U_g) > 1e-3
    assert leakage(m, U_d) < leakage(m, U_g) / 10


def test_fidelity_formulas_agree_for_unitary_channels():
    m = Transmon()
    ox, oy, dt = drag(5.0, 0.05, m.alpha, beta=0.5)
    U = propagate(m, ox, oy, dt)
    f_unitary = avg_gate_fidelity(U, X)
    f_channel = channel_fidelity(lambda r: U @ r @ U.conj().T, X, 3)
    assert f_channel == pytest.approx(f_unitary, abs=1e-12)


def test_lindblad_without_noise_equals_unitary():
    m = Transmon()
    ox, oy, dt = drag(5.0, 0.1, m.alpha, beta=0.5)
    U = propagate(m, ox, oy, dt)
    ch = propagate_channel(m, ox, oy, dt, T1=np.inf, T2=np.inf)
    assert channel_fidelity(ch, X, 3) == pytest.approx(avg_gate_fidelity(U, X), abs=1e-10)


def test_t1_decay_of_excited_state():
    m = Transmon()
    T1 = 20_000.0
    t = 5_000.0
    ch = propagate_channel(m, [0.0], [0.0], t, T1=T1, T2=2 * T1)
    rho = np.zeros((3, 3), complex)
    rho[1, 1] = 1
    assert ch(rho)[1, 1].real == pytest.approx(np.exp(-t / T1), rel=1e-9)


def test_t2_decay_of_coherence():
    m = Transmon(alpha=mhz(-200))
    T1, T2, t = 30_000.0, 20_000.0, 7_000.0
    ch = propagate_channel(m, [0.0], [0.0], t, T1=T1, T2=T2)
    rho = np.zeros((3, 3), complex)
    rho[0, 0] = rho[1, 1] = rho[0, 1] = rho[1, 0] = 0.5
    assert abs(ch(rho)[0, 1]) == pytest.approx(0.5 * np.exp(-t / T2), rel=1e-9)


def test_t2_cannot_exceed_twice_t1():
    with pytest.raises(ValueError):
        propagate_channel(Transmon(), [0.0], [0.0], 1.0, T1=10.0, T2=30.0)


def test_grape_gradient_matches_finite_differences():
    m = Transmon(delta=mhz(1.5))
    rng = np.random.default_rng(0)
    n, dt = 12, 0.4
    u = rng.normal(scale=0.6, size=2 * n)
    F, g = grape._fidelity_and_grad(m, u, n, dt, X, 0.97)
    eps = 1e-6
    for k in rng.choice(2 * n, size=8, replace=False):
        up, dn = u.copy(), u.copy()
        up[k] += eps
        dn[k] -= eps
        fd = (grape._fidelity_and_grad(m, up, n, dt, X, 0.97)[0]
              - grape._fidelity_and_grad(m, dn, n, dt, X, 0.97)[0]) / (2 * eps)
        assert g[k] == pytest.approx(fd, abs=1e-8)


def test_grape_beats_gaussian_on_a_short_gate():
    m = Transmon()
    T = 4.0
    ox, oy, dt = gaussian(T, 0.25)
    base = 1 - avg_gate_fidelity(propagate(m, ox, oy, dt), X)
    res = grape.optimize(m, X, T, 0.25, omega_max=mhz(300), init=(ox, oy), maxiter=300)
    assert res.infidelity < base / 100
    assert np.all(np.abs(res.ox) <= mhz(300) + 1e-9)


@pytest.mark.parametrize('T1,T2', [(50e3, 30e3), (50e3, 100e3), (20e3, 10e3)])
def test_idle_error_matches_first_order_decoherence_formula(T1, T2):
    """Waiting t under T1/T2 costs 1 - F = t/(6 T1) + t/(3 T2) to first order."""
    m = Transmon(levels=2)
    t = 20.0
    ch = propagate_channel(m, [0.0], [0.0], t, T1=T1, T2=T2)
    e = 1 - channel_fidelity(ch, np.eye(2), 2)
    assert e == pytest.approx(t / (6 * T1) + t / (3 * T2), rel=5e-3)
