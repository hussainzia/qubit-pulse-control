"""Analytic pulse shapes, sampled onto a piecewise-constant grid."""

import numpy as np


def time_grid(duration, dt):
    n = max(1, int(round(duration / dt)))
    return n, duration / n


def gaussian(duration, dt, area=np.pi, sigma_frac=0.25):
    """Truncated Gaussian, shifted to start and end at zero, scaled to the given pulse area.

    Returns (ox, oy, dt_actual). A pi-area pulse makes an X gate on an ideal two-level qubit.
    """
    n, dt = time_grid(duration, dt)
    t = (np.arange(n) + 0.5) * dt
    sigma = sigma_frac * duration
    g = np.exp(-0.5 * ((t - duration / 2) / sigma) ** 2)
    g -= np.exp(-0.5 * (duration / 2 / sigma) ** 2)
    g *= area / (g.sum() * dt)
    return g, np.zeros(n), dt


def drag(duration, dt, alpha, beta=1.0, area=np.pi, sigma_frac=0.25):
    """DRAG (Motzoi et al. 2009): add a quadrature component proportional to the derivative.

        Omega_y(t) = -beta * dOmega_x/dt / alpha

    beta = 0 is the plain Gaussian. The derivative is taken analytically, then sampled.
    """
    n, dt = time_grid(duration, dt)
    t = (np.arange(n) + 0.5) * dt
    sigma = sigma_frac * duration
    mid = duration / 2
    g = np.exp(-0.5 * ((t - mid) / sigma) ** 2)
    offset = np.exp(-0.5 * (mid / sigma) ** 2)
    scale = area / ((g - offset).sum() * dt)
    ox = scale * (g - offset)
    dox = scale * g * (-(t - mid) / sigma ** 2)
    oy = -beta * dox / alpha
    return ox, oy, dt
