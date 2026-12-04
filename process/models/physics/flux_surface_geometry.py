"""Miller flux-surface geometry for the Sauter bootstrap calculation."""

import numpy as np
from scipy.interpolate import PchipInterpolator

from process.core.exceptions import ProcessValueError


def miller_shape_profiles(
    x: np.ndarray,
    kappa: float,
    kappa95: float,
    triang: float,
    triang95: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Interpolate assumed shape profiles and their radial derivatives.

    Raises
    ------
    ProcessValueError
        If the input radii or shape parameters are invalid.
    """
    if x.ndim != 1 or np.any(~np.isfinite(x)) or np.any((x < 0) | (x > 1)):
        raise ProcessValueError("Miller profile radii must be finite and in [0, 1]")
    if not all(np.isfinite(v) and v > 0 for v in (kappa, kappa95)):
        raise ProcessValueError("Miller elongations must be positive and finite")
    if not all(np.isfinite(v) and abs(v) < 1 for v in (triang, triang95)):
        raise ProcessValueError(
            "Miller triangularities must be finite and within (-1, 1)"
        )
    k = PchipInterpolator([0.0, 0.95, 1.0], [kappa95, kappa95, kappa])
    d = PchipInterpolator([0.0, 0.95, 1.0], [0.0, triang95, triang])
    return k(x), k(x, 1), d(x), d(x, 1)


def miller_surface_geometry(
    x: np.ndarray,
    theta: np.ndarray,
    rmajor: float,
    rminor: float,
    kappa: float,
    kappa95: float,
    triang: float,
    triang95: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return coordinates, Jacobian and squared radial gradient for Miller surfaces.

    Raises
    ------
    ProcessValueError
        If input parameters are invalid or the evaluated surfaces are not nested.
    """
    if (
        not np.isfinite(rminor)
        or rminor <= 0
        or not np.isfinite(rmajor)
        or rmajor <= rminor
        or np.any(x <= 0)
        or theta.ndim != 1
        or theta.size == 0
        or np.any(~np.isfinite(theta))
    ):
        raise ProcessValueError(
            "Miller surfaces require 0 < rminor < rmajor, positive radii "
            "and finite angles"
        )
    k, dk, delta, ddelta = miller_shape_profiles(x, kappa, kappa95, triang, triang95)
    x = x[:, None]
    k, dk, delta, ddelta = (v[:, None] for v in (k, dk, delta, ddelta))
    theta = theta[None, :]
    sin_theta = np.sin(theta)
    angle = theta + np.arcsin(delta) * sin_theta
    r = rmajor + rminor * x * np.cos(angle)
    z = rminor * x * k * sin_theta
    dr_dx = rminor * (
        np.cos(angle) - x * np.sin(angle) * ddelta * sin_theta / np.sqrt(1 - delta**2)
    )
    dr_dt = -rminor * x * np.sin(angle) * (1 + np.arcsin(delta) * np.cos(theta))
    dz_dx = rminor * (k + x * dk) * sin_theta
    dz_dt = rminor * x * k * np.cos(theta)
    jacobian = dr_dx * dz_dt - dr_dt * dz_dx
    if np.any(~np.isfinite(jacobian)) or np.any(jacobian <= 0) or np.any(r <= 0):
        raise ProcessValueError("Miller surfaces must be nested and have positive R")
    gradient_squared = (dr_dt**2 + dz_dt**2) / jacobian**2
    return r, z, jacobian, gradient_squared
