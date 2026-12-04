"""Miller flux-surface geometry for the Sauter bootstrap calculation."""

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import PchipInterpolator

from process.core import constants
from process.core.exceptions import ProcessValueError


def estimate_shafranov_shift(
    x: np.ndarray,
    pressure: np.ndarray,
    q: np.ndarray,
    rmajor: float,
    rminor: float,
    plasma_current: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Estimate a fixed-boundary shift using circular large-aspect-ratio equilibrium.

    Returns the shift and its derivative with respect to normalized radius.

    Raises
    ------
    ProcessValueError
        If the input profiles or plasma parameters are invalid.
    """
    if (
        x.ndim != 1
        or x.size < 3
        or pressure.shape != x.shape
        or q.shape != x.shape
        or not np.all(np.isfinite(x))
        or x[0] != 0
        or x[-1] != 1
        or np.any(np.diff(x) <= 0)
        or not np.all(np.isfinite(pressure))
        or np.any(pressure < 0)
        or not np.all(np.isfinite(q))
        or np.any(q <= 0)
        or not np.isfinite(rmajor)
        or rmajor <= 0
        or not np.isfinite(rminor)
        or rminor <= 0
        or not np.isfinite(plasma_current)
        or plasma_current == 0
    ):
        raise ProcessValueError("Invalid inputs to Shafranov shift estimate")

    edge_field = constants.RMU0 * abs(plasma_current) / (2 * np.pi * rminor)
    poloidal_field = edge_field * x * q[-1] / q
    pressure_integral = cumulative_simpson(x * pressure, x=x, initial=0)
    field_integral = cumulative_simpson(x * poloidal_field**2, x=x, initial=0)
    # Near the axis, p is quadratic in radius and B_theta is linear.
    pressure_integral[1] = x[1] ** 2 * (pressure[0] + pressure[1]) / 4
    field_integral[1] = x[1] ** 2 * poloidal_field[1] ** 2 / 4
    derivative = np.zeros(x.shape, dtype=float)
    derivative[1:] = (
        -(rminor**2)
        / rmajor
        * (
            4 * constants.RMU0 * (pressure_integral[1:] - x[1:] ** 2 * pressure[1:] / 2)
            + field_integral[1:]
        )
        / (x[1:] * poloidal_field[1:] ** 2)
    )
    integrated = cumulative_simpson(derivative, x=x, initial=0)
    shift = integrated - integrated[-1]
    if not np.all(np.isfinite(shift)) or not np.all(np.isfinite(derivative)):
        raise ProcessValueError("Shafranov shift estimate is not finite")
    return shift, derivative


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
    *,
    shift: float | np.ndarray = 0.0,
    shift_derivative: float | np.ndarray = 0.0,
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
        or np.any(~np.isfinite(shift))
        or np.any(~np.isfinite(shift_derivative))
        or np.asarray(shift).shape not in {(), x.shape}
        or np.asarray(shift_derivative).shape not in {(), x.shape}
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
    r = rmajor + np.asarray(shift)[..., None] + rminor * x * np.cos(angle)
    z = rminor * x * k * sin_theta
    dr_dx = np.asarray(shift_derivative)[..., None] + rminor * (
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
