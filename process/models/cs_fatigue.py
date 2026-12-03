"""Module containing CS fatigue routines"""

import numpy as np
from numba import njit

from process.core import constants
from process.core.model import Model


# --------------------------------------------------------------------------- #
# Numerical kernels (module level, operands only; no model state or selectors)
# --------------------------------------------------------------------------- #
@njit(cache=True)
def _embedded_stress_intensity_factor(hoop_stress, t, w, a, c, phi):
    """
    Assumes an embedded elliptical effect geometry

    geometric quantities
    hoop_stress - change in hoop stress over cycle
    t - plate thickness
    w - plate width
    a - crack depth (t -direction)
    c - crack length (w - direction)
    Ref: J. C. Newman, I. S. Raju "Stress-Intensity Factor Equations for Cracks in
    Three-Dimensional Finite Bodies Subjected to Tension and Bending Loads"
    https://core.ac.uk/download/pdf/42849129.pdf
    Ref: C. Jong, Magnet Structural Design
    Criteria Part 1: Main Structural Components and Welds 2012
    """
    # reuse of calc
    a_c = a / c
    a_t = a / t
    cos_phi = np.cos(phi)
    cos_phi_2 = cos_phi**2.0e0
    sin_phi_2 = np.sin(phi) ** 2.0e0

    if a <= c:
        q = 1.0e0 + 1.464e0 * a_c**1.65e0
        m1 = 1.0e0
        f_phi = (a_c**2.0e0 * cos_phi_2 + sin_phi_2) ** 0.25e0
    else:  # elif a > c:
        c_a = c / a
        q = 1.0e0 + 1.464e0 * c_a**1.65e0
        m1 = np.sqrt(c_a)
        f_phi = (c_a**2.0e0 * sin_phi_2 + cos_phi_2) ** 0.25e0

    # compute the unitless geometric correction
    # compute the stress intensity factor
    return (
        hoop_stress
        * (  # f
            (
                m1
                + (0.05e0 / (0.11e0 + a_c**1.5e0)) * a_t**2.0e0  # m2 *a_t^2
                + (0.29e0 / (0.23e0 + a_c**1.5e0)) * a_t**4.0e0  # m3 *a_t^4
            )
            * (  # g
                1.0e0
                - (a_t**4.0e0 * np.sqrt(2.6e0 - (2.0e0 * a_t)) / (1.0e0 + 4.0e0 * a_c))
                * abs(cos_phi)
            )
            * f_phi
            * np.sqrt(  # f_w
                1.0e0 / np.cos(np.sqrt(a_t) * np.pi * c / (2.0e0 * w))
            )
        )
        * np.sqrt(np.pi * a / q)
    )


@njit(cache=True)
def _surface_stress_intensity_factor(hoop_stress, t, w, a, c, phi):
    """
    Assumes an surface semi elliptical defect geometry

    geometric quantities
    hoop_stress - change in hoop stress over cycle
    t - plate thickness
    w - plate width
    a - crack depth (t -direction)
    c - crack length (w - direction)
    Ref: J. C. Newman, I. S. Raju "Stress-Intensity Factor Equations for Cracks in
    Three-Dimensional Finite Bodies Subjected to Tension and Bending Loads"
    https://core.ac.uk/download/pdf/42849129.pdf
    Ref: C. Jong, Magnet Structural Design
    Criteria Part 1: Main Structural Components and Welds 2012
    """
    bending_stress = 0.0e0  # * 3.0 * M / (w*d**2.0)

    # reuse of calc
    a_t = a / t
    a_t_2 = a_t**2.0e0
    sin_phi = np.sin(phi)
    cos_phi_2 = np.cos(phi) ** 2.0e0

    if a <= c:
        # reuse of calc
        a_c = a / c

        q = 1.0e0 + 1.464e0 * a_c**1.65e0
        m1 = 1.13e0 - 0.09e0 * a_c
        m2 = -0.54e0 + 0.89e0 / (0.2e0 + a_c)
        m3 = 0.5e0 - 1.0e0 / (0.65e0 + a_c) + 14.0e0 * (1 - a_c) ** 24.0e0
        g = 1.0e0 + (0.1e0 + 0.35e0 * a_t**2.0e0) * (1.0e0 - sin_phi) ** 2.0e0
        f_phi = (a_c**2.0e0 * cos_phi_2 + sin_phi**2.0e0) ** 0.25e0
        p = 0.2e0 + a_c + 0.6e0 * a_t
        H1 = 1.0e0 - 0.34e0 * a_t - 0.11e0 * a * a / (c * t)
        H2 = (
            1.0
            + (-1.22e0 - 0.12e0 * a_c) * a_t  # G21 * a / t
            + (0.55e0 - 1.05e0 * a_c**0.75e0 + 0.47e0 * a_c**1.5e0)  # G22
            * a_t_2
        )
    else:  # elif a > c:
        c_a = c / a
        c_a_4 = c_a**4.0e0

        q = 1.0e0 + 1.464e0 * c_a**1.65e0
        m1 = np.sqrt(c_a) * (1.0e0 + 0.04e0 * c_a)

        m2 = 0.2e0 * c_a_4
        m3 = -0.11e0 * c_a_4

        g = 1.0e0 + (0.1e0 + 0.35e0 * c_a * a_t_2) * (1.0e0 - sin_phi) ** 2.0e0
        f_phi = (c_a**2.0e0 * sin_phi**2.0e0 + cos_phi_2) ** 0.25e0
        p = 0.2e0 + c_a + 0.6e0 * a_t
        H1 = (
            1.0e0
            + (-0.04e0 - 0.41e0 * c_a) * a_t  # G11 * a / t
            + (0.55e0 - 1.93e0 * c_a**0.75e0 + 1.38e0 * c_a**1.5e0)  # G12
            * a_t_2
        )
        H2 = (
            1.0e0
            + (-2.11e0 + 0.77e0 * c_a) * a_t  # G21 * a / t
            + (0.55e0 - 0.72e0 * c_a**0.75e0 + 0.14e0 * c_a**1.5e0) * a_t_2  # G22
        )

    # compute the unitless geometric correction
    # compute the stress intensity factor
    return (
        (  # hoop_stress + Hs * bending_stress
            hoop_stress + (H1 + (H2 - H1) * sin_phi**p) * bending_stress
        )
        * (  # f
            (m1 + m2 * a_t_2 + m3 * a_t**4.0e0)
            * g
            * f_phi
            * np.sqrt(  # f_w
                1.0e0 / np.cos(np.sqrt(a_t) * np.pi * c / (2.0e0 * w))
            )
        )
        * np.sqrt(np.pi * a / q)
    )


def _surface_phi_pair():
    """Fixed ``[pi/2, 0]`` phi operand for the surface SIF (fresh each call)."""
    return np.array([np.pi / 2.0e0, 0])


def _mean_stress_ratio(max_hoop_stress_MPa, residual_stress_MPa):
    """Mean-stress ratio r (Fatigue Stress Assessment, Lorenzo et al.)."""
    return residual_stress_MPa / (max_hoop_stress_MPa + residual_stress_MPa)


def _walker_crack_constant(paris_coefficient, paris_power_law, walker_coefficient, r):
    """Walker-equation constant ``cr`` for a given mean-stress ratio ``r``."""
    n = -paris_power_law * (walker_coefficient - 1.0e0)
    return paris_coefficient / (1.0e0 - r) ** n


def _initial_radial_crack(t_crack_vertical):
    """Initial radial crack size (3 x vertical crack size)."""
    return 3.0e0 * t_crack_vertical


def _within_vertical_limit(a, dz_cs_turn_conduit, sf_vertical_crack):
    """Vertical crack-depth limit predicate (inclusive)."""
    return a <= dz_cs_turn_conduit / sf_vertical_crack


def _within_radial_limit(c, dr_cs_turn_conduit, sf_radial_crack):
    """Radial crack-length limit predicate (inclusive)."""
    return c <= dr_cs_turn_conduit / sf_radial_crack


def _within_fracture_limit(k_max, fracture_toughness, sf_fast_fracture):
    """Fast-fracture limit predicate (inclusive)."""
    return k_max <= fracture_toughness / sf_fast_fracture


def _max_stress_intensity(k_a, k_c):
    """Maximum of the vertical and radial stress-intensity factors."""
    return max(k_a, k_c)


def _pulse_increment(delta, cr, k_max, paris_power_law):
    """Number of cycles needed for one crack-growth increment ``delta``."""
    return delta / (cr * (k_max**paris_power_law))


def _crack_growth_step(delta, k_a, k_c, k_max, paris_power_law):
    """Euler crack-growth increments ``(da, dc)`` for one step."""
    da = delta * (k_a / k_max) ** paris_power_law
    dc = delta * (k_c / k_max) ** paris_power_law
    return da, dc


class CsFatigue(Model):
    """Calculate CS fatigue model parameters"""

    def __init__(self):
        self.outfile = constants.NOUT

    def output(self):
        """CsFatigue model doesn't have any output"""

    def run(self):
        """CsFatigue model doesn't need to be run"""

    def ncycle(
        self,
        max_hoop_stress,
        residual_stress,
        t_crack_vertical,
        dz_cs_turn_conduit,
        dr_cs_turn_conduit,
    ):
        """

        Parameters
        ----------
        max_hoop_stress :

        residual_stress :

        t_crack_vertical :

        dz_cs_turn_conduit :

        dr_cs_turn_conduit :

        """
        # Default Parameters for SS 316LN from
        # X. Sarasola et al, IEEE Transactions on Applied Superconductivity,
        # vol. 30, no. 4, pp. 1-5, June 2020, Art no. 4200705

        # Set units to MPa
        max_hoop_stress_MPa = max_hoop_stress / 1.0e6
        residual_stress_MPa = residual_stress / 1.0e6

        # Set initial crack size
        t_crack_radial = _initial_radial_crack(t_crack_vertical)
        a = t_crack_vertical
        c = t_crack_radial

        # Cyclic element of stress
        hoop_stress_MPa = max_hoop_stress_MPa

        # Mean stress ratio
        r = _mean_stress_ratio(max_hoop_stress_MPa, residual_stress_MPa)

        # Calculated constant for a given stress ratio using Walker equation
        # https://en.wikipedia.org/wiki/Crack_growth_equation#Walker_equation
        cr = _walker_crack_constant(
            self.data.cs_fatigue.paris_coefficient,
            self.data.cs_fatigue.paris_power_law,
            self.data.cs_fatigue.walker_coefficient,
            r,
        )

        # select given increase in crack area
        delta = 1.0e-4

        # Initialise number of cycles
        n_pulse = 0.0
        k_max = 0.0

        # factor 2 taken as safety factors in the crack sizes
        # Default CS steel undergoes fast fracture when SIF > 200 MPa,
        # under a safety factor 1.5 we use 133MPa
        pi_2_arr = _surface_phi_pair()
        # Limit predicates are evaluated lazily, in the original order, so a
        # later division is skipped when an earlier limit is already false.
        while (
            _within_vertical_limit(
                a, dz_cs_turn_conduit, self.data.cs_fatigue.sf_vertical_crack
            )
            and _within_radial_limit(
                c, dr_cs_turn_conduit, self.data.cs_fatigue.sf_radial_crack
            )
            and _within_fracture_limit(
                k_max,
                self.data.cs_fatigue.fracture_toughness,
                self.data.cs_fatigue.sf_fast_fracture,
            )
        ):
            # find SIF max from SIF_a and SIF_c
            k_a, k_c = self.surface_stress_intensity_factor(
                hoop_stress_MPa, dz_cs_turn_conduit, dr_cs_turn_conduit, a, c, pi_2_arr
            )
            k_max = _max_stress_intensity(k_a, k_c)

            # run euler_method and find number of cycles needed to give crack increase
            delta_n = _pulse_increment(
                delta, cr, k_max, self.data.cs_fatigue.paris_power_law
            )

            # update a and c, N (+= doesn't work for fortran (?) reasons)
            da, dc = _crack_growth_step(
                delta, k_a, k_c, k_max, self.data.cs_fatigue.paris_power_law
            )
            a += da
            c += dc
            n_pulse += delta_n

        # two pulses - ramp to Vsmax and ramp down per cycle
        return n_pulse / 2.0e0, t_crack_radial

    # Compatibility: static aliases of the module-level Numba kernels. They keep
    # the baseline class attribute type (CPUDispatcher) and signatures.
    embedded_stress_intensity_factor = staticmethod(_embedded_stress_intensity_factor)
    surface_stress_intensity_factor = staticmethod(_surface_stress_intensity_factor)
