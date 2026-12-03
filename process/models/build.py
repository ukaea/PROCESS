"""Module containing routines for build calculations"""

import logging
from dataclasses import dataclass
from enum import IntEnum, unique
from typing import NamedTuple

import numpy as np
from tabulate import tabulate

from process.core import constants
from process.core import process_output as po
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.build_variables import (
    CSPrecompressionConfiguration,
    TFCSRadialConfiguration,
)
from process.data_structure.physics_variables import DivertorNumberModels
from process.models.physics.current_drive import (
    CurrentDriveMethodType,
    CurrentDriveModel,
)
from process.models.tfcoil.base import TFCoilShapeModel, TFConductorModel
from process.models.tfcoil.superconducting import SuperconductingTFWPShapeType

logger = logging.getLogger(__name__)


@dataclass
class RZPoint:
    """A generic container for data that has r and z components"""

    r: float
    z: float


@unique
class FwBlktVVShape(IntEnum):
    """Enum for first wall, blanket, and vacuum vessel shape options."""

    D_SHAPED = 1
    ELLIPTICAL_SHAPED = 2


def _cs_cross_section_areas(
    dr_cs_bore: float, dr_cs: float, z_tf_inside_half: float, f_z_cs_tf_internal: float
) -> tuple[float, float]:
    """Central Solenoid (CS) cross-sectional areas.

    Parameters
    ----------
    dr_cs_bore : float
        CS bore radius (m)
    dr_cs : float
        CS coil radial thickness (m)
    z_tf_inside_half : float
        Height to the inside edge of the TF coil (m)
    f_z_cs_tf_internal : float
        Ratio of CS height to TF coil internal height (-)

    Returns
    -------
    tuple[float, float]
        ``(a_cs_poloidal, a_cs_toroidal)``: total poloidal and top-down
        toroidal CS cross-sectional areas (m²).
    """
    # Central Solenoid mean radius
    r_cs_middle = dr_cs_bore + (0.5e0 * dr_cs)

    # Scale the CS height relative to TF bore height
    z_cs_half = z_tf_inside_half * f_z_cs_tf_internal

    dz_cs_full = 2.0e0 * z_cs_half  # Full height of CS coil

    # Radius of outer edge
    r_cs_coil_outer = r_cs_middle + 0.5e0 * dr_cs

    # Radius of inner edge
    r_cs_coil_inner = r_cs_coil_outer - dr_cs

    # Total poloidal cross-sectional area [m²]
    a_cs_poloidal = dz_cs_full * dr_cs

    # Total top-down toroidal cross-sectional area [m²]
    a_cs_toroidal = np.pi * (r_cs_coil_outer**2 - r_cs_coil_inner**2)

    return a_cs_poloidal, a_cs_toroidal


def _calculate_beam_port_size(
    f_radius_beam_tangency_rmajor: float,
    rmajor: float,
    n_tf_coils: int,
    dx_tf_inboard_out_toroidal: float,
    dr_tf_outboard: float,
    r_tf_outboard_mid: float,
    dx_beam_duct: float,
    dx_beam_shield: float,
) -> tuple[float, float, float, float, bool, bool, bool]:
    """Maximum possible beam tangency radius for adequate beam access.

    Parameters
    ----------
    f_radius_beam_tangency_rmajor : float
        Fraction of rmajor for beam tangency
    rmajor : float
        Major radius (m)
    n_tf_coils : int
        Number of TF coils
    dx_tf_inboard_out_toroidal : float
        Toroidal width of outboard TF coil (m)
    dr_tf_outboard : float
        Radial thickness of outboard TF coil leg (m)
    r_tf_outboard_mid : float
        Major radius of centre of outboard TF coil (m)
    dx_beam_duct : float
        Width of beam duct (m)
    dx_beam_shield : float
        Shielding width on both sides of beam duct (m)

    Returns
    -------
    tuple[float, float, float, float, bool, bool, bool]
        ``(radius_beam_tangency, radius_beam_tangency_max, g, c,
        a_kludged, b_kludged, d_kludged)`` where the booleans report whether
        the intermediates ``a``, ``b`` or ``d`` were infinite and replaced by
        ``1e10``, and ``g``/``c`` are the access-geometry magnitudes the
        caller uses for its ``g <= c`` diagnostic.
    """
    # Have kept the single letter variable names to match the original code and
    # documentation diagram.
    radius_beam_tangency = f_radius_beam_tangency_rmajor * rmajor

    omega = 2.0 * np.pi / n_tf_coils

    a = 0.5e0 * dx_tf_inboard_out_toroidal
    a_kludged = np.isinf(a)
    if a_kludged:
        a = 1e10

    b = dr_tf_outboard
    b_kludged = np.isinf(b)
    if b_kludged:
        b = 1e10

    c = dx_beam_duct + 2.0e0 * dx_beam_shield

    d = r_tf_outboard_mid - 0.5e0 * b
    d_kludged = np.isinf(d)
    if d_kludged:
        d = 1e10

    e = np.sqrt(a**2 + (d + b) ** 2)
    f = np.sqrt(a**2 + d**2)

    theta = omega - np.arctan(a / d)
    phi = theta - np.arcsin(a / e)

    g = np.sqrt(e**2 + f**2 - 2.0e0 * e * f * np.cos(phi))

    if g > c:
        h = np.sqrt(g**2 - c**2)
        alpha = np.arctan(h / c)
        eps = np.arcsin(e * np.sin(phi) / g) - alpha
        radius_beam_tangency_max = f * np.cos(eps) - 0.5e0 * c
    else:
        radius_beam_tangency_max = 0.0e0

    return (
        radius_beam_tangency,
        radius_beam_tangency_max,
        g,
        c,
        bool(a_kludged),
        bool(b_kludged),
        bool(d_kludged),
    )


def _create_vbuild_table(
    vbuild: float, entry: list[tuple[str, float, str]], *, before=False
) -> tuple[float, list[tuple[str, float, float, str]]]:
    """Accumulate one half of the vertical build table.

    Parameters
    ----------
    vbuild : float
        vertical build current point (m)
    entry : list[tuple[str, float, str]]
        the new entries to be added to the vertical build
        ``(description, component height, variable name)``
    before : bool, optional
        whether to remove the variable value from the current entry before
        or after recording the vertical build value.
        Top half of the machine set to False, lower half set to True

    Returns
    -------
    tuple[float, list[tuple[str, float, float, str]]]
        Updated vertical build point and the accumulated table rows
        ``(description, component height, cumulative height, variable name)``.
    """
    table = []
    for desc, var, name in entry:
        if before:
            vbuild -= var
        table.append((desc, var, vbuild, name))
        if not before:
            vbuild -= var
    return vbuild, table


def _sc_wp_conductor_thickness(
    dx_tf_wp_primary_toroidal: float,
    dx_tf_wp_insulation: float,
    dx_tf_wp_insertion_gap: float,
) -> float:
    """Maximum toroidal winding-pack conductor thickness for an SC coil.

    Parameters
    ----------
    dx_tf_wp_primary_toroidal : float
        Primary toroidal winding-pack thickness (m)
    dx_tf_wp_insulation : float
        Winding-pack insulation thickness (m)
    dx_tf_wp_insertion_gap : float
        Winding-pack insertion gap (m)

    Returns
    -------
    float
        Calculated maximum toroidal WP toroidal thickness (m).
    """
    # Calculated maximum toroidal WP toroidal thickness [m]
    return dx_tf_wp_primary_toroidal - 2.0 * (
        dx_tf_wp_insulation + dx_tf_wp_insertion_gap
    )


def _resistive_wp_conductor_thickness(r_wp_max: float, n_tf_coils: int) -> float:
    """Maximum toroidal winding-pack conductor thickness for a resistive coil.

    Parameters
    ----------
    r_wp_max : float
        Radius used to define the winding-pack thickness (m)
    n_tf_coils : int
        Number of TF coils

    Returns
    -------
    float
        Calculated maximum toroidal WP toroidal thickness (m).
    """
    # Calculated maximum toroidal WP toroidal thickness [m]
    return 2.0e0 * r_wp_max * np.tan(np.pi / n_tf_coils)


def _picture_frame_ripple(
    rmajor: float,
    rminor: float,
    r_tf_outboard_mid: float,
    n_tf_coils: int,
    ripple_b_tf_plasma_edge_max: float,
) -> tuple[float, float]:
    """Ken McClements ST picture-frame coil analytical ripple calculation.

    Parameters
    ----------
    rmajor : float
        Plasma major radius (m)
    rminor : float
        Plasma minor radius (m)
    r_tf_outboard_mid : float
        Radius to the centre of the outboard TF coil leg (m)
    n_tf_coils : int
        Number of TF coils
    ripple_b_tf_plasma_edge_max : float
        Maximum allowed ripple at the plasma edge (percent)

    Returns
    -------
    tuple[float, float]
        ``(ripple, r_tf_outboard_midmin)``: calculated ripple for the coil at
        ``r_tf_outboard_mid`` (percent) and the minimum
        ``r_tf_outboard_mid`` that yields the specified maximum ripple (m).
    """
    # Ken McClements ST picture frame coil analytical ripple calc
    # Calculated ripple for coil at r_tf_outboard_mid (%)
    ripple = 100.0e0 * ((rmajor + rminor) / r_tf_outboard_mid) ** (n_tf_coils)
    #  Calculated r_tf_outboard_mid to produce a ripple of amplitude
    # ripple_b_tf_plasma_edge_max
    r_tf_outboard_midmin = (rmajor + rminor) / (
        (0.01e0 * ripple_b_tf_plasma_edge_max) ** (1.0e0 / n_tf_coils)
    )
    return ripple, r_tf_outboard_midmin


def _fitted_ripple_coefficients(
    rmajor: float,
    rminor: float,
    r_tf_outboard_mid: float,
    n_tf_coils: int,
    dx_tf_wp_conductor_max: float,
    ripple_b_tf_plasma_edge_max: float,
) -> tuple[float, float, float, float, float]:
    """Fitted TF ripple parameters and ripple for a non picture-frame coil.

    Parameters
    ----------
    rmajor : float
        Plasma major radius (m)
    rminor : float
        Plasma minor radius (m)
    r_tf_outboard_mid : float
        Radius to the centre of the outboard TF coil leg (m)
    n_tf_coils : int
        Number of TF coils
    dx_tf_wp_conductor_max : float
        Maximum toroidal winding-pack conductor thickness (m)
    ripple_b_tf_plasma_edge_max : float
        Maximum allowed ripple at the plasma edge (percent)

    Returns
    -------
    tuple[float, float, float, float, float]
        ``(x, c1, c2, ripple, base)`` where ``x`` is the winding-pack to
        iter-coil at plasma centre toroidal length ratio, ``c1``/``c2`` are
        the fitted parameters, ``ripple`` is the calculated ripple for the
        coil at ``r_tf_outboard_mid`` (percent) and ``base`` is the
        un-kludged base of the minimum-radius power law.
    """
    # Winding pack to iter-coil at plasma centre toroidal lenth ratio
    x = dx_tf_wp_conductor_max * n_tf_coils / rmajor

    # Fitting parameters
    c1 = 0.875e0 - 0.0557e0 * x
    c2 = 1.617e0 + 0.0832e0 * x

    #  Calculated ripple for coil at r_tf_outboard_mid (%)
    ripple = 100.0e0 * c1 * ((rmajor + rminor) / r_tf_outboard_mid) ** (n_tf_coils - c2)

    #  Calculated r_tf_outboard_mid to produce a ripple of amplitude
    # ripple_b_tf_plasma_edge_max
    base = 0.01 * ripple_b_tf_plasma_edge_max / c1

    return x, c1, c2, ripple, base


def _fitted_ripple_min_radius(
    rmajor: float, rminor: float, base: float, n_tf_coils: int, c2: float
) -> float:
    """Minimum outboard TF mid radius for a specified maximum fitted ripple.

    Parameters
    ----------
    rmajor : float
        Plasma major radius (m)
    rminor : float
        Plasma minor radius (m)
    base : float
        Kludged base of the minimum-radius power law
    n_tf_coils : int
        Number of TF coils
    c2 : float
        Second fitted parameter

    Returns
    -------
    float
        Calculated ``r_tf_outboard_mid`` to produce a ripple of the specified
        amplitude (m); may be infinite for degenerate inputs.
    """
    return (rmajor + rminor) / (base ** (1.0 / (n_tf_coils - c2)))


def _fitted_ripple_flag(
    x: float, n_tf_coils: int, rmajor: float, rminor: float, r_tf_outboard_mid: float
) -> int:
    """Applicability flag for the fitted TF ripple calculation.

    Parameters
    ----------
    x : float
        Winding-pack to iter-coil at plasma centre toroidal length ratio
    n_tf_coils : int
        Number of TF coils
    rmajor : float
        Plasma major radius (m)
    rminor : float
        Plasma minor radius (m)
    r_tf_outboard_mid : float
        Radius to the centre of the outboard TF coil leg (m)

    Returns
    -------
    int
        0 if all fitted-range assumptions hold, otherwise the last violated
        check: 1 (dimensionless coil width out of fitted range),
        2 (number of TF coils outside 16-20 inclusive),
        3 ((R+a)/rtot out of fitted range).
    """
    #  Notify via flag if a range of applicability is violated
    flag = 0
    if (x < 0.737e0) or (x > 2.95e0):
        flag = 1
    if (n_tf_coils < 16) or (n_tf_coils > 20):
        flag = 2
    if ((rmajor + rminor) / r_tf_outboard_mid < 0.7e0) or (
        (rmajor + rminor) / r_tf_outboard_mid > 0.8e0
    ):
        flag = 3
    return flag


def _blanket_inboard_thickness(blbuith: float, blbmith: float, blbpith: float) -> float:
    """Inboard blanket radial thickness.

    Parameters
    ----------
    blbuith : float
        Upper inboard blanket thickness (m)
    blbmith : float
        Mid inboard blanket thickness (m)
    blbpith : float
        Lower inboard blanket thickness (m)

    Returns
    -------
    float
        Inboard blanket radial thickness (m).
    """
    return blbuith + blbmith + blbpith


def _blanket_outboard_thickness(blbuoth: float, blbmoth: float, blbpoth: float) -> float:
    """Outboard blanket radial thickness.

    Parameters
    ----------
    blbuoth : float
        Upper outboard blanket thickness (m)
    blbmoth : float
        Mid outboard blanket thickness (m)
    blbpoth : float
        Lower outboard blanket thickness (m)

    Returns
    -------
    float
        Outboard blanket radial thickness (m).
    """
    return blbuoth + blbmoth + blbpoth


def _mean_pair(a: float, b: float) -> float:
    """Mean of two thicknesses.

    Parameters
    ----------
    a : float
        First thickness (m)
    b : float
        Second thickness (m)

    Returns
    -------
    float
        ``0.5 * (a + b)`` (m).
    """
    return 0.5e0 * (a + b)


def _fw_plasma_gap_floor(
    dr_fw_plasma_gap_inboard: float,
    dr_fw_plasma_gap_outboard: float,
    dz_fw_plasma_gap: float,
) -> float:
    """Top/bottom first wall plasma gap clamped to a minimum value.

    Parameters
    ----------
    dr_fw_plasma_gap_inboard : float
        Inboard first wall plasma gap (m)
    dr_fw_plasma_gap_outboard : float
        Outboard first wall plasma gap (m)
    dz_fw_plasma_gap : float
        Current top/bottom first wall plasma gap (m)

    Returns
    -------
    float
        The current value unless it is smaller than the mean of the inboard
        and outboard gaps, in which case that mean (m).
    """
    return max(
        0.5e0 * (dr_fw_plasma_gap_inboard + dr_fw_plasma_gap_outboard), dz_fw_plasma_gap
    )


def _tf_inboard_leg_thickness(
    dr_tf_wp_with_insulation: float, dr_tf_plasma_case: float, dr_tf_nose_case: float
) -> float:
    """Inboard TF leg radial thickness from the winding pack.

    Parameters
    ----------
    dr_tf_wp_with_insulation : float
        TF winding pack radial thickness including insulation (m)
    dr_tf_plasma_case : float
        TF plasma case radial thickness (m)
    dr_tf_nose_case : float
        TF nose case radial thickness (m)

    Returns
    -------
    float
        Inboard TF leg radial thickness (m).
    """
    return dr_tf_wp_with_insulation + dr_tf_plasma_case + dr_tf_nose_case


def _cs_bore_radius_tf_inside_cs(
    dr_bore: float, dr_tf_inboard: float, dr_cs_tf_gap: float
) -> float:
    """CS bore radius with the inboard TF leg inside the CS.

    Parameters
    ----------
    dr_bore : float
        Machine bore radius (m)
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)
    dr_cs_tf_gap : float
        CS to TF coil radial gap (m)

    Returns
    -------
    float
        CS bore radius (m).
    """
    # CS bore radius [m]
    return dr_bore + dr_tf_inboard + dr_cs_tf_gap


def _cs_precompression_thickness(
    fseppc: float, fcspc: float, sigallpc: float, dr_cs_bore: float, dr_cs: float
) -> float:
    """CS pre-compression structure radial thickness.

    Parameters
    ----------
    fseppc : float
        Pre-compression structure axial force (N)
    fcspc : float
        Pre-compression structure safety factor (-)
    sigallpc : float
        Pre-compression structure allowable stress (Pa)
    dr_cs_bore : float
        CS bore radius (m)
    dr_cs : float
        CS coil radial thickness (m)

    Returns
    -------
    float
        Pre-compression structure radial thickness (m).
    """
    return fseppc / (2.0e0 * np.pi * fcspc * sigallpc * (2.0 * dr_cs_bore + dr_cs))


def _tf_inboard_inner_radius_tf_outside_cs(
    dr_bore: float, dr_cs: float, dr_cs_precomp: float, dr_cs_tf_gap: float
) -> float:
    """Inboard TF inner radius with the TF leg outside the CS.

    Parameters
    ----------
    dr_bore : float
        Machine bore radius (m)
    dr_cs : float
        CS coil radial thickness (m)
    dr_cs_precomp : float
        CS pre-compression structure radial thickness (m)
    dr_cs_tf_gap : float
        CS to TF coil radial gap (m)

    Returns
    -------
    float
        Inboard side inner radius (m).
    """
    # Inboard side inner radius [m]
    # This is not calculated above because it requires the dr_cs_precomp
    return dr_bore + dr_cs + dr_cs_precomp + dr_cs_tf_gap


def _tf_inboard_mid_radius(r_tf_inboard_in: float, dr_tf_inboard: float) -> float:
    """Radial build to the inboard TF coil middle.

    Parameters
    ----------
    r_tf_inboard_in : float
        Inboard TF inner radius (m)
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)

    Returns
    -------
    float
        Radial build to the tfcoil middle (m).
    """
    # Radial build to tfcoil middle [m]
    return r_tf_inboard_in + 0.5e0 * dr_tf_inboard


def _tf_inboard_outer_radius(r_tf_inboard_in: float, dr_tf_inboard: float) -> float:
    """Radial build to the inboard TF coil plasma facing side.

    Parameters
    ----------
    r_tf_inboard_in : float
        Inboard TF inner radius (m)
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)

    Returns
    -------
    float
        Radial build to the tfcoil plasma facing side (m).
    """
    # Radial build to tfcoil plasma facing side [m]
    return r_tf_inboard_in + dr_tf_inboard


def _tf_wp_with_insulation(
    dr_tf_inboard: float, dr_tf_plasma_case: float, dr_tf_nose_case: float
) -> float:
    """TF winding pack radial thickness including insulation.

    Parameters
    ----------
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)
    dr_tf_plasma_case : float
        TF plasma case radial thickness (m)
    dr_tf_nose_case : float
        TF nose case radial thickness (m)

    Returns
    -------
    float
        WP radial thickness (m).
    """
    # WP radial thickness [m]
    return dr_tf_inboard - dr_tf_plasma_case - dr_tf_nose_case


def _cp_top_from_plasma_shape(
    rmajor: float,
    rminor: float,
    triang: float,
    dr_tf_shld_gap: float,
    dr_shld_thermal_inboard: float,
    dr_shld_inboard: float,
    dr_shld_blkt_gap: float,
    dr_blkt_inboard: float,
    dr_fw_inboard: float,
    dr_fw_plasma_gap_inboard: float,
    drtop: float,
) -> float:
    """Centrepost top radius determined from the plasma shape.

    Parameters
    ----------
    rmajor : float
        Plasma major radius (m)
    rminor : float
        Plasma minor radius (m)
    triang : float
        Plasma triangularity (-)
    dr_tf_shld_gap : float
        TF to shield gap (m)
    dr_shld_thermal_inboard : float
        Inboard thermal shield thickness (m)
    dr_shld_inboard : float
        Inboard neutronic shield thickness (m)
    dr_shld_blkt_gap : float
        Shield to blanket gap (m)
    dr_blkt_inboard : float
        Inboard blanket thickness (m)
    dr_fw_inboard : float
        Inboard first wall thickness (m)
    dr_fw_plasma_gap_inboard : float
        Inboard first wall plasma gap (m)
    drtop : float
        TF coil top radial dimension (m)

    Returns
    -------
    float
        Centrepost top radius set using the plasma shape (m).
    """
    return (
        rmajor
        - rminor * triang
        - (
            dr_tf_shld_gap
            + dr_shld_thermal_inboard
            + dr_shld_inboard
            + dr_shld_blkt_gap
            + dr_blkt_inboard
            + dr_fw_inboard
            + 3.0e0 * dr_fw_plasma_gap_inboard
        )
        + drtop
    )


def _min_cp_top_radius(r_tf_inboard_out: float) -> float:
    """Minimum allowed centrepost top radius.

    Parameters
    ----------
    r_tf_inboard_out : float
        Radial build to the inboard TF coil plasma facing side (m)

    Returns
    -------
    float
        ``1.01 * r_tf_inboard_out`` (m).
    """
    # bld.r_cp_top correction
    return r_tf_inboard_out * 1.01e0


def _cp_radius_ratio(r_cp_top: float, r_tf_inboard_out: float) -> float:
    """Top to mid-plane TF coil centrepost radius ratio.

    Parameters
    ----------
    r_cp_top : float
        Centrepost top radius (m)
    r_tf_inboard_out : float
        Radial build to the inboard TF coil plasma facing side (m)

    Returns
    -------
    float
        Top and mid-plane TF coil CP radius ratio (-).
    """
    # Top and mid-plane TF coil CP radius ratio
    return r_cp_top / r_tf_inboard_out


def _cp_top_from_fraction(f_r_cp: float, r_tf_inboard_out: float) -> float:
    """Centrepost top radius as a fraction of the outer TF midplane radius.

    Parameters
    ----------
    f_r_cp : float
        User-defined top/mid-plane CP radius ratio (-)
    r_tf_inboard_out : float
        Radial build to the inboard TF coil plasma facing side (m)

    Returns
    -------
    float
        Centrepost top radius (m).
    """
    # bld.r_cp_top set as a fraction of the outer TF midplane radius
    return f_r_cp * r_tf_inboard_out


def _vv_inboard_out_radius_tf_inside_cs(
    r_tf_inboard_out: float,
    dr_cs: float,
    dr_cs_tf_gap: float,
    dr_cs_precomp: float,
    dr_tf_shld_gap: float,
    dr_shld_thermal_inboard: float,
    dr_shld_vv_gap_inboard: float,
    dr_vv_inboard: float,
) -> float:
    """Radial position of the vacuum vessel with the TF leg inside the CS.

    Parameters
    ----------
    r_tf_inboard_out : float
        Radial build to the inboard TF coil plasma facing side (m)
    dr_cs : float
        CS coil radial thickness (m)
    dr_cs_tf_gap : float
        CS to TF coil radial gap (m)
    dr_cs_precomp : float
        CS pre-compression structure radial thickness (m)
    dr_tf_shld_gap : float
        TF to shield gap (m)
    dr_shld_thermal_inboard : float
        Inboard thermal shield thickness (m)
    dr_shld_vv_gap_inboard : float
        Inboard thermal shield to vessel gap (m)
    dr_vv_inboard : float
        Inboard vacuum vessel thickness (m)

    Returns
    -------
    float
        Radial position of the vacuum vessel (m).
    """
    #  Radial position of vacuum vessel [m]
    return (
        r_tf_inboard_out
        + dr_cs
        + dr_cs_tf_gap
        + dr_cs_precomp
        + dr_tf_shld_gap
        + dr_shld_thermal_inboard
        + dr_shld_vv_gap_inboard
        + dr_vv_inboard
    )


def _vv_inboard_out_radius_tf_outside_cs(
    r_tf_inboard_out: float,
    dr_tf_shld_gap: float,
    dr_shld_thermal_inboard: float,
    dr_shld_vv_gap_inboard: float,
    dr_vv_inboard: float,
) -> float:
    """Radial position of the vacuum vessel with the TF leg outside the CS.

    Parameters
    ----------
    r_tf_inboard_out : float
        Radial build to the inboard TF coil plasma facing side (m)
    dr_tf_shld_gap : float
        TF to shield gap (m)
    dr_shld_thermal_inboard : float
        Inboard thermal shield thickness (m)
    dr_shld_vv_gap_inboard : float
        Inboard thermal shield to vessel gap (m)
    dr_vv_inboard : float
        Inboard vacuum vessel thickness (m)

    Returns
    -------
    float
        Radial position of the vacuum vessel (m).
    """
    #  Radial position of vacuum vessel [m]
    return (
        r_tf_inboard_out
        + dr_tf_shld_gap
        + dr_shld_thermal_inboard
        + dr_shld_vv_gap_inboard
        + dr_vv_inboard
    )


def _sh_inboard_out_radius(r_sh_inboard_in: float, dr_shld_inboard: float) -> float:
    """Radial position of the plasma facing side of the inboard shield.

    Parameters
    ----------
    r_sh_inboard_in : float
        Radial position of the inner side of the inboard shield (m)
    dr_shld_inboard : float
        Inboard neutronic shield thickness (m)

    Returns
    -------
    float
        Radial position of the plasma facing side of inboard shield (m).
    """
    # Radial position of the plasma facing side of inboard neutronic shield [m]
    return r_sh_inboard_in + dr_shld_inboard


def _radial_build_to_plasma_centre(
    r_sh_inboard_out: float,
    dr_shld_blkt_gap: float,
    dr_blkt_inboard: float,
    dr_fw_inboard: float,
    dr_fw_plasma_gap_inboard: float,
    rminor: float,
) -> float:
    """Radial build to the centre of the plasma.

    Parameters
    ----------
    r_sh_inboard_out : float
        Radial position of the plasma facing side of inboard shield (m)
    dr_shld_blkt_gap : float
        Shield to blanket gap (m)
    dr_blkt_inboard : float
        Inboard blanket thickness (m)
    dr_fw_inboard : float
        Inboard first wall thickness (m)
    dr_fw_plasma_gap_inboard : float
        Inboard first wall plasma gap (m)
    rminor : float
        Plasma minor radius (m)

    Returns
    -------
    float
        Radial build to centre of plasma (m); should be equal to rmajor.
    """
    #  Radial build to centre of plasma (should be equal to rmajor)
    return (
        r_sh_inboard_out
        + dr_shld_blkt_gap
        + dr_blkt_inboard
        + dr_fw_inboard
        + dr_fw_plasma_gap_inboard
        + rminor
    )


def _shld_inboard_inner_radius(
    rmajor: float,
    rminor: float,
    dr_fw_plasma_gap_inboard: float,
    dr_fw_inboard: float,
    dr_blkt_inboard: float,
    dr_shld_inboard: float,
) -> float:
    """Radius to the inner edge of the inboard shield.

    Parameters
    ----------
    rmajor : float
        Plasma major radius (m)
    rminor : float
        Plasma minor radius (m)
    dr_fw_plasma_gap_inboard : float
        Inboard first wall plasma gap (m)
    dr_fw_inboard : float
        Inboard first wall thickness (m)
    dr_blkt_inboard : float
        Inboard blanket thickness (m)
    dr_shld_inboard : float
        Inboard neutronic shield thickness (m)

    Returns
    -------
    float
        Radius to inner edge of inboard shield (m).
    """
    #  Radius to inner edge of inboard shield
    return (
        rmajor
        - rminor
        - dr_fw_plasma_gap_inboard
        - dr_fw_inboard
        - dr_blkt_inboard
        - dr_shld_inboard
    )


def _shld_outboard_outer_radius(
    rmajor: float,
    rminor: float,
    dr_fw_plasma_gap_outboard: float,
    dr_fw_outboard: float,
    dr_blkt_outboard: float,
    dr_shld_outboard: float,
) -> float:
    """Radius to the outer edge of the outboard shield.

    Parameters
    ----------
    rmajor : float
        Plasma major radius (m)
    rminor : float
        Plasma minor radius (m)
    dr_fw_plasma_gap_outboard : float
        Outboard first wall plasma gap (m)
    dr_fw_outboard : float
        Outboard first wall thickness (m)
    dr_blkt_outboard : float
        Outboard blanket thickness (m)
    dr_shld_outboard : float
        Outboard neutronic shield thickness (m)

    Returns
    -------
    float
        Radius to outer edge of outboard shield (m).
    """
    #  Radius to outer edge of outboard shield
    return (
        rmajor
        + rminor
        + dr_fw_plasma_gap_outboard
        + dr_fw_outboard
        + dr_blkt_outboard
        + dr_shld_outboard
    )


def _dr_tf_outboard_resistive(
    f_dr_tf_outboard_inboard: float, dr_tf_inboard: float
) -> float:
    """Outboard TF coil leg thickness for a resistive coil.

    Parameters
    ----------
    f_dr_tf_outboard_inboard : float
        Ratio of outboard to inboard TF leg thickness (-)
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)

    Returns
    -------
    float
        Thickness of outboard TF coil legs (m).
    """
    #  Thickness of outboard TF coil legs
    return f_dr_tf_outboard_inboard * dr_tf_inboard


def _tf_outboard_mid_radius(
    r_shld_outboard_outer: float,
    dr_shld_blkt_gap: float,
    dr_vv_outboard: float,
    gapomin: float,
    dr_shld_thermal_outboard: float,
    dr_tf_shld_gap: float,
    dr_tf_outboard: float,
) -> float:
    """Radius to the centre of the outboard TF coil legs.

    Parameters
    ----------
    r_shld_outboard_outer : float
        Radius to outer edge of outboard shield (m)
    dr_shld_blkt_gap : float
        Shield to blanket gap (m)
    dr_vv_outboard : float
        Outboard vacuum vessel thickness (m)
    gapomin : float
        Minimum vessel to TF gap (m)
    dr_shld_thermal_outboard : float
        Outboard thermal shield thickness (m)
    dr_tf_shld_gap : float
        TF to shield gap (m)
    dr_tf_outboard : float
        Outboard TF coil leg thickness (m)

    Returns
    -------
    float
        Radius to centre of outboard TF coil legs (m).
    """
    #  Radius to centre of outboard TF coil legs
    return (
        r_shld_outboard_outer
        + dr_shld_blkt_gap
        + dr_vv_outboard
        + gapomin
        + dr_shld_thermal_outboard
        + dr_tf_shld_gap
        + 0.5e0 * dr_tf_outboard
    )


def _tf_inner_bore_width(
    r_tf_outboard_mid: float,
    dr_tf_outboard: float,
    r_tf_inboard_mid: float,
    dr_tf_inboard: float,
) -> float:
    """TF coil horizontal bore at mid-plane.

    Parameters
    ----------
    r_tf_outboard_mid : float
        Radius to centre of outboard TF coil legs (m)
    dr_tf_outboard : float
        Outboard TF coil leg thickness (m)
    r_tf_inboard_mid : float
        Radial build to the inboard TF coil middle (m)
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)

    Returns
    -------
    float
        TF coil horizontal bore at mid-plane (m).
    """
    # TF coil horizontal bore at mid-plane [m]
    return (r_tf_outboard_mid - 0.5e0 * dr_tf_outboard) - (
        r_tf_inboard_mid - 0.5e0 * dr_tf_inboard
    )


def _dr_shld_vv_gap_outboard_moved(
    r_tf_outboard_mid: float,
    dr_tf_outboard: float,
    dr_vv_outboard: float,
    r_shld_outboard_outer: float,
    dr_shld_thermal_outboard: float,
    dr_tf_shld_gap: float,
    dr_shld_blkt_gap: float,
) -> float:
    """Outboard vessel-to-TF gap after an outboard TF coil move.

    Parameters
    ----------
    r_tf_outboard_mid : float
        (Moved) radius to centre of outboard TF coil legs (m)
    dr_tf_outboard : float
        Outboard TF coil leg thickness (m)
    dr_vv_outboard : float
        Outboard vacuum vessel thickness (m)
    r_shld_outboard_outer : float
        Radius to outer edge of outboard shield (m)
    dr_shld_thermal_outboard : float
        Outboard thermal shield thickness (m)
    dr_tf_shld_gap : float
        TF to shield gap (m)
    dr_shld_blkt_gap : float
        Shield to blanket gap (m)

    Returns
    -------
    float
        Outboard vessel to TF gap (m).
    """
    return (
        r_tf_outboard_mid
        - 0.5e0 * dr_tf_outboard
        - dr_vv_outboard
        - r_shld_outboard_outer
        - dr_shld_thermal_outboard
        - dr_tf_shld_gap
        - dr_shld_blkt_gap
    )


def _xpoint_vertical_extent(rminor: float, kappa: float) -> float:
    """Vertical extent of a plasma X-point from the midplane.

    Parameters
    ----------
    rminor : float
        Plasma minor radius (m)
    kappa : float
        Plasma elongation (-)

    Returns
    -------
    float
        X-point height ``rminor * kappa`` (m).
    """
    # Set the X-point height for the plasma; assumes top-down plasma symmetry
    return rminor * kappa


def _tf_inside_half_height(
    z_plasma_xpoint_upper: float,
    dz_xpoint_divertor: float,
    dz_divertor: float,
    dz_shld_lower: float,
    dz_vv_lower: float,
    dz_shld_vv_gap: float,
    dz_shld_thermal: float,
    dr_tf_shld_gap: float,
) -> float:
    """Height to the inside edge of the TF coil.

    TF coils are assumed to be symmetrical, so this applies to single and
    double null cases.

    Parameters
    ----------
    z_plasma_xpoint_upper : float
        Plasma upper X-point height (m)
    dz_xpoint_divertor : float
        X-point to divertor height (m)
    dz_divertor : float
        Divertor structure vertical thickness (m)
    dz_shld_lower : float
        Lower radiation shield thickness (m)
    dz_vv_lower : float
        Underside vacuum vessel radial thickness (m)
    dz_shld_vv_gap : float
        Vessel to shield vertical gap (m)
    dz_shld_thermal : float
        Thermal shield vertical thickness (m)
    dr_tf_shld_gap : float
        TF to shield gap (m)

    Returns
    -------
    float
        Height to inside edge of TF coil (m).
    """
    return (
        z_plasma_xpoint_upper
        + dz_xpoint_divertor
        + dz_divertor
        + dz_shld_lower
        + dz_vv_lower
        + dz_shld_vv_gap
        + dz_shld_thermal
        + dr_tf_shld_gap
    )


def _double_null_tf_top(z_tf_inside_half: float, dr_tf_inboard: float) -> float:
    """TF coil top location for a double null divertor.

    Parameters
    ----------
    z_tf_inside_half : float
        Height to inside edge of TF coil (m)
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)

    Returns
    -------
    float
        Vertical location of the TF coil top (m).
    """
    return z_tf_inside_half + dr_tf_inboard


def _single_null_tf_top(
    dr_tf_inboard: float,
    dr_tf_shld_gap: float,
    dz_shld_thermal: float,
    dz_shld_vv_gap: float,
    dz_vv_upper: float,
    dz_shld_upper: float,
    dr_shld_blkt_gap: float,
    dz_blkt_upper: float,
    dr_fw_inboard: float,
    dr_fw_outboard: float,
    dz_fw_plasma_gap: float,
    z_plasma_xpoint_upper: float,
) -> float:
    """TF coil top location for a single null divertor.

    Parameters
    ----------
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)
    dr_tf_shld_gap : float
        TF to shield gap (m)
    dz_shld_thermal : float
        Thermal shield vertical thickness (m)
    dz_shld_vv_gap : float
        Vessel to shield vertical gap (m)
    dz_vv_upper : float
        Topside vacuum vessel radial thickness (m)
    dz_shld_upper : float
        Top radiation shield thickness (m)
    dr_shld_blkt_gap : float
        Shield to blanket gap (m)
    dz_blkt_upper : float
        Top blanket thickness (m)
    dr_fw_inboard : float
        Inboard first wall thickness (m)
    dr_fw_outboard : float
        Outboard first wall thickness (m)
    dz_fw_plasma_gap : float
        Top/bottom first wall plasma gap (m)
    z_plasma_xpoint_upper : float
        Plasma upper X-point height (m)

    Returns
    -------
    float
        Vertical location of the TF coil top (m).
    """
    return (
        dr_tf_inboard
        + dr_tf_shld_gap
        + dz_shld_thermal
        + dz_shld_vv_gap
        + dz_vv_upper
        + dz_shld_upper
        + dr_shld_blkt_gap
        + dz_blkt_upper
        + 0.5e0 * (dr_fw_inboard + dr_fw_outboard)
        + dz_fw_plasma_gap
        + z_plasma_xpoint_upper
    )


def _tf_upper_lower_midplane_offset(
    z_tf_top: float, z_tf_inside_half: float, dr_tf_inboard: float
) -> float:
    """Vertical offset of the TF top from the lower midplane location.

    Parameters
    ----------
    z_tf_top : float
        Vertical location of the TF coil top (m)
    z_tf_inside_half : float
        Height to inside edge of TF coil (m)
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)

    Returns
    -------
    float
        ``z_tf_top - (z_tf_inside_half + dr_tf_inboard)`` (m).
    """
    return z_tf_top - (z_tf_inside_half + dr_tf_inboard)


def _tart_divertor_height(rminor: float) -> float:
    """TART divertor height (Peng SOFT paper option).

    Parameters
    ----------
    rminor : float
        Plasma minor radius (m)

    Returns
    -------
    float
        Divertor height ``1.75 * rminor`` (m).
    """
    return 1.75e0 * rminor


def _plasma_arc_radius(rminor: float, kap: float, trilio: float) -> float:
    """Radius of a plasma leg arc.

    Parameters
    ----------
    rminor : float
        Plasma minor radius (m)
    kap : float
        Plasma elongation (-)
    trilio : float
        Leg triangularity offset (-)

    Returns
    -------
    float
        Radius of the plasma arc (m).
    """
    # Find radius of inner and outer plasma arcs
    return 0.5 * np.sqrt((rminor**2 * (trilio**2 + kap**2) ** 2) / (trilio**2))


def _plasma_leg_angle(rminor: float, trilio: float, rcio: float) -> float:
    """Angle between the vertical and a plasma leg.

    Parameters
    ----------
    rminor : float
        Plasma minor radius (m)
    trilio : float
        Leg triangularity offset (-)
    rcio : float
        Radius of the corresponding plasma arc (m)

    Returns
    -------
    float
        Angle between vertical and leg (rad).
    """
    # Find angle between vertical and legs
    return np.arcsin(1 - (rminor * trilio) / rcio)


def _divertor_plate_cosine(l_div_plate: float, theta: float, beta: float) -> float:
    """Radial component of a divertor plate half-length.

    Parameters
    ----------
    l_div_plate : float
        Divertor plate length (m)
    theta : float
        Angle between vertical and leg (rad)
    beta : float
        Angle between leg and plate (rad)

    Returns
    -------
    float
        ``(l_div_plate / 2) * cos(theta + beta)`` (m).
    """
    # Plate cos of angle
    return (l_div_plate / 2) * np.cos(theta + beta)


def _divertor_plate_sine(l_div_plate: float, theta: float, beta: float) -> float:
    """Vertical component of a divertor plate half-length.

    Parameters
    ----------
    l_div_plate : float
        Divertor plate length (m)
    theta : float
        Angle between vertical and leg (rad)
    beta : float
        Angle between leg and plate (rad)

    Returns
    -------
    float
        ``(l_div_plate / 2) * sin(theta + beta)`` (m).
    """
    # Plate sin of angle
    return (l_div_plate / 2) * np.sin(theta + beta)


class DivertorGeometry(NamedTuple):
    """Conventional tokamak divertor geometry result.

    All lengths are in metres and angles in radians. ``plti_r``/``plbi_r``/
    ``plto_r``/``plbo_r`` are the radial coordinates of the inner/outer
    plate top/bottom ends; ``divht`` is the maximum divertor height.
    """

    rco: float
    rci: float
    thetai: float
    thetao: float
    rxpt: float
    zxpt: float
    rspo: float
    zspo: float
    rspi: float
    zspi: float
    zplti: float
    zplbi: float
    zplto: float
    zplbo: float
    plti_r: float
    plbi_r: float
    plto_r: float
    plbo_r: float
    divht: float


def _divertor_geometry(
    rmajor: float,
    rminor: float,
    kap: float,
    tril: float,
    plsepo: float,
    plsepi: float,
    plleni: float,
    plleno: float,
    betai: float,
    betao: float,
) -> DivertorGeometry:
    """Conventional tokamak divertor geometry calculation.

    The inboard (i) and outboard (o) plasma surfaces are approximated by
    arcs, and followed past the X-point to determine the maximum height.

    Parameters
    ----------
    rmajor : float
        Plasma major radius (m)
    rminor : float
        Plasma minor radius (m)
    kap : float
        Plasma elongation (-)
    tril : float
        Plasma triangularity (-)
    plsepo : float
        Outer divertor leg poloidal length (m)
    plsepi : float
        Inner divertor leg poloidal length (m)
    plleni : float
        Inner divertor plate length (m)
    plleno : float
        Outer divertor plate length (m)
    betai : float
        Poloidal angle between inner leg and plate (rad)
    betao : float
        Poloidal angle between outer leg and plate (rad)

    Returns
    -------
    DivertorGeometry
        Arc radii, leg angles, X-point and strike point positions, plate end
        coordinates and the maximum divertor height.
    """
    #  Conventional tokamak divertor model
    #  options for separate upper and lower self.data.physics.triangularity

    rco = _plasma_arc_radius(rminor, kap, tril + 1)
    rci = _plasma_arc_radius(rminor, kap, tril - 1)

    # Inboard arc angle = outboard leg angle
    thetai = _plasma_leg_angle(rminor, 1 + tril, rco)
    # Outboard arc angle = inboard leg angle
    thetao = _plasma_leg_angle(rminor, 1 - tril, rci)

    #  Position of lower x-pt
    rxpt = rmajor - tril * rminor
    zxpt = -1.0e0 * kap * rminor

    # Position of outer strike point
    rspo = rxpt + plsepo * np.cos(thetao)
    zspo = zxpt - plsepo * np.sin(thetao)

    # Position of inner strike point
    rspi = rxpt - plsepi * np.cos(thetai)
    zspi = zxpt - plsepi * np.sin(thetai)

    inner_plte_cos = _divertor_plate_cosine(plleni, thetai, betai)
    inner_plte_sin = _divertor_plate_sine(plleni, thetai, betai)
    outer_plte_cos = _divertor_plate_cosine(plleno, thetao, betao)
    outer_plte_sin = _divertor_plate_sine(plleno, thetao, betao)

    # Inner and Outer plate top and bottom vertical coordinates
    zplti = zspi + inner_plte_sin
    zplbi = zspi - inner_plte_sin
    zplto = zspo + outer_plte_sin
    zplbo = zspo - outer_plte_sin

    divht = max(zplti, zplto) - min(zplbo, zplbi)

    return DivertorGeometry(
        rco=rco,
        rci=rci,
        thetai=thetai,
        thetao=thetao,
        rxpt=rxpt,
        zxpt=zxpt,
        rspo=rspo,
        zspo=zspo,
        rspi=rspi,
        zspi=zspi,
        zplti=zplti,
        zplbi=zplbi,
        zplto=zplto,
        zplbo=zplbo,
        plti_r=rspi + inner_plte_cos,
        plbi_r=rspi - inner_plte_cos,
        plto_r=rspo - outer_plte_cos,
        plbo_r=rspo + outer_plte_cos,
        divht=divht,
    )


def _vertical_build_total(
    dz_tf_cryostat: float,
    dr_tf_inboard: float,
    dr_tf_shld_gap: float,
    dz_shld_thermal: float,
    dz_shld_vv_gap: float,
    dz_vv_upper: float,
    top_shld_blkt_gap: float,
    dz_shld_upper: float,
    top_blanket: float,
    top_scrape_off: float,
    z_plasma_xpoint_upper: float,
) -> float:
    """Cumulative vertical build to the plasma upper X-point.

    Parameters
    ----------
    dz_tf_cryostat : float
        Cryostat roof structure allowance (m)
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)
    dr_tf_shld_gap : float
        TF to shield gap (m)
    dz_shld_thermal : float
        Thermal shield vertical thickness (m)
    dz_shld_vv_gap : float
        Vessel to shield vertical gap (m)
    dz_vv_upper : float
        Topside vacuum vessel radial thickness (m)
    top_shld_blkt_gap : float
        Resolved shield to blanket gap term for the null case (m)
    dz_shld_upper : float
        Top radiation shield thickness (m)
    top_blanket : float
        Resolved top blanket term for the null case (m)
    top_scrape_off : float
        Resolved top scrape-off term for the null case (m)
    z_plasma_xpoint_upper : float
        Plasma upper X-point height (m)

    Returns
    -------
    float
        Vertical build cumulative height at the plasma upper X-point (m).
    """
    return (
        dz_tf_cryostat
        + dr_tf_inboard
        + dr_tf_shld_gap
        + dz_shld_thermal
        + dz_shld_vv_gap
        + dz_vv_upper
        + top_shld_blkt_gap
        + dz_shld_upper
        + top_blanket
        + top_scrape_off
        + z_plasma_xpoint_upper
    )


def _tf_coil_bore_heights(
    vbuild_top: float, vbuild_bottom: float, dz_tf_cryostat: float, dr_tf_inboard: float
) -> tuple[float, float]:
    """Vertical dimensions of the TF coil from the vertical build.

    Parameters
    ----------
    vbuild_top : float
        Vertical build cumulative height at the plasma upper X-point (m)
    vbuild_bottom : float
        Vertical build cumulative height at the plasma lower X-point (m)
    dz_tf_cryostat : float
        Cryostat roof structure allowance (m)
    dr_tf_inboard : float
        Inboard TF leg radial thickness (m)

    Returns
    -------
    tuple[float, float]
        ``(tf_height, dh_tf_inner_bore)``: total TF coil height and inner
        vertical dimension of the TF coil (m).
    """
    # Top of TF coil
    tf_top = vbuild_top - dz_tf_cryostat
    # Total height of TF coil
    tf_height = tf_top - vbuild_bottom + dz_tf_cryostat
    # Inner vertical dimension of TF coil
    dh_tf_inner_bore = tf_height - 2 * dr_tf_inboard
    return tf_height, dh_tf_inner_bore


def _tf_plasma_centre_offset(vbuild_top: float, vbuild_bottom: float) -> float:
    """Vertical offset between TF coil centre and plasma centre.

    Parameters
    ----------
    vbuild_top : float
        Vertical build cumulative height at the plasma upper X-point (m)
    vbuild_bottom : float
        Vertical build cumulative height at the plasma lower X-point (m)

    Returns
    -------
    float
        ``(vbuild_top + vbuild_bottom) / 2`` (m).
    """
    # To calculate vertical offset between TF coil centre and plasma centre
    return (vbuild_top + vbuild_bottom) / 2.0e0


def _ripple_dimensionless_coil_width(
    dx_tf_wp_primary_toroidal: float, n_tf_coils: int, rmajor: float
) -> float:
    """Dimensionless coil width for the ripple fit applicability warning.

    Parameters
    ----------
    dx_tf_wp_primary_toroidal : float
        Primary toroidal winding-pack thickness (m)
    n_tf_coils : int
        Number of TF coils
    rmajor : float
        Plasma major radius (m)

    Returns
    -------
    float
        ``dx_tf_wp_primary_toroidal * n_tf_coils / rmajor`` (-).
    """
    return dx_tf_wp_primary_toroidal * n_tf_coils / rmajor


def _ripple_radius_ratio(
    rmajor: float, rminor: float, r_tf_outboard_mid: float
) -> float:
    """(R+a)/rtot ratio for the ripple fit applicability warning.

    Parameters
    ----------
    rmajor : float
        Plasma major radius (m)
    rminor : float
        Plasma minor radius (m)
    r_tf_outboard_mid : float
        Radius to the centre of the outboard TF coil leg (m)

    Returns
    -------
    float
        ``(rmajor + rminor) / r_tf_outboard_mid`` (-).
    """
    return (rmajor + rminor) / r_tf_outboard_mid


class Build(Model):
    """Routines for build calculations"""

    def __init__(self):
        self.outfile = constants.NOUT
        self.mfile = constants.MFILE

    def output(self):
        """Output the build information"""
        # Radial build
        self.calculate_radial_build(output=True)

        # Vertical build
        self.calculate_vertical_build(output=True)

    def run(self):
        """Run the build routines"""
        self.calculate_radial_build(output=False)
        self.calculate_vertical_build(output=False)

        (
            self.data.current_drive.radius_beam_tangency,
            self.data.current_drive.radius_beam_tangency_max,
        ) = self.calculate_beam_port_size(
            f_radius_beam_tangency_rmajor=self.data.current_drive.f_radius_beam_tangency_rmajor,
            rmajor=self.data.physics.rmajor,
            n_tf_coils=self.data.tfcoil.n_tf_coils,
            dx_tf_inboard_out_toroidal=self.data.tfcoil.dx_tf_inboard_out_toroidal,
            dr_tf_outboard=self.data.build.dr_tf_outboard,
            r_tf_outboard_mid=self.data.build.r_tf_outboard_mid,
            dx_beam_duct=self.data.current_drive.dx_beam_duct,
            dx_beam_shield=self.data.current_drive.dx_beam_shield,
        )

        self.calculate_cs_area()

    def calculate_cs_area(self):
        """Calculates the CS cross-sectional areas."""
        (self.data.pf_coil.a_cs_poloidal, self.data.pf_coil.a_cs_toroidal) = (
            _cs_cross_section_areas(
                dr_cs_bore=self.data.build.dr_cs_bore,
                dr_cs=self.data.build.dr_cs,
                z_tf_inside_half=self.data.build.z_tf_inside_half,
                f_z_cs_tf_internal=self.data.pf_coil.f_z_cs_tf_internal,
            )
        )

    @staticmethod
    def calculate_beam_port_size(
        f_radius_beam_tangency_rmajor: float,
        rmajor: float,
        n_tf_coils: int,
        dx_tf_inboard_out_toroidal: float,
        dr_tf_outboard: float,
        r_tf_outboard_mid: float,
        dx_beam_duct: float,
        dx_beam_shield: float,
    ) -> tuple[float, float]:
        """Calculates the maximum possible tangency radius for adequate beam access.

        Parameters
        ----------
        f_radius_beam_tangency_rmajor : float
            Fraction of rmajor for beam tangency
        rmajor : float
            Major radius
        n_tf_coils : int
            Number of TF coils
        dx_tf_inboard_out_toroidal : float
            Toroidal width of outboard TF coil
        dr_tf_outboard : float
            Radial thickness of outboard TF coil leg
        r_tf_outboard_mid : float
            Major radius of centre of outboard TF coil
        dx_beam_duct : float
            Width of beam duct
        dx_beam_shield : float
            Shielding width on both sides of beam duct

        Returns
        -------
        tuple[float, float]
            Tuple containing (radius_beam_tangency, radius_beam_tangency_max)
        """
        (
            radius_beam_tangency,
            radius_beam_tangency_max,
            g,
            c,
            a_kludged,
            b_kludged,
            d_kludged,
        ) = _calculate_beam_port_size(
            f_radius_beam_tangency_rmajor,
            rmajor,
            n_tf_coils,
            dx_tf_inboard_out_toroidal,
            dr_tf_outboard,
            r_tf_outboard_mid,
            dx_beam_duct,
            dx_beam_shield,
        )
        if a_kludged:
            logger.error("a is inf. Kludging to 1e10.")
        if b_kludged:
            logger.error("b is inf. Kludging to 1e10.")
        if d_kludged:
            logger.error("d is inf. Kludging to 1e10.")
        if g <= c:
            logger.error(
                "Max beam tangency radius set =0 temporarily; "
                "change dx_beam_duct. %s %s",
                g,
                c,
            )

        return radius_beam_tangency, radius_beam_tangency_max

    def _vertical_build_out(self, i_single_null: DivertorNumberModels):
        bld = self.data.build
        sn = i_single_null == i_single_null.SINGLE_NULL

        po.ocmmnt(self.outfile, f"{'Single' if sn else 'Double'} null case")
        bld.dz_vv_upper = _mean_pair(bld.dz_vv_upper, bld.dz_vv_lower)
        bld.dz_fw_upper = _mean_pair(bld.dr_fw_inboard, bld.dr_fw_outboard)

        vbuild = _vertical_build_total(
            self.data.buildings.dz_tf_cryostat,
            bld.dr_tf_inboard,
            bld.dr_tf_shld_gap,
            bld.dz_shld_thermal,
            bld.dz_shld_vv_gap,
            bld.dz_vv_upper,
            bld.dr_shld_blkt_gap if sn else 0,
            bld.dz_shld_upper,
            bld.dz_blkt_upper if sn else 0,
            (
                (bld.dz_fw_upper + bld.dz_fw_plasma_gap)
                if sn
                else (
                    self.data.divertor.dz_divertor + self.data.build.dz_xpoint_divertor
                )
            ),
            bld.z_plasma_xpoint_upper,
        )

        # To calculate vertical offset between TF coil centre and plasma centre
        vbuile1 = vbuild

        dz_fw_upper = _mean_pair(bld.dr_fw_inboard, bld.dr_fw_outboard)

        top = (
            (
                ("Top blanket", bld.dz_blkt_upper, "(dz_blkt_upper)"),
                ("Top first wall", dz_fw_upper, "(dz_fw_upper)"),
            )
            if sn
            else (
                ("Divertor structure", self.data.divertor.dz_divertor, "(dz_divertor)"),
            )
        )

        vbuild, vbuild_top_table = self.create_vbuild_table(
            vbuild=vbuild,
            entry=[
                (
                    "Cryostat roof structure*",
                    self.data.buildings.dz_tf_cryostat,
                    "(dz_tf_cryostat)",
                ),
                ("TF coil", bld.dr_tf_inboard, "(dr_tf_inboard)"),
                ("Gap", bld.dr_tf_shld_gap, "(dr_tf_shld_gap)"),
                ("Thermal shield, vertical", bld.dz_shld_thermal, "(dz_shld_thermal)"),
                ("Gap", bld.dz_shld_vv_gap, "(dz_shld_vv_gap)"),
                (
                    "Vacuum vessel (and shielding)",
                    bld.dz_vv_upper + bld.dz_shld_upper,
                    "(dz_vv_upper+dz_shld_upper)",
                ),
                ("Gap", bld.dr_shld_blkt_gap, "(dr_shld_blkt_gap)"),
                *top,
                ("Top scrape-off", bld.dz_fw_plasma_gap, "(dz_fw_plasma_gap)")
                if sn
                else (
                    "Top scrape-off",
                    self.data.build.dz_xpoint_divertor,
                    "(dz_xpoint_divertor)",
                ),
                (
                    "Plasma upper X-point height (m)",
                    bld.z_plasma_xpoint_upper,
                    "(z_plasma_xpoint_upper)",
                ),
            ],
        )
        top = (
            (
                (
                    "Top blanket vertical thickness (m)",
                    "(dz_blkt_upper)",
                    bld.dz_blkt_upper,
                ),
                ("Top first wall vertical thickness (m)", "(dz_fw_upper)", dz_fw_upper),
            )
            if sn
            else (
                (
                    "Divertor structure vertical thickness (m)",
                    "(dz_divertor)",
                    self.data.divertor.dz_divertor,
                ),
            )
        )
        for desc, name, val in [
            (
                "Cryostat roof structure*",
                "(dz_tf_cryostat)",
                self.data.buildings.dz_tf_cryostat,
            ),
            ("Thermal shield, vertical (m)", "(dz_shld_thermal)", bld.dz_shld_thermal),
            (
                "Vessel - TF coil vertical gap (m)",
                "(dz_shld_vv_gap)",
                bld.dz_shld_vv_gap,
            ),
            (
                "Topside vacuum vessel radial thickness (m)",
                "(dz_vv_upper)",
                bld.dz_vv_upper,
            ),
            ("Top radiation shield thickness (m)", "(dz_shld_upper)", bld.dz_shld_upper),
            *top,
            (
                "Top scrape-off vertical thickness (m)",
                "(dz_fw_plasma_gap)",
                bld.dz_fw_plasma_gap,
            )
            if sn
            else (
                "Top scrape-off vertical thickness (m)",
                "(dz_xpoint_divertor)",
                self.data.build.dz_xpoint_divertor,
            ),
            (
                "Plasma upper X-point height (m)",
                "(z_plasma_xpoint_upper)",
                bld.z_plasma_xpoint_upper,
            ),
        ]:
            po.ovarre(self.mfile, desc, name, val)

        vbuild_table = [*vbuild_top_table]
        vbuild_table.append(("Midplane", 0.0, vbuild, ""))

        vbuild, vbuild_bottom_table = self.create_vbuild_table(
            vbuild=vbuild,
            entry=[
                (
                    "Plasma lower X-point height (m)",
                    bld.z_plasma_xpoint_lower,
                    "(z_plasma_xpoint_lower)",
                ),
                ("Lower scrape-off", bld.dz_xpoint_divertor, "(dz_xpoint_divertor)"),
                ("Divertor structure", self.data.divertor.dz_divertor, "(dz_divertor)"),
                (
                    "Vacuum vessel (and shielding)",
                    bld.dz_vv_lower + bld.dz_shld_lower,
                    "(dz_vv_lower+dz_shld_lower)",
                ),
                ("Gap", bld.dz_shld_vv_gap, "(dz_shld_vv_gap)"),
                ("Thermal shield, vertical", bld.dz_shld_thermal, "(dz_shld_thermal)"),
                ("Gap", bld.dr_tf_shld_gap, "(dr_tf_shld_gap)"),
                ("TF coil", bld.dr_tf_inboard, "(dr_tf_inboard)"),
                (
                    "Cryostat floor structure**",
                    self.data.buildings.dz_tf_cryostat,
                    "(dz_tf_cryostat)",
                ),
            ],
            before=True,
        )
        vbuild_table.extend(vbuild_bottom_table)
        for desc, name, val in [
            (
                "Plasma lower X-point height (m)",
                "(z_plasma_xpoint_lower)",
                bld.z_plasma_xpoint_lower,
            ),
            (
                "Bottom scrape-off vertical thickness (m)",
                "(dz_xpoint_divertor)",
                bld.dz_xpoint_divertor,
            ),
            (
                "Divertor structure vertical thickness (m)",
                "(dz_divertor)",
                self.data.divertor.dz_divertor,
            ),
            (
                "Bottom radiation shield thickness (m)",
                "(dz_shld_lower)",
                bld.dz_shld_lower,
            ),
            (
                "Underside vacuum vessel radial thickness (m)",
                "(dz_vv_lower)",
                bld.dz_vv_lower,
            ),
        ]:
            po.ovarre(self.mfile, desc, name, val)

        po.write(
            self.outfile,
            tabulate(
                vbuild_table,
                headers=[
                    "Description",
                    "Component height",
                    "Cumulative height",
                    "Variable name",
                ],
                floatfmt=".3e",
            ),
        )

        _, dh_tf_inner_bore = _tf_coil_bore_heights(
            vbuile1, vbuild, self.data.buildings.dz_tf_cryostat, bld.dr_tf_inboard
        )
        # Inner vertical dimension of TF coil
        bld.dh_tf_inner_bore = dh_tf_inner_bore

        # To calculate vertical offset between TF coil centre and plasma centre
        bld.dz_tf_plasma_centre_offset = _tf_plasma_centre_offset(vbuile1, vbuild)

    @staticmethod
    def create_vbuild_table(
        vbuild: float, entry: list[tuple[str, float, str]], *, before=False
    ):
        """Write obuild entry

        Parameters
        ----------
        vbuild:
            vertical build current point
        entry:
            the new entries to be added to be vertical build
        before:
            whether to remove the variable value from the current entry before
            or after recording the vertical build value.
            Top half of the machine set to False, lower half set to True
        """
        return _create_vbuild_table(vbuild, entry, before=before)

    def calculate_vertical_build(self, output: bool):
        """Determines the vertical build of the machine.

        This method calculates various parameters related
        to the vertical build of the machine,
        such as thicknesses, radii, and areas.
        Results can be outputted with the `output` flag.

        Parameters
        ----------
        output : bool
            Flag indicating whether to output results

        Raises
        ------
        ProcessValueError
            Only 1 or 2 divertors are supported

        """
        if self.data.divertor.n_divertors not in {1, 2}:
            raise ProcessValueError(
                f"n_divertors = {self.data.divertor.n_divertors} is invalid. "
                "Only 1 or 2 divertors are supported."
            )

        # Set the X-point heights for the top and bottom of the plasma
        # Assumes top-down plasma symmetry
        self.data.build.z_plasma_xpoint_upper = _xpoint_vertical_extent(
            self.data.physics.rminor, self.data.physics.kappa
        )
        self.data.build.z_plasma_xpoint_lower = _xpoint_vertical_extent(
            self.data.physics.rminor, self.data.physics.kappa
        )
        i_single_null = DivertorNumberModels(self.data.physics.i_single_null)

        if output:
            po.oheadr(self.outfile, "Vertical Build")

            po.ovarre(
                self.mfile,
                "Divertor null switch",
                "(i_single_null)",
                self.data.physics.i_single_null,
            )

            self._vertical_build_out(i_single_null)

            po.ovarre(
                self.mfile,
                "Ratio of Central Solenoid height to TF coil internal height",
                "(f_z_cs_tf_internal)",
                self.data.pf_coil.f_z_cs_tf_internal,
            )
            po.ocmmnt(
                self.outfile,
                "\n*Cryostat roof allowance includes uppermost PF coil and "
                "outer thermal shield.\n**Cryostat floor allowance "
                "includes lowermost PF coil, outer thermal shield and gravity support.",
            )

        # Output the cdivertor geometry
        divht = self.divgeom(output)
        # Issue #481 Remove self.data.build.vgaptf
        if self.data.build.dz_xpoint_divertor < 0.00001e0:
            self.data.build.dz_xpoint_divertor = divht

        # If self.data.build.dz_xpoint_divertor /= 0 use the value set by the user.

        # Height to inside edge of TF coil. TF coils are assumed to be symmetrical.
        # Therefore this applies to single and double null cases.
        self.data.build.z_tf_inside_half = _tf_inside_half_height(
            self.data.build.z_plasma_xpoint_upper,
            self.data.build.dz_xpoint_divertor,
            self.data.divertor.dz_divertor,
            self.data.build.dz_shld_lower,
            self.data.build.dz_vv_lower,
            self.data.build.dz_shld_vv_gap,
            self.data.build.dz_shld_thermal,
            self.data.build.dr_tf_shld_gap,
        )

        #  Vertical locations of divertor coils
        match DivertorNumberModels(i_single_null):
            case DivertorNumberModels.DOUBLE_NULL:
                self.data.build.z_tf_top = _double_null_tf_top(
                    self.data.build.z_tf_inside_half, self.data.build.dr_tf_inboard
                )
                self.data.build.dz_tf_upper_lower_midplane = 0.0e0
            case DivertorNumberModels.SINGLE_NULL:
                self.data.build.z_tf_top = _single_null_tf_top(
                    self.data.build.dr_tf_inboard,
                    self.data.build.dr_tf_shld_gap,
                    self.data.build.dz_shld_thermal,
                    self.data.build.dz_shld_vv_gap,
                    self.data.build.dz_vv_upper,
                    self.data.build.dz_shld_upper,
                    self.data.build.dr_shld_blkt_gap,
                    self.data.build.dz_blkt_upper,
                    self.data.build.dr_fw_inboard,
                    self.data.build.dr_fw_outboard,
                    self.data.build.dz_fw_plasma_gap,
                    self.data.build.z_plasma_xpoint_upper,
                )
                self.data.build.dz_tf_upper_lower_midplane = (
                    _tf_upper_lower_midplane_offset(
                        self.data.build.z_tf_top,
                        self.data.build.z_tf_inside_half,
                        self.data.build.dr_tf_inboard,
                    )
                )

    def divgeom(self, output: bool):
        """Divertor geometry calculation

        This subroutine determines the divertor geometry.
        The inboard (i) and outboard (o) plasma surfaces
        are approximated by arcs, and followed past the X-point to
        determine the maximum height.
        TART option: Peng SOFT paper

        Parameters
        ----------
        output: bool

        Returns
        -------
        divht:
            divertor height (m)
        """
        if self.data.physics.itart == 1:
            return _tart_divertor_height(self.data.physics.rminor)

        geo = _divertor_geometry(
            self.data.physics.rmajor,
            self.data.physics.rminor,
            self.data.physics.kappa,
            self.data.physics.triang,
            self.data.build.plsepo,
            self.data.build.plsepi,
            self.data.build.plleni,
            self.data.build.plleno,
            self.data.divertor.betai,
            self.data.divertor.betao,
        )

        # Position of outer strike point
        self.data.build.rspo = geo.rspo

        if output:
            self.divertor_geom_output(
                divht=geo.divht,
                tril=self.data.physics.triang,
                triu=self.data.physics.triang,
                thetai=geo.thetai,
                thetao=geo.thetao,
                rco=geo.rco,
                rci=geo.rci,
                xpt=RZPoint(r=geo.rxpt, z=geo.zxpt),
                spi=RZPoint(r=geo.rspi, z=geo.zspi),
                zspo=geo.zspo,
                # Position of inner strike points
                plti=RZPoint(r=geo.plti_r, z=geo.zplti),
                plbi=RZPoint(r=geo.plbi_r, z=geo.zplbi),
                # Position of outer plate ends
                plto=RZPoint(r=geo.plto_r, z=geo.zplto),
                plbo=RZPoint(r=geo.plbo_r, z=geo.zplbo),
            )

        return geo.divht

    def divertor_geom_output(
        self,
        divht,
        tril,
        triu,
        thetai,
        thetao,
        rco,
        rci,
        xpt,
        spi,
        zspo,
        plti,
        plbi,
        plto,
        plbo,
    ):
        """Divertor geometry output"""
        po.oheadr(self.outfile, "Divertor build and plasma position")

        if self.data.divertor.n_divertors == 1:
            po.ocmmnt(self.outfile, "Divertor Configuration = Single Null Divertor")
            po.oblnkl(self.outfile)

            for desc, name, var in [
                (
                    "Plasma top position, radial (m)",
                    "(ptop_radial)",
                    self.data.physics.rmajor - triu * self.data.physics.rminor,
                ),
                (
                    "Plasma top position, vertical (m)",
                    "(ptop_vertical)",
                    self.data.physics.kappa * self.data.physics.rminor,
                ),
                (
                    "Plasma geometric centre, radial (m)",
                    "(rmajor)",
                    self.data.physics.rmajor,
                ),
                ("Plasma geometric centre, vertical (m)", "(0.0)", 0.0e0),
                ("Plasma lower triangularity", "(tril)", tril),
                ("Plasma elongation", "(kappa)", self.data.physics.kappa),
                (
                    "TF coil vertical offset (m)",
                    "(dz_tf_plasma_centre_offset)",
                    self.data.build.dz_tf_plasma_centre_offset,
                ),
                ("Plasma outer arc radius of curvature (m)", "(rco)", rco),
                ("Plasma inner arc radius of curvature (m)", "(rci)", rci),
                ("Plasma lower X-pt, radial (m)", "(rxpt)", xpt.r),
                ("Plasma lower X-pt, vertical (m)", "(zxpt)", xpt.z),
                (
                    "Poloidal plane angle between vertical and inner leg (rad)",
                    "(thetai)",
                    thetai,
                ),
                (
                    "Poloidal plane angle between vertical and outer leg (rad)",
                    "(thetao)",
                    thetao,
                ),
                (
                    "Poloidal plane angle between inner leg and plate (rad)",
                    "(betai)",
                    self.data.divertor.betai,
                ),
                (
                    "Poloidal plane angle between outer leg and plate (rad)",
                    "(betao)",
                    self.data.divertor.betao,
                ),
                (
                    "Inner divertor leg poloidal length (m)",
                    "(plsepi)",
                    self.data.build.plsepi,
                ),
                (
                    "Outer divertor leg poloidal length (m)",
                    "(plsepo)",
                    self.data.build.plsepo,
                ),
                ("Inner divertor plate length (m)", "(plleni)", self.data.build.plleni),
                ("Outer divertor plate length (m)", "(plleno)", self.data.build.plleno),
                ("Inner strike point, radial (m)", "(rspi)", spi.r),
                ("Inner strike point, vertical (m)", "(zspi)", spi.z),
                ("Inner plate top, radial (m)", "(rplti)", plti.r),
                ("Inner plate top, vertical (m)", "(zplti)", plti.z),
                ("Inner plate bottom, radial (m)", "(rplbi)", plbi.r),
                ("Inner plate bottom, vertical (m)", "(zplbi)", plbi.z),
                ("Outer strike point, radial (m)", "(rspo)", self.data.build.rspo),
                ("Outer strike point, vertical (m)", "(zspo)", zspo),
                ("Outer plate top, radial (m)", "(rplto)", plto.r),
                ("Outer plate top, vertical (m)", "(zplto)", plto.z),
                ("Outer plate bottom, radial (m)", "(rplbo)", plbo.r),
                ("Outer plate bottom, vertical (m)", "(zplbo)", plbo.z),
                ("Calculated maximum divertor height (m)", "(divht)", divht),
            ]:
                po.ovarre(self.outfile, desc, name, var, "OP ")

        elif self.data.divertor.n_divertors == 2:
            po.ocmmnt(self.outfile, "Divertor Configuration = Double Null Divertor")
            po.oblnkl(self.outfile)
            # Assume upper and lower divertors geometries are symmetric.
            for desc, name, var in [
                (
                    "Plasma top position, radial (m)",
                    "(ptop_radial)",
                    self.data.physics.rmajor - triu * self.data.physics.rminor,
                ),
                (
                    "Plasma top position, vertical (m)",
                    "(ptop_vertical)",
                    self.data.physics.kappa * self.data.physics.rminor,
                ),
                (
                    "Plasma geometric centre, radial (m)",
                    "(rmajor)",
                    self.data.physics.rmajor,
                ),
                ("Plasma geometric centre, vertical (m)", "(0.0)", 0.0e0),
                ("Plasma lower triangularity", "(tril)", tril),
                ("Plasma elongation", "(kappa)", self.data.physics.kappa),
                (
                    "TF coil vertical offset (m)",
                    "(dz_tf_plasma_centre_offset)",
                    self.data.build.dz_tf_plasma_centre_offset,
                ),
                ("Plasma upper X-pt, radial (m)", "(rxpt)", xpt.r),
                ("Plasma upper X-pt, vertical (m)", "(-zxpt)", -xpt.z),
                ("Plasma outer arc radius of curvature (m)", "(rco)", rco),
                ("Plasma inner arc radius of curvature (m)", "(rci)", rci),
                ("Plasma lower X-pt, radial (m)", "(rxpt)", xpt.r),
                ("Plasma lower X-pt, vertical (m)", "(zxpt)", xpt.z),
                (
                    "Poloidal plane angle between vertical and inner leg (rad)",
                    "(thetai)",
                    thetai,
                ),
                (
                    "Poloidal plane angle between vertical and outer leg (rad)",
                    "(thetao)",
                    thetao,
                ),
                (
                    "Poloidal plane angle between inner leg and plate (rad)",
                    "(betai)",
                    self.data.divertor.betai,
                ),
                (
                    "Poloidal plane angle between outer leg and plate (rad)",
                    "(betao)",
                    self.data.divertor.betao,
                ),
                (
                    "Inner divertor leg poloidal length (m)",
                    "(plsepi)",
                    self.data.build.plsepi,
                ),
                (
                    "Outer divertor leg poloidal length (m)",
                    "(plsepo)",
                    self.data.build.plsepo,
                ),
                ("Inner divertor plate length (m)", "(plleni)", self.data.build.plleni),
                ("Outer divertor plate length (m)", "(plleno)", self.data.build.plleno),
                ("Upper inner strike point, radial (m)", "(rspi)", spi.r),
                ("Upper inner strike point, vertical (m)", "(-zspi)", -spi.z),
                ("Upper inner plate top, radial (m)", "(rplti)", plti.r),
                ("Upper inner plate top, vertical (m)", "(-zplti)", -plti.z),
                ("Upper inner plate bottom, radial (m)", "(rplbi)", plbi.r),
                ("Upper inner plate bottom, vertical (m)", "(-zplbi)", -plbi.z),
                ("Upper outer strike point, radial (m)", "(rspo)", self.data.build.rspo),
                ("Upper outer strike point, vertical (m)", "(-zspo)", -zspo),
                ("Upper outer plate top, radial (m)", "(rplto)", plto.r),
                ("Upper outer plate top, vertical (m)", "(-zplto)", -plto.z),
                ("Upper outer plate bottom, radial (m)", "(rplbo)", plbo.r),
                ("Upper outer plate bottom, vertical (m)", "(-zplbo)", -plbo.z),
                ("Lower inner strike point, radial (m)", "(rspi)", spi.r),
                ("Lower inner strike point, vertical (m)", "(zspi)", spi.z),
                ("Lower inner plate top, radial (m)", "(rplti)", plti.r),
                ("Lower inner plate top, vertical (m)", "(zplti)", plti.z),
                ("Lower inner plate bottom, radial (m)", "(rplbi)", plbi.r),
                ("Lower inner plate bottom, vertical (m)", "(zplbi)", plbi.z),
                ("Lower outer strike point, radial (m)", "(rspo)", self.data.build.rspo),
                ("Lower outer strike point, vertical (m)", "(zspo)", zspo),
                ("Lower outer plate top, radial (m)", "(rplto)", plto.r),
                ("Lower outer plate top, vertical (m)", "(zplto)", plto.z),
                ("Lower outer plate bottom, radial (m)", "(rplbo)", plbo.r),
                ("Lower outer plate bottom, vertical (m)", "(zplbo)", plbo.z),
                ("Calculated maximum divertor height (m)", "(divht)", divht),
            ]:
                po.ovarre(self.outfile, desc, name, var, "OP ")
        po.ovarre(
            self.outfile,
            "Divertor poloidal angle subtended by plasma (degrees)",
            "(deg_div_poloidal_plasma)",
            self.data.divertor.deg_div_poloidal_plasma,
            "OP ",
        )

    @staticmethod
    def plasma_outboard_edge_toroidal_ripple(
        ripple_b_tf_plasma_edge_max: float,
        r_tf_outboard_mid: float,
        n_tf_coils: int,
        rmajor: float,
        rminor: float,
        r_tf_wp_inboard_inner,
        r_tf_wp_inboard_centre: float,
        r_tf_wp_inboard_outer: float,
        dx_tf_wp_primary_toroidal: float,
        i_tf_shape: int,
        i_tf_sup: int,
        dx_tf_wp_insulation: float,
        dx_tf_wp_insertion_gap: float,
        i_tf_wp_geom: int,
    ) -> tuple[float, float, int]:
        """Plasma outboard toroidal field (TF) ripple calculation.

        This routine computes the TF ripple amplitude at the midplane outboard
        plasma edge and the minimum radius of the TF coil centre that would
        produce a specified maximum allowed ripple. The calculation uses
        fitted coefficients derived from numerical modelling (MAGINT) and
        includes a simplified analytical picture-frame coil model for
        i_tf_shape == 2.

        Parameters
        ----------
        ripple_b_tf_plasma_edge_max : float
            Maximum allowed ripple at plasma edge (percent)
        r_tf_outboard_mid : float
            Radius to the centre of the outboard TF coil leg (m)
        n_tf_coils : int
            Number of TF coils
        rmajor : float
            Plasma major radius (m)
        rminor : float
            Plasma minor radius (m)
        r_tf_wp_inboard_inner : float
            Inner winding-pack inboard radius (m)
        r_tf_wp_inboard_centre : float
            Centre winding-pack inboard radius (m)
        r_tf_wp_inboard_outer : float
            Outer winding-pack inboard radius (m)
        dx_tf_wp_primary_toroidal : float
            Primary toroidal winding-pack thickness (m)
        i_tf_shape : int
            TF coil shape switch (2 => picture-frame analytical model)
        i_tf_sup : int
            TF coil support flag (1 => superconducting)
        dx_tf_wp_insulation : float
            Winding-pack insulation thickness (m)
        dx_tf_wp_insertion_gap : float
            Winding-pack insertion gap (m)
        i_tf_wp_geom: int
            Specifies type of shape for the winding pack
            See SuperconductingTFWPShapeType for more information

        Returns
        -------
        tuple[float, float, int]
            Tuple containing:
            - ripple: Calculated ripple at plasma edge (percent)
            - r_tf_outboard_midmin: Minimum r_tf_outboard_mid that yields the specified
                maximum ripple (m)
            - flag: Applicability flag (0 = OK, non-zero = fitted-range concern)


        Raises
        ------
        ProcessValueError
            If the TF coil parameters are not properly defined.

        Notes
        -----
        - Fitted coefficients originate from parametric MAGINT runs (M. Kovari, 2014).
        - Picture-frame coil analytical model (Ken McClements, 2022) is used when
        `i_tf_shape == 2` and gives approximate results (within ~10% of numerical).
        - The routine sets an applicability flag when fitted-range assumptions are
        exceeded.
        """
        match TFConductorModel(i_tf_sup):
            case TFConductorModel.SUPERCONDUCTING:
                # Minimal inboard WP radius [m]
                r_wp_min = r_tf_wp_inboard_inner

                match SuperconductingTFWPShapeType(i_tf_wp_geom):
                    case SuperconductingTFWPShapeType.RECTANGULAR:
                        r_wp_max = r_wp_min
                    case SuperconductingTFWPShapeType.DOUBLE_RECTANGULAR:
                        r_wp_max = r_tf_wp_inboard_centre
                    case SuperconductingTFWPShapeType.TRAPEZOIDAL:
                        r_wp_max = r_tf_wp_inboard_outer

                dx_tf_wp_conductor_max = _sc_wp_conductor_thickness(
                    dx_tf_wp_primary_toroidal,
                    dx_tf_wp_insulation,
                    dx_tf_wp_insertion_gap,
                )

            # Resistive magnet case
            case (
                TFConductorModel.WATER_COOLED_COPPER
                | TFConductorModel.HELIUM_COOLED_ALUMINIUM
            ):
                # Radius used to define the dx_tf_wp_conductor_max [m]
                r_wp_max = r_tf_wp_inboard_outer
                # Calculated maximum toroidal WP toroidal thickness [m]
                dx_tf_wp_conductor_max = _resistive_wp_conductor_thickness(
                    r_wp_max, n_tf_coils
                )

            case _:
                raise ProcessValueError("Unsupported TF conductor model.")

        flag = 0
        if i_tf_shape == TFCoilShapeModel.PICTURE_FRAME:
            ripple, r_tf_outboard_midmin = _picture_frame_ripple(
                rmajor,
                rminor,
                r_tf_outboard_mid,
                n_tf_coils,
                ripple_b_tf_plasma_edge_max,
            )
        else:
            x, _, c2, ripple, base = _fitted_ripple_coefficients(
                rmajor,
                rminor,
                r_tf_outboard_mid,
                n_tf_coils,
                dx_tf_wp_conductor_max,
                ripple_b_tf_plasma_edge_max,
            )

            # Avoid potential negative or complex result: kludge base to be
            # small and positive if required
            if base <= 1e-6:
                logger.error("base is <= 1e-6. Kludging to 1e-6.")
                base = 1e-6

            r_tf_outboard_midmin = _fitted_ripple_min_radius(
                rmajor, rminor, base, n_tf_coils, c2
            )

            if np.isinf(r_tf_outboard_midmin):
                logger.error(
                    "r_tf_outboard_midmin is inf. Kludging to a large value instead."
                )
                r_tf_outboard_midmin = (rmajor + rminor) * 3

            flag = _fitted_ripple_flag(x, n_tf_coils, rmajor, rminor, r_tf_outboard_mid)

        return ripple, r_tf_outboard_midmin, flag

    def calculate_radial_build(self, output: bool):
        """Method determining the radial build of the machine.
        It calculates various parameters related to the build of the machine,
        such as thicknesses, radii, and areas.
        Results can be outputted with the `output` flag.

        Parameters
        ----------
        output : bool
            Flag indicating whether to output the results
        """
        bld = self.data.build
        if self.data.fwbs.blktmodel > 0:
            bld.dr_blkt_inboard = _blanket_inboard_thickness(
                bld.blbuith, bld.blbmith, bld.blbpith
            )
            bld.dr_blkt_outboard = _blanket_outboard_thickness(
                bld.blbuoth, bld.blbmoth, bld.blbpoth
            )
            bld.dz_shld_upper = _mean_pair(bld.dr_shld_inboard, bld.dr_shld_outboard)

        #  Top/bottom blanket thickness
        bld.dz_blkt_upper = _mean_pair(bld.dr_blkt_inboard, bld.dr_blkt_outboard)

        i_single_null = DivertorNumberModels(self.data.physics.i_single_null)
        if i_single_null == DivertorNumberModels.SINGLE_NULL:
            #  Check if bld.dz_fw_plasma_gap has been set too small
            bld.dz_fw_plasma_gap = _fw_plasma_gap_floor(
                bld.dr_fw_plasma_gap_inboard,
                bld.dr_fw_plasma_gap_outboard,
                bld.dz_fw_plasma_gap,
            )

        # Issue #514 Radial dimensions of inboard leg
        # Calculate bld.dr_tf_inboard if
        # self.data.tfcoil.dr_tf_wp_with_insulation is an iteration variable (140)
        if 140 in self.data.numerics.ixc[0 : self.data.numerics.n_iteration_variables]:
            bld.dr_tf_inboard = _tf_inboard_leg_thickness(
                self.data.tfcoil.dr_tf_wp_with_insulation,
                self.data.tfcoil.dr_tf_plasma_case,
                self.data.tfcoil.dr_tf_nose_case,
            )

        if bld.i_tf_inside_cs == TFCSRadialConfiguration.TF_INSIDE_CS:
            bld.r_tf_inboard_in = bld.dr_bore
            bld.dr_cs_bore = _cs_bore_radius_tf_inside_cs(
                bld.dr_bore, bld.dr_tf_inboard, bld.dr_cs_tf_gap
            )
        else:
            bld.dr_cs_bore = bld.dr_bore

        # Calculate pre-compression structure thickness
        if (
            CSPrecompressionConfiguration(bld.i_cs_precomp)
            == CSPrecompressionConfiguration.CS_PRECOMPRESSION_STRUCTURE_PRESENT
        ):
            bld.dr_cs_precomp = _cs_precompression_thickness(
                bld.fseppc, bld.fcspc, bld.sigallpc, bld.dr_cs_bore, bld.dr_cs
            )
        else:
            bld.dr_cs_precomp = 0.0e0

        if bld.i_tf_inside_cs != TFCSRadialConfiguration.TF_INSIDE_CS:
            bld.r_tf_inboard_in = _tf_inboard_inner_radius_tf_outside_cs(
                bld.dr_bore, bld.dr_cs, bld.dr_cs_precomp, bld.dr_cs_tf_gap
            )

        bld.r_tf_inboard_mid = _tf_inboard_mid_radius(
            bld.r_tf_inboard_in, bld.dr_tf_inboard
        )

        bld.r_tf_inboard_out = _tf_inboard_outer_radius(
            bld.r_tf_inboard_in, bld.dr_tf_inboard
        )

        # WP radial thickness [m]
        # Calculated only if not used as an iteration variable
        if (
            140
            not in self.data.numerics.ixc[0 : self.data.numerics.n_iteration_variables]
        ):
            self.data.tfcoil.dr_tf_wp_with_insulation = _tf_wp_with_insulation(
                bld.dr_tf_inboard,
                self.data.tfcoil.dr_tf_plasma_case,
                self.data.tfcoil.dr_tf_nose_case,
            )

        # Radius of the centrepost at the top of the machine
        if self.data.physics.itart == 1 and self.data.tfcoil.i_tf_sup != 1:
            # bld.r_cp_top is set using the plasma shape
            if bld.i_r_cp_top == 0:
                bld.r_cp_top = _cp_top_from_plasma_shape(
                    self.data.physics.rmajor,
                    self.data.physics.rminor,
                    self.data.physics.triang,
                    bld.dr_tf_shld_gap,
                    bld.dr_shld_thermal_inboard,
                    bld.dr_shld_inboard,
                    bld.dr_shld_blkt_gap,
                    bld.dr_blkt_inboard,
                    bld.dr_fw_inboard,
                    bld.dr_fw_plasma_gap_inboard,
                    self.data.tfcoil.drtop,
                )

                # Notify user that bld.r_cp_top has been set to
                # 1.01*bld.r_tf_inboard_out (lvl 2 error)
                min_cp_top = _min_cp_top_radius(bld.r_tf_inboard_out)
                if bld.r_cp_top < min_cp_top:
                    logger.error(
                        "TF CP top radius (r_cp_top) replaced by 1.01*r_tf_inboard_out "
                        "-> potential top rbuild issue"
                        f"{bld.r_cp_top=} "
                        f"{bld.r_tf_inboard_out=}"
                    )

                    # bld.r_cp_top correction
                    bld.r_cp_top = min_cp_top

                bld.f_r_cp = _cp_radius_ratio(bld.r_cp_top, bld.r_tf_inboard_out)

            # User defined bld.r_cp_top
            elif bld.i_r_cp_top == 1:
                # Notify user that bld.r_cp_top has been set to
                # 1.01*bld.r_tf_inboard_out (lvl 2 error)
                min_cp_top = _min_cp_top_radius(bld.r_tf_inboard_out)
                if bld.r_cp_top < min_cp_top:
                    logger.error(
                        "TF CP top radius (r_cp_top) replaced by 1.01*r_tf_inboard_out "
                        "-> potential top rbuild issue"
                        f"{bld.r_cp_top=} "
                        f"{bld.r_tf_inboard_out=}"
                    )

                    # bld.r_cp_top correction
                    bld.r_cp_top = min_cp_top

                # Top / mid-plane TF CP radius ratio
                bld.f_r_cp = _cp_radius_ratio(bld.r_cp_top, bld.r_tf_inboard_out)

            # bld.r_cp_top set as a fraction of the outer TF midplane radius
            elif bld.i_r_cp_top == 2:
                bld.r_cp_top = _cp_top_from_fraction(bld.f_r_cp, bld.r_tf_inboard_out)

        else:  # End of self.data.physics.itart == 1 .and. self.data.tfcoil.i_tf_sup /= 1
            bld.r_cp_top = bld.r_tf_inboard_out

        if bld.i_r_cp_top != 0 and (
            bld.r_cp_top
            > _cp_top_from_plasma_shape(
                self.data.physics.rmajor,
                self.data.physics.rminor,
                self.data.physics.triang,
                bld.dr_tf_shld_gap,
                bld.dr_shld_thermal_inboard,
                bld.dr_shld_inboard,
                bld.dr_shld_blkt_gap,
                bld.dr_blkt_inboard,
                bld.dr_fw_inboard,
                bld.dr_fw_plasma_gap_inboard,
                self.data.tfcoil.drtop,
            )
        ):
            logger.error(
                "Top CP radius larger that its value determined with plasma shape "
                f"{bld.r_cp_top=}"
            )
        if bld.i_tf_inside_cs == TFCSRadialConfiguration.TF_INSIDE_CS:
            #  Radial position of vacuum vessel [m]
            bld.r_vv_inboard_out = _vv_inboard_out_radius_tf_inside_cs(
                bld.r_tf_inboard_out,
                bld.dr_cs,
                bld.dr_cs_tf_gap,
                bld.dr_cs_precomp,
                bld.dr_tf_shld_gap,
                bld.dr_shld_thermal_inboard,
                bld.dr_shld_vv_gap_inboard,
                bld.dr_vv_inboard,
            )
        else:
            bld.r_vv_inboard_out = _vv_inboard_out_radius_tf_outside_cs(
                bld.r_tf_inboard_out,
                bld.dr_tf_shld_gap,
                bld.dr_shld_thermal_inboard,
                bld.dr_shld_vv_gap_inboard,
                bld.dr_vv_inboard,
            )
        # Radial position of the inner side of inboard neutronic shield [m]
        bld.r_sh_inboard_in = bld.r_vv_inboard_out

        # Radial position of the plasma facing side of inboard neutronic shield [m]
        bld.r_sh_inboard_out = _sh_inboard_out_radius(
            bld.r_sh_inboard_in, bld.dr_shld_inboard
        )

        #  Radial build to centre of plasma (should be equal to self.data.physics.rmajor)
        bld.rbld = _radial_build_to_plasma_centre(
            bld.r_sh_inboard_out,
            bld.dr_shld_blkt_gap,
            bld.dr_blkt_inboard,
            bld.dr_fw_inboard,
            bld.dr_fw_plasma_gap_inboard,
            self.data.physics.rminor,
        )

        #  Radius to inner edge of inboard shield
        bld.r_shld_inboard_inner = _shld_inboard_inner_radius(
            self.data.physics.rmajor,
            self.data.physics.rminor,
            bld.dr_fw_plasma_gap_inboard,
            bld.dr_fw_inboard,
            bld.dr_blkt_inboard,
            bld.dr_shld_inboard,
        )

        #  Radius to outer edge of outboard shield
        bld.r_shld_outboard_outer = _shld_outboard_outer_radius(
            self.data.physics.rmajor,
            self.data.physics.rminor,
            bld.dr_fw_plasma_gap_outboard,
            bld.dr_fw_outboard,
            bld.dr_blkt_outboard,
            bld.dr_shld_outboard,
        )

        #  Thickness of outboard TF coil legs
        if self.data.tfcoil.i_tf_sup != 1:
            bld.dr_tf_outboard = _dr_tf_outboard_resistive(
                bld.f_dr_tf_outboard_inboard, bld.dr_tf_inboard
            )
        else:
            bld.dr_tf_outboard = bld.dr_tf_inboard

        #  Radius to centre of outboard TF coil legs
        bld.r_tf_outboard_mid = _tf_outboard_mid_radius(
            bld.r_shld_outboard_outer,
            bld.dr_shld_blkt_gap,
            bld.dr_vv_outboard,
            bld.gapomin,
            bld.dr_shld_thermal_outboard,
            bld.dr_tf_shld_gap,
            bld.dr_tf_outboard,
        )

        # TF coil horizontal bore at mid-plane [m]
        bld.dr_tf_inner_bore = _tf_inner_bore_width(
            bld.r_tf_outboard_mid,
            bld.dr_tf_outboard,
            bld.r_tf_inboard_mid,
            bld.dr_tf_inboard,
        )

        (self.data.tfcoil.ripple_b_tf_plasma_edge, r_tf_outboard_midl, bld.ripflag) = (
            self.plasma_outboard_edge_toroidal_ripple(
                ripple_b_tf_plasma_edge_max=self.data.tfcoil.ripple_b_tf_plasma_edge_max,
                r_tf_outboard_mid=bld.r_tf_outboard_mid,
                n_tf_coils=self.data.tfcoil.n_tf_coils,
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
                r_tf_wp_inboard_inner=self.data.superconducting_tfcoil.r_tf_wp_inboard_inner,
                r_tf_wp_inboard_centre=self.data.superconducting_tfcoil.r_tf_wp_inboard_centre,
                r_tf_wp_inboard_outer=self.data.superconducting_tfcoil.r_tf_wp_inboard_outer,
                dx_tf_wp_primary_toroidal=self.data.tfcoil.dx_tf_wp_primary_toroidal,
                i_tf_shape=self.data.tfcoil.i_tf_shape,
                i_tf_sup=self.data.tfcoil.i_tf_sup,
                dx_tf_wp_insulation=self.data.tfcoil.dx_tf_wp_insulation,
                dx_tf_wp_insertion_gap=self.data.tfcoil.dx_tf_wp_insertion_gap,
                i_tf_wp_geom=self.data.tfcoil.i_tf_wp_geom,
            )
        )

        #  If the self.data.tfcoil.ripple is too large then move the outboard TF coil leg
        if r_tf_outboard_midl > bld.r_tf_outboard_mid:
            bld.r_tf_outboard_mid = r_tf_outboard_midl
            bld.dr_shld_vv_gap_outboard = _dr_shld_vv_gap_outboard_moved(
                bld.r_tf_outboard_mid,
                bld.dr_tf_outboard,
                bld.dr_vv_outboard,
                bld.r_shld_outboard_outer,
                bld.dr_shld_thermal_outboard,
                bld.dr_tf_shld_gap,
                bld.dr_shld_blkt_gap,
            )
            bld.dr_tf_inner_bore = _tf_inner_bore_width(
                bld.r_tf_outboard_mid,
                bld.dr_tf_outboard,
                bld.r_tf_inboard_mid,
                bld.dr_tf_inboard,
            )
        else:
            bld.dr_shld_vv_gap_outboard = bld.gapomin

        (
            self.data.tfcoil.ripple_b_tf_plasma_edge,
            _r_tf_outboard_midl,
            self.data.build.ripflag,
        ) = self.plasma_outboard_edge_toroidal_ripple(
            ripple_b_tf_plasma_edge_max=self.data.tfcoil.ripple_b_tf_plasma_edge_max,
            r_tf_outboard_mid=self.data.build.r_tf_outboard_mid,
            n_tf_coils=self.data.tfcoil.n_tf_coils,
            rmajor=self.data.physics.rmajor,
            rminor=self.data.physics.rminor,
            r_tf_wp_inboard_inner=self.data.superconducting_tfcoil.r_tf_wp_inboard_inner,
            r_tf_wp_inboard_centre=self.data.superconducting_tfcoil.r_tf_wp_inboard_centre,
            r_tf_wp_inboard_outer=self.data.superconducting_tfcoil.r_tf_wp_inboard_outer,
            dx_tf_wp_primary_toroidal=self.data.tfcoil.dx_tf_wp_primary_toroidal,
            i_tf_shape=self.data.tfcoil.i_tf_shape,
            i_tf_sup=self.data.tfcoil.i_tf_sup,
            dx_tf_wp_insulation=self.data.tfcoil.dx_tf_wp_insulation,
            dx_tf_wp_insertion_gap=self.data.tfcoil.dx_tf_wp_insertion_gap,
            i_tf_wp_geom=self.data.tfcoil.i_tf_wp_geom,
        )

        if output:
            self.radial_build_output()

    def _ripple_flag_validation(self):
        po.ocmmnt(
            self.outfile, "(Ripple result may not be accurate, as the fit was outside"
        )
        po.ocmmnt(self.outfile, " its range of applicability.)")
        po.oblnkl(self.outfile)
        logger.warning(
            "Ripple result may be inaccurate, as the fit has been extrapolated"
        )

        match self.data.build.ripflag:
            case 1:
                warning_str = (
                    "(TF coil ripple calculation) "
                    "Dimensionless coil width X out of fitted range. %s"
                )
                diagnostic = _ripple_dimensionless_coil_width(
                    self.data.tfcoil.dx_tf_wp_primary_toroidal,
                    self.data.tfcoil.n_tf_coils,
                    self.data.physics.rmajor,
                )
            case 2:
                warning_str = (
                    "(TF coil ripple calculation) "
                    "No. of TF coils not between 16 and 20 inclusive "
                )
                diagnostic = f"{self.data.tfcoil.n_tf_coils=}"
            case _:
                diagnostic = _ripple_radius_ratio(
                    self.data.physics.rmajor,
                    self.data.physics.rminor,
                    self.data.build.r_tf_outboard_mid,
                )
                warning_str = (
                    "(TF coil ripple calculation) (R+a)/rtot=%s out of fitted range.",
                )

        logger.warning(warning_str, diagnostic)

    def radial_build_output(self):
        """Print out device build"""
        bld = self.data.build
        po.oheadr(self.outfile, "Radial Build")

        if self.data.build.ripflag != 0:
            self._ripple_flag_validation()

        po.ovarre(
            self.outfile,
            "TF coil radial placement switch",
            "(i_tf_inside_cs)",
            self.data.build.i_tf_inside_cs,
        )
        po.ocmmnt(
            self.outfile,
            (
                "  -> "
                f"{TFCSRadialConfiguration(self.data.build.i_tf_inside_cs).description}"
            ),
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Inboard build thickness (m)",
            "(dr_inboard_build)",
            self.data.physics.rmajor - self.data.physics.rminor,
            "OP ",
        )

        if (
            self.data.build.i_tf_inside_cs == TFCSRadialConfiguration.TF_INSIDE_CS
            and self.data.tfcoil.i_tf_bucking >= 2
        ):
            po.ocmmnt(
                self.outfile,
                "(Bore hollow space has been filled with a solid metal cyclinder to"
                " act as wedge support)\n",
            )

        # an array that holds the following information
        # description, variable name, thickness, radius
        radial_build_data = [["Device centreline", None, 0.0]]

        bore_descr = "Machine dr_bore"
        if bld.i_tf_inside_cs == TFCSRadialConfiguration.TF_INSIDE_CS:
            bore_descr += (
                "wedge support cylinder"
                if self.data.tfcoil.i_tf_bucking >= 2
                else "hole"
            )

        radial_build_data.append([bore_descr, "dr_bore", bld.dr_bore])

        if bld.i_tf_inside_cs == TFCSRadialConfiguration.TF_INSIDE_CS:
            radial_build_data.extend((
                ["TF coil inboard leg (in dr_bore)", "dr_tf_inboard", bld.dr_tf_inboard],
                [
                    "CS precompresion to TF coil radial gap",
                    "dr_cs_tf_gap",
                    bld.dr_cs_tf_gap,
                ],
            ))

        radial_build_data.extend((
            ["Central solenoid", "dr_cs", bld.dr_cs],
            ["CS precompression", "dr_cs_precomp", bld.dr_cs_precomp],
        ))
        if bld.i_tf_inside_cs == TFCSRadialConfiguration.TF_OUTSIDE_CS:
            radial_build_data.extend((
                [
                    "CS precompresion to TF coil radial gap",
                    "dr_cs_tf_gap",
                    bld.dr_cs_tf_gap,
                ],
                ["TF coil inboard leg", "dr_tf_inboard", bld.dr_tf_inboard],
            ))

        radial_build_data.extend((
            ["TF coil inboard leg insulation gap", "dr_tf_shld_gap", bld.dr_tf_shld_gap],
            [
                "Thermal shield, inboard",
                "dr_shld_thermal_inboard",
                bld.dr_shld_thermal_inboard,
            ],
            [
                "Thermal shield to vessel radial gap",
                "dr_shld_vv_gap_inboard",
                bld.dr_shld_vv_gap_inboard,
            ],
            ["Inboard vacuum vessel", "dr_vv_inboard", bld.dr_vv_inboard],
            ["Inner radiation shield", "dr_shld_inboard", bld.dr_shld_inboard],
            ["Gap", "dr_shld_blkt_gap", bld.dr_shld_blkt_gap],
            ["Inboard blanket", "dr_blkt_inboard", bld.dr_blkt_inboard],
            ["Inboard first wall", "dr_fw_inboard", bld.dr_fw_inboard],
            [
                "Inboard scrape-off",
                "dr_fw_plasma_gap_inboard",
                bld.dr_fw_plasma_gap_inboard,
            ],
            ["Plasma geometric centre", "rminor", self.data.physics.rminor],
            ["Plasma outboard edge", "rminor", self.data.physics.rminor],
            [
                "Outboard scrape-off",
                "dr_fw_plasma_gap_outboard",
                bld.dr_fw_plasma_gap_outboard,
            ],
            ["Outboard first wall", "dr_fw_outboard", bld.dr_fw_outboard],
            ["Outboard blanket", "dr_blkt_outboard", bld.dr_blkt_outboard],
            ["Gap", "dr_shld_blkt_gap", bld.dr_shld_blkt_gap],
            ["Outer radiation shield", "dr_shld_outboard", bld.dr_shld_outboard],
            ["Outboard vacuum vessel", "dr_vv_outboard", bld.dr_vv_outboard],
            ["Vessel to TF gap", "dr_shld_vv_gap_outboard", bld.dr_shld_vv_gap_outboard],
            [
                "Outboard thermal shield",
                "dr_shld_thermal_outboard",
                bld.dr_shld_thermal_outboard,
            ],
            ["Gap", "dr_tf_shld_gap", bld.dr_tf_shld_gap],
            ["TF coil outboard leg", "dr_tf_outboard", bld.dr_tf_outboard],
        ))

        # use manual index to ensure count is contiguous in the event
        # of a `None` variable component
        index = 0
        radius = 0.0e0
        radial_build_table = []
        for description, variable, thickness in radial_build_data:
            if variable is None:
                continue
            index += 1
            radius += thickness

            var = f"({variable})" if variable else ""
            radial_build_table.append((description, thickness, radius, var))

            for d, n, v in [
                (f"{description} radial thickness (m)", f"({variable})", thickness),
                (
                    f"Radial build component {index}",
                    f"(radial_label({index}))",
                    f'"{variable}"',
                ),
                (
                    f"Radial build cumulative radius {index}",
                    f"(radial_cum({index}))",
                    radius,
                ),
            ]:
                po.ovarre(self.mfile, d, n, v)

        po.write(
            self.outfile,
            tabulate(
                radial_build_table,
                [
                    "Description",
                    "Component thickness",
                    "Cumulative thickness",
                    "Variable name",
                ],
                floatfmt=".3e",
            ),
        )
        if (
            CurrentDriveModel(
                self.data.current_drive.i_hcd_primary
                or self.data.current_drive.i_hcd_secondary
            ).method
            == CurrentDriveMethodType.NEUTRAL_BEAM
        ):
            po.ovarre(
                self.mfile,
                "Width of neutral beam duct where it passes between the TF coils (m)",
                "(dx_beam_duct)",
                self.data.current_drive.dx_beam_duct,
            )
