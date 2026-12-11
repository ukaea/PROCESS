"""Library containing routines that can be shared by the blanket modules."""

import logging
from enum import IntEnum, unique

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.coolprop_interface import FluidProperties
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.blanket_variables import BlktModelTypes
from process.data_structure.build_variables import InboardBlanketConfiguration
from process.models.build import FwBlktVVShape
from process.models.engineering.ivc_functions import (
    calculate_pipe_bend_radius,
    dshellarea,
    dshellvol,
    eshellarea,
    eshellvol,
)
from process.models.engineering.pumping import (
    CoolantFrictionLossParameters,
    CoolantType,
    calculate_required_mass_flow_rate,
    coolant_friction_pressure_drop,
    coolant_pumping_power,
    pipe_hydraulic_diameter,
)
from process.models.fw import N_FW_PIPE_90_DEG_BENDS, N_FW_PIPE_180_DEG_BENDS
from process.models.power import PumpingPowerModelTypes

logger = logging.getLogger(__name__)

# Acronyms for this module:
# BB          Breeding Blanket
# FW          First Wall
# BZ          Breeder Zone
# MF/BSS      Manifold/Back Supporting Structure
# LT          Low Temperature
# HT          High Temperature
# MMS         Multi Module Segment
# SMS         Single Module Segment
# IB          Inboard
# OB          Outboard
# HCD         Heating & Current Drive
# FCI         Flow Channel Insert


@unique
class FWBlktCoolantLoopTypes(IntEnum):
    """Enumeration for first wall and blanket coolant loop types.
    `i_fw_blkt_shared_coolant`.
    """

    SHARED_LOOP = 0
    SEPARATE_LOOPS = 1


# ---------------------------------------------------------------------------
# Numerical kernels
#
# Module-level, stateless calculations on resolved numerical operands. Model
# selectors (IntEnum switches, raw integer codes, replacement flags and label
# strings) are resolved by the calling adapters on BlanketLibrary and its
# subclasses. Kernels never read or write model state.
# ---------------------------------------------------------------------------


def _blkt_internal_lower_height(
    z_plasma_xpoint_lower: float,
    dz_xpoint_divertor: float,
    dz_divertor: float,
    dz_blkt_upper: float,
) -> float:
    """Internal lower height of the blanket (m)."""
    return z_plasma_xpoint_lower + dz_xpoint_divertor + dz_divertor - dz_blkt_upper


def _blkt_internal_upper_height_single_null(
    z_plasma_xpoint_upper: float,
    dr_fw_plasma_gap_inboard: float,
    dr_fw_plasma_gap_outboard: float,
    dr_fw_inboard: float,
    dr_fw_outboard: float,
) -> float:
    """Internal upper height of the blanket for a single-null plasma (m)."""
    return z_plasma_xpoint_upper + 0.5 * (
        dr_fw_plasma_gap_inboard
        + dr_fw_plasma_gap_outboard
        + dr_fw_inboard
        + dr_fw_outboard
    )


def _blkt_half_height(z_bottom: float, z_top: float) -> float:
    """Average of the internal top and bottom heights (m)."""
    return 0.5 * (z_top + z_bottom)


def _coverage_adjusted_blanket_surfaces_volumes(
    a_inboard_full_coverage: float,
    a_total_full_coverage: float,
    n_divertors: int,
    vol_inboard_full_coverage: float,
    vol_total_full_coverage: float,
    f_ster_div_volume: float,
    f_a_fw_outboard_hcd: float,
) -> tuple[float, float, float, float]:
    """Outboard surface and volume, and total surface and volume, after coverage.

    Returns
    -------
    :
        (a_blkt_outboard_surface, a_blkt_total_surface,
        vol_blkt_outboard, vol_blkt_total).
    """
    f_ster_div_surface = n_divertors * f_ster_div_volume
    a_blkt_outboard_surface = (
        a_total_full_coverage * (1.0 - f_ster_div_surface - f_a_fw_outboard_hcd)
        - a_inboard_full_coverage
    )
    a_blkt_total_surface = a_inboard_full_coverage + a_blkt_outboard_surface

    vol_blkt_outboard = (
        vol_total_full_coverage * (1.0 - f_ster_div_volume - f_a_fw_outboard_hcd)
        - vol_inboard_full_coverage
    )
    vol_blkt_total = vol_inboard_full_coverage + vol_blkt_outboard

    return (
        a_blkt_outboard_surface,
        a_blkt_total_surface,
        vol_blkt_outboard,
        vol_blkt_total,
    )


def _dshaped_shell_radii(
    inboard_build: tuple[float, float, float],
    first_wall_build: tuple[float, float, float, float],
    rminor: float,
) -> tuple[float, float]:
    """Return the major radius and horizontal width of the D-shaped shell [m].

    ``inboard_build`` contains the shield inner radius, shield thickness and
    blanket thickness, in that order [m]. ``first_wall_build`` contains the
    inboard wall thickness, inboard gap, outboard gap and outboard wall
    thickness [m]. ``rminor`` is the plasma minor radius [m].
    """
    r1, dr_shld_inboard, dr_blkt_inboard = inboard_build
    (
        dr_fw_inboard,
        dr_fw_plasma_gap_inboard,
        dr_fw_plasma_gap_outboard,
        dr_fw_outboard,
    ) = first_wall_build
    # Major radius to the outer edge of the inboard blanket.
    r1 = r1 + dr_shld_inboard + dr_blkt_inboard
    # Horizontal distance between inside edges of the shell.
    r2 = (
        dr_fw_inboard
        + dr_fw_plasma_gap_inboard
        + 2.0 * rminor
        + dr_fw_plasma_gap_outboard
        + dr_fw_outboard
    )
    return r1, r2


def _dshaped_blanket_areas(
    inboard_build: tuple[float, float, float],
    first_wall_build: tuple[float, float, float, float],
    rminor: float,
    dz_blkt_half: float,
) -> tuple[float, float, float]:
    """Return inboard, outboard and total D-shaped blanket areas [m²].

    Input lengths are in metres; see `_dshaped_shell_radii` for the build tuples.
    """
    r1, r2 = _dshaped_shell_radii(inboard_build, first_wall_build, rminor)
    return dshellarea(rmajor=r1, rminor=r2, zminor=dz_blkt_half)


def _dshaped_blanket_volumes(
    inboard_build: tuple[float, float, float],
    first_wall_build: tuple[float, float, float, float],
    rminor: float,
    dz_blkt_half: float,
    dr_blkt_outboard: float,
    dz_blkt_upper: float,
) -> tuple[float, float, float]:
    """Return inboard, outboard and total D-shaped blanket volumes [m³].

    Input lengths are in metres; see `_dshaped_shell_radii` for the build tuples.
    """
    r1, r2 = _dshaped_shell_radii(inboard_build, first_wall_build, rminor)
    return dshellvol(
        rmajor=r1,
        rminor=r2,
        zminor=dz_blkt_half,
        drin=inboard_build[2],
        drout=dr_blkt_outboard,
        dz=dz_blkt_upper,
    )


def _elliptical_shell_radii(
    plasma_geometry: tuple[float, float, float],
    inboard_build: tuple[float, float, float],
    outboard_build: tuple[float, float, float],
) -> tuple[float, float, float]:
    """Return the shell centre radius and inboard/outboard widths [m].

    ``plasma_geometry`` gives the major radius, minor radius and triangularity.
    The build tuples give the shield inner/outer radius, shield thickness and
    blanket thickness on the respective sides [m].
    """
    rmajor, rminor, triang = plasma_geometry
    r_shld_inboard_inner, dr_shld_inboard, dr_blkt_inboard = inboard_build
    r_shld_outboard_outer, dr_shld_outboard, dr_blkt_outboard = outboard_build
    # The centre of the two ellipses coincides in radius with the plasma top.
    r1 = rmajor - rminor * triang
    r2 = r1 - r_shld_inboard_inner
    r2 = r2 - dr_shld_inboard - dr_blkt_inboard
    r3 = r_shld_outboard_outer - r1
    r3 = r3 - dr_shld_outboard - dr_blkt_outboard
    return r1, r2, r3


def _elliptical_blanket_areas(
    plasma_geometry: tuple[float, float, float],
    inboard_build: tuple[float, float, float],
    outboard_build: tuple[float, float, float],
    dz_blkt_half: float,
) -> tuple[float, float, float]:
    """Return full-coverage inboard, outboard and total elliptical areas [m²]."""
    r1, r2, r3 = _elliptical_shell_radii(plasma_geometry, inboard_build, outboard_build)
    return eshellarea(r1, r2, r3, dz_blkt_half)


def _elliptical_blanket_volumes(
    plasma_geometry: tuple[float, float, float],
    inboard_build: tuple[float, float, float],
    outboard_build: tuple[float, float, float],
    dz_blkt_half: float,
    dz_blkt_upper: float,
) -> tuple[float, float, float]:
    """Return full-coverage inboard, outboard and total elliptical volumes [m³]."""
    r1, r2, r3 = _elliptical_shell_radii(plasma_geometry, inboard_build, outboard_build)
    return eshellvol(
        rshell=r1,
        rmini=r2,
        rmino=r3,
        zminor=dz_blkt_half,
        drin=inboard_build[2],
        drout=outboard_build[2],
        dz=dz_blkt_upper,
    )


def _ramanujan_perimeter(a: float, b: float) -> float:
    """Ellipse circumference using the Ramanujan approximation (m)."""
    return np.pi * (3.0 * (a + b) - np.sqrt((3.0 * a + b) * (a + 3.0 * b)))


def _dshaped_inboard_poloidal_segment_length(
    dz_blkt_half: float, n_blkt_inboard_modules_poloidal: int
) -> float:
    """Divide the vertical inboard surface height into poloidal segments [m]."""
    return (2.0 * dz_blkt_half) / n_blkt_inboard_modules_poloidal


def _dshaped_outboard_poloidal_perimeter(
    dr_fw_plasma_gap_inboard: float,
    rminor: float,
    dr_fw_plasma_gap_outboard: float,
    dz_blkt_half: float,
) -> float:
    """Return the ellipse perimeter for the outboard first-wall surface [m]."""
    # Horizontal mid-plane distance between the inboard and outboard surfaces.
    a = dr_fw_plasma_gap_inboard + 2.0 * rminor + dr_fw_plasma_gap_outboard
    return _ramanujan_perimeter(a, dz_blkt_half)


def _elliptical_inboard_poloidal_perimeter(
    rmajor: float,
    rminor: float,
    triang: float,
    dr_fw_plasma_gap_inboard: float,
    dz_blkt_half: float,
) -> float:
    """Return the ellipse perimeter for the inboard first-wall surface [m]."""
    # Radius where the two half-ellipses meet.
    r1 = rmajor - rminor * triang
    a = r1 - (rmajor - rminor - dr_fw_plasma_gap_inboard)
    return _ramanujan_perimeter(a, dz_blkt_half)


def _elliptical_outboard_poloidal_perimeter(
    rmajor: float,
    rminor: float,
    triang: float,
    dr_fw_plasma_gap_outboard: float,
    dz_blkt_half: float,
) -> float:
    """Return the ellipse perimeter for the outboard first-wall surface [m]."""
    # Radius where the two half-ellipses meet.
    r1 = rmajor - rminor * triang
    a = rmajor + rminor + dr_fw_plasma_gap_outboard - r1
    return _ramanujan_perimeter(a, dz_blkt_half)


def _toroidal_segment_length(
    n_modules_toroidal: int, rmajor: float, rminor: float, dr_fw_plasma_gap: float
) -> float:
    """Return the mid-plane toroidal segment length from radial dimensions [m]."""
    return (2.0 * np.pi * (rmajor + rminor + dr_fw_plasma_gap)) / n_modules_toroidal


def _inboard_plasma_angle(
    rminor: float, dz_blkt_half: float, dr_fw_plasma_gap_inboard: float
) -> float:
    """Return the angle subtended by the inboard first wall [degrees]."""
    return np.degrees(
        2.0 * np.arctan(dz_blkt_half / (rminor + dr_fw_plasma_gap_inboard))
    )


def _outboard_plasma_angle(
    rminor: float,
    dr_blkt_outboard: float,
    dz_blkt_half: float,
    dr_fw_plasma_gap_outboard: float,
    dr_fw_outboard: float,
) -> float:
    """Return the angle subtended by the outboard blanket [degrees]."""
    return np.degrees(
        2.0
        * np.arctan(
            dz_blkt_half
            / (rminor + dr_blkt_outboard + dr_fw_plasma_gap_outboard + dr_fw_outboard)
        )
    )


def _poloidal_angle_fraction(angle_degrees: float) -> float:
    """Return the fraction of a full poloidal turn covered by the angle."""
    return angle_degrees / 360.0


def _channel_radius_from_diameter(diameter: float) -> float:
    """Return the channel radius [m] from the hydraulic diameter [m]."""
    return diameter / 2


def _poloidal_segment_length(
    ptor: float, f_divertor_poloidal: float, n_modules_poloidal: int
) -> float:
    """Blanket poloidal segment length after removing the divertor length (m).

    ``f_divertor_poloidal`` is the poloidal fraction removed by divertors, already
    scaled by the number of divertors by the calling adapter.
    """
    return 0.5 * ptor * (1.0 - f_divertor_poloidal) / n_modules_poloidal


def _outboard_plasma_angle_single_null(deg_div_poloidal_plasma: float) -> float:
    """Poloidal angle subtended by the outboard blanket, single-null (degrees)."""
    return 180.0 + deg_div_poloidal_plasma


def _bz_liquid_radial_width_both_sides(
    len_radial_inboard: float,
    len_radial_outboard: float,
    r_f_liq_ib: float,
    r_f_liq_ob: float,
    nopol: float,
) -> float:
    """Minimum radial liquid breeder pipe width over both sides (m)."""
    return (
        min((len_radial_inboard * r_f_liq_ib), (len_radial_outboard * r_f_liq_ob))
        / nopol
    )


def _bz_liquid_toroidal_width_both_sides(
    len_toroidal_inboard: float,
    len_toroidal_outboard: float,
    w_f_liq_ib: float,
    w_f_liq_ob: float,
    nopipes: float,
) -> float:
    """Minimum toroidal liquid breeder pipe width over both sides (m)."""
    return (
        min((len_toroidal_inboard * w_f_liq_ib), (len_toroidal_outboard * w_f_liq_ob))
        / nopipes
    )


def _bz_liquid_radial_width_outboard(
    len_radial_outboard: float, r_f_liq_ob: float, nopol: float
) -> float:
    """Radial liquid breeder pipe width, outboard only (m)."""
    return (len_radial_outboard * r_f_liq_ob) / nopol


def _bz_liquid_toroidal_width_outboard(
    len_toroidal_outboard: float, w_f_liq_ob: float, nopipes: float
) -> float:
    """Toroidal liquid breeder pipe width, outboard only (m)."""
    return (len_toroidal_outboard * w_f_liq_ob) / nopipes


def _bz_pipes_too_small_both_sides(
    len_poloidal_inboard: float, len_poloidal_outboard: float, b_bz_liq: float
) -> bool:
    """True if either poloidal segment is shorter than three pipe widths."""
    return (len_poloidal_inboard < (b_bz_liq * 3)) or (
        len_poloidal_outboard < (b_bz_liq * 3)
    )


def _bz_pipes_too_small_outboard(len_poloidal_outboard: float, b_bz_liq: float) -> bool:
    """True if the outboard poloidal segment is shorter than three pipe widths."""
    return len_poloidal_outboard < (b_bz_liq * 3)


def _channel_total_length(
    n_radial_sections: float,
    len_radial: float,
    n_poloidal_sections: float,
    len_poloidal: float,
) -> float:
    """Total primary coolant flow length through a module (m)."""
    return n_radial_sections * len_radial + n_poloidal_sections * len_poloidal


def _midpoint_temperature(temp_a: float, temp_b: float) -> float:
    """Mid value of an inlet/outlet temperature pair (K)."""
    return (temp_a + temp_b) * 0.5


def _coolant_density_out_of_range(density: float) -> bool:
    """True if a coolant density is non-physical."""
    return density > 1e9 or density <= 0 or np.isnan(density)


def _pbli_properties(mid_temp_liq: float) -> tuple[float, float, float, float, float]:
    """PbLi density, specific heat, thermal conductivity, viscosity and
    electrical conductivity at the mid temperature (K).
    """
    density = 1.052e4 * (1 - mid_temp_liq * 1.13e-4)

    specific_heat = 1.95e2 - mid_temp_liq * 9.116e-3

    thermal_conductivity = 1.95 + (mid_temp_liq - 273.15) * 1.96e-2

    dynamic_viscosity = (
        6.11e-3
        - (2.257e-5 * (mid_temp_liq - 273.15))
        + (3.766e-8 * (mid_temp_liq - 273.15) ** 2)
        - (2.289e-11 * (mid_temp_liq - 273.15) ** 3)
    )

    electrical_conductivity = 1.0 / (
        1.03e-6 - (6.75e-11 * mid_temp_liq) + (4.18e-13 * mid_temp_liq**2)
    )

    return (
        density,
        specific_heat,
        thermal_conductivity,
        dynamic_viscosity,
        electrical_conductivity,
    )


def _pbli_outside_temperature_range(mid_temp_liq: float) -> bool:
    """True if the mid temperature is outside the PbLi property validity ranges."""
    t_ranges = np.zeros((5, 2))

    t_ranges[:4, 0] = 508.0
    t_ranges[:4, 1] = 880.0

    t_ranges[4, 0] = 600.0
    t_ranges[4, 1] = 800.0

    return bool(
        (t_ranges[:, 0] > mid_temp_liq).any() or (t_ranges[:, 1] < mid_temp_liq).any()
    )


def _li_properties(mid_temp_liq: float) -> tuple[float, float, float, float]:
    """Li density, specific heat, viscosity and electrical conductivity at the
    mid temperature (K).
    """
    density = (
        504.43
        - (0.2729 * mid_temp_liq)
        - (8.0035e-5 * mid_temp_liq**2)
        + (3.799e-8 * mid_temp_liq**3)
    )
    specific_heat = (
        31.227
        + (0.205e6 * mid_temp_liq ** (-2))
        - (5.265e-3 * mid_temp_liq)
        + (2.628e6 * mid_temp_liq ** (-2))
    )
    dynamic_viscosity = np.exp(
        -4.16e0 - (0.64 * np.log(mid_temp_liq)) + (262.1 / mid_temp_liq)
    )
    electrical_conductivity = (
        (0.9249e9 * mid_temp_liq) + 2.3167e6 - (0.7131e3 * mid_temp_liq)
    )
    return density, specific_heat, dynamic_viscosity, electrical_conductivity


def _blanket_field_ib_present(
    b_plasma_toroidal_on_axis: float,
    rmajor: float,
    aspect: float,
    dr_blkt_inboard: float,
) -> float:
    """Toroidal field at the inboard blanket with an inboard blanket present (T)."""
    return (
        b_plasma_toroidal_on_axis
        * rmajor
        / (rmajor - (rmajor / aspect) - (dr_blkt_inboard / 2))
    )


def _blanket_field_ib_absent(
    b_plasma_toroidal_on_axis: float, rmajor: float, aspect: float
) -> float:
    """Toroidal field at the inboard edge with no inboard blanket (T)."""
    return b_plasma_toroidal_on_axis * rmajor / (rmajor - (rmajor / aspect))


def _blanket_field_ob(
    b_plasma_toroidal_on_axis: float,
    rmajor: float,
    aspect: float,
    dr_blkt_outboard: float,
) -> float:
    """Toroidal field at the outboard blanket (T)."""
    return (
        b_plasma_toroidal_on_axis
        * rmajor
        / (rmajor + (rmajor / aspect) + (dr_blkt_outboard / 2))
    )


def _hartmann_numbers(
    b_mag_blkt: np.ndarray, a_bz_liq: float, conduct_liq: float, vsc_liq: float
) -> np.ndarray:
    """Hartmann numbers for the inboard and outboard blanket breeder flows."""
    con_vsc_rat = conduct_liq / vsc_liq
    return np.asarray(b_mag_blkt) * a_bz_liq / 2.0 * np.sqrt(con_vsc_rat)


def _circular_channel_velocity(
    mass_flow_rate: float, flow_density: float, radius_channel: float
) -> float:
    """Velocity in a circular channel (m/s)."""
    return mass_flow_rate / (flow_density * np.pi * radius_channel * radius_channel)


def _rectangular_channel_velocity(
    mass_flow_rate: float, flow_density: float, a_channel: float, b_channel: float
) -> float:
    """Velocity in a rectangular channel (m/s)."""
    return mass_flow_rate / (flow_density * a_channel * b_channel)


def _mhd_pressure_drop_thin_conducting_walls(
    vel: float,
    conduct_liq: float,
    b_mag: float,
    l_channel: float,
    half_wth_a: float,
    half_wth_b: float,
    wall_conductance_thickness: float,
) -> float:
    """MHD pressure drop per long poloidal section, thin conducting walls
    [Miy1986] (Pa).

    ``wall_conductance_thickness`` is the product of the channel wall conductance
    and the secondary wall thickness.
    """
    r_i = half_wth_b / (conduct_liq * half_wth_a)
    r_w = half_wth_b / wall_conductance_thickness
    big_c = r_i / r_w
    kp = big_c / (1 + half_wth_a / (3 * half_wth_b) + big_c)
    return kp * conduct_liq * vel * (b_mag**2) * l_channel


def _mhd_pressure_drop_insulating_fci(
    vel: float,
    vsc: float,
    conduct_liq: float,
    b_mag: float,
    l_channel: float,
    half_wth_a: float,
) -> float:
    """MHD pressure drop per long poloidal section, perfectly insulating FCIs
    [Mal1995] (Pa).
    """
    return vel * b_mag * l_channel * np.sqrt(conduct_liq * vsc / half_wth_a)


def _channel_count(
    f_a_blkt_cooling_channels: float,
    vol_blkt: float,
    radius_fw_channel: float,
    len_channel_total: float,
) -> float:
    """Number of coolant pipes from the cooling area fraction and channel size.

    Assumes up/down flow, two 90 degree bends per length.
    """
    return (f_a_blkt_cooling_channels * vol_blkt) / (
        np.pi * radius_fw_channel * radius_fw_channel * len_channel_total
    )


def _pipe_count(
    nopipes: float, n_modules_toroidal: float, n_modules_poloidal: float
) -> float:
    """Total number of liquid breeder pipes in all modules."""
    return nopipes * n_modules_toroidal * n_modules_poloidal


def _channel_mass_flow(mflow_total: float, n_channels: float) -> float:
    """Mass flow rate per coolant pipe (kg/s)."""
    return mflow_total / n_channels


def _breeder_mass_flow_per_pipe(mflow_liq: float, npblk: float) -> float:
    """Liquid breeder mass flow rate per pipe (kg/s)."""
    return mflow_liq / npblk


def _breeder_recirculation_flow(n_liq_recirc: float, wht_liq: float) -> float:
    """Breeder mass flow rate for tritium extraction (kg/s).

    ``n_liq_recirc`` is the number of recirculations per day.
    """
    return (n_liq_recirc * wht_liq) / (24 * 3600)


def _partitioned_heat_mw(p_total_mw: float, part: float, total: float) -> float:
    """Nuclear heat (MW) assigned to a part of a total by a geometric fraction."""
    return p_total_mw * part / total


def _structure_or_breeder_heat_mw(
    p_total_mw: float, heat_fraction: float, vol_part: float, vol_total: float
) -> float:
    """Nuclear heat (MW) in the blanket structure or liquid breeder (dual-coolant)."""
    return (p_total_mw * heat_fraction) * (vol_part / vol_total)


def _fw_heat_fraction(p_fw_mw: float, psurf_fw: float, p_bz_mw: float) -> float:
    """Fraction of heat removed by the first wall in a shared coolant loop."""
    return (p_fw_mw + psurf_fw) / (p_fw_mw + psurf_fw + p_bz_mw)


def _mixed_coolant_temperature(fraction: float, t_hot: float, t_cold: float) -> float:
    """Coolant temperature after mixing a fraction of hot and cold coolant (K)."""
    return (fraction * t_hot) + (1 - fraction) * t_cold


class BlanketLibrary(Model):
    """Module containing blanket library routines"""

    def __init__(self, fw):
        self.outfile = constants.NOUT

        self.fw = fw

    def output(self):
        """BlanketLibrary model doesn't have any output"""

    def run(self):
        """BlanketLibrary model doesn't need to be run"""

    def component_volumes(self):
        """Calculate the blanket, shield, vacuum vessel and cryostat volumes

        Calculate the blanket, shield, vacuum vessel and cryostat volumes
        """
        # Calculate half-height
        # Blanket
        self.data.blanket.dz_blkt_half = self.calculate_blkt_half_height(
            z_plasma_xpoint_lower=self.data.build.z_plasma_xpoint_lower,
            dz_xpoint_divertor=self.data.build.dz_xpoint_divertor,
            dz_divertor=self.data.divertor.dz_divertor,
            z_plasma_xpoint_upper=self.data.build.z_plasma_xpoint_upper,
            dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
            dr_fw_plasma_gap_outboard=self.data.build.dr_fw_plasma_gap_outboard,
            dr_fw_inboard=self.data.build.dr_fw_inboard,
            dr_fw_outboard=self.data.build.dr_fw_outboard,
            dz_blkt_upper=self.data.build.dz_blkt_upper,
            n_divertors=self.data.divertor.n_divertors,
        )

        # D-shaped blanket and shield
        if (
            self.data.physics.itart == 1
            or self.data.fwbs.i_fw_blkt_vv_shape == FwBlktVVShape.D_SHAPED
        ):
            (
                self.data.build.a_blkt_inboard_surface_full_coverage,
                self.data.build.a_blkt_outboard_surface_full_coverage,
                self.data.build.a_blkt_total_surface_full_coverage,
            ) = self.calculate_dshaped_blkt_areas(
                r_shld_inboard_inner=self.data.build.r_shld_inboard_inner,
                dr_shld_inboard=self.data.build.dr_shld_inboard,
                dr_blkt_inboard=self.data.build.dr_blkt_inboard,
                dr_fw_inboard=self.data.build.dr_fw_inboard,
                dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
                rminor=self.data.physics.rminor,
                dr_fw_plasma_gap_outboard=self.data.build.dr_fw_plasma_gap_outboard,
                dr_fw_outboard=self.data.build.dr_fw_outboard,
                dz_blkt_half=self.data.blanket.dz_blkt_half,
            )

            (
                self.data.fwbs.vol_blkt_inboard_full_coverage,
                self.data.fwbs.vol_blkt_outboard_full_coverage,
                self.data.fwbs.vol_blkt_total_full_coverage,
            ) = self.calculate_dshaped_blkt_volumes(
                r_shld_inboard_inner=self.data.build.r_shld_inboard_inner,
                dr_shld_inboard=self.data.build.dr_shld_inboard,
                dr_blkt_inboard=self.data.build.dr_blkt_inboard,
                dr_fw_inboard=self.data.build.dr_fw_inboard,
                dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
                rminor=self.data.physics.rminor,
                dr_fw_plasma_gap_outboard=self.data.build.dr_fw_plasma_gap_outboard,
                dr_fw_outboard=self.data.build.dr_fw_outboard,
                dz_blkt_half=self.data.blanket.dz_blkt_half,
                dr_blkt_outboard=self.data.build.dr_blkt_outboard,
                dz_blkt_upper=self.data.build.dz_blkt_upper,
            )

        # Elliptical blanket and shield
        else:
            (
                self.data.build.a_blkt_inboard_surface_full_coverage,
                self.data.build.a_blkt_outboard_surface_full_coverage,
                self.data.build.a_blkt_total_surface_full_coverage,
            ) = self.calculate_elliptical_blkt_areas(
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
                triang=self.data.physics.triang,
                r_shld_inboard_inner=self.data.build.r_shld_inboard_inner,
                dr_shld_inboard=self.data.build.dr_shld_inboard,
                dr_blkt_inboard=self.data.build.dr_blkt_inboard,
                r_shld_outboard_outer=self.data.build.r_shld_outboard_outer,
                dr_shld_outboard=self.data.build.dr_shld_outboard,
                dr_blkt_outboard=self.data.build.dr_blkt_outboard,
                dz_blkt_half=self.data.blanket.dz_blkt_half,
            )

            (
                self.data.fwbs.vol_blkt_inboard_full_coverage,
                self.data.fwbs.vol_blkt_outboard_full_coverage,
                self.data.fwbs.vol_blkt_total_full_coverage,
            ) = self.calculate_elliptical_blkt_volumes(
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
                triang=self.data.physics.triang,
                r_shld_inboard_inner=self.data.build.r_shld_inboard_inner,
                dr_shld_inboard=self.data.build.dr_shld_inboard,
                dr_blkt_inboard=self.data.build.dr_blkt_inboard,
                r_shld_outboard_outer=self.data.build.r_shld_outboard_outer,
                dr_shld_outboard=self.data.build.dr_shld_outboard,
                dr_blkt_outboard=self.data.build.dr_blkt_outboard,
                dz_blkt_half=self.data.blanket.dz_blkt_half,
                dz_blkt_upper=self.data.build.dz_blkt_upper,
            )

        # Apply coverage factors to volumes and surface areas
        self.apply_coverage_factors()

    @staticmethod
    def calculate_blkt_half_height(
        z_plasma_xpoint_lower: float,
        dz_xpoint_divertor: float,
        dz_divertor: float,
        z_plasma_xpoint_upper: float,
        dr_fw_plasma_gap_inboard: float,
        dr_fw_plasma_gap_outboard: float,
        dr_fw_inboard: float,
        dr_fw_outboard: float,
        dz_blkt_upper: float,
        n_divertors: int,
    ) -> float:
        """Calculate the blanket half-height based on plasma and component geometry.

        Parameters
        ----------
        z_plasma_xpoint_lower :
            Lower vertical position of the plasma x-point [m].
        dz_xpoint_divertor :
            Vertical distance from x-point to divertor [m].
        dz_divertor :
            Vertical thickness of the divertor [m].
        z_plasma_xpoint_upper :
            Upper vertical position of the plasma x-point [m].
        dr_fw_plasma_gap_inboard :
            Radial gap between first wall and plasma on inboard side [m].
        dr_fw_plasma_gap_outboard :
            Radial gap between first wall and plasma on outboard side [m].
        dr_fw_inboard :
            Radial thickness of the first wall on inboard side [m].
        dr_fw_outboard :
            Radial thickness of the first wall on outboard side [m].
        dz_blkt_upper :
            Vertical thickness of the upper blanket [m].
        n_divertors :
            Number of divertors (1 for single null, 2 for double null).

        Returns
        -------
        float
            Calculated blanket half-height [m].
        """
        # Calculate component internal lower half-height (m)
        # Blanket
        z_bottom = _blkt_internal_lower_height(
            z_plasma_xpoint_lower=z_plasma_xpoint_lower,
            dz_xpoint_divertor=dz_xpoint_divertor,
            dz_divertor=dz_divertor,
            dz_blkt_upper=dz_blkt_upper,
        )

        # Calculate component internal upper half-height (m)
        # If a double null machine then symmetric
        # (n_divertors topology switch resolved here, not in the kernels)
        if n_divertors == 2:
            z_top = z_bottom
        else:
            z_top = _blkt_internal_upper_height_single_null(
                z_plasma_xpoint_upper=z_plasma_xpoint_upper,
                dr_fw_plasma_gap_inboard=dr_fw_plasma_gap_inboard,
                dr_fw_plasma_gap_outboard=dr_fw_plasma_gap_outboard,
                dr_fw_inboard=dr_fw_inboard,
                dr_fw_outboard=dr_fw_outboard,
            )

        # Average of top and bottom (m)
        return _blkt_half_height(z_bottom, z_top)

    @staticmethod
    def calculate_dshaped_blkt_areas(
        r_shld_inboard_inner: float,
        dr_shld_inboard: float,
        dr_blkt_inboard: float,
        dr_fw_inboard: float,
        dr_fw_plasma_gap_inboard: float,
        rminor: float,
        dr_fw_plasma_gap_outboard: float,
        dr_fw_outboard: float,
        dz_blkt_half: float,
    ) -> tuple[float, float, float]:
        """Calculate D-shaped blanket surface areas.

        Parameters
        ----------
        r_shld_inboard_inner :
            Inner radius of inboard shield [m].
        dr_shld_inboard :
            Thickness of inboard shield [m].
        dr_blkt_inboard :
            Thickness of inboard blanket [m].
        dr_fw_inboard :
            Thickness of inboard first wall [m].
        dr_fw_plasma_gap_inboard :
            Radial gap between inboard first wall and plasma [m].
        rminor :
            Minor radius of the plasma [m].
        dr_fw_plasma_gap_outboard :
            Radial gap between outboard first wall and plasma [m].
        dr_fw_outboard :
            Thickness of outboard first wall [m].
        dz_blkt_half :
            Half-height of the blanket [m].

        Returns
        -------
        :
            Tuple containing inboard blanket surface area [m²],
            outboard blanket surface area [m²],
            and total blanket surface area [m²].
        """
        return _dshaped_blanket_areas(
            (r_shld_inboard_inner, dr_shld_inboard, dr_blkt_inboard),
            (
                dr_fw_inboard,
                dr_fw_plasma_gap_inboard,
                dr_fw_plasma_gap_outboard,
                dr_fw_outboard,
            ),
            rminor,
            dz_blkt_half,
        )

    @staticmethod
    def calculate_dshaped_blkt_volumes(
        r_shld_inboard_inner: float,
        dr_shld_inboard: float,
        dr_blkt_inboard: float,
        dr_fw_inboard: float,
        dr_fw_plasma_gap_inboard: float,
        rminor: float,
        dr_fw_plasma_gap_outboard: float,
        dr_fw_outboard: float,
        dz_blkt_half: float,
        dr_blkt_outboard: float,
        dz_blkt_upper: float,
    ) -> tuple[float, float, float]:
        """Calculate D-shaped blanket volumes.

        Parameters
        ----------
        r_shld_inboard_inner :
            Inner radius of inboard shield [m].
        dr_shld_inboard :
            Thickness of inboard shield [m].
        dr_blkt_inboard :
            Thickness of inboard blanket [m].
        dr_fw_inboard :
            Thickness of inboard first wall [m].
        dr_fw_plasma_gap_inboard :
            Radial gap between inboard first wall and plasma [m].
        rminor :
            Minor radius of the plasma [m].
        dr_fw_plasma_gap_outboard :
            Radial gap between outboard first wall and plasma [m].
        dr_fw_outboard :
            Thickness of outboard first wall [m].
        dz_blkt_half :
            Half-height of the blanket [m].
        dr_blkt_outboard :
            Thickness of outboard blanket [m].
        dz_blkt_upper :
            Upper vertical thickness of the blanket [m].

        Returns
        -------
        tuple[float, float, float]
            Tuple containing inboard blanket volume [m³], outboard blanket volume [m³],
            and total blanket volume [m³].
        """
        return _dshaped_blanket_volumes(
            (r_shld_inboard_inner, dr_shld_inboard, dr_blkt_inboard),
            (
                dr_fw_inboard,
                dr_fw_plasma_gap_inboard,
                dr_fw_plasma_gap_outboard,
                dr_fw_outboard,
            ),
            rminor,
            dz_blkt_half,
            dr_blkt_outboard,
            dz_blkt_upper,
        )

    @staticmethod
    def calculate_elliptical_blkt_areas(
        rmajor: float,
        rminor: float,
        triang: float,
        r_shld_inboard_inner: float,
        dr_shld_inboard: float,
        dr_blkt_inboard: float,
        r_shld_outboard_outer: float,
        dr_shld_outboard: float,
        dr_blkt_outboard: float,
        dz_blkt_half: float,
    ) -> tuple[float, float, float]:
        """Calculate elliptical blanket surface areas.

        Parameters
        ----------
        rmajor :
            Major radius of the plasma [m].
        rminor :
            Minor radius of the plasma [m].
        triang :
            Triangularity of the plasma.
        r_shld_inboard_inner :
            Inner radius of inboard shield [m].
        dr_shld_inboard :
            Thickness of inboard shield [m].
        dr_blkt_inboard :
            Thickness of inboard blanket [m].
        r_shld_outboard_outer :
            Outer radius of outboard shield [m].
        dr_shld_outboard :
            Thickness of outboard shield [m].
        dr_blkt_outboard :
            Thickness of outboard blanket [m].
        dz_blkt_half :
            Half-height of the blanket [m].

        Returns
        -------
        :
            Tuple containing inboard blanket surface area [m²],
            outboard blanket surface area [m²],
            and total blanket surface area [m²].
        """
        return _elliptical_blanket_areas(
            (rmajor, rminor, triang),
            (r_shld_inboard_inner, dr_shld_inboard, dr_blkt_inboard),
            (r_shld_outboard_outer, dr_shld_outboard, dr_blkt_outboard),
            dz_blkt_half,
        )

    @staticmethod
    def calculate_elliptical_blkt_volumes(
        rmajor: float,
        rminor: float,
        triang: float,
        r_shld_inboard_inner: float,
        dr_shld_inboard: float,
        dr_blkt_inboard: float,
        r_shld_outboard_outer: float,
        dr_shld_outboard: float,
        dr_blkt_outboard: float,
        dz_blkt_half: float,
        dz_blkt_upper: float,
    ) -> tuple[float, float, float]:
        """Calculate elliptical blanket volumes.

        Parameters
        ----------
        rmajor :
            Major radius of the plasma [m].
        rminor :
            Minor radius of the plasma [m].
        triang :
            Triangularity of the plasma.
        r_shld_inboard_inner :
            Inner radius of inboard shield [m].
        dr_shld_inboard :
            Thickness of inboard shield [m].
        dr_blkt_inboard :
            Thickness of inboard blanket [m].
        r_shld_outboard_outer :
            Outer radius of outboard shield [m].
        dr_shld_outboard :
            Thickness of outboard shield [m].
        dr_blkt_outboard :
            Thickness of outboard blanket [m].
        dz_blkt_half :
            Half-height of the blanket [m].
        dz_blkt_upper :
            Upper vertical thickness of the blanket [m].

        Returns
        -------
        tuple[float, float, float]
            Tuple containing inboard blanket volume [m³], outboard blanket volume [m³],
            and total blanket volume [m³].
        """
        return _elliptical_blanket_volumes(
            (rmajor, rminor, triang),
            (r_shld_inboard_inner, dr_shld_inboard, dr_blkt_inboard),
            (r_shld_outboard_outer, dr_shld_outboard, dr_blkt_outboard),
            dz_blkt_half,
            dz_blkt_upper,
        )

    def apply_coverage_factors(self):
        """Apply coverage factors to volumes

        Apply coverage factors to volumes
        """
        # The surface loss is proportional to the number of divertor openings.

        (
            self.data.build.a_blkt_outboard_surface,
            self.data.build.a_blkt_total_surface,
            self.data.fwbs.vol_blkt_outboard,
            vol_blkt_total,
        ) = _coverage_adjusted_blanket_surfaces_volumes(
            a_inboard_full_coverage=self.data.build.a_blkt_inboard_surface_full_coverage,
            a_total_full_coverage=self.data.build.a_blkt_total_surface_full_coverage,
            n_divertors=self.data.divertor.n_divertors,
            vol_inboard_full_coverage=self.data.fwbs.vol_blkt_inboard_full_coverage,
            vol_total_full_coverage=self.data.fwbs.vol_blkt_total_full_coverage,
            f_ster_div_volume=self.data.fwbs.f_ster_div_single,
            f_a_fw_outboard_hcd=self.data.fwbs.f_a_fw_outboard_hcd,
        )

        self.data.fwbs.vol_blkt_inboard = self.data.fwbs.vol_blkt_inboard_full_coverage

        self.data.build.a_blkt_inboard_surface = (
            self.data.build.a_blkt_inboard_surface_full_coverage
        )

        self.data.fwbs.vol_blkt_total = vol_blkt_total

    def output_blkt_volumes_and_areas(self):
        """Outputs blanket volumes and areas to the output file"""
        po.oheadr(self.outfile, "Blanket Volumes and Surface Areas")

        po.ovarre(
            self.outfile,
            "Inboard Blanket Volume with gaps and holes (m3)",
            "(vol_blkt_inboard)",
            self.data.fwbs.vol_blkt_inboard,
        )
        po.ovarre(
            self.outfile,
            "Outboard Blanket Volume with gaps and holes (m3)",
            "(vol_blkt_outboard)",
            self.data.fwbs.vol_blkt_outboard,
        )
        po.ovarre(
            self.outfile,
            "Total Blanket Volume with gaps and holes (m3)",
            "(vol_blkt_total)",
            self.data.fwbs.vol_blkt_total,
        )

        po.ovarre(
            self.outfile,
            "Inboard Blanket Volume if toridally continuous (m3)",
            "(vol_blkt_inboard_full_coverage)",
            self.data.fwbs.vol_blkt_inboard_full_coverage,
        )
        po.ovarre(
            self.outfile,
            "Outboard Blanket Volume if toridally continuous (m3)",
            "(vol_blkt_outboard_full_coverage)",
            self.data.fwbs.vol_blkt_outboard_full_coverage,
        )
        po.ovarre(
            self.outfile,
            "Total Blanket Volume if toridally continuous (m3)",
            "(vol_blkt_total_full_coverage)",
            self.data.fwbs.vol_blkt_total_full_coverage,
        )

        po.ovarre(
            self.outfile,
            "Inboard Blanket Surface Area with gaps and holes (m2)",
            "(a_blkt_inboard_surface)",
            self.data.build.a_blkt_inboard_surface,
        )
        po.ovarre(
            self.outfile,
            "Outboard Blanket Surface Area with gaps and holes (m2)",
            "(a_blkt_outboard_surface)",
            self.data.build.a_blkt_outboard_surface,
        )
        po.ovarre(
            self.outfile,
            "Total Blanket Surface Area with gaps and holes (m2)",
            "(a_blkt_total_surface)",
            self.data.build.a_blkt_total_surface,
        )

        po.ovarre(
            self.outfile,
            "Inboard blanket surface area if toridally continuous (m2)",
            "(a_blkt_inboard_surface_full_coverage)",
            self.data.build.a_blkt_inboard_surface_full_coverage,
        )
        po.ovarre(
            self.outfile,
            "Outboard blanket surface area if toridally continuous (m2)",
            "(a_blkt_outboard_surface_full_coverage)",
            self.data.build.a_blkt_outboard_surface_full_coverage,
        )
        po.ovarre(
            self.outfile,
            "Total blanket surface area if toridally continuous (m2)",
            "(a_blkt_total_surface_full_coverage)",
            self.data.build.a_blkt_total_surface_full_coverage,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Outboard blanket poloidal angle subtended by plasma (degrees)",
            "(deg_blkt_outboard_poloidal_plasma)",
            self.data.blanket.deg_blkt_outboard_poloidal_plasma,
        )
        po.ovarre(
            self.outfile,
            "Angle fraction of outboard blanket poloidal angle subtended by plasma",
            "(f_deg_blkt_outboard_poloidal_plasma)",
            self.data.blanket.f_deg_blkt_outboard_poloidal_plasma,
        )
        po.ovarre(
            self.outfile,
            "Inboard blanket poloidal angle subtended by plasma (degrees)",
            "(deg_blkt_inboard_poloidal_plasma)",
            self.data.blanket.deg_blkt_inboard_poloidal_plasma,
        )
        po.ovarre(
            self.outfile,
            "Angle fraction of inboard blanket poloidal angle subtended by plasma",
            "(f_deg_blkt_inboard_poloidal_plasma)",
            self.data.blanket.f_deg_blkt_inboard_poloidal_plasma,
        )

    def primary_coolant_properties(self, output: bool):
        """Calculates the fluid properties of the Primary Coolant in the FW and BZ.
        Uses middle value of input and output temperatures of coolant.
        Curently have H20 and He options.

        References: see pumppower function description

        Parameters
        ----------
        output :

        Raises
        ------
        ProcessValueError
            If there is an error in primary_coolant_properties.
            See

        """
        # Make sure that, if the inputs for the FW and blanket inputs are different,
        # the i_fw_blkt_shared_coolant variable is
        # appropriately set for separate coolants
        if CoolantType(self.data.fwbs.i_fw_coolant_type) != CoolantType(
            self.data.fwbs.i_blkt_coolant_type
        ):
            self.data.fwbs.i_fw_blkt_shared_coolant = (
                FWBlktCoolantLoopTypes.SEPARATE_LOOPS
            )

        # If FW and BB have same coolant...
        i_fw_blkt_shared_coolant = FWBlktCoolantLoopTypes(
            self.data.fwbs.i_fw_blkt_shared_coolant
        )
        if i_fw_blkt_shared_coolant == FWBlktCoolantLoopTypes.SHARED_LOOP:
            # Use FW inlet temp and BB outlet temp
            mid_temp = _midpoint_temperature(
                self.data.fwbs.temp_fw_coolant_in, self.data.fwbs.temp_blkt_coolant_out
            )
            # FW/BB
            fw_bb_fluid_properties = FluidProperties.of(
                CoolantType(self.data.fwbs.i_fw_coolant_type).full_name,
                temperature=mid_temp,
                pressure=self.data.fwbs.pres_fw_coolant,
            )
            self.data.fwbs.den_fw_coolant = fw_bb_fluid_properties.density
            self.data.fwbs.heatcap_pres_fw_coolant_average = (
                fw_bb_fluid_properties.specific_heat_const_p
            )
            self.data.fwbs.heatcap_vol_fw_coolant_average = (
                fw_bb_fluid_properties.specific_heat_const_v
            )
            self.data.fwbs.visc_fw_coolant = fw_bb_fluid_properties.viscosity

            self.data.fwbs.den_blkt_coolant = self.data.fwbs.den_fw_coolant
            self.data.fwbs.visc_blkt_coolant = self.data.fwbs.visc_fw_coolant
            self.data.fwbs.heatcap_pres_blkt_coolant_average = (
                self.data.fwbs.heatcap_pres_fw_coolant_average
            )
            self.data.fwbs.heatcap_vol_blkt_coolant_average = (
                self.data.fwbs.heatcap_vol_fw_coolant_average
            )

        # If FW and BB have different coolants...
        else:
            # FW
            mid_temp_fw = _midpoint_temperature(
                self.data.fwbs.temp_fw_coolant_in, self.data.fwbs.temp_fw_coolant_out
            )
            fw_fluid_properties = FluidProperties.of(
                CoolantType(self.data.fwbs.i_fw_coolant_type).full_name,
                temperature=mid_temp_fw,
                pressure=self.data.fwbs.pres_fw_coolant,
            )
            self.data.fwbs.den_fw_coolant = fw_fluid_properties.density
            self.data.fwbs.heatcap_pres_fw_coolant_average = (
                fw_fluid_properties.specific_heat_const_p
            )
            self.data.fwbs.heatcap_vol_fw_coolant_average = (
                fw_fluid_properties.specific_heat_const_v
            )
            self.data.fwbs.visc_fw_coolant = fw_fluid_properties.viscosity

            # BB
            mid_temp_bl = _midpoint_temperature(
                self.data.fwbs.temp_blkt_coolant_in, self.data.fwbs.temp_blkt_coolant_out
            )
            bb_fluid_properties = FluidProperties.of(
                CoolantType(self.data.fwbs.i_blkt_coolant_type).full_name,
                temperature=mid_temp_bl,
                pressure=self.data.fwbs.pres_blkt_coolant,
            )
            self.data.fwbs.den_blkt_coolant = bb_fluid_properties.density
            self.data.fwbs.heatcap_pres_blkt_coolant_average = (
                bb_fluid_properties.specific_heat_const_p
            )
            self.data.fwbs.heatcap_vol_blkt_coolant_average = (
                bb_fluid_properties.specific_heat_const_v
            )
            self.data.fwbs.visc_blkt_coolant = bb_fluid_properties.viscosity

        if _coolant_density_out_of_range(self.data.fwbs.den_fw_coolant):
            raise ProcessValueError(
                "Error in primary_coolant_properties. "
                f"{self.data.fwbs.den_fw_coolant = }"
            )
        if _coolant_density_out_of_range(self.data.fwbs.den_blkt_coolant):
            raise ProcessValueError(
                "Error in primary_coolant_properties. "
                f"{self.data.fwbs.den_blkt_coolant = }"
            )

        if output:
            po.oheadr(
                self.outfile, "First wall and blanket : (Primary) Coolant Properties"
            )
            po.ocmmnt(
                self.outfile,
                "Calculated using mid temp(s) of system "
                "(or systems if use different coolant types).",
            )

            # FW (or FW/BB)
            if (
                self.data.fwbs.i_fw_blkt_shared_coolant
                == FWBlktCoolantLoopTypes.SEPARATE_LOOPS
            ):
                po.osubhd(self.outfile, "First Wall :")

            po.ovarre(
                self.outfile,
                "Coolant type",
                "(i_fw_coolant_type)",
                f"'{CoolantType(self.data.fwbs.i_fw_coolant_type).full_name}'",
            )
            po.ovarre(
                self.outfile,
                "Density (kg m-3)",
                "(den_fw_coolant)",
                self.data.fwbs.den_fw_coolant,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Viscosity (Pa s)",
                "(visc_fw_coolant)",
                self.data.fwbs.visc_fw_coolant,
                "OP ",
            )

            po.ovarre(
                self.outfile,
                "Inlet Temperature (Celcius)",
                "(temp_fw_coolant_in)",
                self.data.fwbs.temp_fw_coolant_in,
                "OP ",
            )

            if (
                self.data.fwbs.i_fw_blkt_shared_coolant
                == FWBlktCoolantLoopTypes.SHARED_LOOP
            ):
                po.ovarre(
                    self.outfile,
                    "Outlet Temperature (Celcius)",
                    "(temp_blkt_coolant_out)",
                    self.data.fwbs.temp_blkt_coolant_out,
                    "OP ",
                )

            else:
                po.ovarre(
                    self.outfile,
                    "Outlet Temperature (Celcius)",
                    "(temp_fw_coolant_out)",
                    self.data.fwbs.temp_fw_coolant_out,
                    "OP ",
                )

            # BB
            if (
                self.data.fwbs.i_fw_blkt_shared_coolant
                == FWBlktCoolantLoopTypes.SEPARATE_LOOPS
            ):
                po.osubhd(self.outfile, "Breeding Blanket :")

                if self.data.fwbs.i_blkt_coolant_type == CoolantType.HELIUM:
                    po.ocmmnt(
                        self.outfile, "Coolant type (i_blkt_coolant_type=1), Helium"
                    )
                if self.data.fwbs.i_blkt_coolant_type == CoolantType.WATER:
                    po.ocmmnt(
                        self.outfile, "Coolant type (i_blkt_coolant_type=2), Water"
                    )
                po.ovarre(
                    self.outfile,
                    "Density (kg m-3)",
                    "(den_blkt_coolant)",
                    self.data.fwbs.den_blkt_coolant,
                    "OP ",
                )
                po.ovarre(
                    self.outfile,
                    "Viscosity (Pa s)",
                    "(visc_blkt_coolant)",
                    self.data.fwbs.visc_blkt_coolant,
                    "OP ",
                )

                po.ovarre(
                    self.outfile,
                    "Inlet Temperature (Celcius)",
                    "(temp_blkt_coolant_in)",
                    self.data.fwbs.temp_blkt_coolant_in,
                    "OP ",
                )
                po.ovarre(
                    self.outfile,
                    "Outlet Temperature (Celcius)",
                    "(temp_blkt_coolant_out)",
                    self.data.fwbs.temp_blkt_coolant_out,
                    "OP ",
                )

    def set_blanket_module_geometry(self):
        """Sets the geometry parameters for blanket modules,
        including coolant channel dimensions,
        module segmentation, and flow lengths,
        based on the current configuration and input variables.

        The method performs the following steps:
        - Determines inboard and outboard coolant channel radial lengths
            based on blanket type.
        - Segments the blanket modules poloidally and toroidally according to input
            segmentation settings.
        - Calculates the toroidal segment lengths for inboard and outboard
            blanket modules.
        - Computes the poloidal height of blanket modules.
        - For dual coolant blankets, calculates the minimum available space
            for liquid breeder pipes in radial, toroidal, and poloidal directions,
            and checks for geometric constraints.
        - Calculates total flow lengths for primary coolant channels,
            used in pressure drop calculations.

        Raises
        ------
        Error
            If the poloidal segment length is less than three times
            the minimum liquid breeder pipe width.
        """
        i_blanket_type = BlktModelTypes(self.data.fwbs.i_blanket_type)
        if i_blanket_type == BlktModelTypes.DCLL:
            # Unless DCLL then we will use BZ
            self.data.blanket.len_blkt_inboard_coolant_channel_radial = (
                self.data.build.blbuith
            )
            self.data.blanket.len_blkt_outboard_coolant_channel_radial = (
                self.data.build.blbuoth
            )
        else:
            self.data.blanket.len_blkt_inboard_coolant_channel_radial = (
                0.8e0 * self.data.build.dr_blkt_inboard
            )
            self.data.blanket.len_blkt_outboard_coolant_channel_radial = (
                0.8e0 * self.data.build.dr_blkt_outboard
            )

        # Using the total perimeter of the machine, segment the outboard
        # blanket into nblktmodp*nblktmodt modules, all assumed to be the same size

        # If SMS blanket then do not have separate poloidal modules....
        # Should not need this as n_blkt_inboard_modules_poloidal is input
        # but make sure here.
        if self.data.fwbs.i_blkt_module_segmentation == 1:
            self.data.fwbs.n_blkt_inboard_modules_poloidal = 1
            self.data.fwbs.n_blkt_outboard_modules_poloidal = 1

        if (
            self.data.physics.itart == 1
            or self.data.fwbs.i_fw_blkt_vv_shape == FwBlktVVShape.D_SHAPED
        ):
            self.data.blanket.len_blkt_inboard_segment_poloidal = self.calculate_dshaped_inboard_blkt_segment_poloidal(  # noqa: E501
                dz_blkt_half=self.data.blanket.dz_blkt_half,
                n_blkt_inboard_modules_poloidal=self.data.fwbs.n_blkt_inboard_modules_poloidal,
            )

            self.data.blanket.len_blkt_outboard_segment_poloidal = self.calculate_dshaped_outboard_blkt_segment_poloidal(  # noqa: E501
                n_blkt_outboard_modules_poloidal=self.data.fwbs.n_blkt_outboard_modules_poloidal,
                dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
                rminor=self.data.physics.rminor,
                dr_fw_plasma_gap_outboard=self.data.build.dr_fw_plasma_gap_outboard,
                dz_blkt_half=self.data.blanket.dz_blkt_half,
                n_divertors=self.data.divertor.n_divertors,
                f_ster_div_single=self.data.fwbs.f_ster_div_single,
            )
        else:
            self.data.blanket.len_blkt_inboard_segment_poloidal = self.calculate_elliptical_inboard_blkt_segment_poloidal(  # noqa: E501
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
                triang=self.data.physics.triang,
                dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
                dz_blkt_half=self.data.blanket.dz_blkt_half,
                n_blkt_inboard_modules_poloidal=self.data.fwbs.n_blkt_inboard_modules_poloidal,
                n_divertors=self.data.divertor.n_divertors,
                f_ster_div_single=self.data.fwbs.f_ster_div_single,
            )

            self.data.blanket.len_blkt_outboard_segment_poloidal = self.calculate_elliptical_outboard_blkt_segment_poloidal(  # noqa: E501
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
                triang=self.data.physics.triang,
                dz_blkt_half=self.data.blanket.dz_blkt_half,
                dr_fw_plasma_gap_outboard=self.data.build.dr_fw_plasma_gap_outboard,
                n_blkt_outboard_modules_poloidal=self.data.fwbs.n_blkt_outboard_modules_poloidal,
                n_divertors=self.data.divertor.n_divertors,
                f_ster_div_single=self.data.fwbs.f_ster_div_single,
            )

        # If liquid breeder or dual coolant blanket then calculate
        if self.data.fwbs.i_blkt_dual_coolant > 0:
            # Use smallest space available to pipes for pipe sizes
            # in pumping calculations (worst case)
            if (
                self.data.build.i_blkt_inboard
                == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
            ):
                # Radial direction
                self.data.fwbs.b_bz_liq = _bz_liquid_radial_width_both_sides(
                    len_radial_inboard=self.data.blanket.len_blkt_inboard_coolant_channel_radial,
                    len_radial_outboard=self.data.blanket.len_blkt_outboard_coolant_channel_radial,
                    r_f_liq_ib=self.data.fwbs.r_f_liq_ib,
                    r_f_liq_ob=self.data.fwbs.r_f_liq_ob,
                    nopol=self.data.fwbs.nopol,
                )
                # Toroidal direction
                self.data.fwbs.a_bz_liq = _bz_liquid_toroidal_width_both_sides(
                    len_toroidal_inboard=self.data.blanket.len_blkt_inboard_segment_toroidal,
                    len_toroidal_outboard=self.data.blanket.len_blkt_outboard_segment_toroidal,
                    w_f_liq_ib=self.data.fwbs.w_f_liq_ib,
                    w_f_liq_ob=self.data.fwbs.w_f_liq_ob,
                    nopipes=self.data.fwbs.nopipes,
                )
                # Poloidal
                if _bz_pipes_too_small_both_sides(
                    len_poloidal_inboard=self.data.blanket.len_blkt_inboard_segment_poloidal,
                    len_poloidal_outboard=self.data.blanket.len_blkt_outboard_segment_poloidal,
                    b_bz_liq=self.data.fwbs.b_bz_liq,
                ):
                    logger.error(
                        "Your blanket modules are too small for the Liquid Metal pipes"
                    )

            # Unless there is no IB blanket...
            else:
                # Radial direction
                self.data.fwbs.b_bz_liq = _bz_liquid_radial_width_outboard(
                    len_radial_outboard=self.data.blanket.len_blkt_outboard_coolant_channel_radial,
                    r_f_liq_ob=self.data.fwbs.r_f_liq_ob,
                    nopol=self.data.fwbs.nopol,
                )
                # Toroidal direction
                self.data.fwbs.a_bz_liq = _bz_liquid_toroidal_width_outboard(
                    len_toroidal_outboard=self.data.blanket.len_blkt_outboard_segment_toroidal,
                    w_f_liq_ob=self.data.fwbs.w_f_liq_ob,
                    nopipes=self.data.fwbs.nopipes,
                )
                # Poloidal
                if _bz_pipes_too_small_outboard(
                    len_poloidal_outboard=self.data.blanket.len_blkt_outboard_segment_poloidal,
                    b_bz_liq=self.data.fwbs.b_bz_liq,
                ):
                    logger.error(
                        "Your blanket modules are too small for the Liquid Metal pipes"
                    )

        # Calculate total flow lengths, used for pressure drop calculation
        # Blanket primary coolant flow
        self.data.blanket.len_blkt_inboard_channel_total = _channel_total_length(
            n_radial_sections=self.data.fwbs.n_blkt_inboard_module_coolant_sections_radial,
            len_radial=self.data.blanket.len_blkt_inboard_coolant_channel_radial,
            n_poloidal_sections=self.data.fwbs.n_blkt_inboard_module_coolant_sections_poloidal,
            len_poloidal=self.data.blanket.len_blkt_inboard_segment_poloidal,
        )
        self.data.blanket.len_blkt_outboard_channel_total = _channel_total_length(
            n_radial_sections=self.data.fwbs.n_blkt_outboard_module_coolant_sections_radial,
            len_radial=self.data.blanket.len_blkt_outboard_coolant_channel_radial,
            n_poloidal_sections=self.data.fwbs.n_blkt_outboard_module_coolant_sections_poloidal,
            len_poloidal=self.data.blanket.len_blkt_outboard_segment_poloidal,
        )

    def thermo_hydraulic_model_pressure_drop_calculations(self, output: bool):
        """Function that calculates the pressure drops for the thermo-hydraulic model
        when i_p_coolant_pumping = 2.

        Within are calculations necessary for the deltap_tot function but not required
        for other calculations within the thermo-hydraulic model as then they are just
        included there.

        Returns the pressure drops as a list with the number of entries dependent upon
        the switches i_blkt_dual_coolant and i_blkt_inboard.

        Parameters
        ----------
        output :

        """
        npoltoti = 0
        npoltoto = 0
        npblkti_liq = 0
        npblkto_liq = 0

        # Blanket secondary coolant/breeder flow
        pollengi = self.data.blanket.len_blkt_inboard_segment_poloidal
        pollengo = self.data.blanket.len_blkt_outboard_segment_poloidal
        self.data.fwbs.nopol = 2
        self.data.fwbs.nopipes = 4
        bzfllengi_liq = (
            self.data.fwbs.bzfllengi_n_rad_liq
            * self.data.blanket.len_blkt_inboard_coolant_channel_radial
            + self.data.fwbs.bzfllengi_n_pol_liq
            * self.data.blanket.len_blkt_inboard_segment_poloidal
        )
        bzfllengo_liq = (
            self.data.fwbs.bzfllengo_n_rad_liq
            * self.data.blanket.len_blkt_outboard_coolant_channel_radial
            + self.data.fwbs.bzfllengo_n_pol_liq
            * self.data.blanket.len_blkt_outboard_segment_poloidal
        )

        # ======================================================================

        # Coolant channel bends

        # N.B. This is for BZ only, does not include MF/BSS.
        if self.data.fwbs.i_blkt_dual_coolant in {1, 2}:
            N_BLKT_PIPE_90_DEG_BENDS = 4
            N_BLKT_PIPE_180_DEG_BENDS = 1
            no90bz_liq = 2
            no180bz_liq = 1
        else:
            N_BLKT_PIPE_90_DEG_BENDS = 4
            N_BLKT_PIPE_180_DEG_BENDS = 1

        # ======================================================================

        # FW Pipe Flow and Velocity

        # Mass flow rate per FW coolant pipe (kg/s):
        self.data.blanket.mflow_fw_inboard_coolant_channel = _channel_mass_flow(
            mflow_total=self.data.blanket.mflow_fw_inboard_coolant_total,
            n_channels=self.data.blanket.n_fw_inboard_channels,
        )
        self.data.blanket.mflow_fw_outboard_coolant_channel = _channel_mass_flow(
            mflow_total=self.data.blanket.mflow_fw_outboard_coolant_total,
            n_channels=self.data.blanket.n_fw_outboard_channels,
        )

        # Coolant velocity in FW (m/s)
        vel_fw_inboard_coolant = self.flow_velocity(
            i_channel_shape=1,
            mass_flow_rate=self.data.blanket.mflow_fw_inboard_coolant_channel,
            flow_density=self.data.fwbs.den_fw_coolant,
        )
        vel_fw_outboard_coolant = self.flow_velocity(
            i_channel_shape=1,
            mass_flow_rate=self.data.blanket.mflow_fw_outboard_coolant_channel,
            flow_density=self.data.fwbs.den_fw_coolant,
        )

        # If the blanket is dual-coolant...
        if self.data.fwbs.i_blkt_dual_coolant == 2:
            # Calc total num of pipes (in all inboard modules) from
            # coolant frac and channel dimensions
            # Assumes up/down flow, two 90 deg bends per length
            self.data.blanket.n_blkt_outboard_channels = _channel_count(
                f_a_blkt_cooling_channels=self.data.fwbs.f_a_blkt_cooling_channels,
                vol_blkt=self.data.fwbs.vol_blkt_outboard,
                radius_fw_channel=self.data.fwbs.radius_fw_channel,
                len_channel_total=self.data.blanket.len_blkt_outboard_channel_total,
            )
            npblkto_liq = _pipe_count(
                nopipes=self.data.fwbs.nopipes,
                n_modules_toroidal=self.data.fwbs.n_blkt_outboard_modules_toroidal,
                n_modules_poloidal=self.data.fwbs.n_blkt_outboard_modules_poloidal,
            )

            # Mass flow rate per coolant pipe
            self.data.blanket.mflow_blkt_outboard_coolant_channel = _channel_mass_flow(
                mflow_total=self.data.blanket.mflow_blkt_outboard_coolant,
                n_channels=self.data.blanket.n_blkt_outboard_channels,
            )
            mfblktpo_liq = _breeder_mass_flow_per_pipe(
                mflow_liq=self.data.blanket.mfblkto_liq, npblk=npblkto_liq
            )
            # Coolant velocites in blanket (m/s)
            # Assume BZ structure has same channel width as FW
            self.data.blanket.vel_blkt_outboard_coolant = self.flow_velocity(
                i_channel_shape=1,
                mass_flow_rate=self.data.blanket.mflow_blkt_outboard_coolant_channel,
                flow_density=self.data.fwbs.den_blkt_coolant,
            )
            velblkto_liq = self.flow_velocity(
                i_channel_shape=2,
                mass_flow_rate=mfblktpo_liq,
                flow_density=self.data.fwbs.den_liq,
            )

            if (
                self.data.build.i_blkt_inboard
                == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
            ):
                # Calc total num of pipes (in all inboard modules) from
                # coolant frac and channel dimensions
                # Assumes up/down flow, two 90 deg bends per length
                self.data.blanket.n_blkt_inboard_channels = _channel_count(
                    f_a_blkt_cooling_channels=self.data.fwbs.f_a_blkt_cooling_channels,
                    vol_blkt=self.data.fwbs.vol_blkt_inboard,
                    radius_fw_channel=self.data.fwbs.radius_fw_channel,
                    len_channel_total=self.data.blanket.len_blkt_inboard_channel_total,
                )
                # Have DEMO DCLL set here for now
                npblkti_liq = _pipe_count(
                    nopipes=self.data.fwbs.nopipes,
                    n_modules_toroidal=self.data.fwbs.n_blkt_inboard_modules_toroidal,
                    n_modules_poloidal=self.data.fwbs.n_blkt_inboard_modules_poloidal,
                )

                # Mass flow rate per coolant pipe
                self.data.blanket.mflow_blkt_inboard_coolant_channel = (
                    _channel_mass_flow(
                        mflow_total=self.data.blanket.mflow_blkt_inboard_coolant,
                        n_channels=self.data.blanket.n_blkt_inboard_channels,
                    )
                )
                self.data.blanket.mfblktpi_liq = _breeder_mass_flow_per_pipe(
                    mflow_liq=self.data.blanket.mfblkti_liq, npblk=npblkti_liq
                )

                # Coolant velocites in blanket (m/s)
                # Assume BZ structure has same channel width as FW
                self.data.blanket.vel_blkt_inboard_coolant = self.flow_velocity(
                    i_channel_shape=1,
                    mass_flow_rate=self.data.blanket.mflow_blkt_inboard_coolant_channel,
                    flow_density=self.data.fwbs.den_blkt_coolant,
                )
                velblkti_liq = self.flow_velocity(
                    i_channel_shape=2,
                    mass_flow_rate=self.data.blanket.mfblktpi_liq,
                    flow_density=self.data.fwbs.den_liq,
                )

        # If the blanket is single-coolant with liquid metal breeder...
        elif self.data.fwbs.i_blkt_dual_coolant == 1:
            # Calc total num of pipes (in all inboard modules) from
            # coolant frac and channel dimensions
            # Assumes up/down flow, two 90 deg bends per length
            self.data.blanket.n_blkt_outboard_channels = _channel_count(
                f_a_blkt_cooling_channels=self.data.fwbs.f_a_blkt_cooling_channels,
                vol_blkt=self.data.fwbs.vol_blkt_outboard,
                radius_fw_channel=self.data.fwbs.radius_fw_channel,
                len_channel_total=self.data.blanket.len_blkt_outboard_channel_total,
            )
            npblkto_liq = _pipe_count(
                nopipes=self.data.fwbs.nopipes,
                n_modules_toroidal=self.data.fwbs.n_blkt_outboard_modules_toroidal,
                n_modules_poloidal=self.data.fwbs.n_blkt_outboard_modules_poloidal,
            )

            # Mass flow rate per coolant pipe
            self.data.blanket.mflow_blkt_outboard_coolant_channel = _channel_mass_flow(
                mflow_total=self.data.blanket.mflow_blkt_outboard_coolant,
                n_channels=self.data.blanket.n_blkt_outboard_channels,
            )

            # Coolant velocity in blanket (m/s)
            # Assume BZ structure has same channel width as FW
            self.data.blanket.vel_blkt_outboard_coolant = self.flow_velocity(
                i_channel_shape=1,
                mass_flow_rate=self.data.blanket.mflow_blkt_outboard_coolant_channel,
                flow_density=self.data.fwbs.den_blkt_coolant,
            )

            # Get mass flow rate etc. for inboard blanket breeder flow
            # for tritium extraction
            # Use the number of desired recirculations ([Aub2013]=10)
            # and mass from dcll_masses
            # N.B. wht_liq is BZ mass, does not include manifold.
            self.data.blanket.mfblkto_liq = _breeder_recirculation_flow(
                n_liq_recirc=self.data.fwbs.n_liq_recirc,
                wht_liq=self.data.fwbs.wht_liq_ob,
            )
            self.data.blanket.mfblktpo_liq = _breeder_mass_flow_per_pipe(
                mflow_liq=self.data.blanket.mfblkto_liq, npblk=npblkto_liq
            )
            velblkto_liq = self.flow_velocity(
                i_channel_shape=2,
                mass_flow_rate=self.data.blanket.mfblktpo_liq,
                flow_density=self.data.fwbs.den_liq,
            )

            if (
                self.data.build.i_blkt_inboard
                == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
            ):
                # Calc total num of pipes (in all inboard modules) from
                # coolant frac and channel dimensions
                # Assumes up/down flow, two 90 deg bends per length
                self.data.blanket.n_blkt_inboard_channels = _channel_count(
                    f_a_blkt_cooling_channels=self.data.fwbs.f_a_blkt_cooling_channels,
                    vol_blkt=self.data.fwbs.vol_blkt_inboard,
                    radius_fw_channel=self.data.fwbs.radius_fw_channel,
                    len_channel_total=self.data.blanket.len_blkt_inboard_channel_total,
                )
                # Have DEMO DCLL set here for now
                npblkti_liq = _pipe_count(
                    nopipes=self.data.fwbs.nopipes,
                    n_modules_toroidal=self.data.fwbs.n_blkt_inboard_modules_toroidal,
                    n_modules_poloidal=self.data.fwbs.n_blkt_inboard_modules_poloidal,
                )

                # Mass flow rate per coolant pipe
                self.data.blanket.mflow_blkt_inboard_coolant_channel = (
                    _channel_mass_flow(
                        mflow_total=self.data.blanket.mflow_blkt_inboard_coolant,
                        n_channels=self.data.blanket.n_blkt_inboard_channels,
                    )
                )

                # Coolant velocity in blanket (m/s)
                # Assume BZ structure has same channel width as FW
                self.data.blanket.vel_blkt_inboard_coolant = self.flow_velocity(
                    i_channel_shape=1,
                    mass_flow_rate=self.data.blanket.mflow_blkt_inboard_coolant_channel,
                    flow_density=self.data.fwbs.den_blkt_coolant,
                )

                # Get mass flow rate etc. for inboard blanket breeder flow for
                # tritium extraction
                # Use the number of desired recirculations ([Aub2013]=10) and
                # mass from dcll_masses
                # N.B. wht_liq is BZ mass, does not include manifold.
                self.data.blanket.mfblkti_liq = _breeder_recirculation_flow(
                    n_liq_recirc=self.data.fwbs.n_liq_recirc,
                    wht_liq=self.data.fwbs.wht_liq_ib,
                )
                self.data.blanket.mfblktpi_liq = _breeder_mass_flow_per_pipe(
                    mflow_liq=self.data.blanket.mfblkti_liq, npblk=npblkti_liq
                )
                velblkti_liq = self.flow_velocity(
                    i_channel_shape=2,
                    mass_flow_rate=self.data.blanket.mfblktpi_liq,
                    flow_density=self.data.fwbs.den_liq,
                )

        # If the blanket is single-coolant with solid breeder...
        else:
            # Calculate total number of pipes (in all outboard modules) from
            # coolant fraction and
            # channel dimensions (assumes up/down flow, two 90 deg bends per length)
            self.data.blanket.n_blkt_outboard_channels = _channel_count(
                f_a_blkt_cooling_channels=self.data.fwbs.f_a_blkt_cooling_channels,
                vol_blkt=self.data.fwbs.vol_blkt_outboard,
                radius_fw_channel=self.data.fwbs.radius_fw_channel,
                len_channel_total=self.data.blanket.len_blkt_outboard_channel_total,
            )

            # Mass flow rate per coolant pipe
            self.data.blanket.mflow_blkt_outboard_coolant_channel = _channel_mass_flow(
                mflow_total=self.data.blanket.mflow_blkt_outboard_coolant,
                n_channels=self.data.blanket.n_blkt_outboard_channels,
            )

            # Coolant velocity in blanket (m/s)
            # Assume BZ structure has same channel width as FW
            self.data.blanket.vel_blkt_outboard_coolant = self.flow_velocity(
                i_channel_shape=1,
                mass_flow_rate=self.data.blanket.mflow_blkt_outboard_coolant_channel,
                flow_density=self.data.fwbs.den_blkt_coolant,
            )

            if (
                self.data.build.i_blkt_inboard
                == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
            ):
                # Calc total num of pipes (in all inboard modules) from
                # coolant frac and channel dimensions
                # Assumes up/down flow, two 90 deg bends per length
                self.data.blanket.n_blkt_inboard_channels = _channel_count(
                    f_a_blkt_cooling_channels=self.data.fwbs.f_a_blkt_cooling_channels,
                    vol_blkt=self.data.fwbs.vol_blkt_inboard,
                    radius_fw_channel=self.data.fwbs.radius_fw_channel,
                    len_channel_total=self.data.blanket.len_blkt_inboard_channel_total,
                )

                # Mass flow rate per coolant pipe
                self.data.blanket.mflow_blkt_inboard_coolant_channel = (
                    _channel_mass_flow(
                        mflow_total=self.data.blanket.mflow_blkt_inboard_coolant,
                        n_channels=self.data.blanket.n_blkt_inboard_channels,
                    )
                )

                # Coolant velocity in blanket (m/s)
                # Assume BZ structure has same channel width as FW
                self.data.blanket.vel_blkt_inboard_coolant = self.flow_velocity(
                    i_channel_shape=1,
                    mass_flow_rate=self.data.blanket.mflow_blkt_inboard_coolant_channel,
                    flow_density=self.data.fwbs.den_blkt_coolant,
                )

        # FW Presure Drops ###############

        (
            self.data.fwbs.radius_blkt_channel_90_bend,
            self.data.fwbs.radius_blkt_channel_180_bend,
        ) = calculate_pipe_bend_radius(
            i_ps=1,
            radius_fw_channel=self.data.fwbs.radius_fw_channel,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )

        dpres_fw_inboard_coolant, _ = self.total_pressure_drop(
            output,
            icoolpump=1,
            vel_coolant=vel_fw_inboard_coolant,
            len_pipe=self.data.fwbs.len_fw_channel,
            n_pipe_90_deg_bends=N_FW_PIPE_90_DEG_BENDS,
            n_pipe_180_deg_bends=N_FW_PIPE_180_DEG_BENDS,
            den_coolant=self.data.fwbs.den_fw_coolant,
            visc_coolant_dynamic=self.data.fwbs.visc_fw_coolant,
            coolant_electrical_conductivity=0.0e0,
            pol_channel_length=pollengi,
            nopolchan=npoltoti,
            label="Inboard first wall",
        )

        dpres_fw_outboard_coolant, _ = self.total_pressure_drop(
            output,
            icoolpump=1,
            vel_coolant=vel_fw_outboard_coolant,
            len_pipe=self.data.fwbs.len_fw_channel,
            n_pipe_90_deg_bends=N_FW_PIPE_90_DEG_BENDS,
            n_pipe_180_deg_bends=N_FW_PIPE_180_DEG_BENDS,
            den_coolant=self.data.fwbs.den_fw_coolant,
            visc_coolant_dynamic=self.data.fwbs.visc_fw_coolant,
            coolant_electrical_conductivity=0.0e0,
            pol_channel_length=pollengo,
            nopolchan=npoltoto,
            label="Outboard first wall",
        )

        # BB Presure Drops ###############
        (
            self.data.fwbs.radius_blkt_channel_90_bend,
            self.data.fwbs.radius_blkt_channel_180_bend,
        ) = calculate_pipe_bend_radius(
            i_ps=1,
            radius_fw_channel=self.data.fwbs.radius_fw_channel,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )

        # Long polodal flows
        if (
            self.data.build.i_blkt_inboard
            == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
        ):
            npoltoti = self.data.fwbs.nopol * npblkti_liq
        npoltoto = self.data.fwbs.nopol * npblkto_liq

        dpres_blkt_outboard_coolant, blkt_outboard_friction_params = (
            self.total_pressure_drop(
                output,
                icoolpump=1,
                vel_coolant=self.data.blanket.vel_blkt_outboard_coolant,
                len_pipe=self.data.blanket.len_blkt_outboard_channel_total,
                n_pipe_90_deg_bends=N_BLKT_PIPE_90_DEG_BENDS,
                n_pipe_180_deg_bends=N_BLKT_PIPE_180_DEG_BENDS,
                den_coolant=self.data.fwbs.den_blkt_coolant,
                visc_coolant_dynamic=self.data.fwbs.visc_blkt_coolant,
                coolant_electrical_conductivity=0.0e0,
                pol_channel_length=pollengo,
                nopolchan=npoltoto,
                label="Outboard blanket",
            )
        )

        self.data.blanket.dpres_blkt_outboard_coolant_channel_straight_total = (
            blkt_outboard_friction_params.dpres_straight
        )
        self.data.blanket.dpres_blkt_outboard_coolant_channel_90_bend = (
            blkt_outboard_friction_params.dpres_90
        )
        self.data.blanket.dpres_blkt_outboard_coolant_channel_90_bends_total = (
            blkt_outboard_friction_params.dpres_90_total
        )
        self.data.blanket.dpres_blkt_outboard_coolant_channel_180_bend = (
            blkt_outboard_friction_params.dpres_180
        )
        self.data.blanket.dpres_blkt_outboard_coolant_channel_180_bends_total = (
            blkt_outboard_friction_params.dpres_180_total
        )
        self.data.blanket.dpres_blkt_outboard_bends_total = (
            blkt_outboard_friction_params.dpres_bends_total
        )

        self.data.blanket.reynolds_blkt_outboard_coolant = (
            blkt_outboard_friction_params.reynolds_number
        )
        self.data.blanket.darcy_frict_blkt_outboard_coolant = (
            blkt_outboard_friction_params.darcy_friction_factor
        )
        self.data.blanket.f_straight_blkt_outboard_coolant = (
            blkt_outboard_friction_params.f_straight
        )
        self.data.blanket.len_blkt_outboard_coolant_channel_straight_total = (
            blkt_outboard_friction_params.len_straight
        )
        self.data.blanket.f_elbow_blkt_outboard_90_bend = (
            blkt_outboard_friction_params.f_elbow_90
        )
        self.data.blanket.f_elbow_blkt_outboard_180_bend = (
            blkt_outboard_friction_params.f_elbow_180
        )

        if (
            self.data.build.i_blkt_inboard
            == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
        ):
            dpres_blkt_inboard_coolant, blkt_inboard_friction_params = (
                self.total_pressure_drop(
                    output,
                    icoolpump=1,
                    vel_coolant=self.data.blanket.vel_blkt_inboard_coolant,
                    len_pipe=self.data.blanket.len_blkt_inboard_channel_total,
                    n_pipe_90_deg_bends=N_BLKT_PIPE_90_DEG_BENDS,
                    n_pipe_180_deg_bends=N_BLKT_PIPE_180_DEG_BENDS,
                    den_coolant=self.data.fwbs.den_blkt_coolant,
                    visc_coolant_dynamic=self.data.fwbs.visc_blkt_coolant,
                    coolant_electrical_conductivity=0.0e0,
                    pol_channel_length=pollengi,
                    nopolchan=npoltoti,
                    label="Inboard blanket",
                )
            )

            self.data.blanket.dpres_blkt_inboard_coolant_channel_straight_total = (
                blkt_inboard_friction_params.dpres_straight
            )
            self.data.blanket.dpres_blkt_inboard_coolant_channel_90_bend = (
                blkt_inboard_friction_params.dpres_90
            )
            self.data.blanket.dpres_blkt_inboard_coolant_channel_90_bends_total = (
                blkt_inboard_friction_params.dpres_90_total
            )
            self.data.blanket.dpres_blkt_inboard_coolant_channel_180_bend = (
                blkt_inboard_friction_params.dpres_180
            )
            self.data.blanket.dpres_blkt_inboard_coolant_channel_180_bends_total = (
                blkt_inboard_friction_params.dpres_180_total
            )
            self.data.blanket.dpres_blkt_inboard_bends_total = (
                blkt_inboard_friction_params.dpres_bends_total
            )

            self.data.blanket.reynolds_blkt_inboard_coolant = (
                blkt_inboard_friction_params.reynolds_number
            )
            self.data.blanket.darcy_frict_blkt_inboard_coolant = (
                blkt_inboard_friction_params.darcy_friction_factor
            )
            self.data.blanket.f_straight_blkt_inboard_coolant = (
                blkt_inboard_friction_params.f_straight
            )
            self.data.blanket.len_blkt_inboard_coolant_channel_straight_total = (
                blkt_inboard_friction_params.len_straight
            )
            self.data.blanket.f_elbow_blkt_inboard_90_bend = (
                blkt_inboard_friction_params.f_elbow_90
            )
            self.data.blanket.f_elbow_blkt_inboard_180_bend = (
                blkt_inboard_friction_params.f_elbow_180
            )

        # If the blanket has a liquid metal breeder...
        if self.data.fwbs.i_blkt_dual_coolant > 0:
            deltap_blo_liq, _ = self.total_pressure_drop(
                output,
                icoolpump=2,
                vel_coolant=velblkto_liq,
                len_pipe=bzfllengo_liq,
                n_pipe_90_deg_bends=no90bz_liq,
                n_pipe_180_deg_bends=no180bz_liq,
                den_coolant=self.data.fwbs.den_liq,
                visc_coolant_dynamic=self.data.fwbs.dynamic_viscosity_liq,
                coolant_electrical_conductivity=self.data.fwbs.electrical_conductivity_liq,
                pol_channel_length=pollengo,
                nopolchan=npoltoto,
                label="Outboard blanket breeder liquid",
            )
            if (
                self.data.build.i_blkt_inboard
                == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
            ):
                deltap_bli_liq, _ = self.total_pressure_drop(
                    output,
                    icoolpump=2,
                    vel_coolant=velblkti_liq,
                    len_pipe=bzfllengi_liq,
                    n_pipe_90_deg_bends=no90bz_liq,
                    n_pipe_180_deg_bends=no180bz_liq,
                    den_coolant=self.data.fwbs.den_liq,
                    visc_coolant_dynamic=self.data.fwbs.dynamic_viscosity_liq,
                    coolant_electrical_conductivity=self.data.fwbs.electrical_conductivity_liq,
                    pol_channel_length=pollengi,
                    nopolchan=npoltoti,
                    label="Inboard blanket breeder liquid",
                )

                return [
                    dpres_fw_inboard_coolant,
                    dpres_fw_outboard_coolant,
                    dpres_blkt_outboard_coolant,
                    dpres_blkt_inboard_coolant,
                    deltap_blo_liq,
                    deltap_bli_liq,
                ]
            return [
                dpres_fw_inboard_coolant,
                dpres_fw_outboard_coolant,
                dpres_blkt_outboard_coolant,
                deltap_blo_liq,
            ]

        if (
            self.data.build.i_blkt_inboard
            == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
        ):
            return [
                dpres_fw_inboard_coolant,
                dpres_fw_outboard_coolant,
                dpres_blkt_outboard_coolant,
                dpres_blkt_inboard_coolant,
            ]
        return [
            dpres_fw_inboard_coolant,
            dpres_fw_outboard_coolant,
            dpres_blkt_outboard_coolant,
        ]

    @staticmethod
    def calculate_dshaped_inboard_blkt_segment_poloidal(
        dz_blkt_half: float, n_blkt_inboard_modules_poloidal: int
    ) -> float:
        """Calculate D-shaped inboard blanket module poloidal segment length.

        Parameters
        ----------
        dz_blkt_half :
            Half-height of the blanket module [m].
        n_blkt_inboard_modules_poloidal :
            Number of inboard blanket modules in poloidal direction.

        Returns
        -------
        :
            Segment length of inboard blanket module in poloidal direction [m].
        """
        return _dshaped_inboard_poloidal_segment_length(
            dz_blkt_half, n_blkt_inboard_modules_poloidal
        )

    @staticmethod
    def calculate_dshaped_outboard_blkt_segment_poloidal(
        n_blkt_outboard_modules_poloidal: int,
        dr_fw_plasma_gap_inboard: float,
        rminor: float,
        dr_fw_plasma_gap_outboard: float,
        dz_blkt_half: float,
        n_divertors: int,
        f_ster_div_single: float,
    ) -> float:
        """Calculate D-shaped outboard blanket module poloidal segment length.

        Parameters
        ----------
        n_blkt_outboard_modules_poloidal :
            Number of outboard blanket modules in poloidal direction.
        dr_fw_plasma_gap_inboard :
            Radial gap between inboard first wall and plasma [m].
        rminor :
            Minor radius of the plasma [m].
        dr_fw_plasma_gap_outboard :
            Radial gap between outboard first wall and plasma [m].
        dz_blkt_half :
            Half-height of the blanket module [m].
        n_divertors :
            Number of divertors (1 for single null, 2 for double null).
        f_ster_div_single :
            Fractional poloidal length of the divertor in single null configuration.

        Returns
        -------
        :
            Segment length of outboard blanket module in poloidal direction [m].
        """
        ptor = _dshaped_outboard_poloidal_perimeter(
            dr_fw_plasma_gap_inboard, rminor, dr_fw_plasma_gap_outboard, dz_blkt_half
        )

        # Divertor poloidal fraction: double null removes two divertor segments
        # (n_divertors topology switch resolved here, not in the kernel)
        # kit hcll version only had the single null option
        f_divertor_poloidal = n_divertors * f_ster_div_single

        return _poloidal_segment_length(
            ptor, f_divertor_poloidal, n_blkt_outboard_modules_poloidal
        )

    @staticmethod
    def calculate_elliptical_inboard_blkt_segment_poloidal(
        rmajor: float,
        rminor: float,
        triang: float,
        dr_fw_plasma_gap_inboard: float,
        dz_blkt_half: float,
        n_blkt_inboard_modules_poloidal: int,
        n_divertors: int,
        f_ster_div_single: float,
    ) -> float:
        """Calculate elliptical inboard blanket module poloidal segment length.

        Parameters
        ----------
        rmajor :
            Major radius of the plasma [m].
        rminor :
            Minor radius of the plasma [m].
        triang :
            Triangularity of the plasma.
        dr_fw_plasma_gap_inboard :
            Radial gap between inboard first wall and plasma [m].
        dz_blkt_half :
            Half-height of the blanket module [m].
        n_blkt_inboard_modules_poloidal :
            Number of inboard blanket modules in poloidal direction.
        n_divertors :
            Number of divertors (1 for single null, 2 for double null).
        f_ster_div_single :
            Fractional poloidal length of the divertor in single null configuration.

        Returns
        -------
        :
            Segment length of inboard blanket module in poloidal direction [m].
        """
        ptor = _elliptical_inboard_poloidal_perimeter(
            rmajor, rminor, triang, dr_fw_plasma_gap_inboard, dz_blkt_half
        )

        # Calculate inboard blanket poloidal length and segment,
        # subtracting divertor length (m)
        # Assume divertor lies between the two ellipses,
        # so fraction f_ster_div_single still applies
        # kit hcll version only had the single null option
        # (n_divertors topology switch resolved here, not in the kernel)
        f_divertor_poloidal = n_divertors * f_ster_div_single

        return _poloidal_segment_length(
            ptor, f_divertor_poloidal, n_blkt_inboard_modules_poloidal
        )

    @staticmethod
    def calculate_elliptical_outboard_blkt_segment_poloidal(
        rmajor: float,
        rminor: float,
        triang: float,
        dz_blkt_half: float,
        dr_fw_plasma_gap_outboard: float,
        n_blkt_outboard_modules_poloidal: int,
        n_divertors: int,
        f_ster_div_single: float,
    ) -> float:
        """Calculate elliptical outboard blanket module poloidal segment length.

        Parameters
        ----------
        rmajor :
            Major radius of the plasma [m].
        rminor :
            Minor radius of the plasma [m].
        triang :
            Triangularity of the plasma.
        dz_blkt_half :
            Half-height of the blanket module [m].
        dr_fw_plasma_gap_outboard :
            Radial gap between outboard first wall and plasma [m].
        n_blkt_outboard_modules_poloidal :
            Number of outboard blanket modules in poloidal direction.
        n_divertors :
            Number of divertors (1 for single null, 2 for double null).
        f_ster_div_single :
            Fractional poloidal length of the divertor in single null configuration.

        Returns
        -------
        :
            Segment length of outboard blanket module in poloidal direction [m].
        """
        ptor = _elliptical_outboard_poloidal_perimeter(
            rmajor, rminor, triang, dr_fw_plasma_gap_outboard, dz_blkt_half
        )

        # kit hcll version only had the single null option
        # Calculate outboard blanket poloidal length and segment,
        # subtracting divertor length (m)
        # (n_divertors topology switch resolved here, not in the kernel)
        #
        f_divertor_poloidal = n_divertors * f_ster_div_single

        return _poloidal_segment_length(
            ptor, f_divertor_poloidal, n_blkt_outboard_modules_poloidal
        )

    def liquid_breeder_properties(self, output: bool = False):
        """Calculates the fluid properties of the
        Liquid Metal Breeder/Coolant in the Blanket BZ

        Uses middle value of input and output temperatures of
        Liquid Metal Breeder/Coolant
        Curently have PbLi but can expand with e.g., Lithium

        Parameters
        ----------
        output :
             (Default value = False).

        References
        ----------
        [Mal1995]   Malang and Mattas (1995), Comparison of lithium and the eutectic
                    lead-lithium alloy, two candidate liquid metal breeder materials
                    for self-cooled blankets, Fusion Engineering and Design 27, 399-406.

        [Mas2008]   Mas de les Valles et al. (2008), Lead-lithium material database for
                    nuclear fusion technology, Journal of Nuclear Materials, Vol. 376(6).

        [Mar2019]   Martelli et al. (2019), Literature review of lead-lithium
                    thermophysical properties, Fusion Engineering and Design, 138,
                    183-195.
        """
        # Use mid temp
        if self.data.fwbs.inlet_temp_liq == self.data.fwbs.outlet_temp_liq:
            mid_temp_liq = self.data.fwbs.outlet_temp_liq
        else:
            mid_temp_liq = (
                self.data.fwbs.inlet_temp_liq + self.data.fwbs.outlet_temp_liq
            ) * 0.5

        # If the liquid metal is PbLi...
        if self.data.fwbs.i_blkt_liquid_breeder_type == 0:
            # PbLi from [Mar2019]
            # Constant pressure ~ 17 atmospheres ~ 1.7D6 Pa
            # Li content is ~ 17%
            #
            # density                      kg m-3     T in Kelvin     range = 508-880 K
            #
            # specific_heat                J kg-1 K-1 T in Kelvin     range = 508-880 K
            #
            # thermal_conductivity         W m-1 K-1  T in Celcius    range = 508-773 K
            #
            # dynamic_viscosity            Pa s       T in Celcius    range = 508-873 K
            #
            # electrical_conductivity      A V-1 m-1  T in Kelvin     range = 600-800 K

            # Caculate properties
            (
                self.data.fwbs.den_liq,
                self.data.fwbs.specific_heat_liq,
                self.data.fwbs.thermal_conductivity_liq,
                self.data.fwbs.dynamic_viscosity_liq,
                self.data.fwbs.electrical_conductivity_liq,
            ) = _pbli_properties(mid_temp_liq)

        # If the liquid metal is Li...
        elif self.data.fwbs.i_blkt_liquid_breeder_type == 1:
            # Temporary - should be updated with information from Li reviews conducted
            # at CCFE once completed
            # Li Properties from [Mal1995] at 300 Celcius
            # den_liq = 505                            kg/m3
            # specific_heat_liq = 4260                 J kg-1 K-1
            # thermal_conductivity_liq = 46            W m-1 K-1
            # dynamic_viscosity_liq = 1.0D-6           m2 s-1
            # electrical_conductivity_liq = 3.03D6     A V-1 m-1

            # New from 'Application of lithium in systems of fusion reactors.
            # 1. Physical and chemical properties of lithium'
            # Lyublinski et al., 2009, Plasma Devicec and Operations
            # thermal_conductivity_liq also in paper
            (
                self.data.fwbs.den_liq,
                self.data.fwbs.specific_heat_liq,
                self.data.fwbs.dynamic_viscosity_liq,
                self.data.fwbs.electrical_conductivity_liq,
            ) = _li_properties(mid_temp_liq)

        # Magnetic field strength in T for Hartmann calculation
        # IB
        # Magnetic field operands are chosen by the inboard blanket configuration
        if (
            self.data.build.i_blkt_inboard
            == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
        ):
            self.data.fwbs.b_mag_blkt[0] = _blanket_field_ib_present(
                b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
                rmajor=self.data.physics.rmajor,
                aspect=self.data.physics.aspect,
                dr_blkt_inboard=self.data.build.dr_blkt_inboard,
            )
        # We do not use this if there is no IB blanket, but will use edge as fill value
        if (
            self.data.build.i_blkt_inboard
            == InboardBlanketConfiguration.NO_INBOARD_BLANKET
        ):
            self.data.fwbs.b_mag_blkt[0] = _blanket_field_ib_absent(
                b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
                rmajor=self.data.physics.rmajor,
                aspect=self.data.physics.aspect,
            )
        # OB
        self.data.fwbs.b_mag_blkt[1] = _blanket_field_ob(
            b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
            rmajor=self.data.physics.rmajor,
            aspect=self.data.physics.aspect,
            dr_blkt_outboard=self.data.build.dr_blkt_outboard,
        )

        # Calculate Hartmann number
        # Use toroidal width of the rectangular cooling channel
        # as characteristic length scale
        self.data.fwbs.hartmann_liq = _hartmann_numbers(
            b_mag_blkt=self.data.fwbs.b_mag_blkt,
            a_bz_liq=self.data.fwbs.a_bz_liq,
            conduct_liq=self.data.fwbs.electrical_conductivity_liq,
            vsc_liq=self.data.fwbs.dynamic_viscosity_liq,
        )

        # Error for temperature range of breeder property realtions
        if self.data.fwbs.i_blkt_liquid_breeder_type == 0 and (
            _pbli_outside_temperature_range(mid_temp_liq)
        ):
            logger.error(
                "Outside temperature limit for one or more "
                "liquid metal breeder properties"
            )

            if output:
                po.ocmmnt(
                    self.outfile,
                    "Outside temperature limit for one or "
                    "more liquid metal breeder properties.",
                )
                po.ovarre(
                    self.outfile,
                    "Liquid metal temperature (K)",
                    "(mid_temp_liq)",
                    mid_temp_liq,
                    "OP ",
                )
                po.ocmmnt(self.outfile, "Density: Max T = 880 K, Min T = 508 K")
                po.ocmmnt(self.outfile, "Specific heat: Max T = 880 K, Min T = 508 K")
                po.ocmmnt(
                    self.outfile, "Thermal conductivity: Max T = 880 K, Min T = 508 K"
                )
                po.ocmmnt(
                    self.outfile, "Dynamic viscosity : Max T = 880 K, Min T = 508 K"
                )
                po.ocmmnt(
                    self.outfile, "Electrical conductivity: Max T = 800 K, Min T = 600 K"
                )

        if not output:
            return

        po.oheadr(self.outfile, "Blanket : Liquid Breeder Properties")

        if self.data.fwbs.i_blkt_dual_coolant == 1:
            po.ocmmnt(
                self.outfile,
                "Single coolant: liquid metal circulted for tritium extraction.",
            )
        if self.data.fwbs.i_blkt_dual_coolant == 2:
            po.ocmmnt(self.outfile, "Dual coolant: self-cooled liquid metal breeder.")

        if self.data.fwbs.i_blkt_liquid_breeder_type == 0:
            po.ocmmnt(
                self.outfile,
                "Blanket breeder type (i_blkt_liquid_breeder_type=0), PbLi (~ 17% Li)",
            )
        if self.data.fwbs.i_blkt_liquid_breeder_type == 1:
            po.ocmmnt(
                self.outfile, "Blanket breeder type (i_blkt_liquid_breeder_type=1), Li"
            )

        po.ovarre(
            self.outfile, "Density (kg m-3)", "(den_liq)", self.data.fwbs.den_liq, "OP "
        )
        po.ovarre(
            self.outfile,
            "Viscosity (Pa s)",
            "(dynamic_viscosity_liq)",
            self.data.fwbs.dynamic_viscosity_liq,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Electrical Conductivity (A V-1 m-1)",
            "(electrical_conductivity_liq)",
            self.data.fwbs.electrical_conductivity_liq,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Hartmann Number IB",
            "(hartmann_liq)",
            self.data.fwbs.hartmann_liq[0],
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Hartmann Number OB",
            "(hartmann_liq)",
            self.data.fwbs.hartmann_liq[0],
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Inlet Temperature (Celcius)",
            "(inlet_temp_liq)",
            self.data.fwbs.inlet_temp_liq,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Outlet Temperature (Celcius)",
            "(outlet_temp_liq)",
            self.data.fwbs.outlet_temp_liq,
            "OP ",
        )

    def flow_velocity(self, i_channel_shape, mass_flow_rate, flow_density):
        """Calculate the coolant flow velocity (m/s) for given pipe mass flow rate
        and pipe size/shape.

        N.B. Assumed that primary BB and FW coolants have same pipe radius
        (= radius_fw_channel).


        Parameters
        ----------
        i_channel_shape :
            Switch for circular or rectangular channel crossection.
            Shape depends on whether primary or secondary coolant.
            1: circle (primary)
            2: rectangle (secondary)
        mass_flow_rate :
            Coolant mass flow rate per pipe [kg/s].
        flow_density :
            Coolant density.

        Raises
        ------
        ProcessValueError
            If i_channel_shape is an invalid option (not in [1,2])
        """
        # Channel shape switch is resolved here; the kernels take the geometry
        if i_channel_shape == 1:
            return _circular_channel_velocity(
                mass_flow_rate=mass_flow_rate,
                flow_density=flow_density,
                radius_channel=self.data.fwbs.radius_fw_channel,
            )

        # If secondary coolant then rectangular channels assumed
        if i_channel_shape == 2:
            return _rectangular_channel_velocity(
                mass_flow_rate=mass_flow_rate,
                flow_density=flow_density,
                a_channel=self.data.fwbs.a_bz_liq,
                b_channel=self.data.fwbs.b_bz_liq,
            )

        raise ProcessValueError(
            f"i_channel_shape ={i_channel_shape} is an invalid option."
        )

    def thermo_hydraulic_model(self, output: bool):
        """Thermo-hydraulic model for first wall and blanket
        ONLY CALLED if i_p_coolant_pumping = 2 or 3

        Calculations for detailed powerflow model i_thermal_electric_conversion > 1

        Dual-coolant modifications and generalisation refactor: G. Graham, CCFE

        Three options:
        1.   Solid breeder - nuclear heating in the blanket is
            exctrated by the primary coolant.
        2.   Liquid metal breeder, single-coolant
                 - nuclear heating in the blanket is exctrated by the primary coolant.
                 - liquid metal is circulated for tritium extraction, specified
                    by number of circulations/day.
        3.   Liquid metal breeder, dual-coolant -
                 - nuclear heating in the liquid breeder/coolant is extracted
                    by the liquid breeder/coolant.
                 - nuclear heating in the blanket structure is extracted
                    by the primary coolant

        Flow Channel and Coolant Input Info:

        N.B. Primary coolant applies to single-coolant BB, or structural cooling of
        dual-coolant BB.
        Secondary coolant applies to self-cooled breeder material.

        Coolant Channels          FW                      BB primary          BB Liquid Breeder/Coolant

        length (m)                  len_fw_channel
        width (m)                   radius_fw_channel    radius_fw_channel    a_bz_liq, b_bz_liq (rectangular)
                                    (radius, cicular)
        wall thickness (m)          dr_fw_wall                 dr_fw_wall      th_wall_secondary
        dx_fw_module (m)            dx_fw_module
        roughness epsilon           roughness_fw_channel
        peak FW temp (K)            temp_fw_peak
        maximum temp (K)            temp_fw_max
        FCI switch                  ---                     ---        i_blkt_liquid_breeder_channel_type

        Coolant                     FW                      BB primary              BB secondary

        primary coolant switch      i_fw_coolant_type       i_blkt_coolant_type     ---
        secondary coolant switch   ---                  ---                         i_blkt_liquid_breeder_type
        inlet temp (K)              temp_fw_coolant_in      temp_blkt_coolant_in    inlet_temp_liq
        outlet temp (K)             temp_fw_coolant_out     temp_blkt_coolant_out   outlet_temp_liq
        pressure (Pa)               pres_fw_coolant         pres_blkt_coolant       blpressure_liq

        Parameters
        ----------
        output :

        """  # noqa: E501
        ######################################################
        # Pre calculations needed for thermo-hydraulic model #
        ######################################################
        # IB/OB FW (MW)
        self.data.blanket.p_fw_inboard_nuclear_heat_mw = _partitioned_heat_mw(
            p_total_mw=self.data.fwbs.p_fw_nuclear_heat_total_mw,
            part=self.data.first_wall.a_fw_inboard,
            total=self.data.first_wall.a_fw_total,
        )
        self.data.blanket.p_fw_outboard_nuclear_heat_mw = _partitioned_heat_mw(
            p_total_mw=self.data.fwbs.p_fw_nuclear_heat_total_mw,
            part=self.data.first_wall.a_fw_outboard,
            total=self.data.first_wall.a_fw_total,
        )

        # IB/OB Blanket (MW)

        # Neutron power deposited in inboard blanket (MW)
        if (
            self.data.build.i_blkt_inboard
            == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
        ):
            self.data.blanket.p_blkt_nuclear_heat_inboard_mw = _partitioned_heat_mw(
                p_total_mw=self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                part=self.data.fwbs.vol_blkt_inboard,
                total=self.data.fwbs.vol_blkt_total,
            )

        # Neutron power deposited in outboard blanket (MW)
        self.data.blanket.p_blkt_nuclear_heat_outboard_mw = _partitioned_heat_mw(
            p_total_mw=self.data.fwbs.p_blkt_nuclear_heat_total_mw,
            part=self.data.fwbs.vol_blkt_outboard,
            total=self.data.fwbs.vol_blkt_total,
        )

        # For a dual-coolant blanket, some fraction of the power goes into the
        # structure of the BZ and is cooled by the primary coolant, and some fraction
        # goes into the liquid breeder to be cooled by itself.

        # If the blanket is dual-coolant...
        if self.data.fwbs.i_blkt_dual_coolant == 2:
            f_nuc_pow_bz_liq = 1 - self.data.fwbs.f_nuc_pow_bz_struct

            # Inboard blanket calc. Will return 0 if no inboard dr_shld_inboard thickness
            pnucblkti_struct = _structure_or_breeder_heat_mw(
                p_total_mw=self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                heat_fraction=self.data.fwbs.f_nuc_pow_bz_struct,
                vol_part=self.data.fwbs.vol_blkt_inboard,
                vol_total=self.data.fwbs.vol_blkt_total,
            )
            pnucblkti_liq = _structure_or_breeder_heat_mw(
                p_total_mw=self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                heat_fraction=f_nuc_pow_bz_liq,
                vol_part=self.data.fwbs.vol_blkt_inboard,
                vol_total=self.data.fwbs.vol_blkt_total,
            )
            pnucblkto_struct = _structure_or_breeder_heat_mw(
                p_total_mw=self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                heat_fraction=self.data.fwbs.f_nuc_pow_bz_struct,
                vol_part=self.data.fwbs.vol_blkt_outboard,
                vol_total=self.data.fwbs.vol_blkt_total,
            )
            pnucblkto_liq = _structure_or_breeder_heat_mw(
                p_total_mw=self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                heat_fraction=f_nuc_pow_bz_liq,
                vol_part=self.data.fwbs.vol_blkt_outboard,
                vol_total=self.data.fwbs.vol_blkt_total,
            )

        # FW and BB Mass Flow ###########

        # Make sure that, if the inputs for the FW and blanket inputs are different,
        # the i_fw_blkt_shared_coolant variable is appropriately set
        # for separate coolants
        if CoolantType(self.data.fwbs.i_fw_coolant_type) != CoolantType(
            self.data.fwbs.i_blkt_coolant_type
        ):
            self.data.fwbs.i_fw_blkt_shared_coolant = (
                FWBlktCoolantLoopTypes.SEPARATE_LOOPS
            )

        # If FW and BB have the same coolant...
        if self.data.fwbs.i_fw_blkt_shared_coolant == FWBlktCoolantLoopTypes.SHARED_LOOP:
            # Fraction of heat to be removed by IB/OB FW
            if self.data.fwbs.i_blkt_dual_coolant == 2:
                f_nuc_fwi = _fw_heat_fraction(
                    p_fw_mw=self.data.blanket.p_fw_inboard_nuclear_heat_mw,
                    psurf_fw=self.data.fwbs.psurffwi,
                    p_bz_mw=pnucblkti_struct,
                )
                f_nuc_fwo = _fw_heat_fraction(
                    p_fw_mw=self.data.blanket.p_fw_outboard_nuclear_heat_mw,
                    psurf_fw=self.data.fwbs.psurffwo,
                    p_bz_mw=pnucblkto_struct,
                )
            else:
                f_nuc_fwi = _fw_heat_fraction(
                    p_fw_mw=self.data.blanket.p_fw_inboard_nuclear_heat_mw,
                    psurf_fw=self.data.fwbs.psurffwi,
                    p_bz_mw=self.data.blanket.p_blkt_nuclear_heat_inboard_mw,
                )
                f_nuc_fwo = _fw_heat_fraction(
                    p_fw_mw=self.data.blanket.p_fw_outboard_nuclear_heat_mw,
                    psurf_fw=self.data.fwbs.psurffwo,
                    p_bz_mw=self.data.blanket.p_blkt_nuclear_heat_outboard_mw,
                )

            # Outlet FW/inlet BB temp (mass flow FW = mass flow BB)
            if (
                self.data.build.i_blkt_inboard
                == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
            ):
                temp_fw_coolant_out = _mixed_coolant_temperature(
                    fraction=f_nuc_fwi,
                    t_hot=self.data.fwbs.temp_blkt_coolant_out,
                    t_cold=self.data.fwbs.temp_fw_coolant_in,
                )
                temp_blkt_coolant_in = temp_fw_coolant_out
            else:
                temp_fw_coolant_out = self.data.fwbs.temp_fw_coolant_out

            temp_fw_coolant_out = _mixed_coolant_temperature(
                fraction=f_nuc_fwo,
                t_hot=self.data.fwbs.temp_blkt_coolant_out,
                t_cold=self.data.fwbs.temp_fw_coolant_in,
            )
            temp_blkt_coolant_in = temp_fw_coolant_out

        elif (
            self.data.fwbs.i_fw_blkt_shared_coolant
            == FWBlktCoolantLoopTypes.SEPARATE_LOOPS
        ):
            temp_fw_coolant_out = self.data.fwbs.temp_fw_coolant_out
            temp_blkt_coolant_in = self.data.fwbs.temp_blkt_coolant_in
            temp_fw_coolant_out = self.data.fwbs.temp_fw_coolant_out
            temp_blkt_coolant_in = self.data.fwbs.temp_blkt_coolant_in

        # Maximum FW temperature. (27/11/2015) Issue #348
        # First wall flow is just along the first wall, with no allowance for radial
        # pipes, manifolds etc. The outputs are mid quantities of inlet and outlet.
        # This subroutine recalculates cp and rhof.
        (
            self.data.blanket.temp_fw_inboard_peak,
            _,
            _,
            self.data.blanket.mflow_fw_inboard_coolant_channel,
        ) = self.fw.fw_temp(
            output,
            self.data.fwbs.radius_fw_channel,
            self.data.build.dr_fw_inboard,
            self.data.first_wall.a_fw_inboard,
            self.data.fwbs.psurffwi,
            self.data.blanket.p_fw_inboard_nuclear_heat_mw,
            "Inboard first wall",
        )
        (
            self.data.blanket.temp_fw_outboard_peak,
            _cf,
            _rhof,
            self.data.blanket.mflow_fw_outboard_coolant_channel,
        ) = self.fw.fw_temp(
            output,
            self.data.fwbs.radius_fw_channel,
            self.data.build.dr_fw_outboard,
            self.data.first_wall.a_fw_outboard,
            self.data.fwbs.psurffwo,
            self.data.blanket.p_fw_outboard_nuclear_heat_mw,
            "Outboard first wall",
        )

        # Peak first wall temperature (K)
        self.data.fwbs.temp_fw_peak = max(
            self.data.blanket.temp_fw_inboard_peak,
            self.data.blanket.temp_fw_outboard_peak,
        )

        # Total mass flow rate to remove inboard FW power (kg/s)
        self.data.blanket.mflow_fw_inboard_coolant_total = (
            calculate_required_mass_flow_rate(
                p_heat_total=1.0e6
                * (
                    self.data.blanket.p_fw_inboard_nuclear_heat_mw
                    + self.data.fwbs.psurffwi
                ),
                heatcap_coolant=self.data.fwbs.heatcap_pres_fw_coolant_average,
                temp_in_coolant=self.data.fwbs.temp_fw_coolant_in,
                temp_out_coolant=temp_fw_coolant_out,
            )
        )

        # Total mass flow rate to remove outboard FW power (kg/s)
        self.data.blanket.mflow_fw_outboard_coolant_total = (
            calculate_required_mass_flow_rate(
                p_heat_total=1.0e6
                * (
                    self.data.blanket.p_fw_outboard_nuclear_heat_mw
                    + self.data.fwbs.psurffwo
                ),
                heatcap_coolant=self.data.fwbs.heatcap_pres_fw_coolant_average,
                temp_in_coolant=self.data.fwbs.temp_fw_coolant_in,
                temp_out_coolant=temp_fw_coolant_out,
            )
        )

        # If the blanket is dual-coolant...
        if self.data.fwbs.i_blkt_dual_coolant == 2:
            # Mass flow rates for outboard blanket coolants (kg/s)
            self.data.blanket.mflow_blkt_outboard_coolant = (
                calculate_required_mass_flow_rate(
                    p_heat_total=1.0e6 * pnucblkto_struct,
                    heatcap_coolant=self.data.fwbs.heatcap_pres_blkt_coolant_average,
                    temp_in_coolant=temp_blkt_coolant_in,
                    temp_out_coolant=self.data.fwbs.temp_blkt_coolant_out,
                )
            )

            self.data.blanket.mfblkto_liq = calculate_required_mass_flow_rate(
                p_heat_total=1.0e6 * pnucblkto_liq,
                heatcap_coolant=self.data.fwbs.specific_heat_liq,
                temp_in_coolant=self.data.fwbs.inlet_temp_liq,
                temp_out_coolant=self.data.fwbs.outlet_temp_liq,
            )

            # If there is an IB blanket...
            if (
                self.data.build.i_blkt_inboard
                == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
            ):
                # Mass flow rates for inboard blanket coolants (kg/s)
                self.data.blanket.mflow_blkt_inboard_coolant = (
                    calculate_required_mass_flow_rate(
                        p_heat_total=1.0e6 * pnucblkti_struct,
                        heatcap_coolant=self.data.fwbs.heatcap_pres_blkt_coolant_average,
                        temp_in_coolant=temp_blkt_coolant_in,
                        temp_out_coolant=self.data.fwbs.temp_blkt_coolant_out,
                    )
                )

                self.data.blanket.mfblkti_liq = calculate_required_mass_flow_rate(
                    p_heat_total=1.0e6 * pnucblkti_liq,
                    heatcap_coolant=self.data.fwbs.specific_heat_liq,
                    temp_in_coolant=self.data.fwbs.inlet_temp_liq,
                    temp_out_coolant=self.data.fwbs.outlet_temp_liq,
                )

        # If the blanket is single-coolant with liquid metal breeder...
        elif self.data.fwbs.i_blkt_dual_coolant == 1:
            # Mass flow rate for outboard blanket coolant (kg/s)
            self.data.blanket.mflow_blkt_outboard_coolant = (
                calculate_required_mass_flow_rate(
                    p_heat_total=1.0e6
                    * self.data.blanket.p_blkt_nuclear_heat_outboard_mw,
                    heatcap_coolant=self.data.fwbs.heatcap_pres_blkt_coolant_average,
                    temp_in_coolant=temp_blkt_coolant_in,
                    temp_out_coolant=self.data.fwbs.temp_blkt_coolant_out,
                )
            )

            # Get mass flow rate etc. for inboard blanket breeder flow
            # for tritium extraction
            # Use the number of desired recirculations ([Aub2013]=10)
            # and mass from dcll_masses
            # N.B. wht_liq is BZ mass, does not include manifold.
            self.data.blanket.mfblkto_liq = _breeder_recirculation_flow(
                n_liq_recirc=self.data.fwbs.n_liq_recirc,
                wht_liq=self.data.fwbs.wht_liq_ob,
            )

            # If there is an IB blanket...
            if (
                self.data.build.i_blkt_inboard
                == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
            ):
                # Mass flow rate for inboard blanket coolant (kg/s)
                self.data.blanket.mflow_blkt_inboard_coolant = (
                    calculate_required_mass_flow_rate(
                        p_heat_total=1.0e6
                        * self.data.blanket.p_blkt_nuclear_heat_inboard_mw,
                        heatcap_coolant=self.data.fwbs.heatcap_pres_blkt_coolant_average,
                        temp_in_coolant=temp_blkt_coolant_in,
                        temp_out_coolant=self.data.fwbs.temp_blkt_coolant_out,
                    )
                )

                # Mass flow rate for inboard breeder flow (kg/s)
                self.data.fwbs.mfblkti_liq = _breeder_recirculation_flow(
                    n_liq_recirc=self.data.fwbs.n_liq_recirc,
                    wht_liq=self.data.fwbs.wht_liq_ib,
                )

        # If the blanket is single-coolant with solid breeder...
        else:
            # Mass flow rate for inboard blanket coolant (kg/s)
            self.data.blanket.mflow_blkt_outboard_coolant = (
                calculate_required_mass_flow_rate(
                    p_heat_total=1.0e6
                    * self.data.blanket.p_blkt_nuclear_heat_outboard_mw,
                    heatcap_coolant=self.data.fwbs.heatcap_pres_blkt_coolant_average,
                    temp_in_coolant=temp_blkt_coolant_in,
                    temp_out_coolant=self.data.fwbs.temp_blkt_coolant_out,
                )
            )

            # If there is an IB blanket...
            # Mass flow rate for inboard blanket coolant (kg/s)
            if (
                self.data.build.i_blkt_inboard
                == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
            ):
                self.data.blanket.mflow_blkt_inboard_coolant = (
                    calculate_required_mass_flow_rate(
                        p_heat_total=1.0e6
                        * self.data.blanket.p_blkt_nuclear_heat_inboard_mw,
                        heatcap_coolant=self.data.fwbs.heatcap_pres_blkt_coolant_average,
                        temp_in_coolant=temp_blkt_coolant_in,
                        temp_out_coolant=self.data.fwbs.temp_blkt_coolant_out,
                    )
                )

        ########################################################
        # Handling of pressure drops and coolant pumping power #
        ########################################################

        # load in pressures if primary pumping == 2
        i_p_coolant_pumping = PumpingPowerModelTypes(self.data.fwbs.i_p_coolant_pumping)
        if i_p_coolant_pumping == PumpingPowerModelTypes.CALCULATE_PRESSURE_DROP:
            deltap = self.thermo_hydraulic_model_pressure_drop_calculations(
                output=output
            )
            dpres_fw_inboard_coolant = deltap[0]
            dpres_fw_outboard_coolant = deltap[1]
            dpres_blkt_outboard_coolant = deltap[2]
            if self.data.fwbs.i_blkt_dual_coolant > 0:
                if (
                    self.data.build.i_blkt_inboard
                    == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
                ):
                    dpres_blkt_inboard_coolant = deltap[3]
                    deltap_blo_liq = deltap[4]
                    deltap_bli_liq = deltap[5]
                else:
                    deltap_blo_liq = deltap[3]
            elif (
                self.data.build.i_blkt_inboard
                == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
            ):
                dpres_blkt_inboard_coolant = deltap[3]

        # Pumping Power
        # If FW and BB have the same coolant...
        if self.data.fwbs.i_fw_blkt_shared_coolant == FWBlktCoolantLoopTypes.SHARED_LOOP:
            # Total pressure drop in the first wall/blanket  (Pa)
            if i_p_coolant_pumping == PumpingPowerModelTypes.CALCULATE_PRESSURE_DROP:
                if (
                    self.data.build.i_blkt_inboard
                    == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
                ):
                    deltap_fw_blkt = (
                        dpres_fw_inboard_coolant
                        + dpres_blkt_inboard_coolant
                        + dpres_fw_outboard_coolant
                        + dpres_blkt_outboard_coolant
                    )
                if (
                    self.data.build.i_blkt_inboard
                    == InboardBlanketConfiguration.NO_INBOARD_BLANKET
                ):
                    deltap_fw_blkt = (
                        dpres_fw_inboard_coolant
                        + dpres_fw_outboard_coolant
                        + dpres_blkt_outboard_coolant
                    )
            elif i_p_coolant_pumping == PumpingPowerModelTypes.INPUT_PRESSURE_DROP:
                deltap_fw_blkt = self.data.primary_pumping.dp_fw_blkt
            # Total coolant mass flow rate in the first wall/blanket (kg/s)
            self.data.blanket.mftotal = (
                self.data.blanket.mflow_fw_inboard_coolant_total
                + self.data.blanket.mflow_fw_outboard_coolant_total
            )

            # Total mechanical pumping power (MW)
            self.data.primary_pumping.p_fw_blkt_coolant_pump_mw = coolant_pumping_power(
                i_liquid_breeder=1,
                temp_coolant_pump_outlet=self.data.fwbs.temp_fw_coolant_in,
                temp_coolant_pump_inlet=self.data.fwbs.temp_blkt_coolant_out,
                pres_coolant_pump_inlet=self.data.fwbs.pres_fw_coolant,
                dpres_coolant=deltap_fw_blkt,
                mflow_coolant_total=self.data.blanket.mftotal,
                i_coolant_type=self.data.fwbs.i_fw_coolant_type,
                den_coolant=self.data.fwbs.den_fw_coolant,
                etaiso=self.data.fwbs.etaiso,
                etaiso_liq=self.data.fwbs.etaiso_liq,
            )

        # If FW and BB have different coolants...
        elif (
            self.data.fwbs.i_fw_blkt_shared_coolant
            == FWBlktCoolantLoopTypes.SEPARATE_LOOPS
        ):
            if i_p_coolant_pumping == PumpingPowerModelTypes.CALCULATE_PRESSURE_DROP:
                # Total pressure drop in the first wall (Pa)
                dpres_fw_coolant_total = (
                    dpres_fw_inboard_coolant + dpres_fw_outboard_coolant
                )

                # Total pressure drop in the blanket (Pa)
                if (
                    self.data.build.i_blkt_inboard
                    == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
                ):
                    dpres_blkt_coolant_total = (
                        dpres_blkt_inboard_coolant + dpres_blkt_outboard_coolant
                    )
                if (
                    self.data.build.i_blkt_inboard
                    == InboardBlanketConfiguration.NO_INBOARD_BLANKET
                ):
                    dpres_blkt_coolant_total = dpres_blkt_outboard_coolant
            elif i_p_coolant_pumping == PumpingPowerModelTypes.INPUT_PRESSURE_DROP:
                dpres_fw_coolant_total = self.data.primary_pumping.dp_fw
                dpres_blkt_coolant_total = self.data.primary_pumping.dp_blkt

            # Total coolant mass flow rate in the first wall (kg/s)
            self.data.blanket.mflow_fw_coolant_total = (
                self.data.blanket.mflow_fw_inboard_coolant_total
                + self.data.blanket.mflow_fw_outboard_coolant_total
            )
            # Total coolant mass flow rate in the blanket (kg/s)
            self.data.blanket.mflow_blkt_coolant_total = (
                self.data.blanket.mflow_blkt_inboard_coolant
                + self.data.blanket.mflow_blkt_outboard_coolant
            )

            # Mechanical pumping power for the first wall (MW)
            self.data.heat_transport.p_fw_coolant_pump_mw = coolant_pumping_power(
                i_liquid_breeder=1,
                temp_coolant_pump_outlet=self.data.fwbs.temp_fw_coolant_in,
                temp_coolant_pump_inlet=self.data.fwbs.temp_fw_coolant_out,
                pres_coolant_pump_inlet=self.data.fwbs.pres_fw_coolant,
                dpres_coolant=dpres_fw_coolant_total,
                mflow_coolant_total=self.data.blanket.mflow_fw_coolant_total,
                i_coolant_type=self.data.fwbs.i_fw_coolant_type,
                den_coolant=self.data.fwbs.den_fw_coolant,
                etaiso=self.data.fwbs.etaiso,
                etaiso_liq=self.data.fwbs.etaiso_liq,
            )

            # Mechanical pumping power for the blanket (MW)
            self.data.heat_transport.p_blkt_coolant_pump_mw = coolant_pumping_power(
                i_liquid_breeder=1,
                temp_coolant_pump_outlet=self.data.fwbs.temp_blkt_coolant_in,
                temp_coolant_pump_inlet=self.data.fwbs.temp_blkt_coolant_out,
                pres_coolant_pump_inlet=self.data.fwbs.pres_blkt_coolant,
                dpres_coolant=dpres_blkt_coolant_total,
                mflow_coolant_total=self.data.blanket.mflow_blkt_coolant_total,
                i_coolant_type=(self.data.fwbs.i_blkt_coolant_type),
                den_coolant=self.data.fwbs.den_blkt_coolant,
                etaiso=self.data.fwbs.etaiso,
                etaiso_liq=self.data.fwbs.etaiso_liq,
            )

            # Total mechanical pumping power (MW)
            self.data.primary_pumping.p_fw_blkt_coolant_pump_mw = (
                self.data.heat_transport.p_fw_coolant_pump_mw
                + self.data.heat_transport.p_blkt_coolant_pump_mw
            )

        # If the blanket has a liquid metal breeder...
        if self.data.fwbs.i_blkt_dual_coolant > 0:
            # Total pressure drop in the blanket (Pa)
            if i_p_coolant_pumping == PumpingPowerModelTypes.CALCULATE_PRESSURE_DROP:
                if (
                    self.data.build.i_blkt_inboard
                    == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
                ):
                    deltap_bl_liq = deltap_bli_liq + deltap_blo_liq
                if (
                    self.data.build.i_blkt_inboard
                    == InboardBlanketConfiguration.NO_INBOARD_BLANKET
                ):
                    deltap_bl_liq = deltap_blo_liq
            elif i_p_coolant_pumping == PumpingPowerModelTypes.INPUT_PRESSURE_DROP:
                deltap_bl_liq = self.data.primary_pumping.dp_liq
            # Total liquid metal breeder/coolant mass flow rate in the blanket (kg/s)
            self.data.blanket.mfblkt_liq = (
                self.data.blanket.mfblkti_liq + self.data.blanket.mfblkto_liq
            )

            # Mechanical pumping power for the blanket (MW)
            self.data.heat_transport.p_blkt_breeder_pump_mw = coolant_pumping_power(
                i_liquid_breeder=2,
                temp_coolant_pump_outlet=self.data.fwbs.inlet_temp_liq,
                temp_coolant_pump_inlet=self.data.fwbs.outlet_temp_liq,
                pres_coolant_pump_inlet=self.data.fwbs.blpressure_liq,
                dpres_coolant=deltap_bl_liq,
                mflow_coolant_total=self.data.blanket.mfblkt_liq,
                i_coolant_type=(self.data.fwbs.i_blkt_coolant_type),
                den_coolant=self.data.fwbs.den_liq,
                etaiso=self.data.fwbs.etaiso,
                etaiso_liq=self.data.fwbs.etaiso_liq,
            )

            self.data.heat_transport.htpmw_blkt_tot = (
                self.data.primary_pumping.p_fw_blkt_coolant_pump_mw
                + self.data.heat_transport.p_blkt_breeder_pump_mw
            )

        if output:
            po.oheadr(self.outfile, "Summary of first wall and blanket thermohydraulics")

            # FW
            po.osubhd(self.outfile, "First wall: ")

            po.ovarre(
                self.outfile,
                "First wall coolant type",
                "(i_fw_coolant_type)",
                self.data.fwbs.i_fw_coolant_type,
            )
            po.ovarre(
                self.outfile,
                "Wall thickness of first wall cooling channels (m)",
                "(dr_fw_wall)",
                self.data.fwbs.dr_fw_wall,
            )
            po.ovarre(
                self.outfile,
                "Radius of first wall cooling channels (m)",
                "(radius_fw_channel)",
                self.data.fwbs.radius_fw_channel,
            )
            po.ovarre(
                self.outfile,
                "Radius of blanket cooling channels (m)",
                "(radius_blkt_channel)",
                self.data.fwbs.radius_blkt_channel,
            )
            po.ovarre(
                self.outfile,
                "Roughness of first wall cooling channels (m)",
                "(roughness_fw_channel)",
                self.data.fwbs.roughness_fw_channel,
            )
            po.ovarre(
                self.outfile,
                "Inlet temperature of first wall coolant (K)",
                "(temp_fw_coolant_in)",
                self.data.fwbs.temp_fw_coolant_in,
            )
            po.ovarre(
                self.outfile,
                "Outlet temperature of first wall coolant (K)",
                "(temp_fw_coolant_out)",
                self.data.fwbs.temp_fw_coolant_out,
            )
            po.ovarre(
                self.outfile,
                "First wall coolant pressure (Pa)",
                "(pres_fw_coolant)",
                self.data.fwbs.pres_fw_coolant,
            )
            if (
                self.data.fwbs.i_fw_blkt_shared_coolant
                == FWBlktCoolantLoopTypes.SEPARATE_LOOPS
            ):
                po.ovarre(
                    self.outfile,
                    "First wall coolant mass flow rate (kg/s)",
                    "(mflow_fw_coolant_total)",
                    self.data.blanket.mflow_fw_coolant_total,
                    "OP ",
                )
            po.ovarre(
                self.outfile,
                "Allowable temperature of first wall material, excluding armour (K)",
                "(temp_fw_max)",
                self.data.fwbs.temp_fw_max,
            )
            po.ovarre(
                self.outfile,
                "Actual peak temperature of first wall material (K)",
                "(temp_fw_peak)",
                self.data.fwbs.temp_fw_peak,
                "OP ",
            )

            # BB
            po.osubhd(self.outfile, "Breeding Blanket (primary): ")
            po.ovarre(
                self.outfile,
                "Blanket half height (m)",
                "(dz_blkt_half)",
                self.data.blanket.dz_blkt_half,
            )
            po.ovarre(
                self.outfile,
                "Blanket coolant type (1=He, 2=H20)",
                "(i_blkt_coolant_type)",
                self.data.fwbs.i_blkt_coolant_type,
            )
            po.ovarre(
                self.outfile,
                "Inlet temperature of blanket coolant (K)",
                "(temp_blkt_coolant_in)",
                self.data.fwbs.temp_blkt_coolant_in,
            )
            po.ovarre(
                self.outfile,
                "Outlet temperature of blanket coolant (K)",
                "(temp_blkt_coolant_out)",
                self.data.fwbs.temp_blkt_coolant_out,
            )
            po.ovarre(
                self.outfile,
                "Blanket (primary) coolant pressure (Pa)",
                "(pres_blkt_coolant)",
                self.data.fwbs.pres_blkt_coolant,
            )
            if (
                self.data.fwbs.i_fw_blkt_shared_coolant
                == FWBlktCoolantLoopTypes.SEPARATE_LOOPS
            ):
                po.ovarre(
                    self.outfile,
                    "Blanket coolant mass flow rate (kg/s)",
                    "(mflow_blkt_coolant_total)",
                    self.data.blanket.mflow_blkt_coolant_total,
                    "OP ",
                )

            # Total primary coolant mass flow rate (if they are the same coolant)
            if (
                self.data.fwbs.i_fw_blkt_shared_coolant
                == FWBlktCoolantLoopTypes.SHARED_LOOP
            ):
                po.ovarre(
                    self.outfile,
                    "Total (FW+BB) primary coolant mass flow rate(kg/s)",
                    "(mftotal)",
                    self.data.blanket.mftotal,
                    "OP ",
                )

            # BB Liquid Metal Breeder !
            if self.data.fwbs.i_blkt_dual_coolant > 0:
                po.osubhd(self.outfile, "Breeding Blanket (breeder): ")

                po.ovarre(
                    self.outfile,
                    "Blanket liquid breeder type (0=PbLi, 1=Li)",
                    "(i_blkt_liquid_breeder_type)",
                    self.data.fwbs.i_blkt_liquid_breeder_type,
                )
                if self.data.fwbs.i_blkt_dual_coolant == 2:
                    po.ocmmnt(self.outfile, "Dual-coolant BB, i.e. self-cooled breeder.")
                    po.ovarre(
                        self.outfile,
                        "Inlet temperature of blanket liquid breeder (K)",
                        "(inlet_temp_liq)",
                        self.data.fwbs.inlet_temp_liq,
                    )
                    po.ovarre(
                        self.outfile,
                        "Outlet temperature of blanket liquid breeder (K)",
                        "(outlet_temp_liq)",
                        self.data.fwbs.outlet_temp_liq,
                    )
                    po.ovarre(
                        self.outfile,
                        "Blanket liquid breeder pressure (Pa)",
                        "(blpressure_liq)",
                        self.data.fwbs.blpressure_liq,
                    )
                else:
                    po.ocmmnt(
                        self.outfile,
                        "single-coolant BB, breeder circulated for tritium extraction.",
                    )

                po.ovarre(
                    self.outfile,
                    "Blanket liquid breeder mass flow rate (kg/s)",
                    "(mfblkt_liq)",
                    self.data.blanket.mfblkt_liq,
                    "OP ",
                )

            # Pumping Power
            po.osubhd(self.outfile, "Mechanical pumping power: ")

            if (
                self.data.fwbs.i_fw_blkt_shared_coolant
                == FWBlktCoolantLoopTypes.SEPARATE_LOOPS
            ):
                po.ovarre(
                    self.outfile,
                    "Mechanical pumping power for FW (MW)",
                    "(p_fw_coolant_pump_mw)",
                    self.data.heat_transport.p_fw_coolant_pump_mw,
                    "OP ",
                )
                po.ovarre(
                    self.outfile,
                    "Mechanical pumping power for blanket (primary) coolant (MW)",
                    "(p_blkt_coolant_pump_mw)",
                    self.data.heat_transport.p_blkt_coolant_pump_mw,
                    "OP ",
                )
            if self.data.fwbs.i_blkt_dual_coolant > 0:
                po.ovarre(
                    self.outfile,
                    "Mechanical pumping power for blanket liquid breeder (MW)",
                    "(p_blkt_breeder_pump_mw)",
                    self.data.heat_transport.p_blkt_breeder_pump_mw,
                    "OP ",
                )
            po.ovarre(
                self.outfile,
                "Total mechanical pumping power for FW and blanket (MW)",
                "(p_fw_blkt_coolant_pump_mw)",
                self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
                "OP ",
            )
            if self.data.fwbs.i_blkt_dual_coolant > 0:
                po.ovarre(
                    self.outfile,
                    "Total mechanical pumping power for FW, "
                    "blanket and liquid metal breeder(MW)",
                    "(htpmw_blkt_tot)",
                    self.data.heat_transport.htpmw_blkt_tot,
                    "OP ",
                )
            po.ovarre(
                self.outfile,
                "Pumping power for divertor (MW)",
                "(p_div_coolant_pump_mw)",
                self.data.heat_transport.p_div_coolant_pump_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Pumping power for shield and vacuum vessel (MW)",
                "(p_shld_coolant_pump_mw)",
                self.data.heat_transport.p_shld_coolant_pump_mw,
                "OP ",
            )

    def total_pressure_drop(
        self,
        output: bool,
        icoolpump: int,
        vel_coolant: float,
        len_pipe: float,
        n_pipe_90_deg_bends: int,
        n_pipe_180_deg_bends: int,
        den_coolant: float,
        visc_coolant_dynamic: float,
        coolant_electrical_conductivity: float,
        pol_channel_length: float,
        nopolchan: int,
        label: str,
    ) -> tuple[float, CoolantFrictionLossParameters]:
        """Calculate the total pressure drop (Pa) for coolant flow in the first wall
        (FW) and breeding blanket (BZ).

        This includes frictional losses and, for liquid breeder coolants,
        magnetohydrodynamic (MHD) losses.

        Parameters
        ----------
        output :
            Whether to write output to file.
        icoolpump :
            Switch for coolant type (1=primary He/H2O, 2=secondary PbLi/Li).
        vel_coolant :
            Coolant flow velocity [m/s].
        len_pipe :
            Total flow length along pipe [m].
        n_pipe_90_deg_bends :
            Number of 90 degree bends in pipe.
        n_pipe_180_deg_bends :
            Number of 180 degree bends in pipe.
        den_coolant :
            Coolant density [kg/m³].
        visc_coolant_dynamic :
            Coolant dynamic viscosity [Pa s].
        coolant_electrical_conductivity :
            Coolant electrical conductivity [A V⁻¹ m⁻¹].
        pol_channel_length :
            Length of poloidal channel section [m].
        nopolchan :
            Number of poloidal channel sections.
        label :
            Description label for output.

        Returns
        -------
        tuple
            Total pressure drop [Pa] and friction loss parameters.
        """
        radius_pipe_90_deg_bend, radius_pipe_180_deg_bend = calculate_pipe_bend_radius(
            i_ps=icoolpump,
            radius_fw_channel=self.data.fwbs.radius_fw_channel,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )

        # Friction - for all coolants
        friction_params = coolant_friction_pressure_drop(
            i_ps=icoolpump,
            radius_pipe_90_deg_bend=radius_pipe_90_deg_bend,
            radius_pipe_180_deg_bend=radius_pipe_180_deg_bend,
            n_pipe_90_deg_bends=n_pipe_90_deg_bends,
            n_pipe_180_deg_bends=n_pipe_180_deg_bends,
            len_pipe=len_pipe,
            den_coolant=den_coolant,
            visc_coolant=visc_coolant_dynamic,
            vel_coolant=vel_coolant,
            roughness_channel=self.data.fwbs.roughness_fw_channel,
            radius_channel=self.data.fwbs.radius_fw_channel,
            a_bz_liq=self.data.fwbs.a_bz_liq,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )
        dpres_friction = friction_params.dpres_total

        if icoolpump == 2:
            dpres_mhd = self.liquid_breeder_mhd_pressure_drop(
                vel_coolant,
                visc_coolant_dynamic,
                coolant_electrical_conductivity,
                pol_channel_length,
                nopolchan,
                label,
                output=output,
            )
        else:
            dpres_mhd = 0

        # Total pressure drop (Pa)
        dpres_total = dpres_friction + dpres_mhd

        return dpres_total, friction_params

    def liquid_breeder_mhd_pressure_drop(
        self,
        vel: float,
        vsc: float,
        conduct_liq: float,
        l_channel: float,
        num_pol: int,
        label: str,
        output: bool = False,
    ):
        """Calculates the pressure drop in a liquid metal flow channel
        due to MHD effects.
        The total pressure drop is the sum of contributions.
        This is only used for secondary coolant/breeder so rectangular flow
        channels are assumed.



        Parameters
        ----------
        vel :
            Liquid metal coolant/breeder flow velocity [m/s].
        vsc :
            Liquid metal visosity.
        conduct_liq :
            Liquid metal conductivity.
        l_channel :
            Length long poloidal sections of channel.
        num_pol :
            Number long poloidal sections of channel.
        label :
            Description of calculation.
        output : bool
             (Default value = False).

        References
        ----------
        [Miy1986]   Miyazaki et al. (1986), Magneto-Hydro-Dynamic
        Pressure Drop of Lithium
        Flow in Rectangular Ducts, Fusion Technology, 10:3P2A, 830-836,
        DOI: 10.13182/FST10-830

        [Mal1995]   Malang and Mattas (1995), Comparison of lithium and the eutectic
        lead-lithium alloy, two candidate liquid metal breeder materials
        for self-cooled blankets, Fusion Engineering and Design 27, 399-406

        [Iba2013]   Ibano et al (2013), neutronics and pumping power analysis on the
        Tokamak reactor for the fusion-biomass hybrid concept,
        Fusion Engineering and Design, 88

        [Sho2018]   Shoki et al (2018), MHD pressure drop measurement of PbLi flow
        in double-bended pipe, Fusion Engineering and Design, 136, 17-23

        [Klu2019]   Kluber et al. (2019), Numerical simulations of 3D magnetohydrodynamic
        flows in dual-coolant lead lithium blankets, Fusion Engineering and Design,
        146, 684-687

        [Sua2021]   MHD effects in geometrical sigularities on high velocity breeding
        blanket designs. Part II, ENR-PRD.BB-T007-D002, EFDA_D_2PDT9U.
        Also, see asssociated paper: Suarez et al. (2021), On the use of CFD
        to obtain head loss coefficients in hydraulic systems and it's appliaction
        to liquid metal flows in nuclear fusion reactor blankets, Plasma. Phys.
        Control fusion, 63, 124002

        """
        # Magnetic field strength in IB or OB blanket (label resolved here)
        if label == "Inboard blanket breeder liquid":
            b_mag = self.data.fwbs.b_mag_blkt[0]  # IB
        if label == "Outboard blanket breeder liquid":
            b_mag = self.data.fwbs.b_mag_blkt[1]  # OB

        # Half-widths
        # N.B. a_bz_liq (width in the toroidal direction) is in B direction
        half_wth_a = self.data.fwbs.a_bz_liq * 0.5
        half_wth_b = self.data.fwbs.b_bz_liq * 0.5

        # Channel type switch resolved here (1 = perfectly insulating FCIs,
        # otherwise thin conducting walls); only the selected kernel is evaluated
        if self.data.fwbs.i_blkt_liquid_breeder_channel_type != 1:
            # Thin conducting walls [Miy1986]
            mhd_pressure_drop = _mhd_pressure_drop_thin_conducting_walls(
                vel=vel,
                conduct_liq=conduct_liq,
                b_mag=b_mag,
                l_channel=l_channel,
                half_wth_a=half_wth_a,
                half_wth_b=half_wth_b,
                wall_conductance_thickness=(
                    self.data.fwbs.bz_channel_conduct_liq
                    * self.data.fwbs.th_wall_secondary
                ),
            )
        else:
            # Perfectly insulating FCI [Mal1995]
            mhd_pressure_drop = _mhd_pressure_drop_insulating_fci(
                vel=vel,
                vsc=vsc,
                conduct_liq=conduct_liq,
                b_mag=b_mag,
                l_channel=l_channel,
                half_wth_a=half_wth_a,
            )

        # Total (Pa): num_pol long poloidal sections
        liquid_breeder_pressure_drop_mhd = num_pol * mhd_pressure_drop

        if output:
            po.osubhd(
                self.outfile,
                f"Liquid metal breeder/coolant MHD pressure drop for {label}",
            )

            if self.data.fwbs.i_blkt_liquid_breeder_channel_type == 0:
                po.ocmmnt(
                    self.outfile,
                    "Flow channels have thin conducting walls "
                    "(i_blkt_liquid_breeder_channel_type==0)",
                )
                po.ovarre(
                    self.outfile,
                    "Wall conductance (A V-1 m-1)",
                    "(bz_channel_conduct_liq)",
                    self.data.fwbs.bz_channel_conduct_liq,
                    "OP ",
                )
            elif self.data.fwbs.i_blkt_liquid_breeder_channel_type == 2:
                po.ocmmnt(
                    self.outfile,
                    "Flow Channel Inserts (FCIs) used "
                    "(i_blkt_liquid_breeder_channel_type==2)",
                )
                po.ovarre(
                    self.outfile,
                    "FCI conductance (A V-1 m-1)",
                    "(bz_channel_conduct_liq)",
                    self.data.fwbs.bz_channel_conduct_liq,
                    "OP ",
                )
            else:
                po.ocmmnt(
                    self.outfile,
                    "Flow Channel Inserts - assumed perfect insulator "
                    "(i_blkt_liquid_breeder_channel_type==1)",
                )

            po.ovarre(
                self.outfile,
                "Length of long poloidal secion of channel (m)",
                "(l_channel)",
                l_channel,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Number of long poloidal secions of channel",
                "(num_pol)",
                num_pol,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "MHD pressure drop (Pa)",
                "(liquid_breeder_pressure_drop_mhd)",
                liquid_breeder_pressure_drop_mhd,
                "OP ",
            )

        return liquid_breeder_pressure_drop_mhd

    def output_outboard_blkt_pumping_variables(self):
        """Output the outboard blanket pumping variables to the output file."""
        po.oheadr(self.outfile, "Outboard Blanket pumping variables")

        po.ovarre(
            self.outfile,
            "Outboard blanket coolant channel length (radial direction) (m)",
            "(len_blkt_outboard_coolant_channel_radial)",
            self.data.blanket.len_blkt_outboard_coolant_channel_radial,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Outboard blanket coolant channel length (poloidal direction) (m)",
            "(len_blkt_outboard_segment_poloidal)",
            self.data.blanket.len_blkt_outboard_segment_poloidal,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Number of outboard blanket coolant sections in the radial direction",
            "(n_blkt_outboard_module_coolant_sections_radial)",
            self.data.fwbs.n_blkt_outboard_module_coolant_sections_radial,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Number of outboard blanket coolant sections in the poloidal direction",
            "(n_blkt_outboard_module_coolant_sections_poloidal)",
            self.data.fwbs.n_blkt_outboard_module_coolant_sections_poloidal,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total length of outboard blanket coolant channel straight sections (m)",
            "(len_blkt_outboard_channel_total)",
            self.data.blanket.len_blkt_outboard_channel_total,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Pressure drop for straight sections of outboard blanket (Pa)",
            "(dpres_blkt_outboard_coolant_channel_straight_total)",
            self.data.blanket.dpres_blkt_outboard_coolant_channel_straight_total,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Pressure drop for 90° bends of outboard blanket (Pa)",
            "(dpres_blkt_outboard_coolant_channel_90_bend)",
            self.data.blanket.dpres_blkt_outboard_coolant_channel_90_bend,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total pressure drop for 90° bends of outboard blanket (Pa)",
            "(dpres_blkt_outboard_coolant_channel_90_bends_total)",
            self.data.blanket.dpres_blkt_outboard_coolant_channel_90_bends_total,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Pressure drop for 180° bends of outboard blanket (Pa)",
            "(dpres_blkt_outboard_coolant_channel_180_bend)",
            self.data.blanket.dpres_blkt_outboard_coolant_channel_180_bend,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total pressure drop for 180° bends of outboard blanket (Pa)",
            "(dpres_blkt_outboard_coolant_channel_180_bends_total)",
            self.data.blanket.dpres_blkt_outboard_coolant_channel_180_bends_total,
            "OP ",
        )

        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total pressure drop for all bends (Pa)",
            "(dpres_blkt_outboard_bends_total)",
            self.data.blanket.dpres_blkt_outboard_bends_total,
            "OP ",
        )

        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Reynolds number of outboard blanket coolant",
            "(reynolds_blkt_outboard_coolant)",
            self.data.blanket.reynolds_blkt_outboard_coolant,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Darcy friction factor of outboard blanket coolant",
            "(darcy_frict_blkt_outboard_coolant)",
            self.data.blanket.darcy_frict_blkt_outboard_coolant,
            "OP ",
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Pressure drop coefficient for straight sections of outboard blanket",
            "(f_straight_blkt_outboard_coolant)",
            self.data.blanket.f_straight_blkt_outboard_coolant,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Total length of straight sections of outboard blanket coolant channels (m)",
            "(len_blkt_outboard_coolant_channel_straight_total)",
            self.data.blanket.len_blkt_outboard_coolant_channel_straight_total,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Pressure drop coefficient for 90° bends in outboard blanket",
            "(f_elbow_blkt_outboard_90_bend)",
            self.data.blanket.f_elbow_blkt_outboard_90_bend,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Pressure drop coefficient for 180° bends in outboard blanket",
            "(f_elbow_blkt_outboard_180_bend)",
            self.data.blanket.f_elbow_blkt_outboard_180_bend,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Mass flow rate of outboard blanket coolant (kg/s)",
            "(mflow_blkt_outboard_coolant)",
            self.data.blanket.mflow_blkt_outboard_coolant,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Mass flow rate of outboard blanket coolant in single channel (kg/s)",
            "(mflow_blkt_outboard_coolant_channel)",
            self.data.blanket.mflow_blkt_outboard_coolant_channel,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Velocity of outboard blanket coolant in single channel (m/s)",
            "(vel_blkt_outboard_coolant)",
            self.data.blanket.vel_blkt_outboard_coolant,
            "OP ",
        )

    def output_inboard_blkt_pumping_variables(self):
        """Output the inboard blanket pumping variables to the output file."""
        po.oheadr(self.outfile, "Inboard Blanket pumping variables")

        po.ovarre(
            self.outfile,
            "Inboard blanket coolant channel length (radial direction) (m)",
            "(len_blkt_inboard_coolant_channel_radial)",
            self.data.blanket.len_blkt_inboard_coolant_channel_radial,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Inboard blanket coolant channel length (poloidal direction) (m)",
            "(len_blkt_inboard_segment_poloidal)",
            self.data.blanket.len_blkt_inboard_segment_poloidal,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Number of inboard blanket coolant sections in the radial direction",
            "(n_blkt_inboard_module_coolant_sections_radial)",
            self.data.fwbs.n_blkt_inboard_module_coolant_sections_radial,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Number of inboard blanket coolant sections in the poloidal direction",
            "(n_blkt_inboard_module_coolant_sections_poloidal)",
            self.data.fwbs.n_blkt_inboard_module_coolant_sections_poloidal,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total length of inboard blanket coolant channel straight sections (m)",
            "(len_blkt_inboard_channel_total)",
            self.data.blanket.len_blkt_inboard_channel_total,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Pressure drop for straight sections of inboard blanket (Pa)",
            "(dpres_blkt_inboard_coolant_channel_straight_total)",
            self.data.blanket.dpres_blkt_inboard_coolant_channel_straight_total,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Pressure drop for 90° bends of inboard blanket (Pa)",
            "(dpres_blkt_inboard_coolant_channel_90_bend)",
            self.data.blanket.dpres_blkt_inboard_coolant_channel_90_bend,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total pressure drop for 90° bends of inboard blanket (Pa)",
            "(dpres_blkt_inboard_coolant_channel_90_bends_total)",
            self.data.blanket.dpres_blkt_inboard_coolant_channel_90_bends_total,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Pressure drop for 180° bends of inboard blanket (Pa)",
            "(dpres_blkt_inboard_coolant_channel_180_bend)",
            self.data.blanket.dpres_blkt_inboard_coolant_channel_180_bend,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total pressure drop for 180° bends of inboard blanket (Pa)",
            "(dpres_blkt_inboard_coolant_channel_180_bends_total)",
            self.data.blanket.dpres_blkt_inboard_coolant_channel_180_bends_total,
            "OP ",
        )

        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total pressure drop for all bends (Pa)",
            "(dpres_blkt_inboard_bends_total)",
            self.data.blanket.dpres_blkt_inboard_bends_total,
            "OP ",
        )

        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Reynolds number of inboard blanket coolant",
            "(reynolds_blkt_inboard_coolant)",
            self.data.blanket.reynolds_blkt_inboard_coolant,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Darcy friction factor of inboard blanket coolant",
            "(darcy_frict_blkt_inboard_coolant)",
            self.data.blanket.darcy_frict_blkt_inboard_coolant,
            "OP ",
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Pressure drop coefficient for straight sections of inboard blanket",
            "(f_straight_blkt_inboard_coolant)",
            self.data.blanket.f_straight_blkt_inboard_coolant,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Total length of straight sections of inboard blanket coolant channels (m)",
            "(len_blkt_inboard_coolant_channel_straight_total)",
            self.data.blanket.len_blkt_inboard_coolant_channel_straight_total,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Pressure drop coefficient for 90° bends in inboard blanket",
            "(f_elbow_blkt_inboard_90_bend)",
            self.data.blanket.f_elbow_blkt_inboard_90_bend,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Pressure drop coefficient for 180° bends in inboard blanket",
            "(f_elbow_blkt_inboard_180_bend)",
            self.data.blanket.f_elbow_blkt_inboard_180_bend,
            "OP ",
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Mass flow rate of inboard blanket coolant (kg/s)",
            "(mflow_blkt_inboard_coolant)",
            self.data.blanket.mflow_blkt_inboard_coolant,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Mass flow rate of inboard blanket coolant in single channel (kg/s)",
            "(mflow_blkt_inboard_coolant_channel)",
            self.data.blanket.mflow_blkt_inboard_coolant_channel,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Velocity of inboard blanket coolant in single channel (m/s)",
            "(vel_blkt_inboard_coolant)",
            self.data.blanket.vel_blkt_inboard_coolant,
            "OP ",
        )


class OutboardBlanket(BlanketLibrary):
    """Outboard blanket routines"""

    def calculate_basic_geometry(self):
        """Calculate basic outboard blanket geometry"""
        self.component_volumes()

        self.data.fwbs.radius_blkt_channel = _channel_radius_from_diameter(
            pipe_hydraulic_diameter(
                i_channel_shape=1,
                radius_fw_channel=self.data.fwbs.radius_fw_channel,
                a_bz_liq=self.data.fwbs.a_bz_liq,
                b_bz_liq=self.data.fwbs.b_bz_liq,
            )
        )
        (
            self.data.fwbs.radius_blkt_channel_90_bend,
            self.data.fwbs.radius_blkt_channel_180_bend,
        ) = calculate_pipe_bend_radius(
            i_ps=1,
            radius_fw_channel=self.data.fwbs.radius_fw_channel,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )

    @staticmethod
    def blkt_outboard_poloidal_plasma_angle(
        n_divertors: int, deg_div_poloidal_plasma: float
    ) -> float:
        """Calculate the poloidal angle subtended by the outboard blanket at the
        plasma mid-plane.

        Parameters
        ----------
        n_divertors :
            Number of divertors in the design (1 or 2).
        deg_div_poloidal_plasma :
            Poloidal angle subtended by the divertor at the plasma mid-plane [degrees].

        Returns
        -------
        float
            Poloidal angle subtended by outboard blanket at plasma mid-plane [degrees].

        Raises
        ------
        ProcessValueError
            If n_divertors is not 1 or 2.
        """
        if n_divertors == 1:
            return _outboard_plasma_angle_single_null(deg_div_poloidal_plasma)
        if n_divertors == 2:
            return 180.0
        raise ProcessValueError(
            f"n_divertors = {n_divertors} is an invalid option. Only 1 or 2 divertors "
            f"are supported."
        )

    @property
    def f_deg_blkt_outboard_poloidal_plasma(self) -> float:
        """Calculate the poloidal angle subtended by the outboard blanket at the
        plasma mid-plane.
        """
        return _poloidal_angle_fraction(
            self.data.blanket.deg_blkt_outboard_poloidal_plasma
        )

    @staticmethod
    def calculate_blkt_outboard_poloidal_plasma_angle(
        rminor: float,
        dr_blkt_outboard: float,
        dz_blkt_half: float,
        dr_fw_plasma_gap_outboard: float,
        dr_fw_outboard: float,
    ) -> float:
        """Calculate the poloidal angle subtended by the outboard blanket at the
        plasma mid-plane.

        Parameters
        ----------
        rminor :
            Plasma minor radius [m].
        dr_blkt_outboard :
            Radial thickness of outboard blanket [m].
        dz_blkt_half :
            Vertical half-height of outboard blanket [m].
        dr_fw_plasma_gap_outboard :
            Outboard first wall to plasma gap [m].
        dr_fw_outboard :
            Radial thickness of outboard first wall [m].

        Returns
        -------
        deg_blkt_outboard_poloidal_plasma :
            Poloidal angle subtended by outboard blanket at plasma mid-plane [degrees].
        """
        return _outboard_plasma_angle(
            rminor,
            dr_blkt_outboard,
            dz_blkt_half,
            dr_fw_plasma_gap_outboard,
            dr_fw_outboard,
        )

    @staticmethod
    def calculate_blanket_outboard_module_geometry(
        n_blkt_outboard_modules_toroidal: int,
        rmajor: float,
        rminor: float,
        dr_fw_plasma_gap_outboard: float,
    ) -> float:
        """Calculate the mid-plane toroidal circumference and segment length of the
        outboard blanket.

        Parameters
        ----------
        n_blkt_outboard_modules_toroidal :
            Number of outboard blanket modules in the toroidal direction.
        rmajor :
            Major radius [m].
        rminor :
            Minor radius [m].
        dr_fw_plasma_gap_outboard :
            Outboard first wall to plasma gap [m].

        Returns
        -------
        float
            Length of outboard blanket segment in the toroidal direction [m].
        """
        return _toroidal_segment_length(
            n_blkt_outboard_modules_toroidal, rmajor, rminor, dr_fw_plasma_gap_outboard
        )


class InboardBlanket(BlanketLibrary):
    """Inboard blanket routines"""

    def calculate_basic_geometry(self):
        """Calculate basic inboard blanket geometry"""
        self.component_volumes()

        self.data.fwbs.radius_blkt_channel = _channel_radius_from_diameter(
            pipe_hydraulic_diameter(
                i_channel_shape=1,
                radius_fw_channel=self.data.fwbs.radius_fw_channel,
                a_bz_liq=self.data.fwbs.a_bz_liq,
                b_bz_liq=self.data.fwbs.b_bz_liq,
            )
        )
        (
            self.data.fwbs.radius_blkt_channel_90_bend,
            self.data.fwbs.radius_blkt_channel_180_bend,
        ) = calculate_pipe_bend_radius(
            i_ps=1,
            radius_fw_channel=self.data.fwbs.radius_fw_channel,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )

        self.set_blanket_module_geometry()

    @staticmethod
    def calculate_blkt_inboard_poloidal_plasma_angle(
        rminor: float, dz_blkt_half: float, dr_fw_plasma_gap_inboard: float
    ) -> float:
        """Calculate the poloidal angle subtended by the inboard blanket
        at the plasma mid-plane.

        Angle is taken from the FW surface

        Parameters
        ----------
        rminor :
            Plasma minor radius [m].
        dz_blkt_half :
            Vertical half-height of inboard blanket [m].
        dr_fw_plasma_gap_inboard :
            Inboard first wall to plasma gap [m].

        Returns
        -------
        deg_blkt_inboard_poloidal_plasma :
            Poloidal angle subtended by inboard blanket at plasma mid-plane [degrees].
        """
        return _inboard_plasma_angle(rminor, dz_blkt_half, dr_fw_plasma_gap_inboard)

    @staticmethod
    def calculate_blanket_inboard_module_geometry(
        n_blkt_inboard_modules_toroidal: int,
        rmajor: float,
        rminor: float,
        dr_fw_plasma_gap_inboard: float,
    ) -> float:
        """Calculate the mid-plane toroidal circumference and segment length
        of the inboard blanket.

        Parameters
        ----------
        n_blkt_inboard_modules_toroidal :
            Number of inboard blanket modules in the toroidal direction.
        rmajor :
            Major radius [m].
        rminor :
            Minor radius [m].
        dr_fw_plasma_gap_inboard :
            Inboard first wall to plasma gap [m].

        Returns
        -------
        float
            Length of inboard blanket segment in the toroidal direction [m].
        """
        return _toroidal_segment_length(
            n_blkt_inboard_modules_toroidal, rmajor, rminor, dr_fw_plasma_gap_inboard
        )
