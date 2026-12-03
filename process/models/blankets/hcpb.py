"""Module containing the PROCESS CCFE HCPB blanket model"""

import logging

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.coolprop_interface import FluidProperties
from process.core.exceptions import ProcessValueError
from process.models.blankets.blanket_library import InboardBlanket, OutboardBlanket
from process.models.engineering.ivc_functions import (
    calculate_pipe_bend_radius,
    pumping_powers_as_fractions,
)
from process.models.engineering.pumping import CoolantType, pipe_hydraulic_diameter
from process.models.power import PumpingPowerModelTypes
from process.models.tfcoil.base import TFConductorModel

logger = logging.getLogger(__name__)


# Numerical kernels
# -----------------
# Module-level, stateless functions taking resolved numerical operands and
# returning results. Model selectors (IntEnum / configuration switches), state
# reads and writes, logging, output and exceptions stay in the CCFE_HCPB adapters.


def _cp_shield_top_radius(rmajor, rminor, triang, dr_fw_plasma_gap_inboard):
    """Inboard shield outer radius at the top of the centrepost [m].

    The maximum shield radius is assumed to be at the X-point.

    Parameters
    ----------
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    triang :
        Plasma triangularity [-].
    dr_fw_plasma_gap_inboard :
        Inboard first wall to plasma gap [m].

    Returns
    -------
    float
        Inboard shield outer radius at the top of the CP [m].
    """
    return rmajor - rminor * triang - 3 * dr_fw_plasma_gap_inboard


def _st_cp_angle_fraction(z_cp_top, r_cp_mid, r_cp_top, rmajor):
    """Estimate the CP angular solid angle coverage fraction.

    Equation (1-3) from
    ref : P. Guest THE-REVIEW OF SCIENTIFIC INSTRUMENTS, vol 32, n 2 (1960)
    Initial, but undocumented calculation kept as commented section
    without any talor expansion approximation

    Parameters
    ----------
    z_cp_top :
        Centrepost shield half height [m]
    r_cp_top :
        Centrepost top radius [m]
    r_cp_mid :
        Centrepost mid-plane radius [m]
    rmajor :
        Plasma major radius [m]

    Returns
    -------
    type
        Solid angle fraction covered by the CP [-]
    """
    n_integral = 10

    # Initial calculation
    # -------------------
    # Kept as commented section for documentation
    # ! Fraction of neutrons that hit the centre post neutronic shield
    # f_geom_cp = cphalflen / sqrt(cphalflen**2 + (rmajor-r_cp_outer)**2 ) &
    #           * atan(r_cp_outer/(rmajor-r_cp_outer) )/pi
    # -------------------

    # Major radius normalised to the CP average radius [-]
    rho_maj = 2.0 * rmajor / (r_cp_mid + r_cp_top)

    # Average CP extent in the toroidal plane [rad]
    phy_cp = np.arcsin(1.0 / rho_maj)

    # toroidal plane infinitesimal angle used in the integral [rad]
    d_phy_cp = phy_cp / n_integral

    # CP solid angle integral using trapezoidal method
    phy_cp_calc = 0.0
    cp_sol_angle = 0.0

    for _ in range(n_integral):
        # Little tricks to avoild NaNs due to rounding
        int_calc_3 = 1.0 - rho_maj**2 * np.sin(phy_cp_calc) ** 2
        int_calc_3 = max(int_calc_3, 0.0)

        int_calc_1 = 1.0 / np.sqrt(
            z_cp_top**2 + (rho_maj * np.cos(phy_cp_calc) - np.sqrt(int_calc_3)) ** 2
        )

        phy_cp_calc += d_phy_cp

        # Little tricks to avoild NaNs due to rounding
        int_calc_3 = 1.0 - rho_maj**2 * np.sin(phy_cp_calc) ** 2
        int_calc_3 = max(int_calc_3, 0.0)

        int_calc_2 = 1.0 / np.sqrt(
            z_cp_top**2 + (rho_maj * np.cos(phy_cp_calc) - np.sqrt(int_calc_3)) ** 2
        )

        cp_sol_angle += d_phy_cp * 0.5 * (int_calc_1 + int_calc_2)

    cp_sol_angle = cp_sol_angle * 4.0 * z_cp_top

    # Solid angle fraction covered by the CP (OUTPUT) [-]
    return 0.25 * cp_sol_angle / np.pi


def _cp_neutron_flux_superconducting(p_neutron_total_mw, sh_width, rmajor):
    """Fast neutron (E > 0.1 MeV) flux at a superconducting centrepost TF [m^-2.s^-1].

    Parameters
    ----------
    p_neutron_total_mw :
        neutron fusion power [MW]
    sh_width :
        Neutron shield width [m]
    rmajor :
        Plasma major radius [m]

    Returns
    -------
    float
        CP fast neutron flux (E > 0.1 MeV) [m^-2.s^-1].
    """
    # Fraction of fast neutrons originating from the outer wall reflection [-]
    f_neut_flux_out_wall = 1

    # Tungsten density may vary with different manufacturing processes.
    f_wc_density = 2

    # Fraction of steel structures
    f_steel_struct = 0.1

    # Effecting shield width, removing steel structures
    sh_width_eff = sh_width * (1.0 - f_steel_struct)

    # Fit [10^{-13}.cm^{-2}]
    neut_flux_cp = 5.835 * np.exp(-15.392 * sh_width_eff) + 39.70 * (
        sh_width_eff / rmajor
    ) * np.exp(-24.722 * sh_width_eff)

    # Units conversion [10^{-13}.cm^{-2}] -> [m^{-2}]
    neut_flux_cp *= 1.0e17

    # Scaling to the actual plasma neutron power
    return (
        f_wc_density * f_neut_flux_out_wall * neut_flux_cp * (p_neutron_total_mw / 800)
    )


def _cp_nuclear_heating_aluminium(pneut, sh_width):
    """Nuclear heating of an aluminium centrepost TF and its shield [MW].

    Parameters
    ----------
    pneut :
        14 MeV plasma neutron power generated by the plasma [MW]
    sh_width :
        Thickness of the centrepost neutron shield [m]

    Returns
    -------
    tuple[float, float, float]
        Nuclear heat deposited in the centrepost TF [MW], nuclear heat deposited
        in the centrepost shield [MW], total centrepost nuclear heat [MW].
    """
    # Fraction of steel structures
    f_steel_struct = 0.1

    # Steel support structure effective WC shield thickness reduction
    sh_width_eff = sh_width * (1 - f_steel_struct)

    # Aluminium CP
    # ------------
    # From Pfus = 1 GW ST MCNP neutronic calculations assuming
    # Tungsten carbide with 13% water cooling fraction
    pnuc_cp_tf = (pneut / 800) * np.exp(3.882 - 16.69 * sh_width_eff)

    # WARINING, this is an extraoilation from TF heat ...
    # DO NOT TRUST THIS VALUE !!
    p_cp_shield_nuclear_heat_mw = (pneut / 800.0) * np.exp(3.882) - pnuc_cp_tf
    # ------------

    # Total CP nuclear heat [MW]
    pnuc_cp = pnuc_cp_tf + p_cp_shield_nuclear_heat_mw

    return pnuc_cp_tf, p_cp_shield_nuclear_heat_mw, pnuc_cp


def _cp_winding_pack_heating_copper_sc(pneut, sh_width, rmajor):
    """Gamma and neutron heating of the copper or superconducting CP winding pack [MW].

    Parameters
    ----------
    pneut :
        14 MeV plasma neutron power generated by the plasma [MW]
    sh_width :
        Thickness of the centrepost neutron shield [m]
    rmajor :
        Plasma major radius [m]

    Returns
    -------
    tuple[float, float]
        Winding pack gamma heating [MW] and winding pack neutron heating [MW],
        scaled to the plasma neutron power and the outer wall reflection.
    """
    # Outer wall reflection TF nuclear heating enhancement factor [-]
    f_pnuc_cp_tf = 1

    # Fraction of steel structures
    f_steel_struct = 0.1

    # Steel support structure effective WC shield thickness reduction
    sh_width_eff = sh_width * (1 - f_steel_struct)

    # MCNP calculations made with a TF magnet model with very large WP
    # so the TF is mostly copper, making the calculation also valid for
    # Copper TF centrepost
    # This subroutine uses an shielding length per decade
    # (/10 drop in neutron heating)
    # of 15.5 cm, within to the "15 - 16 cm" of Menard et al. 2016.
    # (This is an e-folding lenth of 6.72 cm.)

    # Nuclear powers fits for a 800 MW plasma neutron source
    # ***
    # Nuclear power deposited in the CP winding pack by gammas [MW]
    pnuc_cp_wp_gam = 16.3 * np.exp(-14.63 * sh_width_eff) + 143.08 * sh_width_eff * (
        sh_width / rmajor
    ) * np.exp(-21.747 * sh_width_eff)

    # Nuclear power deposited in the CP winding pack by neutrons [MW]
    pnuc_cp_wp_n = 1.403 * np.exp(-16.535 * sh_width_eff) + 3.812 * sh_width_eff * (
        sh_width / rmajor
    ) * np.exp(-23.631 * sh_width_eff)

    # Fit generalisation
    # ***
    # Correction for the actual 14 MeV plasma neutron power
    pnuc_cp_wp_gam = (pneut / 800) * pnuc_cp_wp_gam
    pnuc_cp_wp_n = (pneut / 800) * pnuc_cp_wp_n

    # Correction for neutron reflected by the outer wall hitting the CP
    pnuc_cp_wp_gam = f_pnuc_cp_tf * pnuc_cp_wp_gam
    pnuc_cp_wp_n = f_pnuc_cp_tf * pnuc_cp_wp_n
    return pnuc_cp_wp_gam, pnuc_cp_wp_n


def _cp_case_heating_copper_sc(pneut, sh_width, rmajor):
    """Gamma and neutron heating of the copper or superconducting CP steel case [MW].

    Parameters
    ----------
    pneut :
        14 MeV plasma neutron power generated by the plasma [MW]
    sh_width :
        Thickness of the centrepost neutron shield [m]
    rmajor :
        Plasma major radius [m]

    Returns
    -------
    tuple[float, float]
        Steel case gamma heating [MW] and steel case neutron heating [MW],
        scaled to the plasma neutron power and the outer wall reflection.
    """
    # Outer wall reflection TF nuclear heating enhancement factor [-]
    f_pnuc_cp_tf = 1

    # Fraction of steel structures
    f_steel_struct = 0.1

    # Steel support structure effective WC shield thickness reduction
    sh_width_eff = sh_width * (1 - f_steel_struct)

    # Nuclear power deposited in the CP steel case by gammas [MW]
    pnuc_cp_case_gam = 1.802 * np.exp(-13.993 * sh_width_eff) + 38.592 * sh_width * (
        sh_width_eff / rmajor
    ) * np.exp(-27.051 * sh_width_eff)

    # Nuclear power deposited in the CP steel case by neutrons [MW]
    pnuc_cp_case_n = 0.158 * np.exp(-55.046 * sh_width_eff) + 2.0742 * sh_width_eff * (
        sh_width / rmajor
    ) * np.exp(-24.401 * sh_width_eff)

    # Fit generalisation
    # ***
    # Correction for the actual 14 MeV plasma neutron power
    pnuc_cp_case_gam = (pneut / 800) * pnuc_cp_case_gam
    pnuc_cp_case_n = (pneut / 800) * pnuc_cp_case_n

    # Correction for neutron reflected by the outer wall hitting the CP
    pnuc_cp_case_gam = f_pnuc_cp_tf * pnuc_cp_case_gam
    pnuc_cp_case_n = f_pnuc_cp_tf * pnuc_cp_case_n
    return pnuc_cp_case_gam, pnuc_cp_case_n


def _cp_tf_nuclear_heating_copper_superconducting(pneut, sh_width, rmajor):
    """Nuclear heating of a copper or superconducting centrepost TF [MW].

    Parameters
    ----------
    pneut :
        14 MeV plasma neutron power generated by the plasma [MW]
    sh_width :
        Thickness of the centrepost neutron shield [m]
    rmajor :
        Plasma major radius [m]

    Returns
    -------
    float
        Nuclear heat deposited in the centrepost TF [MW].
    """
    # Tungsten density may vary with different manufacturing processes.
    f_wc_density = 2

    pnuc_cp_wp_gam, pnuc_cp_wp_n = _cp_winding_pack_heating_copper_sc(
        pneut, sh_width, rmajor
    )
    pnuc_cp_case_gam, pnuc_cp_case_n = _cp_case_heating_copper_sc(
        pneut, sh_width, rmajor
    )

    # TF nuclear heat [MW]
    pnuc_cp_tf = pnuc_cp_wp_gam + pnuc_cp_wp_n + pnuc_cp_case_gam + pnuc_cp_case_n

    # Tungsten density correction
    pnuc_cp_tf *= f_wc_density
    return pnuc_cp_tf


def _cp_shield_nuclear_heating_copper_superconducting(pneut, sh_width):
    """Nuclear heating of a copper or superconducting centrepost shield [MW].

    Parameters
    ----------
    pneut :
        14 MeV plasma neutron power generated by the plasma [MW]
    sh_width :
        Thickness of the centrepost neutron shield [m]

    Returns
    -------
    float
        Nuclear heat deposited in the centrepost shield [MW].
    """
    # Outer wall reflection shield nuclear heating enhancement factor [-]
    f_pnuc_cp_sh = 1.7

    # Fraction of steel structures
    f_steel_struct = 0.1

    # Steel support structure effective WC shield thickness reduction
    sh_width_eff = sh_width * (1 - f_steel_struct)

    # Nuclear power density deposited in the
    # tungsten carbide shield by photons [MW]
    pnuc_cp_sh_gam = sh_width_eff * (
        596 * np.exp(-4.130 * sh_width_eff) + 90.586 * np.exp(0.6837 * sh_width_eff)
    )

    # Nuclear power density deposited in the
    # tungsten carbide shield by neutrons [MW]
    pnuc_cp_sh_n = sh_width_eff * (
        202.10 * np.exp(-10.533 * sh_width_eff) + 80.510 * np.exp(-0.9801 * sh_width_eff)
    )

    # Correction for the actual 14 MeV plasma neutron power
    pnuc_cp_sh_gam = (pneut / 800) * pnuc_cp_sh_gam
    pnuc_cp_sh_n = (pneut / 800) * pnuc_cp_sh_n

    # Correction for neutron reflected by the outer wall hitting the CP
    pnuc_cp_sh_gam = f_pnuc_cp_sh * pnuc_cp_sh_gam
    pnuc_cp_sh_n = f_pnuc_cp_sh * pnuc_cp_sh_n

    # Shield nuclear heat [MW]
    return pnuc_cp_sh_gam + pnuc_cp_sh_n


def _cp_nuclear_heating_copper_superconducting(pneut, sh_width, rmajor):
    """Nuclear heating of a copper or superconducting centrepost and its shield [MW].

    Parameters
    ----------
    pneut :
        14 MeV plasma neutron power generated by the plasma [MW]
    sh_width :
        Thickness of the centrepost neutron shield [m]
    rmajor :
        Plasma major radius [m]

    Returns
    -------
    tuple[float, float, float]
        Nuclear heat deposited in the centrepost TF [MW], nuclear heat deposited
        in the centrepost shield [MW], total centrepost nuclear heat [MW].
    """
    pnuc_cp_tf = _cp_tf_nuclear_heating_copper_superconducting(pneut, sh_width, rmajor)
    p_cp_shield_nuclear_heat_mw = _cp_shield_nuclear_heating_copper_superconducting(
        pneut, sh_width
    )

    # Total CP nuclear heat [MW]
    pnuc_cp = pnuc_cp_tf + p_cp_shield_nuclear_heat_mw

    return pnuc_cp_tf, p_cp_shield_nuclear_heat_mw, pnuc_cp


def _total_nuclear_heating_sector_mw(p_fw_mw, p_blkt_mw, p_shld_mw, p_tf_mw):
    """Total nuclear power deposited in the blanket sector [MW].

    Parameters
    ----------
    p_fw_mw :
        Nuclear heating in the first wall [MW].
    p_blkt_mw :
        Nuclear heating in the blanket [MW].
    p_shld_mw :
        Nuclear heating in the shield [MW].
    p_tf_mw :
        Nuclear heating in the TF coils [MW].

    Returns
    -------
    float
        Total nuclear power deposited in the blanket sector [MW].
    """
    return p_fw_mw + p_blkt_mw + p_shld_mw + p_tf_mw


def _blanket_solid_angle_fraction(n_divertors, f_ster_div_single, f_geom_cp):
    """Solid angle fraction taken by the breeding blankets and shields [-].

    Parameters
    ----------
    n_divertors :
        Number of divertors [-].
    f_ster_div_single :
        Solid angle fraction taken by one divertor [-].
    f_geom_cp :
        Solid angle fraction taken by the centrepost [-].

    Returns
    -------
    float
        Solid angle fraction of the breeding blankets and shields [-].
    """
    return 1 - n_divertors * f_ster_div_single - f_geom_cp


def _normalised_heating_mw(
    p_component_mw,
    pnuc_tot_blk_sector,
    f_p_blkt_multiplication,
    f_geom_blanket,
    p_neutron_total_mw,
):
    """Nuclear heating of a component normalised to the neutron power [MW].

    Parameters
    ----------
    p_component_mw :
        Raw nuclear heating of the component [MW].
    pnuc_tot_blk_sector :
        Total nuclear power deposited in the blanket sector [MW].
    f_p_blkt_multiplication :
        Energy multiplication factor of the blanket [-].
    f_geom_blanket :
        Solid angle fraction of the breeding blankets and shields [-].
    p_neutron_total_mw :
        Neutron fusion power [MW].

    Returns
    -------
    float
        Normalised nuclear heating of the component [MW].
    """
    return (
        (p_component_mw / pnuc_tot_blk_sector)
        * f_p_blkt_multiplication
        * f_geom_blanket
        * p_neutron_total_mw
    )


def _tf_normalised_heating_mw(
    p_tf_mw,
    pnuc_tot_blk_sector,
    f_p_blkt_multiplication,
    f_geom_blanket,
    p_neutron_total_mw,
    pnuc_cp_tf,
):
    """Normalised TF coil nuclear heating including the centrepost TF heat [MW].

    Parameters
    ----------
    p_tf_mw :
        Raw nuclear heating of the TF coils [MW].
    pnuc_tot_blk_sector :
        Total nuclear power deposited in the blanket sector [MW].
    f_p_blkt_multiplication :
        Energy multiplication factor of the blanket [-].
    f_geom_blanket :
        Solid angle fraction of the breeding blankets and shields [-].
    p_neutron_total_mw :
        Neutron fusion power [MW].
    pnuc_cp_tf :
        Centrepost TF nuclear heating [MW].

    Returns
    -------
    float
        Normalised TF coil nuclear heating [MW].
    """
    return (
        _normalised_heating_mw(
            p_tf_mw,
            pnuc_tot_blk_sector,
            f_p_blkt_multiplication,
            f_geom_blanket,
            p_neutron_total_mw,
        )
        + pnuc_cp_tf
    )


def _cp_shield_heating_mw(f_geom_cp, p_neutron_total_mw, pnuc_cp_tf):
    """Nuclear power deposited in the centrepost shield [MW].

    Parameters
    ----------
    f_geom_cp :
        Solid angle fraction taken by the centrepost [-].
    p_neutron_total_mw :
        Neutron fusion power [MW].
    pnuc_cp_tf :
        Centrepost TF nuclear heating [MW].

    Returns
    -------
    float
        Nuclear power deposited in the centrepost shield [MW].
    """
    return f_geom_cp * p_neutron_total_mw - pnuc_cp_tf


def _blanket_multiplication_mw(
    f_p_blkt_multiplication, f_geom_blanket, p_neutron_total_mw
):
    """Nuclear power added by the blanket energy multiplication [MW].

    Parameters
    ----------
    f_p_blkt_multiplication :
        Energy multiplication factor of the blanket [-].
    f_geom_blanket :
        Solid angle fraction of the breeding blankets and shields [-].
    p_neutron_total_mw :
        Neutron fusion power [MW].

    Returns
    -------
    float
        Blanket multiplication power [MW].
    """
    return (f_p_blkt_multiplication - 1) * f_geom_blanket * p_neutron_total_mw


def _fw_coolant_void_fraction(radius_fw_channel, dx_fw_module, dr_fw_inboard):
    """Void fraction of the first wall coolant channels [-].

    Parameters
    ----------
    radius_fw_channel :
        First wall coolant channel radius [m].
    dx_fw_module :
        First wall module width [m].
    dr_fw_inboard :
        Inboard first wall thickness [m].

    Returns
    -------
    float
        First wall coolant void fraction [-].
    """
    return np.pi * radius_fw_channel**2 / (dx_fw_module * dr_fw_inboard)


def _armour_smeared_density(vffwm):
    """Smeared density of the tungsten armour with He coolant voids [kg/m^3].

    Gaseous He coolant in armour, FW & blanket: He mass is neglected.

    Parameters
    ----------
    vffwm :
        Mean first wall coolant void fraction [-].

    Returns
    -------
    float
        Armour smeared density [kg/m^3].
    """
    return constants.DEN_TUNGSTEN * (1.0 - vffwm)


def _fw_smeared_density(den_steel, vffwm):
    """Smeared density of the first wall with He coolant voids [kg/m^3].

    Parameters
    ----------
    den_steel :
        Steel density [kg/m^3].
    vffwm :
        Mean first wall coolant void fraction [-].

    Returns
    -------
    float
        First wall smeared density [kg/m^3].
    """
    return den_steel * (1.0 - vffwm)


def _blanket_smeared_density(m_blkt_total, vol_blkt_total):
    """Smeared density of the blanket [kg/m^3].

    Parameters
    ----------
    m_blkt_total :
        Total blanket mass [kg].
    vol_blkt_total :
        Total blanket volume [m^3].

    Returns
    -------
    float
        Blanket smeared density [kg/m^3].
    """
    return m_blkt_total / vol_blkt_total


def _shield_smeared_density(whtshld, vol_shld_total):
    """Smeared density of the shield [kg/m^3].

    Parameters
    ----------
    whtshld :
        Shield mass [kg].
    vol_shld_total :
        Total shield volume [m^3].

    Returns
    -------
    float
        Shield smeared density [kg/m^3].
    """
    return whtshld / vol_shld_total


def _vv_smeared_density(dr_vv_inboard, dr_vv_outboard, m_vv, vol_vv):
    """Smeared density of the vacuum vessel [kg/m^3].

    The largest of the inboard and outboard VV thicknesses sets the threshold.

    Parameters
    ----------
    dr_vv_inboard :
        Inboard vacuum vessel thickness [m].
    dr_vv_outboard :
        Outboard vacuum vessel thickness [m].
    m_vv :
        Vacuum vessel mass [kg].
    vol_vv :
        Vacuum vessel volume [m^3].

    Returns
    -------
    float
        Vacuum vessel smeared density [kg/m^3]; zero if the VV is absent.
    """
    d_vv_all = max(dr_vv_inboard, dr_vv_outboard)

    if d_vv_all > 1.0e-6:
        return m_vv / vol_vv
    return 0.0


def _mean_thickness(thickness_outboard, thickness_inboard):
    """Average of an outboard and an inboard thickness [m].

    Parameters
    ----------
    thickness_outboard :
        Outboard thickness [m].
    thickness_inboard :
        Inboard thickness [m].

    Returns
    -------
    float
        Average thickness [m].
    """
    return 0.5 * (thickness_outboard + thickness_inboard)


def _blanket_line_density(
    armour_density,
    fw_armour_thickness,
    fw_density,
    dr_fw_inboard,
    dr_fw_outboard,
    blanket_density,
    th_blanket_av,
):
    """Blanket line density [tonne/m^2].

    Parameters
    ----------
    armour_density :
        Smeared armour density [kg/m^3].
    fw_armour_thickness :
        First wall armour thickness [m].
    fw_density :
        Smeared first wall density [kg/m^3].
    dr_fw_inboard :
        Inboard first wall thickness [m].
    dr_fw_outboard :
        Outboard first wall thickness [m].
    blanket_density :
        Smeared blanket density [kg/m^3].
    th_blanket_av :
        Average blanket thickness [m].

    Returns
    -------
    float
        Blanket line density [tonne/m^2].
    """
    return (
        armour_density * fw_armour_thickness
        + fw_density * (dr_fw_inboard + dr_fw_outboard) / 2.0
        + blanket_density * th_blanket_av
    ) / 1000.0


def _shield_line_density(
    shield_density, th_shield_av, vv_density, dr_vv_inboard, dr_vv_outboard
):
    """Shield line density [tonne/m^2].

    Parameters
    ----------
    shield_density :
        Smeared shield density [kg/m^3].
    th_shield_av :
        Average shield thickness [m].
    vv_density :
        Smeared vacuum vessel density [kg/m^3].
    dr_vv_inboard :
        Inboard vacuum vessel thickness [m].
    dr_vv_outboard :
        Outboard vacuum vessel thickness [m].

    Returns
    -------
    float
        Shield line density [tonne/m^2].
    """
    return (
        shield_density * th_shield_av
        + vv_density * (dr_vv_inboard + dr_vv_outboard) / 2.0
    ) / 1000.0


def _tf_unit_nuclear_heating(x_blanket, x_shield, mass_kg):
    """Unit nuclear heating of the TF coils times the coil mass [W/GW].

    Parameters
    ----------
    x_blanket :
        Blanket line density [tonne/m^2].
    x_shield :
        Shield line density [tonne/m^2].
    mass_kg :
        TF coil mass (legs only for ST, total for conventional) [kg].

    Returns
    -------
    float
        Unit nuclear heating of the TF coils [W/GW] times the mass [kg].
    """
    # Model factors and coefficients
    a = 2.830  # Exponential factor (m2/tonne)
    b = 0.583  # Exponential factor (m2/tonne)
    e = 9.062  # Pre-factor (1/kg). Corrected see issue #272

    return e * np.exp(-a * x_blanket) * np.exp(-b * x_shield) * mass_kg


def _tf_nuclear_heating_mw(tfc_nuc_heating, p_fusion_total_mw):
    """Total nuclear heating in the TF coils [MW].

    Parameters
    ----------
    tfc_nuc_heating :
        Unit nuclear heating of the TF coils times the coil mass [W/GW kg].
    p_fusion_total_mw :
        Total fusion power [MW].

    Returns
    -------
    float
        Total nuclear heating in the TF coils [MW].
    """
    return tfc_nuc_heating * (p_fusion_total_mw / 1000.0) / 1.0e6


def _fw_nuclear_heating_mw(m_fw_total, fw_armour_u_nuc_heating, p_fusion_total_mw):
    """Total nuclear heating in the first wall before the sign check [MW].

    Parameters
    ----------
    m_fw_total :
        Total mass of the first wall (kg).
    fw_armour_u_nuc_heating :
        Unit nuclear heating of the FW and armour (W/kg per W of fusion power).
    p_fusion_total_mw :
        Total fusion power (MW).

    Returns
    -------
    float
        Total nuclear heating in the first wall (MW).
    """
    return m_fw_total * fw_armour_u_nuc_heating * p_fusion_total_mw


def _blanket_nuclear_heating(m_blkt_total, p_fusion_total_mw):
    """Total nuclear heating in the blanket [MW] and the blanket exponential factor.

    Parameters
    ----------
    m_blkt_total :
        Total mass of the blanket in kilograms.
    p_fusion_total_mw :
        Total fusion power in megawatts.

    Returns
    -------
    tuple[float, float, float]
        Total nuclear heating in the blanket (MW), exponential blanket factor
        (dimensionless), and blanket mass in tonnes.
    """
    # Blanket nuclear heating coefficient and exponent
    a = 0.764
    b = 2.476e-3  # 1/tonne

    # Mass of the blanket in tonnes
    m_blkt_total_tonnes = m_blkt_total / 1000

    # Total blanket nuclear heating (MW)
    exp_blanket = 1 - np.exp(-b * m_blkt_total_tonnes)
    p_blkt_nuclear_heat_total_mw = p_fusion_total_mw * a * exp_blanket

    return p_blkt_nuclear_heat_total_mw, exp_blanket, m_blkt_total_tonnes


def _shield_nuclear_heating(
    whtshld, shield_density, dr_shld_average, x_blanket, p_fusion_total_mw
):
    """Total nuclear heating in the shield and its exponential factors.

    Parameters
    ----------
    whtshld :
        Shield mass (kg).
    shield_density :
        Shield smeared density (kg/m^3).
    dr_shld_average :
        Average neutronic shield thickness [m].
    x_blanket :
        Blanket line density (tonne/m^2).
    p_fusion_total_mw :
        Total fusion power (MW).

    Returns
    -------
    tuple[float, float, float, float]
        Total nuclear heating in shield (MW), first exponential factor, second
        exponential factor, and unit nuclear heating of the shield (W/kg/GW of
        fusion power) x mass.
    """
    # Shield nuclear heating coefficients and exponents
    f = 6.88e2  # Shield nuclear heating coefficient (W/kg/W)
    g = 2.723  # Shield nuclear heating exponent m²/tonne
    h = 0.798  # Shield nuclear heating exponent m²/tonne

    # Decay length [m-2]
    y = (shield_density / 1000) * dr_shld_average

    # Unit nuclear heating of shield (W/kg/GW of fusion power) x mass
    exp_shield1 = np.exp(-g * x_blanket)
    exp_shield2 = np.exp(-h * y)
    shld_u_nuc_heating = whtshld * f * exp_shield1 * exp_shield2

    # Total nuclear heating in shield (MW)
    p_shld_nuclear_heat_mw = shld_u_nuc_heating * (p_fusion_total_mw / 1000) / 1.0e6

    return p_shld_nuclear_heat_mw, exp_shield1, exp_shield2, shld_u_nuc_heating


def _fw_radiation_split_mw(p_plasma_rad_mw, p_div_rad_total_mw, f_a_fw_outboard_hcd):
    """Radiation power incident on the HCD apparatus and on the first wall [MW].

    Parameters
    ----------
    p_plasma_rad_mw :
        Plasma radiation power [MW].
    p_div_rad_total_mw :
        Radiation power incident on the divertor [MW].
    f_a_fw_outboard_hcd :
        Fraction of outboard first wall area covered by HCD and diagnostics [-].

    Returns
    -------
    tuple[float, float]
        Radiation power incident on the HCD apparatus [MW] and on the first wall [MW].
    """
    # Radiation power incident on HCD apparatus (MW)
    p_fw_hcd_rad_total_mw = p_plasma_rad_mw * f_a_fw_outboard_hcd

    # Radiation power incident on first wall (MW)
    p_fw_rad_total_mw = p_plasma_rad_mw - p_div_rad_total_mw - p_fw_hcd_rad_total_mw

    return p_fw_hcd_rad_total_mw, p_fw_rad_total_mw


def _surface_heat_fluxes_mw(
    p_fw_rad_total_mw, a_fw_outboard, a_fw_total, p_beam_orbit_loss_mw, p_fw_alpha_mw
):
    """Surface heat loads on the outboard and inboard first wall [MW].

    Parameters
    ----------
    p_fw_rad_total_mw :
        Radiation power incident on the first wall [MW].
    a_fw_outboard :
        Outboard first wall area [m^2].
    a_fw_total :
        Total first wall area [m^2].
    p_beam_orbit_loss_mw :
        Beam orbit loss power [MW].
    p_fw_alpha_mw :
        Alpha particle power incident on the first wall [MW].

    Returns
    -------
    tuple[float, float]
        Outboard surface heat flux [MW] and inboard surface heat flux [MW].
    """
    # Surface heat flux on first wall (outboard and inboard) (MW)
    # All of the fast particle losses go to the outer wall.
    psurffwo = (
        p_fw_rad_total_mw * a_fw_outboard / a_fw_total
        + p_beam_orbit_loss_mw
        + p_fw_alpha_mw
    )
    psurffwi = p_fw_rad_total_mw * (1 - a_fw_outboard / a_fw_total)

    return psurffwo, psurffwi


def _shld_coolant_pump_mw(
    f_p_shld_coolant_pump_total_heat, p_shld_nuclear_heat_mw, p_cp_shield_nuclear_heat_mw
):
    """Mechanical pumping power for the shield coolant [MW].

    Parameters
    ----------
    f_p_shld_coolant_pump_total_heat :
        Pumping power fraction of the shield thermal power [-].
    p_shld_nuclear_heat_mw :
        Nuclear heating in the shield [MW].
    p_cp_shield_nuclear_heat_mw :
        Nuclear heating in the centrepost shield [MW].

    Returns
    -------
    float
        Mechanical pumping power for the shield and vacuum vessel [MW].
    """
    return f_p_shld_coolant_pump_total_heat * (
        p_shld_nuclear_heat_mw + p_cp_shield_nuclear_heat_mw
    )


def _div_coolant_pump_mw(
    f_p_div_coolant_pump_total_heat,
    p_plasma_separatrix_mw,
    p_div_nuclear_heat_total_mw,
    p_div_rad_total_mw,
):
    """Mechanical pumping power for the divertor coolant [MW].

    Parameters
    ----------
    f_p_div_coolant_pump_total_heat :
        Pumping power fraction of the divertor thermal power [-].
    p_plasma_separatrix_mw :
        Power crossing the separatrix [MW].
    p_div_nuclear_heat_total_mw :
        Nuclear heating in the divertor [MW].
    p_div_rad_total_mw :
        Radiation power incident on the divertor [MW].

    Returns
    -------
    float
        Mechanical pumping power for the divertor [MW].
    """
    return f_p_div_coolant_pump_total_heat * (
        p_plasma_separatrix_mw + p_div_nuclear_heat_total_mw + p_div_rad_total_mw
    )


def _primary_pressure_ratio(p_he, dp_he, gamma_he):
    """Compressor pressure ratio factor for the primary coolant [-].

    Parameters
    ----------
    p_he :
        Primary coolant pressure at the pump outlet [Pa].
    dp_he :
        Pressure drop in the primary coolant circuit [Pa].
    gamma_he :
        Ratio of specific heats of the primary coolant [-].

    Returns
    -------
    float
        Pressure ratio factor ((p + dp) / p) ** ((gamma - 1) / gamma) [-].
    """
    return (p_he / (p_he - dp_he)) ** ((gamma_he - 1) / gamma_he)


def _compressor_inlet_and_fpump(t_in_bb, t_out_bb, etaiso, pfactor):
    """Compressor inlet temperature and pumping power fraction [K, -].

    Parameters
    ----------
    t_in_bb :
        Coolant temperature at the blanket inlet [K].
    t_out_bb :
        Coolant temperature at the blanket outlet [K].
    etaiso :
        Isentropic efficiency of the coolant pumps [-].
    pfactor :
        Compressor pressure ratio factor [-].

    Returns
    -------
    tuple[float, float]
        Compressor inlet temperature [K] and pumping power fraction [-].
    """
    t_in_compressor = t_in_bb / pfactor
    dt_he = t_out_bb - t_in_bb
    fpump = t_in_compressor / (etaiso * dt_he) * (pfactor - 1)
    return t_in_compressor, fpump


def _plasma_absorbed_power_mw(
    p_fw_nuclear_heat_total_mw, psurffwi, psurffwo, p_blkt_nuclear_heat_total_mw
):
    """Total power absorbed by the first wall and blanket [MW].

    Parameters
    ----------
    p_fw_nuclear_heat_total_mw :
        Nuclear heating in the first wall [MW].
    psurffwi :
        Inboard surface heat flux [MW].
    psurffwo :
        Outboard surface heat flux [MW].
    p_blkt_nuclear_heat_total_mw :
        Nuclear heating in the blanket [MW].

    Returns
    -------
    float
        Total power absorbed by the first wall and blanket [MW].
    """
    return (
        p_fw_nuclear_heat_total_mw + psurffwi + psurffwo + p_blkt_nuclear_heat_total_mw
    )


def _fw_blkt_pump_power_mw(f_p_fw_blkt_pump, fpump, p_plasma_mw):
    """Mechanical pumping power for the first wall and blanket loop [MW].

    Parameters
    ----------
    f_p_fw_blkt_pump :
        Pumping power multiplier for the first wall and blanket [-].
    fpump :
        Pumping power fraction of the first wall and blanket thermal power [-].
    p_plasma_mw :
        Total power absorbed by the first wall and blanket [MW].

    Returns
    -------
    float
        Mechanical pumping power for the first wall and blanket loop [MW].
    """
    return f_p_fw_blkt_pump * fpump / (1 - fpump) * p_plasma_mw


def _divertor_blanket_shield_coolant_volume_m3(
    a_div_surface_total,
    f_vol_div_coolant,
    dx_div_plate,
    vol_blkt_total,
    f_a_blkt_cooling_channels,
    vol_shld_total,
    vfshld,
):
    """Coolant volume of the divertor, blanket and shield [m^3].

    Parameters
    ----------
    a_div_surface_total :
        Total divertor surface area [m^2].
    f_vol_div_coolant :
        Divertor coolant volume fraction [-].
    dx_div_plate :
        Divertor plate thickness [m].
    vol_blkt_total :
        Total blanket volume [m^3].
    f_a_blkt_cooling_channels :
        Blanket cooling channel area fraction [-].
    vol_shld_total :
        Total shield volume [m^3].
    vfshld :
        Shield coolant volume fraction [-].

    Returns
    -------
    float
        Coolant volume of the divertor, blanket and shield [m^3].
    """
    # Divertor coolant volume (m3)
    coolvol = a_div_surface_total * f_vol_div_coolant * dx_div_plate

    # Blanket coolant volume (m3)
    coolvol += vol_blkt_total * f_a_blkt_cooling_channels

    # Shield coolant volume (m3)
    coolvol += vol_shld_total * vfshld
    return coolvol


def _total_coolant_volume_m3(
    coolvol_div_blkt_shld_m3,
    a_fw_inboard,
    dr_fw_inboard,
    f_a_fw_coolant_inboard,
    a_fw_outboard,
    dr_fw_outboard,
    f_a_fw_coolant_outboard,
):
    """Total coolant volume including the first wall [m^3].

    Parameters
    ----------
    coolvol_div_blkt_shld_m3 :
        Coolant volume of the divertor, blanket and shield [m^3].
    a_fw_inboard :
        Inboard first wall area [m^2].
    dr_fw_inboard :
        Inboard first wall thickness [m].
    f_a_fw_coolant_inboard :
        Inboard first wall coolant area fraction [-].
    a_fw_outboard :
        Outboard first wall area [m^2].
    dr_fw_outboard :
        Outboard first wall thickness [m].
    f_a_fw_coolant_outboard :
        Outboard first wall coolant area fraction [-].

    Returns
    -------
    float
        Total coolant volume [m^3].
    """
    # First wall coolant volume (m3)
    return (
        coolvol_div_blkt_shld_m3
        + a_fw_inboard * dr_fw_inboard * f_a_fw_coolant_inboard
        + a_fw_outboard * dr_fw_outboard * f_a_fw_coolant_outboard
    )


def _helium_coolant_mass_kg(coolvol_m3):
    """Mass of helium coolant at typical coolant temperatures and pressures [kg].

    Parameters
    ----------
    coolvol_m3 :
        Coolant volume [m^3].

    Returns
    -------
    float
        Mass of helium coolant [kg].
    """
    return coolvol_m3 * 1.517


def _fw_average_coolant_fraction(
    a_fw_inboard,
    dr_fw_inboard,
    f_a_fw_coolant_inboard,
    a_fw_outboard,
    dr_fw_outboard,
    f_a_fw_coolant_outboard,
    a_fw_total,
):
    """Average first wall coolant fraction [-].

    Parameters
    ----------
    a_fw_inboard :
        Inboard first wall area [m^2].
    dr_fw_inboard :
        Inboard first wall thickness [m].
    f_a_fw_coolant_inboard :
        Inboard first wall coolant area fraction [-].
    a_fw_outboard :
        Outboard first wall area [m^2].
    dr_fw_outboard :
        Outboard first wall thickness [m].
    f_a_fw_coolant_outboard :
        Outboard first wall coolant area fraction [-].
    a_fw_total :
        Total first wall area [m^2].

    Returns
    -------
    float
        Average first wall coolant fraction [-].
    """
    return (
        a_fw_inboard * dr_fw_inboard * f_a_fw_coolant_inboard
        + a_fw_outboard * dr_fw_outboard * f_a_fw_coolant_outboard
    ) / (a_fw_total * 0.5 * (dr_fw_inboard + dr_fw_outboard))


def _divertor_surface_area_m2(fdiva, rmajor, rminor):
    """Surface area of a single divertor [m^2].

    Parameters
    ----------
    fdiva :
        Divertor area fraction of the torus surface [-].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].

    Returns
    -------
    float
        Surface area of a single divertor [m^2].
    """
    return fdiva * 2.0 * np.pi * rmajor * rminor


def _divertor_plate_mass_kg(
    a_div_surface_total, den_div_structure, f_vol_div_coolant, dx_div_plate
):
    """Divertor plate structural mass [kg].

    Parameters
    ----------
    a_div_surface_total :
        Total divertor surface area [m^2].
    den_div_structure :
        Divertor structure density [kg/m^3].
    f_vol_div_coolant :
        Divertor coolant volume fraction [-].
    dx_div_plate :
        Divertor plate thickness [m].

    Returns
    -------
    float
        Divertor plate mass [kg].
    """
    return (
        a_div_surface_total
        * den_div_structure
        * (1.0 - f_vol_div_coolant)
        * dx_div_plate
    )


def _shield_mass_kg(vol_shld_total, den_steel, vfshld):
    """Shield structural mass [kg].

    Parameters
    ----------
    vol_shld_total :
        Total shield volume [m^3].
    den_steel :
        Steel density [kg/m^3].
    vfshld :
        Shield coolant volume fraction [-].

    Returns
    -------
    float
        Shield mass [kg].
    """
    return vol_shld_total * den_steel * (1.0 - vfshld)


def _fw_volume_m3(
    a_fw_inboard,
    dr_fw_inboard,
    f_a_fw_coolant_inboard,
    a_fw_outboard,
    dr_fw_outboard,
    f_a_fw_coolant_outboard,
):
    """First wall volume excluding coolant [m^3].

    Parameters
    ----------
    a_fw_inboard :
        Inboard first wall area [m^2].
    dr_fw_inboard :
        Inboard first wall thickness [m].
    f_a_fw_coolant_inboard :
        Inboard first wall coolant area fraction [-].
    a_fw_outboard :
        Outboard first wall area [m^2].
    dr_fw_outboard :
        Outboard first wall thickness [m].
    f_a_fw_coolant_outboard :
        Outboard first wall coolant area fraction [-].

    Returns
    -------
    float
        First wall volume [m^3].
    """
    return a_fw_inboard * dr_fw_inboard * (
        1.0 - f_a_fw_coolant_inboard
    ) + a_fw_outboard * dr_fw_outboard * (1.0 - f_a_fw_coolant_outboard)


def _fw_armour_volume_m3(a_plasma_surface, fw_armour_thickness):
    """First wall armour volume [m^3].

    Parameters
    ----------
    a_plasma_surface :
        Plasma surface area [m^2].
    fw_armour_thickness :
        First wall armour thickness [m].

    Returns
    -------
    float
        First wall armour volume [m^3].
    """
    return a_plasma_surface * fw_armour_thickness


def _fw_armour_mass_kg(fw_armour_vol):
    """First wall armour mass (tungsten) [kg].

    Parameters
    ----------
    fw_armour_vol :
        First wall armour volume [m^3].

    Returns
    -------
    float
        First wall armour mass [kg].
    """
    return fw_armour_vol * constants.DEN_TUNGSTEN


def _clamped_breeder_fraction(breeder_f):
    """Breeder fraction clipped to the range [1e-10, 1] [-].

    Parameters
    ----------
    breeder_f :
        Breeder fraction [-].

    Returns
    -------
    float
        Clipped breeder fraction [-].
    """
    return min(max(breeder_f, 1.0e-10), 1.0)


def _blanket_material_composition(
    vol_blkt_total, breeder_f, breeder_multiplier, vfcblkt, vfpblkt, den_steel
):
    """Blanket material volume fractions and masses.

    Parameters
    ----------
    vol_blkt_total :
        Total blanket volume [m^3].
    breeder_f :
        Clipped breeder fraction [-].
    breeder_multiplier :
        Breeder multiplier (lithium orthosilicate plus titanium beryllide) [-].
    vfcblkt :
        Blanket coolant volume fraction [-].
    vfpblkt :
        Blanket purge gas volume fraction [-].
    den_steel :
        Steel density [kg/m^3].

    Returns
    -------
    tuple[float, float, float, float, float, float, float]
        Lithium orthosilicate fraction [-], titanium beryllide fraction [-],
        titanium beryllide mass [kg], lithium orthosilicate mass [kg],
        steel fraction [-], steel mass [kg], total blanket mass [kg].
    """
    # f_vol_blkt_tibe12 = f_vol_blkt_li4sio4 * (1 - breeder_f)/breeder_f
    # New combined variable breeder_multiplier
    # Lithium orthosilicate fraction:
    f_vol_blkt_li4sio4 = breeder_f * breeder_multiplier

    # Titanium beryllide fraction, and mass (kg):
    f_vol_blkt_tibe12 = breeder_multiplier - f_vol_blkt_li4sio4
    m_blkt_tibe12 = vol_blkt_total * f_vol_blkt_tibe12 * 2260.0

    # Blanket Lithium orthosilicate mass (kg)
    # Ref: www.rockwoodlithium.com...
    m_blkt_li4sio4 = vol_blkt_total * f_vol_blkt_li4sio4 * 2400.0

    # Steel fraction by volume is the remainder:
    f_vol_blkt_steel = 1.0 - f_vol_blkt_li4sio4 - f_vol_blkt_tibe12 - vfcblkt - vfpblkt

    # Steel mass (kg)
    m_blkt_steel_total = vol_blkt_total * f_vol_blkt_steel * den_steel

    # Total blanket mass (kg)
    m_blkt_total = m_blkt_tibe12 + m_blkt_li4sio4 + m_blkt_steel_total

    return (
        f_vol_blkt_li4sio4,
        f_vol_blkt_tibe12,
        m_blkt_tibe12,
        m_blkt_li4sio4,
        f_vol_blkt_steel,
        m_blkt_steel_total,
        m_blkt_total,
    )


def _armour_fw_blanket_mass_kg(fw_armour_mass, m_fw_total, m_blkt_total):
    """Total mass of the armour, first wall and blanket [kg].

    Parameters
    ----------
    fw_armour_mass :
        First wall armour mass [kg].
    m_fw_total :
        First wall mass, excluding armour [kg].
    m_blkt_total :
        Total blanket mass [kg].

    Returns
    -------
    float
        Total mass of the armour, first wall and blanket [kg].
    """
    return fw_armour_mass + m_fw_total + m_blkt_total


class CCFE_HCPB(OutboardBlanket, InboardBlanket):
    """Module containing the PROCESS CCFE HCPB blanket model
    based on CCFE HCPB model from the PROCESS engineering paper
    PROCESS Engineering paper (M. Kovari et al.)

    References
    ----------
    - M. Kovari et al., “PROCESS: A systems code for fusion power plants -
    Part 2: Engineering,”
    Fusion Engineering and Design, vol. 104, pp. 9-20, Mar. 2016,
    doi: https://doi.org/10.1016/j.fusengdes.2016.01.007.
    """

    def output(self):
        """Output CCFE HCPB information"""
        self.run(output=True)

    def run(self, output: bool = False):
        """Run CCFE HCPB routines"""
        # Coolant type
        self.data.fwbs.i_blkt_coolant_type = CoolantType.HELIUM
        # Note that the first wall coolant is now input separately.

        # Calculate blanket, shield, vacuum vessel and cryostat volumes
        self.component_volumes()

        # If Shafranov shift is added, the angle formula can be used where the shift is
        # added to the minor radius. For now, the shift is neglected and
        # the angle is calculated using the minor radius only.
        self.data.blanket.deg_blkt_outboard_poloidal_plasma = (
            self.blkt_outboard_poloidal_plasma_angle(
                n_divertors=self.data.divertor.n_divertors,
                deg_div_poloidal_plasma=self.data.divertor.deg_div_poloidal_plasma,
            )
        )
        self.data.blanket.f_deg_blkt_outboard_poloidal_plasma = (
            self.f_deg_blkt_outboard_poloidal_plasma
        )

        self.data.blanket.deg_blkt_inboard_poloidal_plasma = (
            self.calculate_blkt_inboard_poloidal_plasma_angle(
                rminor=self.data.physics.rminor,
                dz_blkt_half=self.data.blanket.dz_blkt_half,
                dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
            )
        )

        self.data.blanket.f_deg_blkt_inboard_poloidal_plasma = (
            self.data.blanket.deg_blkt_inboard_poloidal_plasma / 360.0
        )

        self.data.blanket.len_blkt_inboard_segment_toroidal = self.calculate_blanket_inboard_module_geometry(  # noqa: E501
            n_blkt_inboard_modules_toroidal=self.data.fwbs.n_blkt_inboard_modules_toroidal,
            rmajor=self.data.physics.rmajor,
            rminor=self.data.physics.rminor,
            dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
        )
        self.data.blanket.len_blkt_outboard_segment_toroidal = self.calculate_blanket_outboard_module_geometry(  # noqa: E501
            n_blkt_outboard_modules_toroidal=self.data.fwbs.n_blkt_outboard_modules_toroidal,
            rmajor=self.data.physics.rmajor,
            rminor=self.data.physics.rminor,
            dr_fw_plasma_gap_outboard=self.data.build.dr_fw_plasma_gap_outboard,
        )

        dia_blkt_channel = pipe_hydraulic_diameter(
            i_channel_shape=1,
            radius_fw_channel=self.data.fwbs.radius_fw_channel,
            a_bz_liq=self.data.fwbs.a_bz_liq,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )
        self.data.fwbs.radius_blkt_channel = dia_blkt_channel / 2
        (
            self.data.fwbs.radius_blkt_channel_90_bend,
            self.data.fwbs.radius_blkt_channel_180_bend,
        ) = calculate_pipe_bend_radius(
            i_ps=1,
            radius_fw_channel=self.data.fwbs.radius_fw_channel,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )

        self.set_blanket_module_geometry()

        # Centrepost neutronics
        if self.data.physics.itart == 1:
            # CP radius at the point of maximum shield radius [m]
            # The maximum shield radius is assumed to be at the X-point
            r_sh_inboard_out_top = _cp_shield_top_radius(
                self.data.physics.rmajor,
                self.data.physics.rminor,
                self.data.physics.triang,
                self.data.build.dr_fw_plasma_gap_inboard,
            )

            # Half height of the CP at the largest shield radius [m]
            h_sh_max_r = self.data.build.z_plasma_xpoint_upper

            # Solid angle fraction of neutrons that hit the centrepost shield [-]
            # Calculating the CP solid angle coverage fraction
            # Rem : This calculation considered the shield flaring
            #       while the MCNP based neutronics considers a
            #       cylinder
            f_geom_cp = self.st_cp_angle_fraction(
                h_sh_max_r,
                self.data.build.r_sh_inboard_out,
                r_sh_inboard_out_top,
                self.data.physics.rmajor,
            )

            # TF fast neutron flux (E > 0.1 MeV) [m^{-2}.s^{-1}]
            self.data.fwbs.neut_flux_cp = self.st_tf_centrepost_fast_neut_flux(
                self.data.physics.p_neutron_total_mw,
                self.data.build.dr_shld_inboard,
                self.data.physics.rmajor,
            )

            # TF, shield and total CP nuclear heating [MW]
            (
                self.data.fwbs.pnuc_cp_tf,
                self.data.fwbs.p_cp_shield_nuclear_heat_mw,
                self.data.fwbs.pnuc_cp,
            ) = self.st_centrepost_nuclear_heating(
                self.data.physics.p_neutron_total_mw, self.data.build.dr_shld_inboard
            )

        else:  # No CP
            f_geom_cp = 0
            self.data.fwbs.pnuc_cp_tf = 0
            self.data.fwbs.p_cp_shield_nuclear_heat_mw = 0
            self.data.fwbs.pnuc_cp = 0
            self.data.fwbs.neut_flux_cp = 0

        self.component_masses()

        # Calculate the nuclear heating
        # Rem : The heating power will be normalised to the neutron power using
        #       the divertor and the centrepost (for itart == 1),
        self.nuclear_heating_magnets(output=output)

        self.data.fwbs.p_fw_nuclear_heat_total_mw = self.nuclear_heating_fw(
            m_fw_total=self.data.fwbs.m_fw_total,
            fw_armour_u_nuc_heating=self.data.ccfe_hcpb.fw_armour_u_nuc_heating,
            p_fusion_total_mw=self.data.physics.p_fusion_total_mw,
        )

        self.data.fwbs.p_blkt_nuclear_heat_total_mw, self.data.ccfe_hcpb.exp_blanket = (
            self.nuclear_heating_blanket(
                m_blkt_total=self.data.fwbs.m_blkt_total,
                p_fusion_total_mw=self.data.physics.p_fusion_total_mw,
            )
        )
        (
            self.data.fwbs.p_shld_nuclear_heat_mw,
            self.data.ccfe_hcpb.exp_shield1,
            self.data.ccfe_hcpb.exp_shield2,
            self.data.ccfe_hcpb.shld_u_nuc_heating,
        ) = self.nuclear_heating_shield(
            itart=self.data.physics.itart,
            dr_shld_outboard=self.data.build.dr_shld_outboard,
            dr_shld_inboard=self.data.build.dr_shld_inboard,
            shield_density=self.data.ccfe_hcpb.shield_density,
            whtshld=self.data.fwbs.whtshld,
            x_blanket=self.data.ccfe_hcpb.x_blanket,
            p_fusion_total_mw=self.data.physics.p_fusion_total_mw,
        )

        # Normalisation of the nuclear heating
        # The nuclear heating are normalised assuming no energy multiplication
        # in the divertor and the centrepost
        # Assume that all the neutrons are absorbed.
        # (Not applicable for very thin blankets)
        # Rem SK : This calculation effectively only uses the angular fractions to get
        #          the energy multiplication and hence the power balance ...

        # Split neutron power to main wall between fw, bkt, shld and TF with same
        # fractions as before.
        # Total nuclear power deposited in the blanket sector (MW)
        self.data.ccfe_hcpb.pnuc_tot_blk_sector = _total_nuclear_heating_sector_mw(
            self.data.fwbs.p_fw_nuclear_heat_total_mw,
            self.data.fwbs.p_blkt_nuclear_heat_total_mw,
            self.data.fwbs.p_shld_nuclear_heat_mw,
            self.data.fwbs.p_tf_nuclear_heat_mw,
        )

        # Solid angle fraction taken by the breeding blankets/shields
        f_geom_blanket = _blanket_solid_angle_fraction(
            self.data.divertor.n_divertors, self.data.fwbs.f_ster_div_single, f_geom_cp
        )

        # Power to the first wall (MW)
        self.data.fwbs.p_fw_nuclear_heat_total_mw = _normalised_heating_mw(
            self.data.fwbs.p_fw_nuclear_heat_total_mw,
            self.data.ccfe_hcpb.pnuc_tot_blk_sector,
            self.data.fwbs.f_p_blkt_multiplication,
            f_geom_blanket,
            self.data.physics.p_neutron_total_mw,
        )

        # Power to the blanket (MW)
        self.data.fwbs.p_blkt_nuclear_heat_total_mw = _normalised_heating_mw(
            self.data.fwbs.p_blkt_nuclear_heat_total_mw,
            self.data.ccfe_hcpb.pnuc_tot_blk_sector,
            self.data.fwbs.f_p_blkt_multiplication,
            f_geom_blanket,
            self.data.physics.p_neutron_total_mw,
        )

        # Power to the shield(MW)
        # The power deposited in the CP shield is added back in powerflow_calc
        self.data.fwbs.p_shld_nuclear_heat_mw = _normalised_heating_mw(
            self.data.fwbs.p_shld_nuclear_heat_mw,
            self.data.ccfe_hcpb.pnuc_tot_blk_sector,
            self.data.fwbs.f_p_blkt_multiplication,
            f_geom_blanket,
            self.data.physics.p_neutron_total_mw,
        )

        # Power to the TF coils (MW)
        # The power deposited in the CP conductor is added back here
        self.data.fwbs.p_tf_nuclear_heat_mw = _tf_normalised_heating_mw(
            self.data.fwbs.p_tf_nuclear_heat_mw,
            self.data.ccfe_hcpb.pnuc_tot_blk_sector,
            self.data.fwbs.f_p_blkt_multiplication,
            f_geom_blanket,
            self.data.physics.p_neutron_total_mw,
            self.data.fwbs.pnuc_cp_tf,
        )

        # Power deposited in the CP
        self.data.fwbs.p_cp_shield_nuclear_heat_mw = _cp_shield_heating_mw(
            f_geom_cp, self.data.physics.p_neutron_total_mw, self.data.fwbs.pnuc_cp_tf
        )

        # New code, a bit simpler
        self.data.fwbs.p_blkt_multiplication_mw = _blanket_multiplication_mw(
            self.data.fwbs.f_p_blkt_multiplication,
            f_geom_blanket,
            self.data.physics.p_neutron_total_mw,
        )

        # powerflow calculation for pumping power
        self.powerflow_calc(output=output)

        # output
        if output:
            self.write_output()

    def component_masses(self):
        """Calculations for component masses

        This model used to be in the blanket library. However,
        it only appears to contain code relevant to hcpb.
        """
        # CCFE HCPB modal calculates the coolant mass,
        # have added an if staement using the i_blanket_type switch for this.
        # N.B. i_blanket_type=1 for CCFE HCPB

        # Total coolant volume (m3), using the divertor surface area from the
        # previous evaluation (read before it is recalculated below)
        coolvol = _total_coolant_volume_m3(
            _divertor_blanket_shield_coolant_volume_m3(
                self.data.divertor.a_div_surface_total,
                self.data.divertor.f_vol_div_coolant,
                self.data.divertor.dx_div_plate,
                self.data.fwbs.vol_blkt_total,
                self.data.fwbs.f_a_blkt_cooling_channels,
                self.data.fwbs.vol_shld_total,
                self.data.fwbs.vfshld,
            ),
            self.data.first_wall.a_fw_inboard,
            self.data.build.dr_fw_inboard,
            self.data.fwbs.f_a_fw_coolant_inboard,
            self.data.first_wall.a_fw_outboard,
            self.data.build.dr_fw_outboard,
            self.data.fwbs.f_a_fw_coolant_outboard,
        )

        # Mass of He coolant = volume * density at typical coolant temperatures
        # and pressures (kg)
        self.data.fwbs.m_fw_blkt_div_coolant_total = _helium_coolant_mass_kg(coolvol)

        # Average first wall coolant fraction, only used by old routines in fispact.f90,
        # safety.f90
        self.data.fwbs.fwclfr = _fw_average_coolant_fraction(
            self.data.first_wall.a_fw_inboard,
            self.data.build.dr_fw_inboard,
            self.data.fwbs.f_a_fw_coolant_inboard,
            self.data.first_wall.a_fw_outboard,
            self.data.build.dr_fw_outboard,
            self.data.fwbs.f_a_fw_coolant_outboard,
            self.data.first_wall.a_fw_total,
        )

        # CCFE HCPB calculates the mass of the divertor,
        # blanket (including separate masses for each material),
        # shield, FW and FW armour.
        # KIT HCPB calculates the mass of the blanket
        # (including separate masses for each material)
        # and the void fraction for the blanket.
        # N.B. i_blanket_type=1 for CCFE HCPB

        # Component masses

        # Divertor mass (kg)
        self.data.divertor.a_div_surface_total = _divertor_surface_area_m2(
            self.data.divertor.fdiva, self.data.physics.rmajor, self.data.physics.rminor
        )
        # Double null: both divertors are included in the surface area
        if self.data.divertor.n_divertors == 2:
            self.data.divertor.a_div_surface_total *= 2.0
        self.data.divertor.m_div_plate = _divertor_plate_mass_kg(
            self.data.divertor.a_div_surface_total,
            self.data.divertor.den_div_structure,
            self.data.divertor.f_vol_div_coolant,
            self.data.divertor.dx_div_plate,
        )

        # Shield mass (kg)
        self.data.fwbs.whtshld = _shield_mass_kg(
            self.data.fwbs.vol_shld_total,
            self.data.fwbs.den_steel,
            self.data.fwbs.vfshld,
        )

        # Penetration shield mass (set = internal shield) (kg)
        self.data.fwbs.wpenshld = self.data.fwbs.whtshld

        # First wall volume (m^3)
        self.data.fwbs.vol_fw_total = _fw_volume_m3(
            self.data.first_wall.a_fw_inboard,
            self.data.build.dr_fw_inboard,
            self.data.fwbs.f_a_fw_coolant_inboard,
            self.data.first_wall.a_fw_outboard,
            self.data.build.dr_fw_outboard,
            self.data.fwbs.f_a_fw_coolant_outboard,
        )

        # First wall mass, excluding armour (kg)
        self.data.fwbs.m_fw_total = (
            self.data.fwbs.den_steel * self.data.fwbs.vol_fw_total
        )

        # First wall armour volume (m^3)
        self.data.fwbs.fw_armour_vol = _fw_armour_volume_m3(
            self.data.physics.a_plasma_surface, self.data.fwbs.fw_armour_thickness
        )

        # First wall armour mass (kg)
        self.data.fwbs.fw_armour_mass = _fw_armour_mass_kg(self.data.fwbs.fw_armour_vol)

        self.data.fwbs.breeder_f = _clamped_breeder_fraction(self.data.fwbs.breeder_f)

        (
            self.data.fwbs.f_vol_blkt_li4sio4,
            self.data.fwbs.f_vol_blkt_tibe12,
            self.data.fwbs.m_blkt_tibe12,
            self.data.fwbs.m_blkt_li4sio4,
            self.data.fwbs.f_vol_blkt_steel,
            self.data.fwbs.m_blkt_steel_total,
            self.data.fwbs.m_blkt_total,
        ) = _blanket_material_composition(
            self.data.fwbs.vol_blkt_total,
            self.data.fwbs.breeder_f,
            self.data.fwbs.breeder_multiplier,
            self.data.fwbs.vfcblkt,
            self.data.fwbs.vfpblkt,
            self.data.fwbs.den_steel,
        )

        # TODO sort this out so that costs model uses new variables.
        # #327 For backwards compatibility, set the old blanket masses the same:
        self.data.fwbs.m_blkt_beryllium = self.data.fwbs.m_blkt_tibe12
        self.data.fwbs.m_blkt_li2o = self.data.fwbs.m_blkt_li4sio4

        # Total mass of first wall and blanket
        self.data.fwbs.armour_fw_bl_mass = _armour_fw_blanket_mass_kg(
            self.data.fwbs.fw_armour_mass,
            self.data.fwbs.m_fw_total,
            self.data.fwbs.m_blkt_total,
        )

    def nuclear_heating_magnets(self, output: bool):
        """Nuclear heating in the magnets for CCFE HCPB model

        This subroutine calculates the nuclear heating in the
        coils.
        PROCESS Engineering paper (M. Kovari et al.)

        Parameters
        ----------
        output: bool

        """
        # First wall void fractions

        # inboard FW coolant void fraction
        self.data.fwbs.f_a_fw_coolant_inboard = _fw_coolant_void_fraction(
            self.data.fwbs.radius_fw_channel,
            self.data.fwbs.dx_fw_module,
            self.data.build.dr_fw_inboard,
        )

        # outboard FW coolant void fraction
        self.data.fwbs.f_a_fw_coolant_outboard = self.data.fwbs.f_a_fw_coolant_inboard

        # mean FW coolant void fraction
        vffwm = self.data.fwbs.f_a_fw_coolant_inboard

        # Calculate smeared densities of blanket sections
        # Each density is committed in turn so that state is preserved if a later
        # division fails (the baseline writes them one at a time).
        self.data.ccfe_hcpb.armour_density = _armour_smeared_density(vffwm)
        self.data.ccfe_hcpb.fw_density = _fw_smeared_density(
            self.data.fwbs.den_steel, vffwm
        )
        self.data.ccfe_hcpb.blanket_density = _blanket_smeared_density(
            self.data.fwbs.m_blkt_total, self.data.fwbs.vol_blkt_total
        )
        self.data.ccfe_hcpb.shield_density = _shield_smeared_density(
            self.data.fwbs.whtshld, self.data.fwbs.vol_shld_total
        )

        # Picking the largest value for VV thickness
        self.data.ccfe_hcpb.vv_density = _vv_smeared_density(
            self.data.build.dr_vv_inboard,
            self.data.build.dr_vv_outboard,
            self.data.fwbs.m_vv,
            self.data.fwbs.vol_vv,
        )

        # Calculation of average blanket/shield thickness [m]
        if self.data.physics.itart == 1:
            # There is no inner blanket for TART design [m]
            th_blanket_av = self.data.build.dr_blkt_outboard

            # The CP shield in considered in a separate calculation [m]
            th_shield_av = self.data.build.dr_shld_outboard

        else:
            # Average breeding blanket thickness [m]
            th_blanket_av = _mean_thickness(
                self.data.build.dr_blkt_outboard, self.data.build.dr_blkt_inboard
            )

            # Average neutronic shield thickness [m]
            th_shield_av = _mean_thickness(
                self.data.build.dr_shld_outboard, self.data.build.dr_shld_inboard
            )

        # Exponents (tonne/m2)
        # Blanket exponent (/1000 for kg -> tonnes)
        self.data.ccfe_hcpb.x_blanket = _blanket_line_density(
            self.data.ccfe_hcpb.armour_density,
            self.data.fwbs.fw_armour_thickness,
            self.data.ccfe_hcpb.fw_density,
            self.data.build.dr_fw_inboard,
            self.data.build.dr_fw_outboard,
            self.data.ccfe_hcpb.blanket_density,
            th_blanket_av,
        )

        # Shield exponent(/1000 for kg -> tonnes)
        self.data.ccfe_hcpb.x_shield = _shield_line_density(
            self.data.ccfe_hcpb.shield_density,
            th_shield_av,
            self.data.ccfe_hcpb.vv_density,
            self.data.build.dr_vv_inboard,
            self.data.build.dr_vv_outboard,
        )

        # If spherical tokamak, this is outboard only. pnuc_cp_tf is evaluated separately
        if self.data.physics.itart == 1:
            # Nuclear heating in outobard TF coil legs (m_tf_return_legs_total)
            # Unit heating (W/kg/GW of fusion power) x legs mass only (kg)
            self.data.ccfe_hcpb.tfc_nuc_heating = _tf_unit_nuclear_heating(
                self.data.ccfe_hcpb.x_blanket,
                self.data.ccfe_hcpb.x_shield,
                self.data.tfcoil.m_tf_return_legs_total,
            )
        else:
            # Nuclear heating in TF coil
            # Unit heating (W/kg/GW of fusion power) x total mass (kg)
            self.data.ccfe_hcpb.tfc_nuc_heating = _tf_unit_nuclear_heating(
                self.data.ccfe_hcpb.x_blanket,
                self.data.ccfe_hcpb.x_shield,
                self.data.tfcoil.m_tf_coils_total,
            )

        # Total heating (MW)
        self.data.fwbs.p_tf_nuclear_heat_mw = _tf_nuclear_heating_mw(
            self.data.ccfe_hcpb.tfc_nuc_heating, self.data.physics.p_fusion_total_mw
        )

        if output:
            po.oheadr(self.outfile, "Nuclear Heating Magnets Before Renormalisation")
            po.ovarre(
                self.outfile,
                "Shield line density (tonne/m2)",
                "(x_shield)",
                self.data.ccfe_hcpb.x_shield,
            )
            po.ovarre(
                self.outfile,
                "Blanket line density (tonne/m2)",
                "(x_blanket)",
                self.data.ccfe_hcpb.x_blanket,
            )
            po.ovarre(
                self.outfile,
                "Unit nuclear heating in TF coil (W/GW)",
                "(tfc_nuc_heating)",
                self.data.ccfe_hcpb.tfc_nuc_heating,
            )
            po.ovarre(
                self.outfile,
                "Total nuclear heating in TF coil (MW)",
                "(p_tf_nuclear_heat_mw.)",
                self.data.fwbs.p_tf_nuclear_heat_mw,
            )
            po.ovarre(
                self.outfile,
                "total mass of the TF coils (kg)",
                "(m_tf_coils_total)",
                self.data.tfcoil.m_tf_coils_total,
            )

    @staticmethod
    def nuclear_heating_fw(
        m_fw_total: float, fw_armour_u_nuc_heating: float, p_fusion_total_mw: float
    ) -> float:
        """Calculate the nuclear heating in the first wall (FW) for the CCFE HCPB model.

        Parameters
        ----------
        m_fw_total:
            Total mass of the first wall (kg).
        fw_armour_u_nuc_heating:
            Unit nuclear heating of the FW and armour (W/kg per W of fusion power).
        p_fusion_total_mw:
            Total fusion power (MW).

        Returns
        -------
        :
            Total nuclear heating in the first wall (MW).

        Raises
        ------
        ProcessValueError
            If the calculated nuclear heating is negative.
        """
        # Total nuclear heating in FW (MW)
        p_fw_nuclear_heat_total_mw = _fw_nuclear_heating_mw(
            m_fw_total, fw_armour_u_nuc_heating, p_fusion_total_mw
        )

        if p_fw_nuclear_heat_total_mw < 0:
            raise ProcessValueError(
                f"""Error in nuclear_heating_fw. {p_fw_nuclear_heat_total_mw = },
                {p_fusion_total_mw = }, {m_fw_total = }"""
            )
        return p_fw_nuclear_heat_total_mw

    @staticmethod
    def nuclear_heating_blanket(
        m_blkt_total: float, p_fusion_total_mw: float
    ) -> tuple[float, float]:
        """Calculates the nuclear heating in the blanket for the CCFE HCPB model.

        Parameters
        ----------
        m_blkt_total:
            Total mass of the blanket in kilograms.
        p_fusion_total_mw:
            Total fusion power in megawatts.

        Returns
        -------
        :
            p_blkt_nuclear_heat_total_mw (float): Total nuclear heating in the blanket
            (MW).
            - exp_blanket (float): Exponential blanket factor (dimensionless).

        Raises
        ------
        ProcessValueError
            If the calculated nuclear heating is less than 1 MW.
        """
        p_blkt_nuclear_heat_total_mw, exp_blanket, m_blkt_total_tonnes = (
            _blanket_nuclear_heating(m_blkt_total, p_fusion_total_mw)
        )

        if p_blkt_nuclear_heat_total_mw < 1:
            logger.error(
                "Blanket heating is <1 MW or NaN. Is something wrong? "
                "p_blkt_nuclear_heat_total_mw=%s, exp_blanket=%s, "
                "p_fusion_total_mw=%s, m_blkt_total_tonnes%s",
                p_blkt_nuclear_heat_total_mw,
                exp_blanket,
                p_fusion_total_mw,
                m_blkt_total_tonnes,
            )

        return p_blkt_nuclear_heat_total_mw, exp_blanket

    @staticmethod
    def nuclear_heating_shield(
        itart: int,
        dr_shld_outboard: float,
        dr_shld_inboard: float,
        shield_density: float,
        whtshld: float,
        x_blanket: float,
        p_fusion_total_mw: float,
    ) -> tuple[float, float, float, float]:
        """Calculate the nuclear heating in the shield for the CCFE HCPB model.

        This method calculates the nuclear heating in the shield using empirical
        coefficients and exponents, based on the shield's geometry, density,
        and the total fusion power. The calculation distinguishes
        between spherical tokamak and
        conventional configurations for the average shield thickness.

        Parameters
        ----------
        itart:
            Indicator for spherical tokamak (1 if ST, else 0).
        dr_shld_outboard:
            Outboard shield thickness (m).
        dr_shld_inboard:
            Inboard shield thickness (m).
        shield_density:
            Shield smeared density (kg/m^3).
        whtshld:
            Shield mass (kg).
        x_blanket:
            Blanket line density (tonne/m^2).
        p_fusion_total_mw:
            Total fusion power (MW).

        Returns
        -------
        :
            p_shld_nuclear_heat_mw (float): Total nuclear heating in shield (MW).
            - exp_shield1 (float): First exponential factor for shield heating.
            - exp_shield2 (float): Second exponential factor for shield heating.
            - shld_u_nuc_heating (float): Unit nuclear heating of shield
                (W/kg/GW of fusion power) x mass.

        """
        # Calculation of average blanket/shield thickness [m]
        if itart == 1:
            # The CP shield in considered in a separate calculation
            dr_shld_average = dr_shld_outboard
        else:
            # Average neutronic shield thickness [m]
            dr_shld_average = _mean_thickness(dr_shld_outboard, dr_shld_inboard)

        return _shield_nuclear_heating(
            whtshld, shield_density, dr_shld_average, x_blanket, p_fusion_total_mw
        )

    def powerflow_calc(self, output: bool):
        """Calculations for powerflow

        Parameters
        ----------
        output:

        """
        # Radiation power incident on HCD apparatus and first wall (MW)
        (self.data.fwbs.p_fw_hcd_rad_total_mw, self.data.fwbs.p_fw_rad_total_mw) = (
            _fw_radiation_split_mw(
                self.data.physics.p_plasma_rad_mw,
                self.data.fwbs.p_div_rad_total_mw,
                self.data.fwbs.f_a_fw_outboard_hcd,
            )
        )

        # If we have chosen pressurised water as the blanket coolant, set the
        # coolant outlet temperature as 20 deg C below the boiling point
        if self.data.fwbs.i_blkt_coolant_type == CoolantType.WATER:
            outlet_saturated_fluid_properties = FluidProperties.of(
                "Water",
                pressure=self.data.fwbs.pres_blkt_coolant * 1.0e6,
                vapor_quality=0,
            )
            self.data.fwbs.temp_blkt_coolant_out = (
                outlet_saturated_fluid_properties.temperature - 20.0
            )  # in K

        # Surface heat flux on first wall (outboard and inboard) (MW)
        (self.data.fwbs.psurffwo, self.data.fwbs.psurffwi) = _surface_heat_fluxes_mw(
            self.data.fwbs.p_fw_rad_total_mw,
            self.data.first_wall.a_fw_outboard,
            self.data.first_wall.a_fw_total,
            self.data.current_drive.p_beam_orbit_loss_mw,
            self.data.physics.p_fw_alpha_mw,
        )

        match PumpingPowerModelTypes(self.data.fwbs.i_p_coolant_pumping):
            case PumpingPowerModelTypes.FRACTION_OF_HEAT:
                # User sets mechanical pumping power directly
                (
                    self.data.heat_transport.p_fw_coolant_pump_mw,
                    self.data.heat_transport.p_blkt_coolant_pump_mw,
                    self.data.heat_transport.p_shld_coolant_pump_mw,
                    self.data.heat_transport.p_div_coolant_pump_mw,
                ) = pumping_powers_as_fractions(
                    f_p_fw_coolant_pump_total_heat=self.data.heat_transport.f_p_fw_coolant_pump_total_heat,
                    f_p_blkt_coolant_pump_total_heat=self.data.heat_transport.f_p_blkt_coolant_pump_total_heat,
                    f_p_shld_coolant_pump_total_heat=self.data.heat_transport.f_p_shld_coolant_pump_total_heat,
                    f_p_div_coolant_pump_total_heat=self.data.heat_transport.f_p_div_coolant_pump_total_heat,
                    p_fw_nuclear_heat_total_mw=self.data.fwbs.p_fw_nuclear_heat_total_mw,
                    psurffwi=self.data.fwbs.psurffwi,
                    psurffwo=self.data.fwbs.psurffwo,
                    p_blkt_nuclear_heat_total_mw=self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                    p_shld_nuclear_heat_mw=self.data.heat_transport.p_shld_secondary_heat_mw,
                    p_cp_shield_nuclear_heat_mw=self.data.fwbs.p_cp_shield_nuclear_heat_mw,
                    p_plasma_separatrix_mw=self.data.physics.p_plasma_separatrix_mw,
                    p_div_nuclear_heat_total_mw=self.data.fwbs.p_div_nuclear_heat_total_mw,
                    p_div_rad_total_mw=self.data.fwbs.p_div_rad_total_mw,
                )
            case PumpingPowerModelTypes.CALCULATE_PRESSURE_DROP:
                # Calculate the required material properties of the FW and BB coolant.
                self.primary_coolant_properties(output=output)
                # Mechanical pumping power is calculated for first wall and blanket
                self.thermo_hydraulic_model(output)

                # For divertor and shield, mechanical pumping power is a fraction
                # of thermal power removed by coolant
                self.data.heat_transport.p_shld_coolant_pump_mw = _shld_coolant_pump_mw(
                    self.data.heat_transport.f_p_shld_coolant_pump_total_heat,
                    self.data.fwbs.p_shld_nuclear_heat_mw,
                    self.data.fwbs.p_cp_shield_nuclear_heat_mw,
                )
                self.data.heat_transport.p_div_coolant_pump_mw = _div_coolant_pump_mw(
                    self.data.heat_transport.f_p_div_coolant_pump_total_heat,
                    self.data.physics.p_plasma_separatrix_mw,
                    self.data.fwbs.p_div_nuclear_heat_total_mw,
                    self.data.fwbs.p_div_rad_total_mw,
                )
                if output:
                    po.ovarre(
                        self.outfile,
                        "Mechanical pumping power for FW and blanket cooling loop "
                        "including heat exchanger (MW)",
                        "(p_fw_blkt_coolant_pump_mw)",
                        self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
                        "OP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Pumping power for FW and Blanket multiplier factor",
                        "(f_p_fw_blkt_pump)",
                        self.data.primary_pumping.f_p_fw_blkt_pump,
                        "IP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Mechanical pumping power for divertor (MW)",
                        "(p_div_coolant_pump_mw)",
                        self.data.heat_transport.p_div_coolant_pump_mw,
                        "OP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Mechanical pumping power for shield and vacuum vessel (MW)",
                        "(p_shld_coolant_pump_mw)",
                        self.data.heat_transport.p_shld_coolant_pump_mw,
                        "OP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Radius of blanket cooling channels (m)",
                        "(radius_blkt_channel)",
                        self.data.fwbs.radius_blkt_channel,
                    )
                    po.ovarre(
                        self.outfile,
                        "Radius of 90 degree coolant channel bend (m)",
                        "(radius_blkt_channel_90_bend)",
                        self.data.fwbs.radius_blkt_channel_90_bend,
                    )
                    po.ovarre(
                        self.outfile,
                        "Radius of 180 degree coolant channel bend (m)",
                        "(radius_blkt_channel_180_bend)",
                        self.data.fwbs.radius_blkt_channel_180_bend,
                    )

            case PumpingPowerModelTypes.INPUT_PRESSURE_DROP:
                # Issue #503
                # Mechanical pumping power is calculated using specified pressure drop
                # for first wall and blanket circuit, including heat exchanger and pipes
                # N.B. Currenlty i_p_coolant_pumping==3 uses separate variables found in
                # primary_pumping_variables rather than self.data.fwbs.
                # The pressure (p_he) is assumed to be the pressure at the
                # blanket inlet/pump oulet.
                # The pressures (found in fwbs_variables) for coolants using
                # i_p_coolant_pumping==2 are assumed to be the pressure at the
                # blanket oulet/pump inlet.
                # The equation below is used for i_p_coolant_pumping==2:
                # pfactor = ((pressure+deltap)/pressure)**((gamma-1.0d0)/gamma)
                pfactor = _primary_pressure_ratio(
                    self.data.primary_pumping.p_he,
                    self.data.primary_pumping.dp_he,
                    self.data.primary_pumping.gamma_he,
                )
                t_in_compressor, fpump = _compressor_inlet_and_fpump(
                    self.data.primary_pumping.t_in_bb,
                    self.data.primary_pumping.t_out_bb,
                    self.data.fwbs.etaiso,
                    pfactor,
                )
                p_plasma = _plasma_absorbed_power_mw(
                    self.data.fwbs.p_fw_nuclear_heat_total_mw,
                    self.data.fwbs.psurffwi,
                    self.data.fwbs.psurffwo,
                    self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                )
                self.data.primary_pumping.p_fw_blkt_coolant_pump_mw = (
                    _fw_blkt_pump_power_mw(
                        self.data.primary_pumping.f_p_fw_blkt_pump, fpump, p_plasma
                    )
                )

                # For divertor and shield, mechanical pumping power is a fraction of
                # thermal power removed by coolant
                self.data.heat_transport.p_shld_coolant_pump_mw = _shld_coolant_pump_mw(
                    self.data.heat_transport.f_p_shld_coolant_pump_total_heat,
                    self.data.fwbs.p_shld_nuclear_heat_mw,
                    self.data.fwbs.p_cp_shield_nuclear_heat_mw,
                )
                self.data.heat_transport.p_div_coolant_pump_mw = _div_coolant_pump_mw(
                    self.data.heat_transport.f_p_div_coolant_pump_total_heat,
                    self.data.physics.p_plasma_separatrix_mw,
                    self.data.fwbs.p_div_nuclear_heat_total_mw,
                    self.data.fwbs.p_div_rad_total_mw,
                )
                if output:
                    po.oheadr(self.outfile, "Pumping for primary coolant (helium)")
                    po.ovarre(
                        self.outfile,
                        "Pressure drop in FW and blanket coolant incl. hx and "
                        "pipes [Pa]",
                        "(dp_he)",
                        self.data.primary_pumping.dp_he,
                    )
                    po.ovarre(
                        self.outfile,
                        "Fraction of FW and blanket thermal power required for pumping",
                        "(fpump)",
                        fpump,
                        "OP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Total power absorbed by FW & blanket (MW)",
                        "(p_plasma)",
                        p_plasma,
                        "OP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Inlet temperature of FW & blanket coolant pump (K)",
                        "(t_in_compressor)",
                        t_in_compressor,
                        "OP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Coolant pump outlet/Inlet temperature of FW & blanket (K)",
                        "(t_in_bb)",
                        self.data.primary_pumping.t_in_bb,
                    )
                    po.ovarre(
                        self.outfile,
                        "Outlet temperature of FW & blanket (K)",
                        "(t_out_bb)",
                        self.data.primary_pumping.t_out_bb,
                    )
                    po.ovarre(
                        self.outfile,
                        "Mechanical pumping power for FW and "
                        "blanket cooling loop including heat exchanger (MW)",
                        "(p_fw_blkt_coolant_pump_mw)",
                        self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
                        "OP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Pumping power for FW and Blanket multiplier factor",
                        "(f_p_fw_blkt_pump)",
                        self.data.primary_pumping.f_p_fw_blkt_pump,
                        "IP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Mechanical pumping power for divertor (MW)",
                        "(p_div_coolant_pump_mw)",
                        self.data.heat_transport.p_div_coolant_pump_mw,
                        "OP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Mechanical pumping power for shield and vacuum vessel (MW)",
                        "(p_shld_coolant_pump_mw)",
                        self.data.heat_transport.p_shld_coolant_pump_mw,
                        "OP ",
                    )
                    po.ovarre(
                        self.outfile,
                        "Radius of blanket cooling channels (m)",
                        "(radius_blkt_channel)",
                        self.data.fwbs.radius_blkt_channel,
                    )
                    po.ovarre(
                        self.outfile,
                        "Radius of 90 degree coolant channel bend (m)",
                        "(radius_blkt_channel_90_bend)",
                        self.data.fwbs.radius_blkt_channel_90_bend,
                    )
                    po.ovarre(
                        self.outfile,
                        "Radius of 180 degree coolant channel bend (m)",
                        "(radius_blkt_channel_180_bend)",
                        self.data.fwbs.radius_blkt_channel_180_bend,
                    )

    @staticmethod
    def st_cp_angle_fraction(z_cp_top, r_cp_mid, r_cp_top, rmajor):
        """
        Estimates the CP angular solid angle coverage fration
        Equation (1-3) from
        ref : P. Guest THE-REVIEW OF SCIENTIFIC INSTRUMENTS, vol 32, n 2 (1960)

        Parameters
        ----------
        z_cp_top :
            Centrepost shield half height [m]
        r_cp_top :
            Centrepost top radius [m]
        r_cp_mid :
            Centrepost mid-plane radius [m]
        rmajor :
            Plasma major radius [m]

        Returns
        -------
        type
            Solid angle fraction covered by the CP [-]
        """
        return _st_cp_angle_fraction(z_cp_top, r_cp_mid, r_cp_top, rmajor)

    def st_tf_centrepost_fast_neut_flux(self, p_neutron_total_mw, sh_width, rmajor):
        """
        Routine calculating the fast neutron (E > 0.1 MeV) flux reaching the TF
        at the centerpost. These calculation are made from a CP only MCNP fit
        with a variable tungsten carbide shield with 13% water cooling. The
        TF size is kept constant in the MCNP runs in such a way tha it increases
        size.
        This subroutine uses an shielding length per decade (/10 drop in flux)
        of 16.6 cm, close to the "15 - 16 cm" of Menard et al. 2016.
        (This is an e-folding lenth of 7.22 cm.)

        Parameters
        ----------
        p_neutron_total_mw :
            neutron fusion power [MW]
        sh_width :
            Neutron shield width [m]
        rmajor :
            Plasma major radius [m]
        """
        # Superconducting CP only: the flux is zero for other conductor types
        if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
            return _cp_neutron_flux_superconducting(p_neutron_total_mw, sh_width, rmajor)
        return 0

    def st_centrepost_nuclear_heating(self, pneut, sh_width):
        """
        Estimates the nuclear power absorbed by the ST centrepost magnet
        This routine calculates the neutron power absorbed by a
        copper spherical tokamak centrepost.
        The calculation estimates the fraction of neutrons hitting
        the centrepost from a point source at the plasma centre,
        and assumes an average path length of 2*r_cp_outer, and an
        e-folding decay length of 0.08m (copper-water mixture).
        J D Galambos, STAR Code : Spherical Tokamak Analysis and Reactor Code,
        unpublished internal Oak Ridge document

        Parameters
        ----------
        pneut :
            14 MeV plasma neutron power generated by the plasma [MW]
        sh_width :
            Thickeness of the centrepost neutron shield [m]

        Returns
        -------
        type
            Nuclear nuclear heat deposited in the centrepost TF coil [MW],
            Nuclear nuclear heat deposited in the centrepost shield [MW],
            Total nuclear heat deposited in the centrepost shield [MW])
        """
        # Aluminium CP; all other conductor types use the copper/superconducting fit
        if self.data.tfcoil.i_tf_sup == TFConductorModel.HELIUM_COOLED_ALUMINIUM:
            return _cp_nuclear_heating_aluminium(pneut, sh_width)
        return _cp_nuclear_heating_copper_superconducting(
            pneut, sh_width, self.data.physics.rmajor
        )

    def write_output(self):
        """Output CCFE HCPB information"""
        po.oheadr(self.outfile, "First wall and blanket : CCFE HCPB model")

        self.output_blkt_volumes_and_areas()

        po.osubhd(self.outfile, "Blanket Composition by volume :")

        po.ovarre(
            self.outfile,
            "Titanium beryllide fraction",
            "(f_vol_blkt_tibe12)",
            self.data.fwbs.f_vol_blkt_tibe12,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Lithium orthosilicate fraction",
            "(f_vol_blkt_li4sio4)",
            self.data.fwbs.f_vol_blkt_li4sio4,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Steel fraction",
            "(f_vol_blkt_steel)",
            self.data.fwbs.f_vol_blkt_steel,
            "OP ",
        )
        po.ovarre(self.outfile, "Coolant fraction", "(vfcblkt)", self.data.fwbs.vfcblkt)
        po.ovarre(
            self.outfile, "Purge gas fraction", "(vfpblkt)", self.data.fwbs.vfpblkt
        )

        po.osubhd(self.outfile, "Component Volumes :")

        po.ovarre(
            self.outfile,
            "First Wall Armour Volume (m3)",
            "(fw_armour_vol)",
            self.data.fwbs.fw_armour_vol,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "First Wall Volume (m3)",
            "(vol_fw_total)",
            self.data.fwbs.vol_fw_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Blanket Volume (m3)",
            "(vol_blkt_total)",
            self.data.fwbs.vol_blkt_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Shield Volume (m3)",
            "(vol_shld_total)",
            self.data.fwbs.vol_shld_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Vacuum vessel volume (m3)",
            "(vol_vv)",
            self.data.fwbs.vol_vv,
            "OP ",
        )

        po.osubhd(self.outfile, "Component Masses :")

        po.ovarre(
            self.outfile,
            "First Wall Armour Mass (kg)",
            "(fw_armour_mass)",
            self.data.fwbs.fw_armour_mass,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "First Wall Mass, excluding armour (kg)",
            "(m_fw_total)",
            self.data.fwbs.m_fw_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Blanket Mass - Total(kg)",
            "(m_blkt_total)",
            self.data.fwbs.m_blkt_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "    Blanket Mass - TiBe12 (kg)",
            "(m_blkt_tibe12)",
            self.data.fwbs.m_blkt_tibe12,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "    Blanket Mass - Li4SiO4 (kg)",
            "(m_blkt_li4sio4)",
            self.data.fwbs.m_blkt_li4sio4,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "    Blanket Mass - Steel (kg)",
            "(m_blkt_steel_total)",
            self.data.fwbs.m_blkt_steel_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total mass of armour, first wall and blanket (kg)",
            "(armour_fw_bl_mass)",
            self.data.fwbs.armour_fw_bl_mass,
            "OP ",
        )
        po.ovarre(
            self.outfile, "Shield Mass (kg)", "(whtshld)", self.data.fwbs.whtshld, "OP "
        )
        po.ovarre(
            self.outfile, "Vacuum vessel mass (kg)", "(m_vv)", self.data.fwbs.m_vv, "OP "
        )

        #  Nuclear heating section
        po.osubhd(self.outfile, "Nuclear heating :")

        #  ST centre post
        if self.data.physics.itart == 1:
            match TFConductorModel(self.data.tfcoil.i_tf_sup):
                case TFConductorModel.WATER_COOLED_COPPER:
                    po.osubhd(self.outfile, "(Copper resistive centrepost used)")
                case TFConductorModel.SUPERCONDUCTING:
                    po.osubhd(self.outfile, "(Superconducting magnet centrepost used)")
                    po.ovarre(
                        self.outfile,
                        "ST centrepost TF fast neutron fllux (E > 0.1 MeV) [m⁻²s⁻¹]",
                        "(neut_flux_cp)",
                        self.data.fwbs.neut_flux_cp,
                        "OP ",
                    )
                case TFConductorModel.HELIUM_COOLED_ALUMINIUM:
                    po.osubhd(self.outfile, "(Aluminium magnet centrepost used)")

            po.ovarre(
                self.outfile,
                "ST centrepost TF heating (MW)",
                "(pnuc_cp_tf)",
                self.data.fwbs.pnuc_cp_tf,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "ST centrepost shield heating (MW)",
                "(p_cp_shield_nuclear_heat_mw)",
                self.data.fwbs.p_cp_shield_nuclear_heat_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "ST centrepost total heating (MW)",
                "(pnuc_cp)",
                self.data.fwbs.pnuc_cp,
                "OP ",
            )

        po.ovarre(
            self.outfile,
            "Total nuclear heating in TF+PF coils (CS is negligible) (MW)",
            "(p_tf_nuclear_heat_mw)",
            self.data.fwbs.p_tf_nuclear_heat_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total nuclear heating in FW (MW)",
            "(p_fw_nuclear_heat_total_mw)",
            self.data.fwbs.p_fw_nuclear_heat_total_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total nuclear heating in the blanket "
            "(including f_p_blkt_multiplication) (MW)",
            "(p_blkt_nuclear_heat_total_mw)",
            self.data.fwbs.p_blkt_nuclear_heat_total_mw,
            "OP ",
        )
        po.ocmmnt(
            self.outfile,
            "(Note: f_p_blkt_multiplication is fixed for this model inside the code)",
        )
        po.ovarre(
            self.outfile,
            "Total nuclear heating in the shield (MW)",
            "(p_shld_nuclear_heat_mw)",
            self.data.fwbs.p_shld_nuclear_heat_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total nuclear heating in the divertor (MW)",
            "(p_div_nuclear_heat_total_mw)",
            self.data.fwbs.p_div_nuclear_heat_total_mw,
            "OP ",
        )
        po.osubhd(self.outfile, " Diagostic output for nuclear heating :")
        po.ovarre(
            self.outfile,
            "Blanket exponential factor",
            "(exp_blanket)",
            self.data.ccfe_hcpb.exp_blanket,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Shield: first exponential",
            "(exp_shield1)",
            self.data.ccfe_hcpb.exp_shield1,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Shield: second exponential",
            "(exp_shield2)",
            self.data.ccfe_hcpb.exp_shield2,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Solid angle fraction taken by on divertor",
            "(f_ster_div_single)",
            self.data.fwbs.f_ster_div_single,
        )
        po.ovarre(
            self.outfile,
            "Fraction of outboard first wall area covered by HCD and diagnostics",
            "(f_a_fw_outboard_hcd)",
            self.data.fwbs.f_a_fw_outboard_hcd,
        )
        po.ovarre(
            self.outfile,
            "Switch for plant secondary cycle ",
            "(i_thermal_electric_conversion)",
            self.data.fwbs.i_thermal_electric_conversion,
        )
        po.ovarre(
            self.outfile,
            "First wall coolant pressure (Pa)",
            "(pres_fw_coolant)",
            self.data.fwbs.pres_fw_coolant,
        )
        po.ovarre(
            self.outfile,
            "Blanket coolant pressure (Pa)",
            "(pres_blkt_coolant)",
            self.data.fwbs.pres_blkt_coolant,
        )

        if (
            self.data.fwbs.i_p_coolant_pumping
            != PumpingPowerModelTypes.INPUT_PRESSURE_DROP
        ):
            po.ovarre(
                self.outfile,
                "Mechanical pumping power for first wall (MW)",
                "(p_fw_coolant_pump_mw)",
                self.data.heat_transport.p_fw_coolant_pump_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Mechanical pumping power for blanket (MW)",
                "(p_blkt_coolant_pump_mw)",
                self.data.heat_transport.p_blkt_coolant_pump_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Mechanical pumping power for divertor (MW)",
                "(p_div_coolant_pump_mw)",
                self.data.heat_transport.p_div_coolant_pump_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Mechanical pumping power for shield and vacuum vessel (MW)",
                "(p_shld_coolant_pump_mw)",
                self.data.heat_transport.p_shld_coolant_pump_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total electrical coolant pumping power: "
                "first wall, blanket, shield and divertor (MW)",
                "(p_coolant_pump_elec_total_mw)",
                self.data.heat_transport.p_coolant_pump_elec_total_mw,
                "OP ",
            )

        po.ovarre(
            self.outfile,
            "Allowable nominal neutron fluence at first wall (MW.year/m2)",
            "(abktflnc)",
            self.data.costs.abktflnc,
        )
        po.ovarre(
            self.outfile,
            "Blanket half height (m)",
            "(dz_blkt_half)",
            self.data.blanket.dz_blkt_half,
        )
        po.ovarre(
            self.outfile,
            "No of inboard blanket modules poloidally",
            "(n_blkt_inboard_modules_poloidal)",
            self.data.fwbs.n_blkt_inboard_modules_poloidal,
        )
        po.ovarre(
            self.outfile,
            "No of inboard blanket modules toroidally",
            "(n_blkt_inboard_modules_toroidal)",
            self.data.fwbs.n_blkt_inboard_modules_toroidal,
        )
        po.ovarre(
            self.outfile,
            "No of outboard blanket modules poloidally",
            "(n_blkt_outboard_modules_poloidal)",
            self.data.fwbs.n_blkt_outboard_modules_poloidal,
        )
        po.ovarre(
            self.outfile,
            "No of outboard blanket modules toroidally",
            "(n_blkt_outboard_modules_toroidal)",
            self.data.fwbs.n_blkt_outboard_modules_toroidal,
        )
        po.ovarre(
            self.outfile,
            "Isentropic efficiency of first wall / blanket coolant pumps",
            "(etaiso)",
            self.data.fwbs.etaiso,
        )
        po.ovarre(
            self.outfile,
            "First wall area (m^2)",
            "(a_fw_total)",
            self.data.first_wall.a_fw_total,
        )
        po.ovarre(
            self.outfile,
            "First wall area, no holes (m^2)",
            "(a_fw_total_full_coverage)",
            self.data.first_wall.a_fw_total_full_coverage,
        )
        po.ovarre(
            self.outfile,
            "Divertor area (m2)",
            "(a_div_surface_total)",
            self.data.divertor.a_div_surface_total,
        )
        po.ovarre(
            self.outfile,
            "Divertor mass (kg)",
            "(m_div_plate)",
            self.data.divertor.m_div_plate,
        )
