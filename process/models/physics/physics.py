"""Physics models and calculations for the PROCESS fusion reactor design code."""

from __future__ import annotations

import logging
import math
from enum import IntEnum, unique
from types import DynamicClassAttribute
from typing import TYPE_CHECKING

import numba as nb
import numpy as np

import process.models.physics.fusion_reactions as reactions
from process.core import constants
from process.core import process_output as po
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.impurity_radiation_variables import N_ION_SPECIES, IonSpecies
from process.data_structure.physics_variables import (
    ConfinementRadiationLossModel,
    CurrentProfileIndexModel,
    PlasmaIgnitionModel,
)
from process.data_structure.stellarator_variables import StellaratorModel
from process.models.physics import impurity_radiation
from process.models.physics.bootstrap_current import BootstrapCurrentFractionModel
from process.models.physics.current_drive import (
    CurrentDriveMethodType,
    CurrentDriveModel,
)
from process.models.physics.exhaust import calculate_brunner_divertor_power_splits
from process.models.physics.plasma_profiles import (
    _parabolic_density_weighted_temperature_factor as _parabolic_profile_factor,
)
from process.models.physics.plasma_profiles import (
    _thermal_pressure_vol_avg_pa as _density_weighted_thermal_pressure,
)
from process.models.physics.profiles import (
    DensityProfilePedestalType,
    PlasmaProfileShapeType,
    calculate_profile_shell_contributions,
)
from process.models.pulse import PulseTimings

if TYPE_CHECKING:
    from process.data_structure.physics_variables import PhysicsData
    from process.models.physics.bootstrap_current import PlasmaBootstrapCurrent
    from process.models.physics.confinement_time import PlasmaConfinementTime
    from process.models.physics.density_limit import PlasmaDensityLimit
    from process.models.physics.exhaust import PlasmaExhaust
    from process.models.physics.fusion_reactions import BeamReactions, PlasmaReactions
    from process.models.physics.l_h_transition import PlasmaConfinementTransition
    from process.models.physics.plasma_current import (
        PlasmaCurrent,
        PlasmaDiamagneticCurrent,
    )
    from process.models.physics.plasma_fields import PlasmaFields
    from process.models.physics.plasma_geometry import PlasmaGeom
    from process.models.physics.plasma_profiles import PlasmaProfile
    from process.models.physics.radiation_power import PlasmaRadiation
    from process.models.physics.scrape_off_layer import ScrapeOffLayer

logger = logging.getLogger(__name__)


@nb.jit(nopython=True, cache=True)
def calculate_cylindrical_safety_factor(
    rmajor: float,
    rminor: float,
    plasma_current: float,
    b_plasma_toroidal_on_axis: float,
    kappa95: float,
    triang95: float,
) -> float:
    """Calculate the cylindrical safety factor from the IPDG89 guidelines.

    Parameters
    ----------
    rmajor : float
        Major radius of the plasma (R₀) [m].
    rminor : float
        Minor radius of the plasma (a) [m].
    plasma_current : float
        Plasma current (Iₚ) [A].
    b_plasma_toroidal_on_axis : float
        Toroidal magnetic field on axis (Bᴛ(R₀)) [T].
    kappa95 : float
        Elongation at 95% of the plasma boundary (κ₉₅) [-].
    triang95 : float
        Triangularity at 95% of the plasma boundary (δ₉₅) [-].

    Returns
    -------
    :
        Cylindrical safety factor [-].

    Notes
    -----
    - The cylindrical safety factor is calculated following the IPDG89 guidelines.
    -The formula accounts for plasma elongation and triangularity effects on the
    safety factor through the kappa95 and triang95 parameters.

    """
    # Calculate cyclindrical safety factor from IPDG89
    return (
        ((2 * np.pi) / constants.RMU0)
        * rminor**2
        / (rmajor * plasma_current / b_plasma_toroidal_on_axis)
        * 0.5
        * (1.0 + kappa95**2 * (1.0 + 2.0 * triang95**2 - 1.2 * triang95**3))
    )


@nb.jit(nopython=True, cache=True)
def rether(
    alphan,
    alphat,
    nd_plasma_electrons_vol_avg,
    dlamie,
    te,
    temp_plasma_ion_vol_avg_kev,
    n_charge_plasma_effective_mass_weighted_vol_avg,
):
    """Routine to find the equilibration power between the
    ions and electrons
    This routine calculates the equilibration power between the
    ions and electrons.
    Unknown origin

    Parameters
    ----------
    alphan :
        Density profile index.
    alphat :
        Temperature profile index.
    nd_plasma_electrons_vol_avg :
        Electron density [/m3].
    dlamie :
        ion-electron coulomb logarithm.
    te :
        Electron temperature [keV].
    temp_plasma_ion_vol_avg_kev :
        Ion temperature [keV].
    n_charge_plasma_effective_mass_weighted_vol_avg :
        Mass weighted plasma effective charge.

    Returns
    -------
    pden_ion_electron_equilibration_vol_avg_mw :
        ion/electron equilibration power [MW/m3].

    """
    profie = (1.0 + alphan) ** 2 / (
        (2.0 * alphan - 0.5 * alphat + 1.0) * np.sqrt(1.0 + alphat)
    )
    conie = (
        2.42165e-41
        * dlamie
        * nd_plasma_electrons_vol_avg**2
        * n_charge_plasma_effective_mass_weighted_vol_avg
        * profie
    )

    return conie * (temp_plasma_ion_vol_avg_kev - te) / (te**1.5)


# -----------------------------------------------------
# Diamagnetic and Pfirsch-Schlüter Current Calculations
# -----------------------------------------------------


@nb.jit(nopython=True, cache=True)
def ps_fraction_scene(beta: float) -> float:
    """Calculate the Pfirsch-Schlüter fraction based on the SCENE fit by Tim Hender
    2019.

    Parameters
    ----------
    beta :
        The plasma beta value (β) [-].


    Returns
    -------
    :
        The Pfirsch-Schlüter current fraction [-].

    """
    return -9e-2 * beta


def _calculate_current_profile_index_wesson(qstar: float, q0: float) -> float:
    """Calculate the Wesson current profile index.

    Parameters
    ----------
    qstar : float
        Cylindrical safety factor (q*) [-].
    q0 : float
        Safety factor on axis (q₀) [-].

    Returns
    -------
    :
        The Wesson current profile index (αⱼ) [-].

    Notes
    -----
    - It is recommended to use this method with the other Wesson relations for
    normalised beta and normalised internal inductance.
    - This relation is only true for the cyclindrical plasma approximation.

    References
    ----------
    [1] Wesson, J. (2011) Tokamaks. 4th Edition, 2011 Oxford Science Publications,
    International Series of Monographs on Physics, Volume 149.

    """
    return qstar / q0 - 1.0


@nb.njit(cache=True)
def _phyaux(
    aspect: float,
    densities: tuple[float, float, float, float],
    plasma_current: float,
    sbar: float,
    confinement: tuple[float, float],
    vol_plasma: float,
    burnup_in: float,
) -> tuple[float, float, float, float, float, float, float]:
    """Return burnup, merit, fusion and fuelling rates, burn rate, and alpha times.

    densities contains fuel ions, total and alpha reaction rates per m³,
    and thermal alpha ions, in that order. confinement contains the energy
    confinement time (s) and the particle-to-energy confinement ratio.
    """
    (
        nd_plasma_fuel_ions_vol_avg,
        fusden_total_vol_avg,
        fusden_alpha_total_vol_avg,
        nd_plasma_alphas_thermal_vol_avg,
    ) = densities
    t_energy_confinement, tauratio = confinement
    figmer = 1.0e-6 * plasma_current * aspect**sbar

    fusrat = fusden_total_vol_avg * vol_plasma
    # Alpha particle confinement time (s): number of alphas / production rate.
    t_alpha_confinement = (
        0.0
        if fusden_alpha_total_vol_avg == 0.0  # noqa: RUF069
        else nd_plasma_alphas_thermal_vol_avg / fusden_alpha_total_vol_avg
    )

    # Fractional burnup
    # (Consider detailed model in: G. L. Jackson, V. S. Chan, R. D. Stambaugh,
    # Fusion Science and Technology, vol.64, no.1, July 2013, pp.8-12)
    #
    # burnup = fuel ion-pairs burned / initial fuel ion-pairs
    if burnup_in <= 1.0e-9:
        burnup = (
            nd_plasma_alphas_thermal_vol_avg
            / (nd_plasma_alphas_thermal_vol_avg + 0.5 * nd_plasma_fuel_ions_vol_avg)
            / tauratio
        )
    else:
        burnup = burnup_in

    rndfuel = fusrat
    # Plasma fuelling rate required to satisfy fuel-ion equilibrium (pairs/s).
    molflow_plasma_fuelling_equilibrium = rndfuel / burnup
    f_t_alpha_energy_confinement = t_alpha_confinement / t_energy_confinement

    return (
        burnup,
        figmer,
        fusrat,
        molflow_plasma_fuelling_equilibrium,
        rndfuel,
        t_alpha_confinement,
        f_t_alpha_energy_confinement,
    )


@nb.njit(cache=True)
def _calculate_plasma_masses(
    m_fuel_amu: float,
    m_ions_total_amu: float,
    nd_plasma_ions_total_vol_avg: float,
    nd_plasma_fuel_ions_vol_avg: float,
    nd_plasma_alphas_thermal_vol_avg: float,
    vol_plasma: float,
    nd_plasma_electrons_vol_avg: float,
) -> tuple[float, float, float, float, float]:
    """Calculate the plasma masses.

    Parameters
    ----------
    m_fuel_amu :
        Average mass of fuel [amu].
    m_ions_total_amu :
        Average mass of all ions [amu].
    nd_plasma_ions_total_vol_avg :
        Total ion density [/m³].
    nd_plasma_fuel_ions_vol_avg :
        Fuel ion density [/m³].
    nd_plasma_alphas_thermal_vol_avg :
        Alpha ash density [/m³].
    vol_plasma :
        Plasma volume  [m³].
    nd_plasma_electrons_vol_avg :
        Volume averaged electron density (⟨nₑ⟩) [/m³].

    Returns
    -------
    :
        A tuple containing the masses of the plasma components:
        - m_plasma_fuel_ions: Mass of fuel ions [kg].
        - m_plasma_ions_total: Mass of all ions [kg].
        - m_plasma_alpha: Mass of alpha particles [kg].
        - m_plasma_electron: Mass of electrons [kg].
        - m_plasma: Total plasma mass [kg].

    """
    # Calculate mass of fuel ions
    m_plasma_fuel_ions = (m_fuel_amu * constants.ATOMIC_MASS_UNIT) * (
        nd_plasma_fuel_ions_vol_avg * vol_plasma
    )

    m_plasma_ions_total = (m_ions_total_amu * constants.ATOMIC_MASS_UNIT) * (
        nd_plasma_ions_total_vol_avg * vol_plasma
    )

    m_plasma_alpha = (
        nd_plasma_alphas_thermal_vol_avg * vol_plasma
    ) * constants.ALPHA_MASS

    m_plasma_electron = constants.ELECTRON_MASS * (
        nd_plasma_electrons_vol_avg * vol_plasma
    )

    m_plasma = m_plasma_electron + m_plasma_ions_total

    return (
        m_plasma_fuel_ions,
        m_plasma_ions_total,
        m_plasma_alpha,
        m_plasma_electron,
        m_plasma,
    )


def _calculate_total_plasma_heating_power(
    f_p_alpha_plasma_deposited: float,
    p_alpha_total_mw: float,
    p_non_alpha_charged_mw: float,
    p_plasma_ohmic_mw: float,
    p_hcd_injected_total_mw: float,
) -> float:
    """Calculate the total plasma heating power (Pₕₑₐₜ).

    Parameters
    ----------
    f_p_alpha_plasma_deposited :
        Fraction of alpha power deposited in plasma [-].
    p_alpha_total_mw :
        Total alpha power [MW].
    p_non_alpha_charged_mw :
        Non-alpha charged particle heating power [MW].
    p_plasma_ohmic_mw :
        Ohmic heating power [MW].
    p_hcd_injected_total_mw :
        Total heating power from HCD injection [MW].

    Returns
    -------
    :
        Total plasma heating power (Pₕₑₐₜ) [MW].
    """
    return (
        f_p_alpha_plasma_deposited * p_alpha_total_mw
        + p_non_alpha_charged_mw
        + p_plasma_ohmic_mw
        + p_hcd_injected_total_mw
    )


def _calculate_total_ion_heating_power(
    p_alpha_heating_ions_mw: float,
    p_non_alpha_charged_mw: float,
    p_hcd_injected_ions_mw: float,
    p_electron_ion_equilibration_mw: float,
) -> float:
    """Return ion heating [MW]; positive equilibration transfers power to ions."""
    return (
        (p_alpha_heating_ions_mw + p_non_alpha_charged_mw)
        + p_hcd_injected_ions_mw
        + p_electron_ion_equilibration_mw
    )


def _calculate_total_electron_heating_power(
    p_alpha_heating_electrons_mw: float,
    p_non_alpha_charged_mw: float,
    p_hcd_injected_electrons_mw: float,
    p_plasma_ohmic_mw: float,
) -> float:
    """Return electron heating [MW], excluding ion-electron equilibration."""
    return (
        (p_alpha_heating_electrons_mw + p_non_alpha_charged_mw)
        + p_hcd_injected_electrons_mw
        + p_plasma_ohmic_mw
    )


def _calculate_stored_thermal_energy(
    vol_plasma: float,
    nd_plasma_vol_avg: float,
    temp_plasma_density_weighted_vol_avg_kev: float,
) -> tuple[float, float]:
    """Calculate the stored thermal energy in the (W) plasma.

    Parameters
    ----------
    vol_plasma :
        Plasma volume [m³].
    nd_plasma_vol_avg :
        Volume averaged plasma density (⟨n⟩) [/m³].
    temp_plasma_density_weighted_vol_avg_kev :
        Volume averaged density weighted plasma temperature (⟨T⟩ₙ) [keV].

    Returns
    -------
    :
        A tuple containing:
        - Volume averaged thermal energy density [J/m³].
        - Total stored thermal energy in the plasma [J].

    """
    eden_plasma_thermal_vol_avg = (
        1.5
        * constants.KILOELECTRON_VOLT
        * nd_plasma_vol_avg
        * temp_plasma_density_weighted_vol_avg_kev
    )

    e_plasma_thermal = eden_plasma_thermal_vol_avg * vol_plasma

    return eden_plasma_thermal_vol_avg, e_plasma_thermal


def _plasma_resistance(
    kappa95: float,
    rmajor: float,
    rminor: float,
    temp_plasma_electron_density_weighted_kev: float,
    zeff: float,
    plasma_res_factor: float,
) -> tuple[float, float]:
    """Return neoclassical enhancement and plasma resistance [Ω].

    Parameters
    ----------
    kappa95 :
        Plasma elongation at 95% flux surface (κ₉₅) [-].
    rmajor :
        Major radius of the plasma (R₀) [m].
    rminor :
        Minor radius of the plasma (a) [m].
    temp_plasma_electron_density_weighted_kev :
        Density weighted electron temperature of the plasma (⟨Tₑ⟩ₙ) [keV].
    zeff :
        Effective charge of the plasma (Zₑff) [-].
    plasma_res_factor :
        Plasma resistivity factor [-].

    Returns
    -------
    :
        A tuple containing:
        - Neo-classical resistivity enhancement factor [-].
        - Plasma resistance [Ω].

    """
    # Density weighted electron temperature in 10 keV units
    t10 = temp_plasma_electron_density_weighted_kev / 10.0

    # Plasma resistance, from loop voltage calculation in ITER Physics Design
    # Guidelines: 1989
    res_plasma = (
        plasma_res_factor * 2.15e-9 * zeff * rmajor / (kappa95 * rminor**2 * t10**1.5)
    )

    # Neo-classical resistivity enhancement factor
    # Taken from ITER Physics Design Guidelines: 1989
    # The expression is valid for aspect ratios in the range 2.5 to 4.0

    f_res_plasma_neo = (
        1.0 if 2.5 >= rmajor / rminor <= 4.0 else 4.3 - 0.6 * rmajor / rminor
    )

    res_plasma *= f_res_plasma_neo

    # Check to see if plasma resistance is negative
    return f_res_plasma_neo, res_plasma


def _plasma_ohmic_power(
    f_c_plasma_inductive: float,
    plasma_current: float,
    res_plasma: float,
    vol_plasma: float,
) -> tuple[float, float]:
    """Return ohmic heating density [MW/m³] and power [MW]."""
    # Ohmic heating power per unit volume

    pden_plasma_ohmic_mw = (
        f_c_plasma_inductive * plasma_current**2 * res_plasma * 1.0e-6 / vol_plasma
    )

    # Total ohmic heating power
    p_plasma_ohmic_mw = pden_plasma_ohmic_mw * vol_plasma
    return pden_plasma_ohmic_mw, p_plasma_ohmic_mw


def _integrated_power(power_density_mw: float, volume: float) -> float:
    """Integrate volume-averaged power density [MW/m³] over volume [m³]."""
    return power_density_mw * volume


def _divertor_power(fraction: float, separatrix_power_mw: float) -> float:
    """Return the power [MW] allocated to a divertor leg or SOL."""
    return fraction * separatrix_power_mw


def _ramp_time(plasma_current: float, current_ramp_rate: float) -> float:
    """Return ramp time [s] for current [A] and rate [A/s]."""
    return plasma_current / current_ramp_rate


def _total_thermal_energy(
    electron: float | np.ndarray, ion: float | np.ndarray
) -> float | np.ndarray:
    """Add electron and ion energy or energy density [J] or [J/m³]."""
    return electron + ion


def _impurity_ion_density(impurity_fraction: float, electron_density: float) -> float:
    """Return impurity ion density [m⁻³]."""
    return impurity_fraction * electron_density


def _effective_charge_contribution(
    impurity_fraction: float, mean_ion_charge: float | np.ndarray
) -> float | np.ndarray:
    """Return the impurity contribution to effective charge."""
    return impurity_fraction * mean_ion_charge**2


def _effective_charge_profile(
    impurity_fractions: np.ndarray, charge_profiles: np.ndarray, profile_dtype: np.dtype
) -> np.ndarray:
    """Reduce species-by-radius charge profiles using a fixed output dtype."""
    effective_charge = np.zeros(charge_profiles.shape[1], dtype=profile_dtype)
    for imp, charge_profile in enumerate(charge_profiles):
        # Preserve species order and rounding to the profile dtype at each addition.
        effective_charge = np.asarray(
            effective_charge
            + _effective_charge_contribution(impurity_fractions[imp], charge_profile),
            dtype=profile_dtype,
        )
    return effective_charge


def _power_imbalance(power_in: float, power_out: float) -> float:
    """Return the signed power imbalance [MW]."""
    return power_in - power_out


def _coulomb_log_electron_electron(
    nd_plasma_electrons_vol_avg: float, temp_plasma_electron_vol_avg_kev: float
) -> float:
    """Return the electron-electron Coulomb logarithm."""
    return (
        31.0
        - np.log(nd_plasma_electrons_vol_avg) / 2.0
        + np.log(temp_plasma_electron_vol_avg_kev * 1000.0)
    )


def _coulomb_log_ion_electron(
    nd_plasma_electrons_vol_avg: float, temp_plasma_electron_vol_avg_kev: float
) -> float:
    """Return the ion-electron Coulomb logarithm."""
    return (
        31.3
        - np.log(nd_plasma_electrons_vol_avg) / 2.0
        + np.log(temp_plasma_electron_vol_avg_kev * 1000.0)
    )


def _internal_current_fraction(
    f_c_plasma_bootstrap: float,
    f_c_plasma_diamagnetic: float,
    f_c_plasma_pfirsch_schluter: float,
) -> float:
    """Sum bootstrap, diamagnetic and Pfirsch-Schlüter current fractions."""
    return f_c_plasma_bootstrap + f_c_plasma_diamagnetic + f_c_plasma_pfirsch_schluter


def _inductive_current_fraction(f_c_plasma_non_inductive: float) -> float:
    """Subtract the non-inductive fraction from one and floor the result at 1e-10."""
    return max(1e-10, 1.0 - f_c_plasma_non_inductive)


def _auxiliary_current_fraction(
    f_c_plasma_non_inductive: float, f_c_plasma_internal: float
) -> float:
    """Return the auxiliary driven fraction of plasma current."""
    return f_c_plasma_non_inductive - f_c_plasma_internal


def _beam_alpha_rate_density(p_beam_alpha_mw: float, vol_plasma: float) -> float:
    """Convert beam alpha power [MW] into reactions per [m³] per [s]."""
    return 1000000.0 * p_beam_alpha_mw / constants.DT_ALPHA_ENERGY / vol_plasma


def _fusden_total_vol_avg(
    fusden_plasma_vol_avg: float, beam_alpha_rate_add: float
) -> float:
    """Return total fusion reaction rate density [m⁻³ s⁻¹] (volume-averaged)."""
    return fusden_plasma_vol_avg + beam_alpha_rate_add


def _fusden_alpha_total_vol_avg(
    fusden_plasma_alpha_vol_avg: float, beam_alpha_rate_add: float
) -> float:
    """Return total alpha fusion reaction rate density [m⁻³ s⁻¹] (volume-averaged)."""
    return fusden_plasma_alpha_vol_avg + beam_alpha_rate_add


def _dt_power_with_beam(p_plasma_dt_mw: float, p_beam_alpha_mw: float) -> float:
    """Return total D-T power [MW] from thermal and beam components."""
    return (
        p_plasma_dt_mw
        + 1.0 / (1.0 - constants.DT_NEUTRON_ENERGY_FRACTION) * p_beam_alpha_mw
    )


def _fusrat_total(fusden_total_vol_avg: float, vol_plasma: float) -> float:
    """Return total fusion reaction rate [s⁻¹]."""
    return fusden_total_vol_avg * vol_plasma


def _fusion_gain(
    p_fusion_total_mw: float,
    p_hcd_injected_total_mw: float,
    p_beam_orbit_loss_mw: float,
    p_plasma_ohmic_mw: float,
) -> float:
    """Return fusion power divided by applied heating power (Qₚₗₐₛₘₐ).

    Parameters
    ----------
    p_fusion_total_mw :
        Total fusion power [MW].
    p_hcd_injected_total_mw :
        Total injected heating power [MW].
    p_beam_orbit_loss_mw :
        Beam orbit loss power [MW].
    p_plasma_ohmic_mw :
        Ohmic heating power [MW].

    Returns
    -------
    :
        Fusion gain (Qₚₗₐₛₘₐ) [-].

    """
    return p_fusion_total_mw / (
        p_hcd_injected_total_mw + p_beam_orbit_loss_mw + p_plasma_ohmic_mw
    )


def _neutron_surface_power_density(
    p_neutron_total_mw: float, a_plasma_surface: float
) -> float:
    """Return surface-averaged neutron load [MW/m²]."""
    return p_neutron_total_mw / a_plasma_surface


def _separatrix_power_normalizer(p_plasma_separatrix_mw: float) -> float:
    """Return the normalizer keeping separatrix power positive [MW]."""
    return 1 - np.exp(-p_plasma_separatrix_mw)


def _upper_divertor_power(
    f_p_div_lower_separatrix: float, p_plasma_separatrix_mw: float
) -> float:
    """Return upper divertor power [MW]."""
    return (1.0 - f_p_div_lower_separatrix) * p_plasma_separatrix_mw


def _magnetic_stored_energy(ind_plasma: float, plasma_current: float) -> float:
    """Return the plasma stored magnetic energy [J].

    Parameters
    ----------
    ind_plasma :
        Plasma inductance (L) [H].
    plasma_current :
        Plasma current (Iₚ) [A].

    Returns
    -------
    :
        Plasma stored magnetic energy [J].
    """
    return 0.5 * ind_plasma * plasma_current**2


def _pscalingmw(
    p_electron_transport_loss_mw: float, p_ion_transport_loss_mw: float
) -> float:
    """Sum electron and ion transport power losses [MW]."""
    return p_electron_transport_loss_mw + p_ion_transport_loss_mw


def _separatrix_radial_separation(f_p_div_lower_separatrix: float) -> float:
    """Return the Brunner outboard-midplane separatrix separation [m]."""
    if f_p_div_lower_separatrix < 4.5e-5:
        return 1.5e-2
    if f_p_div_lower_separatrix > (1.0e0 - 4.5e-5):
        return -1.5e-2
    return -2.0e0 * 1.5e-3 * math.atanh(2.0e0 * (f_p_div_lower_separatrix - 0.5e0))


def _total_radiation_fraction(
    f_p_plasma_separatrix_rad: float, rad_fraction_sol: float
) -> float:
    """Return combined plasma and SOL radiation fraction [-]."""
    return (
        f_p_plasma_separatrix_rad + (1.0 - f_p_plasma_separatrix_rad) * rad_fraction_sol
    )


def _greenwald_density_ratio(
    nd_plasma_electron_max_array: float, nd_plasma_electrons_vol_avg: float
) -> float:
    """Return the ratio of the limit to the volume-average density [-]."""
    return nd_plasma_electron_max_array / nd_plasma_electrons_vol_avg


def _nd_plasma_alphas_thermal_vol_avg(
    nd_plasma_electrons_vol_avg: float, f_nd_alpha_thermal_electron: float
) -> float:
    """Return number density [m⁻³] from an electron density fraction."""
    return nd_plasma_electrons_vol_avg * f_nd_alpha_thermal_electron


def _proton_density_initial(
    f_nd_protium_electrons: float,
    nd_plasma_electrons_vol_avg: float,
    nd_plasma_alphas_thermal_vol_avg: float,
    f_plasma_fuel_helium3: float,
) -> float:
    """Return proton density [m⁻³] with the user-supplied floor."""
    return max(
        f_nd_protium_electrons * nd_plasma_electrons_vol_avg,
        nd_plasma_alphas_thermal_vol_avg * (f_plasma_fuel_helium3 + 0.001),
    )


def _proton_density_from_fusion(
    f_nd_protium_electrons: float,
    nd_plasma_electrons_vol_avg: float,
    nd_plasma_alphas_thermal_vol_avg: float,
    fusden_plasma_protons_vol_avg: float,
    fusden_alpha_total_vol_avg: float,
) -> float:
    """Return proton density [m⁻³] with the user-supplied floor."""
    return max(
        f_nd_protium_electrons * nd_plasma_electrons_vol_avg,
        nd_plasma_alphas_thermal_vol_avg
        * fusden_plasma_protons_vol_avg
        / fusden_alpha_total_vol_avg,
    )


def _nd_beam_ions(
    nd_plasma_electrons_vol_avg: float, f_nd_beam_electron: float
) -> float:
    """Return number density [m⁻³] from an electron density fraction."""
    return nd_plasma_electrons_vol_avg * f_nd_beam_electron


def _impurity_charge_density(
    mean_ion_charge: float, impurity_fraction: float, nd_plasma_electrons_vol_avg: float
) -> float:
    """Return the mean impurity charge times its density [m⁻³]."""
    return mean_ion_charge * (impurity_fraction * nd_plasma_electrons_vol_avg)


def _fuel_charge_density(
    nd_plasma_electrons_vol_avg: float,
    nd_plasma_alphas_thermal_vol_avg: float,
    nd_plasma_protons_vol_avg: float,
    nd_beam_ions: float,
    znimp: float,
) -> float:
    """Return the fuel charge density from quasineutrality [m⁻³]."""
    return (
        nd_plasma_electrons_vol_avg
        - 2.0 * nd_plasma_alphas_thermal_vol_avg
        - nd_plasma_protons_vol_avg
        - nd_beam_ions
        - znimp
    )


def _fuel_ion_density(znfuel: float, f_plasma_fuel_helium3: float) -> float:
    """Return the charge-neutral fuel ion density [m⁻³]."""
    return znfuel / (1.0 + f_plasma_fuel_helium3)


def _hydrogen_density_fraction(
    nd_plasma_protons_vol_avg: float,
    f_plasma_fuel_deuterium: float,
    f_plasma_fuel_tritium: float,
    nd_plasma_fuel_ions_vol_avg: float,
    nd_beam_ions: float,
    nd_plasma_electrons_vol_avg: float,
) -> float:
    """Return the hydrogen density fraction for radiation [-]."""
    return (
        nd_plasma_protons_vol_avg
        + (f_plasma_fuel_deuterium + f_plasma_fuel_tritium) * nd_plasma_fuel_ions_vol_avg
        + nd_beam_ions
    ) / nd_plasma_electrons_vol_avg


def _helium_density_fraction(
    f_plasma_fuel_helium3: float,
    nd_plasma_fuel_ions_vol_avg: float,
    nd_plasma_electrons_vol_avg: float,
    f_nd_alpha_thermal_electron: float,
) -> float:
    """Return the helium density fraction for radiation [-]."""
    return (
        f_plasma_fuel_helium3 * nd_plasma_fuel_ions_vol_avg / nd_plasma_electrons_vol_avg
        + f_nd_alpha_thermal_electron
    )


def _total_ion_density(
    nd_plasma_fuel_ions_vol_avg: float,
    nd_plasma_alphas_thermal_vol_avg: float,
    nd_plasma_protons_vol_avg: float,
    nd_beam_ions: float,
    nd_plasma_impurities_vol_avg: float,
) -> float:
    """Sum ion densities by species [m⁻³] in their original order."""
    return (
        nd_plasma_fuel_ions_vol_avg
        + nd_plasma_alphas_thermal_vol_avg
        + nd_plasma_protons_vol_avg
        + nd_beam_ions
        + nd_plasma_impurities_vol_avg
    )


def _iron_argon_fraction(
    f_nd_iron_electrons: float, f_nd_argon_electrons: float
) -> float:
    """Return the total iron and argon density fraction [-]."""
    return f_nd_iron_electrons + f_nd_argon_electrons


def _alpha_energy_partition(
    temp_plasma_electron_vol_avg_kev: float, pc: float
) -> tuple[float, float]:
    """Return the birth-alpha energy fractions deposited on electrons and ions [-].

    Parameters
    ----------
    temp_plasma_electron_vol_avg_kev :
        Volume-averaged electron temperature (⟨Tₑ⟩) [keV].
    pc :
        Resolved dimensionless profile factor [-].
    """
    f_p_alpha_electrons = 0.88155 * np.exp(
        -temp_plasma_electron_vol_avg_kev * pc / 67.4036
    )
    return f_p_alpha_electrons, 1.0 - f_p_alpha_electrons


def _average_fuel_mass(
    f_plasma_fuel_deuterium: float,
    f_plasma_fuel_tritium: float,
    f_plasma_fuel_helium3: float,
) -> float:
    """Return the fuel mix average mass (amu)."""
    return (
        constants.M_DEUTERON_AMU * f_plasma_fuel_deuterium
        + constants.M_TRITON_AMU * f_plasma_fuel_tritium
        + constants.M_HELION_AMU * f_plasma_fuel_helium3
    )


def _average_beam_mass(f_beam_tritium: float) -> float:
    """Return the beam mix average mass (amu)."""
    return (
        constants.M_DEUTERON_AMU * (1.0 - f_beam_tritium)
        + constants.M_TRITON_AMU * f_beam_tritium
    )


def _light_ion_mass_density(
    m_fuel_amu: float,
    nd_plasma_fuel_ions_vol_avg: float,
    nd_plasma_alphas_thermal_vol_avg: float,
    nd_plasma_protons_vol_avg: float,
    m_beam_amu: float,
    nd_beam_ions: float,
) -> float:
    """Return mass density of light ions (amu/m³)."""
    return (
        m_fuel_amu * nd_plasma_fuel_ions_vol_avg
        + constants.M_ALPHA_AMU * nd_plasma_alphas_thermal_vol_avg
        + nd_plasma_protons_vol_avg * constants.M_PROTON_AMU
        + m_beam_amu * nd_beam_ions
    )


def _impurity_mass_density(
    nd_plasma_electrons_vol_avg: float,
    impurity_fraction: float,
    impurity_mass_amu: float,
) -> float:
    """Return the impurity contribution to ion mass density (amu/m³)."""
    return nd_plasma_electrons_vol_avg * impurity_fraction * impurity_mass_amu


def _light_ion_mass_weighted_charge(
    fuel_mix: tuple[float, float, float],
    nd_plasma_fuel_ions_vol_avg: float,
    nd_plasma_alphas_thermal_vol_avg: float,
    nd_plasma_protons_vol_avg: float,
    f_beam_tritium: float,
    nd_beam_ions: float,
    nd_plasma_electrons_vol_avg: float,
) -> float:
    """Return the light-ion contribution to mass-weighted effective charge.

    fuel_mix: D, T and helium-3 particle fractions.
    """
    f_plasma_fuel_deuterium, f_plasma_fuel_tritium, f_plasma_fuel_helium3 = fuel_mix
    return (
        f_plasma_fuel_deuterium * nd_plasma_fuel_ions_vol_avg / constants.M_DEUTERON_AMU
        + f_plasma_fuel_tritium * nd_plasma_fuel_ions_vol_avg / constants.M_TRITON_AMU
        + 4.0
        * f_plasma_fuel_helium3
        * nd_plasma_fuel_ions_vol_avg
        / constants.M_HELION_AMU
        + 4.0 * nd_plasma_alphas_thermal_vol_avg / constants.M_ALPHA_AMU
        + nd_plasma_protons_vol_avg / constants.M_PROTON_AMU
        + (1.0 - f_beam_tritium) * nd_beam_ions / constants.M_DEUTERON_AMU
        + f_beam_tritium * nd_beam_ions / constants.M_TRITON_AMU
    ) / nd_plasma_electrons_vol_avg


def _impurity_mass_weighted_charge(
    impurity_fraction: float, mean_ion_charge: float, impurity_mass_amu: float
) -> float:
    """Return an impurity contribution to mass-weighted effective charge."""
    return impurity_fraction * mean_ion_charge**2 / impurity_mass_amu


def _normalized_collisionality(
    dlamie: float,
    geometry: tuple[float, float, float, float],
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line: float,
    e_plasma_beta: float,
    plasma_current: float,
) -> float:
    """Return dimensionless plasma collisionality.

    geometry: Plasma volume (m³), major radius (m), inverse aspect ratio and elongation.
    """
    vol_plasma, rmajor, eps, kappa = geometry
    return (
        1
        / constants.RMU0
        * (15.0 * constants.ELECTRON_CHARGE**4 * dlamie)
        / (4.0 * np.pi**1.5 * constants.EPSILON0**2)
        * vol_plasma**2
        * rmajor**2
        * b_plasma_toroidal_on_axis
        * np.sqrt(eps)
        * nd_plasma_electron_line**3
        * kappa
        / (e_plasma_beta**2 * plasma_current)
    )


def _normalized_gyroradius(
    m_ions_total_amu: float,
    e_plasma_beta: float,
    vol_plasma: float,
    nd_plasma_electron_line: float,
    b_plasma_toroidal_on_axis: float,
    eps: float,
    rmajor: float,
) -> float:
    """Return dimensionless gyroradius."""
    return np.sqrt(
        2.0
        * constants.PROTON_MASS
        * m_ions_total_amu
        * e_plasma_beta
        / (3.0 * vol_plasma * nd_plasma_electron_line)
    ) / (constants.ELECTRON_CHARGE * b_plasma_toroidal_on_axis * eps * rmajor)


def _mcdonald_beta(
    e_plasma_beta: float, vol_plasma: float, b_plasma_toroidal_on_axis: float
) -> float:
    """Return McDonald beta from plasma energy, volume, and field."""
    return (
        4.0
        / 3.0
        * constants.RMU0
        * e_plasma_beta
        / (vol_plasma * b_plasma_toroidal_on_axis**2)
    )


def _p_loss_mw(f_p_beam_orbit_loss: float, p_beam_shine_through_mw: float) -> float:
    """Add the beam orbit-loss fraction and shine-through power.

    The current expression mixes a dimensionless fraction with powers in MW.
    """
    return f_p_beam_orbit_loss + p_beam_shine_through_mw


def _p_plasma_out(
    p_plasma_separatrix_mw: float, p_loss_mw: float, p_plasma_rad_mw: float
) -> float:
    """Add separatrix power, the loss term, and plasma radiation power."""
    return p_plasma_separatrix_mw + p_loss_mw + p_plasma_rad_mw


def _p_reactor_in(
    p_fusion_total_mw: float,
    p_blkt_multiplication_mw: float,
    p_hcd_injected_total_mw: float,
    p_plasma_ohmic_mw: float,
    p_fw_blkt_coolant_pump_mw: float,
    p_div_coolant_pump_mw: float,
) -> float:
    """Return p reactor in (MW)."""
    return (
        p_fusion_total_mw
        + p_blkt_multiplication_mw
        + p_hcd_injected_total_mw
        + p_plasma_ohmic_mw
        + p_fw_blkt_coolant_pump_mw
        + p_div_coolant_pump_mw
    )


def _p_reactor_out(
    p_plant_primary_heat_mw: float,
    p_div_secondary_heat_mw: float,
    p_shld_secondary_heat_mw: float,
    p_tf_nuclear_heat_mw: float,
    p_fw_hcd_nuclear_heat_mw: float,
    p_fw_hcd_rad_total_mw: float,
) -> float:
    """Return p reactor out (MW)."""
    return (
        p_plant_primary_heat_mw
        + p_div_secondary_heat_mw
        + p_shld_secondary_heat_mw
        + p_tf_nuclear_heat_mw
        + p_fw_hcd_nuclear_heat_mw
        + p_fw_hcd_rad_total_mw
    )


def _p_electric_demand(
    p_plant_electric_net_mw: float,
    p_tf_electric_supplies_mw: float,
    p_pf_electric_supplies_mw: float,
    p_hcd_electric_total_mw: float,
    p_coolant_pump_elec_total_mw: float,
    auxiliary_loads: tuple[float, float, float, float],
) -> float:
    """Return p electric demand (MW).

    auxiliary_loads: Vacuum, cryogenic, tritium and facility loads (MW).
    """
    vachtmw, p_cryo_plant_electric_mw, p_tritium_plant_electric_mw, fachtmw = (
        auxiliary_loads
    )
    return (
        p_plant_electric_net_mw
        + p_tf_electric_supplies_mw
        + p_pf_electric_supplies_mw
        + p_hcd_electric_total_mw
        + p_coolant_pump_elec_total_mw
        + vachtmw
        + p_cryo_plant_electric_mw
        + p_tritium_plant_electric_mw
        + fachtmw
    )


def _p_plant_in_mw(p_fusion_total_mw: float, p_blkt_multiplication_mw: float) -> float:
    """Sum fusion power and blanket energy multiplication power [MW]."""
    return p_fusion_total_mw + p_blkt_multiplication_mw


def _p_plant_out_mw(
    p_plant_electric_net_mw: float,
    p_turbine_loss_mw: float,
    p_plant_secondary_heat_mw: float,
) -> float:
    """Sum net electrical power, turbine losses, and secondary heat [MW]."""
    return p_plant_electric_net_mw + p_turbine_loss_mw + p_plant_secondary_heat_mw


def _lh_power_ratio(p_plasma_separatrix_mw: float, p_l_h_threshold_mw: float) -> float:
    """Return the separatrix power relative to the L-H threshold."""
    return p_plasma_separatrix_mw / p_l_h_threshold_mw


def _impurity_profile_density(impurity_fraction: float, profile_value: float) -> float:
    """Return the impurity density (m⁻³) at a radial point."""
    return impurity_fraction * profile_value


def _ion_density_profile(
    electron_density_profile_y: np.ndarray,
    nd_plasma_ions_total_vol_avg: float,
    nd_plasma_electrons_vol_avg: float,
) -> np.ndarray:
    """Scale the electron density profile by the mean ion-to-electron ratio."""
    return electron_density_profile_y * (
        nd_plasma_ions_total_vol_avg / nd_plasma_electrons_vol_avg
    )


def _ion_temperature_profile(
    electron_temperature_profile_y: np.ndarray, f_temp_plasma_ion_electron: float
) -> np.ndarray:
    """Scale the electron temperature profile (keV) to the ion profile."""
    return electron_temperature_profile_y * f_temp_plasma_ion_electron


class Physics(Model):
    """Class to calculate plasma physics information for a tokamak fusion reactor
    design.
    """

    def __init__(
        self,
        plasma_profile: PlasmaProfile,
        current_drive,
        plasma_beta,
        plasma_inductance,
        plasma_density_limit: PlasmaDensityLimit,
        plasma_exhaust: PlasmaExhaust,
        plasma_bootstrap_current: PlasmaBootstrapCurrent,
        plasma_confinement: PlasmaConfinementTime,
        plasma_transition: PlasmaConfinementTransition,
        plasma_current: PlasmaCurrent,
        plasma_fields: PlasmaFields,
        plasma_dia_current: PlasmaDiamagneticCurrent,
        plasma_geometry: PlasmaGeom,
        scrape_off_layer: ScrapeOffLayer,
        plasma_reactions: PlasmaReactions,
        beam_reactions: BeamReactions,
        plasma_radiation: PlasmaRadiation,
    ):
        self.outfile = constants.NOUT
        self.mfile = constants.MFILE
        self.plasma_profile = plasma_profile
        self.current_drive = current_drive
        self.beta = plasma_beta
        self.inductance = plasma_inductance
        self.density_limit = plasma_density_limit
        self.exhaust = plasma_exhaust
        self.plasma_bootstrap_current = plasma_bootstrap_current
        self.confinement = plasma_confinement
        self.plasma_transition = plasma_transition
        self.current = plasma_current
        self.fields = plasma_fields
        self.dia_current = plasma_dia_current
        self.geometry = plasma_geometry
        self.scrape_off_layer = scrape_off_layer
        self.plasma_reactions = plasma_reactions
        self.beam_reactions = beam_reactions
        self.plasma_radiation = plasma_radiation

    def output(self) -> None:
        """Output plasma physics information."""
        self.calculate_effective_charge_ionisation_profiles()
        self.calculate_stored_thermal_energy_profiles()
        self.outplas()
        self.outtim()

    def run(self):
        """Routine to calculate tokamak plasma physics information
        This routine calculates all the primary plasma physics parameters for a tokamak
        fusion reactor.


        Raises
        ------
        ProcessValueError
            If an illegal value of i_alphaj is provided.

        References
        ----------
        - M. Kovari et al, 2014, "PROCESS": A systems code for fusion power plants
          - Part 1: Physics
          https://www.sciencedirect.com/science/article/pii/S0920379614005961

        - H. Zohm et al, 2013, On the Physics Guidelines for a Tokamak DEMO
          https://iopscience.iop.org/article/10.1088/0029-5515/53/7/073019

        - T. Hartmann, 2013, Development of a modular systems code to analyse the
          implications of physics assumptions on the design of a demonstration fusion
          power plant
          https://inis.iaea.org/search/search.aspx?orig_q=RN:45031642


        """
        # Calculate plasma composition
        # Issue #261 Remove old radiation model (imprad_model=0)
        self.plasma_composition()

        (
            self.data.physics.m_plasma_fuel_ions,
            self.data.physics.m_plasma_ions_total,
            self.data.physics.m_plasma_alpha,
            self.data.physics.m_plasma_electron,
            self.data.physics.m_plasma,
        ) = self.calculate_plasma_masses(
            self.data.physics.m_fuel_amu,
            self.data.physics.m_ions_total_amu,
            self.data.physics.nd_plasma_ions_total_vol_avg,
            self.data.physics.nd_plasma_fuel_ions_vol_avg,
            self.data.physics.nd_plasma_alphas_thermal_vol_avg,
            self.data.physics.vol_plasma,
            self.data.physics.nd_plasma_electrons_vol_avg,
        )

        # Define coulomb logarithm
        # (collisions: ion-electron, electron-electron)
        self.data.physics.dlamee = _coulomb_log_electron_electron(
            self.data.physics.nd_plasma_electrons_vol_avg,
            self.data.physics.temp_plasma_electron_vol_avg_kev,
        )
        self.data.physics.dlamie = _coulomb_log_ion_electron(
            self.data.physics.nd_plasma_electrons_vol_avg,
            self.data.physics.temp_plasma_electron_vol_avg_kev,
        )

        # Calculate plasma current
        self.data.physics.plasma_current = self.current.calculate_plasma_current(
            self.data.physics.alphaj,
            self.data.physics.alphap,
            self.data.physics.b_plasma_toroidal_on_axis,
            self.data.physics.eps,
            self.data.physics.i_plasma_current,
            self.data.physics.kappa,
            self.data.physics.kappa95,
            self.data.physics.pres_plasma_thermal_on_axis,
            self.data.physics.len_plasma_poloidal,
            self.data.physics.q95,
            self.data.physics.rmajor,
            self.data.physics.rminor,
            self.data.physics.triang,
            self.data.physics.triang95,
        )

        self.data.physics.qstar = calculate_cylindrical_safety_factor(
            rmajor=self.data.physics.rmajor,
            rminor=self.data.physics.rminor,
            plasma_current=self.data.physics.plasma_current,
            b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
            kappa95=self.data.physics.kappa95,
            triang95=self.data.physics.triang95,
        )

        # Calculate the poloidal field generated by the plasma current
        self.data.physics.b_plasma_surface_poloidal_average = (
            self.fields.calculate_surface_averaged_poloidal_field(
                i_plasma_current=self.data.physics.i_plasma_current,
                cur_plasma=self.data.physics.plasma_current,
                q95=self.data.physics.q95,
                aspect=self.data.physics.aspect,
                b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
                kappa=self.data.physics.kappa,
                triang=self.data.physics.triang,
                len_plasma_poloidal=self.data.physics.len_plasma_poloidal,
            )
        )

        # -----------------------------------------------------
        # Plasma Current Profile
        # -----------------------------------------------------

        self.data.physics.alphaj_wesson = self.calculate_current_profile_index_wesson(
            qstar=self.data.physics.qstar, q0=self.data.physics.q0
        )

        match CurrentProfileIndexModel(self.data.physics.i_alphaj):
            case CurrentProfileIndexModel.USER_INPUT:
                self.data.physics.alphaj = self.data.physics.alphaj
            case CurrentProfileIndexModel.WESSON:
                self.data.physics.alphaj = self.data.physics.alphaj_wesson
            case _:
                raise ProcessValueError(
                    "Illegal value of i_alphaj", i_alphaj=self.data.physics.i_alphaj
                )

        # ==================================================

        # -----------------------------------------------------
        # Plasma Normalised Internal Inductance
        # -----------------------------------------------------

        self.inductance.run()

        # ===================================================

        # Calculate density and temperature profile quantities
        # If self.data.physics.i_plasma_pedestal = 1 then set pedestal density to
        #   self.data.physics.f_nd_plasma_pedestal_greenwald * Greenwald density limit
        # Note: this used to be done before plasma current
        if (
            PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal)
            == PlasmaProfileShapeType.PEDESTAL_PROFILE
        ):
            self.plasma_profile.neprofile.set_pedestal_and_separatrix_values()

        self.plasma_profile.run()

        # Calculate total magnetic field [T]
        self.data.physics.b_plasma_total = self.fields.calculate_total_magnetic_field(
            b_plasma_toroidal=self.data.physics.b_plasma_toroidal_on_axis,
            b_plasma_poloidal=self.data.physics.b_plasma_surface_poloidal_average,
        )

        # Calculate the inboard and outboard toroidal field
        self.data.physics.b_plasma_inboard_toroidal = (
            self.fields.calculate_plasma_inboard_toroidal_field(
                b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
            )
        )

        self.data.physics.b_plasma_outboard_toroidal = (
            self.fields.calculate_plasma_outboard_toroidal_field(
                b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
            )
        )

        # Calculate total magnetic field at the outboard [T]
        self.data.physics.b_plasma_outboard_total = (
            self.fields.calculate_total_magnetic_field(
                b_plasma_toroidal=self.data.physics.b_plasma_outboard_toroidal,
                b_plasma_poloidal=self.data.physics.b_plasma_surface_poloidal_average,
            )
        )

        # Calculate total magnetic field at the inboard [T]
        self.data.physics.b_plasma_inboard_total = (
            self.fields.calculate_total_magnetic_field(
                b_plasma_toroidal=self.data.physics.b_plasma_inboard_toroidal,
                b_plasma_poloidal=self.data.physics.b_plasma_surface_poloidal_average,
            )
        )

        self.data.physics.deg_b_plasma_outboard_flux_midplane = (
            self.fields.calculate_plasma_magnetic_flux_angle(
                b_plasma_toroidal=self.data.physics.b_plasma_outboard_toroidal,
                b_plasma_poloidal=self.data.physics.b_plasma_surface_poloidal_average,
            )
        )

        self.data.physics.deg_b_plasma_inboard_flux_midplane = (
            self.fields.calculate_plasma_magnetic_flux_angle(
                b_plasma_toroidal=self.data.physics.b_plasma_inboard_toroidal,
                b_plasma_poloidal=self.data.physics.b_plasma_surface_poloidal_average,
            )
        )

        # Calculate the toroidal field across the plasma
        # Calculate the toroidal field profile across the plasma (1/R dependence)
        # Double element size to include both sides of the plasma
        self.data.physics.b_plasma_toroidal_profile = (
            self.fields.calculate_toroidal_field_profile(
                b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
                n_plasma_profile_elements=self.data.physics.n_plasma_profile_elements,
            )
        )

        # ============================================

        # Stored thermal energies in the plasma

        (
            self.data.physics.eden_plasma_electrons_thermal_vol_avg,
            self.data.physics.e_plasma_electrons_thermal,
        ) = self.calaculate_stored_thermal_energy(
            vol_plasma=self.data.physics.vol_plasma,
            nd_plasma_vol_avg=self.data.physics.nd_plasma_electrons_vol_avg,
            temp_plasma_density_weighted_vol_avg_kev=self.data.physics.temp_plasma_electron_density_weighted_kev,
        )

        (
            self.data.physics.eden_plasma_ions_thermal_vol_avg,
            self.data.physics.e_plasma_ions_thermal,
        ) = self.calaculate_stored_thermal_energy(
            vol_plasma=self.data.physics.vol_plasma,
            nd_plasma_vol_avg=self.data.physics.nd_plasma_ions_total_vol_avg,
            temp_plasma_density_weighted_vol_avg_kev=self.data.physics.temp_plasma_ion_density_weighted_kev,
        )

        self.data.physics.eden_plasma_thermal_vol_avg = _total_thermal_energy(
            self.data.physics.eden_plasma_electrons_thermal_vol_avg,
            self.data.physics.eden_plasma_ions_thermal_vol_avg,
        )

        self.data.physics.e_plasma_thermal_total = _total_thermal_energy(
            self.data.physics.e_plasma_electrons_thermal,
            self.data.physics.e_plasma_ions_thermal,
        )

        # =======================================================

        # Set PF coil ramp times
        if self.data.pulse.i_pulsed_plant != 1:
            if self.data.times.i_t_current_ramp_up == 0:
                self.data.times.t_plant_pulse_plasma_current_ramp_up = _ramp_time(
                    self.data.physics.plasma_current, 5.0e5
                )
                self.data.times.t_plant_pulse_coil_precharge = (
                    self.data.times.t_plant_pulse_plasma_current_ramp_up
                )
                self.data.times.t_plant_pulse_plasma_current_ramp_down = (
                    self.data.times.t_plant_pulse_plasma_current_ramp_up
                )

        elif self.data.times.pulsetimings == 0:
            # self.data.times.t_plant_pulse_coil_precharge is input
            self.data.times.t_plant_pulse_plasma_current_ramp_up = _ramp_time(
                self.data.physics.plasma_current, 1.0e5
            )
            self.data.times.t_plant_pulse_plasma_current_ramp_down = (
                self.data.times.t_plant_pulse_plasma_current_ramp_up
            )

        else:
            # self.data.times.t_plant_pulse_plasma_current_ramp_up is set either in
            # INITIAL or INPUT, or by being
            # iterated using limit equation 41.
            self.data.times.t_plant_pulse_coil_precharge = max(
                self.data.times.t_plant_pulse_coil_precharge,
                self.data.times.t_plant_pulse_plasma_current_ramp_up,
            )
            # t_plant_pulse_plasma_current_ramp_down =
            # max(t_plant_pulse_plasma_current_ramp_down,
            # t_plant_pulse_plasma_current_ramp_up)
            self.data.times.t_plant_pulse_plasma_current_ramp_down = (
                self.data.times.t_plant_pulse_plasma_current_ramp_up
            )

        pulse_timings = PulseTimings(
            t_plant_pulse_coil_precharge=self.data.times.t_plant_pulse_coil_precharge,
            t_plant_pulse_plasma_current_ramp_up=self.data.times.t_plant_pulse_plasma_current_ramp_up,
            t_plant_pulse_fusion_ramp=self.data.times.t_plant_pulse_fusion_ramp,
            t_plant_pulse_burn=self.data.times.t_plant_pulse_burn,
            t_plant_pulse_plasma_current_ramp_down=self.data.times.t_plant_pulse_plasma_current_ramp_down,
            t_plant_pulse_dwell=self.data.times.t_plant_pulse_dwell,
        )

        # Reset second self.data.times.t_plant_pulse_burn value
        # (self.data.times.t_burn_0).
        # This is used to ensure that the burn time is used consistently;
        # see convergence loop in fcnvmc1, evaluators.f90
        self.data.times.t_burn_0 = self.data.times.t_plant_pulse_burn

        # Time during the pulse in which a plasma is present
        self.data.times.t_plant_pulse_plasma_present = pulse_timings.plasma_present

        self.data.times.t_plant_pulse_no_burn = pulse_timings.no_burn

        # Total cycle time
        self.data.times.t_plant_pulse_total = pulse_timings.total

        # ***************************** #
        #      DIAMAGNETIC CURRENT      #
        # ***************************** #

        self.dia_current.run()

        # ***************************** #
        #    PFIRSCH-SCHLÜTER CURRENT   #
        # ***************************** #

        # Pfirsch-Schlüter scaling for diamagnetic current
        self.data.current_drive.f_c_plasma_pfirsch_schluter_scene = ps_fraction_scene(
            self.data.physics.beta_total_vol_avg
        )

        if self.data.physics.i_pfirsch_schluter_current == 1:
            self.data.current_drive.f_c_plasma_pfirsch_schluter = (
                self.data.current_drive.f_c_plasma_pfirsch_schluter_scene
            )

        self.plasma_bootstrap_current.run()

        self.data.physics.err242 = 0
        if (
            self.data.current_drive.f_c_plasma_bootstrap
            > self.data.current_drive.f_c_plasma_bootstrap_max
        ) and BootstrapCurrentFractionModel(
            self.data.physics.i_bootstrap_current
        ) != BootstrapCurrentFractionModel.USER_INPUT:
            self.data.current_drive.f_c_plasma_bootstrap = min(
                self.data.current_drive.f_c_plasma_bootstrap,
                self.data.current_drive.f_c_plasma_bootstrap_max,
            )
            self.data.physics.err242 = 1

        self.data.current_drive.f_c_plasma_internal = _internal_current_fraction(
            self.data.current_drive.f_c_plasma_bootstrap,
            self.data.current_drive.f_c_plasma_diamagnetic,
            self.data.current_drive.f_c_plasma_pfirsch_schluter,
        )

        # Plasma driven current fraction (Bootstrap + Diamagnetic
        # + Pfirsch-Schlüter) constrained to be less than
        # or equal to the total fraction of the plasma current
        # produced by non-inductive means (which also includes
        # the current drive proportion)
        self.data.physics.err243 = 0
        if (
            self.data.current_drive.f_c_plasma_internal
            > self.data.physics.f_c_plasma_non_inductive
        ):
            self.data.current_drive.f_c_plasma_internal = min(
                self.data.current_drive.f_c_plasma_internal,
                self.data.physics.f_c_plasma_non_inductive,
            )
            self.data.physics.err243 = 1

        # Fraction of plasma current produced by inductive means
        self.data.physics.f_c_plasma_inductive = _inductive_current_fraction(
            self.data.physics.f_c_plasma_non_inductive
        )
        #  Fraction of plasma current produced by auxiliary current drive
        self.data.physics.f_c_plasma_auxiliary = _auxiliary_current_fraction(
            self.data.physics.f_c_plasma_non_inductive,
            self.data.current_drive.f_c_plasma_internal,
        )

        # Auxiliary current drive power calculations

        if self.data.current_drive.i_hcd_calculations != 0:
            self.current_drive.current_drive()

        # ***************************** #
        #        FUSION REACTIONS       #
        # ***************************** #

        # Calculate fusion power + components from the thermal plasma

        self.plasma_reactions.deuterium_branching(
            self.data.physics.temp_plasma_ion_vol_avg_kev
        )
        self.plasma_reactions.calculate_fusion_rates()
        self.plasma_reactions.set_physics_variables()

        # Calculate neutral beam slowing down effects and beam-target fusion.
        # Neglected if there is no beam current or the plasma is ignited.
        if (
            CurrentDriveModel(self.data.current_drive.i_hcd_primary).method
            == CurrentDriveMethodType.NEUTRAL_BEAM
            or CurrentDriveModel(self.data.current_drive.i_hcd_secondary).method
            == CurrentDriveMethodType.NEUTRAL_BEAM
        ):
            self.beam_reactions.calculate_beam_fusion()
            self.beam_reactions.set_physics_variables()

        # Combine the plasma-only and beam-target fusion contributions
        self.data.physics.p_plasma_dt_mw = _integrated_power(
            self.data.physics.pden_plasma_dt_vol_avg_mw, self.data.physics.vol_plasma
        )
        self.data.physics.p_dhe3_total_mw = _integrated_power(
            self.data.physics.pden_dhe3_total_vol_avg_mw, self.data.physics.vol_plasma
        )
        self.data.physics.p_dd_total_mw = _integrated_power(
            self.data.physics.pden_dd_total_vol_avg_mw, self.data.physics.vol_plasma
        )

        beam_alpha_rate_add = _beam_alpha_rate_density(
            self.data.physics.p_beam_alpha_mw, self.data.physics.vol_plasma
        )
        self.data.physics.fusden_total_vol_avg = _fusden_total_vol_avg(
            self.data.physics.fusden_plasma_vol_avg, beam_alpha_rate_add
        )
        self.data.physics.fusden_alpha_total_vol_avg = _fusden_alpha_total_vol_avg(
            self.data.physics.fusden_plasma_alpha_vol_avg, beam_alpha_rate_add
        )
        self.data.physics.p_dt_total_mw = _dt_power_with_beam(
            self.data.physics.p_plasma_dt_mw, self.data.physics.p_beam_alpha_mw
        )

        self.data.physics.fusrat_total = _fusrat_total(
            self.data.physics.fusden_total_vol_avg, self.data.physics.vol_plasma
        )

        # Create some derived values and add beam contribution to fusion power
        (
            self.data.physics.pden_neutron_total_vol_avg_mw,
            self.data.physics.p_plasma_alpha_mw,
            self.data.physics.p_alpha_total_mw,
            self.data.physics.p_plasma_neutron_mw,
            self.data.physics.p_neutron_total_mw,
            self.data.physics.p_non_alpha_charged_mw,
            self.data.physics.pden_alpha_total_vol_avg_mw,
            self.data.physics.f_pden_alpha_electron_mw,
            self.data.physics.f_pden_alpha_ions_mw,
            self.data.physics.p_charged_particle_mw,
            self.data.physics.p_fusion_total_mw,
            self.data.physics.p_alpha_heating_electrons_mw,
            self.data.physics.p_alpha_heating_ions_mw,
        ) = reactions.set_fusion_powers(
            self.data.physics.f_p_alpha_electrons,
            self.data.physics.f_p_alpha_ions,
            self.data.physics.p_beam_alpha_mw,
            self.data.physics.pden_non_alpha_charged_mw,
            self.data.physics.pden_plasma_neutron_vol_avg_mw,
            self.data.physics.vol_plasma,
            self.data.physics.pden_plasma_alpha_vol_avg_mw,
            self.data.physics.f_p_alpha_plasma_deposited,
        )

        # Calculate beta quantities.
        self.beta.run()

        # Calculate ion/electron equilibration power

        # self.data.physics.pden_ion_electron_equilibration_vol_avg_mw = rether(
        #     self.data.physics.alphan,
        #     self.data.physics.alphat,
        #     self.data.physics.nd_plasma_electrons_vol_avg,
        #     self.data.physics.dlamie,
        #     self.data.physics.temp_plasma_electron_vol_avg_kev,
        #     self.data.physics.temp_plasma_ion_vol_avg_kev,
        #     self.data.physics.n_charge_plasma_effective_mass_weighted_vol_avg,
        # )
        self.data.physics.pden_ion_electron_equilibration_vol_avg_mw = calculate_total_ion_electron_equilibration_power_density(  # noqa: E501
            nd_electrons=self.data.physics.nd_plasma_electrons_vol_avg,
            temp_plasma_electron_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
            temp_plasma_ion_kev=self.data.physics.temp_plasma_ion_vol_avg_kev,
            nd_deuterons=(
                self.data.physics.nd_plasma_fuel_ions_vol_avg
                * self.data.physics.f_plasma_fuel_deuterium
            ),
            nd_tritons=(
                self.data.physics.nd_plasma_fuel_ions_vol_avg
                * self.data.physics.f_plasma_fuel_tritium
            ),
            nd_thermal_alphas=self.data.physics.nd_plasma_alphas_thermal_vol_avg,
            plasma_coulomb_log_electron_ion=self.data.physics.dlamie,
        )

        self.data.physics.p_ion_electron_equilibration_mw = (
            self.data.physics.pden_ion_electron_equilibration_vol_avg_mw
            * self.data.physics.vol_plasma
        )

        # Calculate radiation power

        self.plasma_radiation.run()

        # Calculate ohmic power
        (
            self.data.physics.pden_plasma_ohmic_mw,
            self.data.physics.p_plasma_ohmic_mw,
            self.data.physics.f_res_plasma_neo,
            self.data.physics.res_plasma,
        ) = self.plasma_ohmic_heating(
            self.data.physics.f_c_plasma_inductive,
            self.data.physics.kappa95,
            self.data.physics.plasma_current,
            self.data.physics.rmajor,
            self.data.physics.rminor,
            self.data.physics.temp_plasma_electron_density_weighted_kev,
            self.data.physics.vol_plasma,
            self.data.physics.n_charge_plasma_effective_vol_avg,
            self.data.physics.plasma_res_factor,
            self.data.physics.aspect,
        )

        # Ratio of fusion to input (injection+ohmic) power
        # Moved out of current_drive model because ohmic heating is calculated
        # in the physics model
        self.data.current_drive.big_q_plasma = _fusion_gain(
            self.data.physics.p_fusion_total_mw,
            self.data.current_drive.p_hcd_injected_total_mw,
            self.data.current_drive.p_beam_orbit_loss_mw,
            self.data.physics.p_plasma_ohmic_mw,
        )

        # Calculate L- to H-mode power threshold for different scalings
        self.plasma_transition.run()

        # Power transported to the divertor by charged particles,
        # i.e. excludes neutrons and radiation, and also NBI orbit loss power,
        # which is assumed to be absorbed by the first wall
        pinj = (
            self.data.current_drive.p_hcd_injected_total_mw
            if PlasmaIgnitionModel(self.data.physics.i_plasma_ignited)
            == PlasmaIgnitionModel.NON_IGNITED
            else 0.0
        )

        self.data.physics.p_plasma_separatrix_mw = (
            self.exhaust.calculate_separatrix_power(
                f_p_alpha_plasma_deposited=self.data.physics.f_p_alpha_plasma_deposited,
                p_alpha_total_mw=self.data.physics.p_alpha_total_mw,
                p_non_alpha_charged_mw=self.data.physics.p_non_alpha_charged_mw,
                p_hcd_injected_total_mw=pinj,
                p_plasma_ohmic_mw=self.data.physics.p_plasma_ohmic_mw,
                p_plasma_rad_mw=self.data.physics.p_plasma_rad_mw,
            )
        )

        self.data.physics.p_plasma_separatrix_rmajor_mw = (
            self.exhaust.calculate_psep_over_r_metric(
                p_plasma_separatrix_mw=self.data.physics.p_plasma_separatrix_mw,
                rmajor=self.data.physics.rmajor,
            )
        )

        self.data.physics.p_div_bt_q_aspect_rmajor_mw = (
            self.exhaust.calculate_eu_demo_re_attachment_metric(
                p_plasma_separatrix_mw=self.data.physics.p_plasma_separatrix_mw,
                b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
                q95=self.data.physics.q95,
                aspect=self.data.physics.aspect,
                rmajor=self.data.physics.rmajor,
            )
        )

        # ===============================

        # Calculate scrape-off layer physics

        self.scrape_off_layer.run()

        # ===============================
        self.data.physics.pflux_plasma_surface_neutron_avg_mw = (
            _neutron_surface_power_density(
                self.data.physics.p_neutron_total_mw, self.data.physics.a_plasma_surface
            )
        )

        # KLUDGE: Ensure p_plasma_separatrix_mw is continuously positive
        # (physical, rather than negative potential power),
        # as required by other models (e.g.
        # Physics.calculate_density_limit())
        self.data.physics.p_plasma_separatrix_mw /= _separatrix_power_normalizer(
            self.data.physics.p_plasma_separatrix_mw
        )

        # if double null configuration share the power
        # over the upper and lower divertor, where
        # self.data.physics.f_p_div_lower_separatrix gives the factor of power conducted
        # to the lower divertor
        if self.data.divertor.n_divertors == 2:
            self.data.physics.p_div_lower_separatrix_mw = _divertor_power(
                self.data.physics.f_p_div_lower_separatrix,
                self.data.physics.p_plasma_separatrix_mw,
            )
            self.data.physics.p_div_upper_separatrix_mw = _upper_divertor_power(
                self.data.physics.f_p_div_lower_separatrix,
                self.data.physics.p_plasma_separatrix_mw,
            )
            self.data.physics.p_div_separatrix_max_mw = max(
                self.data.physics.p_div_lower_separatrix_mw,
                self.data.physics.p_div_upper_separatrix_mw,
            )

        # Resistive diffusion time = current penetration time ~ mu0.a^2/resistivity
        self.data.physics.t_plasma_res_diffusion = res_diff_time(
            self.data.physics.rmajor,
            self.data.physics.res_plasma,
            self.data.physics.kappa95,
        )

        self.density_limit.run()

        # Calculate transport losses and energy confinement time using the
        # chosen scaling law
        confinement_time_data = self.confinement.calculate_confinement_time(
            m_fuel_amu=self.data.physics.m_fuel_amu,
            p_alpha_total_mw=self.data.physics.p_alpha_total_mw,
            aspect=self.data.physics.aspect,
            b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
            nd_plasma_electrons_vol_avg=self.data.physics.nd_plasma_electrons_vol_avg,
            nd_plasma_electron_line=self.data.physics.nd_plasma_electron_line,
            eps=self.data.physics.eps,
            hfact=self.data.physics.hfact,
            i_confinement_time=self.data.physics.i_confinement_time,
            i_plasma_ignited=self.data.physics.i_plasma_ignited,
            kappa=self.data.physics.kappa,
            kappa95=self.data.physics.kappa95,
            p_non_alpha_charged_mw=self.data.physics.p_non_alpha_charged_mw,
            p_hcd_injected_total_mw=self.data.current_drive.p_hcd_injected_total_mw,
            plasma_current=self.data.physics.plasma_current,
            pden_plasma_core_rad_reduced_vol_avg_mw=self.data.physics.pden_plasma_core_rad_reduced_vol_avg_mw,
            rmajor=self.data.physics.rmajor,
            rminor=self.data.physics.rminor,
            temp_plasma_electron_density_weighted_kev=self.data.physics.temp_plasma_electron_density_weighted_kev,
            q95=self.data.physics.q95,
            qstar=self.data.physics.qstar,
            vol_plasma=self.data.physics.vol_plasma,
            zeff=self.data.physics.n_charge_plasma_effective_vol_avg,
            eden_plasma_electrons_thermal_vol_avg=self.data.physics.eden_plasma_electrons_thermal_vol_avg,
            eden_plasma_ions_thermal_vol_avg=self.data.physics.eden_plasma_ions_thermal_vol_avg,
        )
        self.data.physics.pden_electron_transport_loss_mw = (
            confinement_time_data.pden_electron_transport_loss_mw
        )
        self.data.physics.pden_ion_transport_loss_mw = (
            confinement_time_data.pden_ion_transport_loss_mw
        )
        self.data.physics.t_electron_energy_confinement = (
            confinement_time_data.t_electron_energy_confinement
        )
        self.data.physics.t_energy_confinement = (
            confinement_time_data.t_plasma_energy_confinement
        )
        self.data.physics.t_ion_energy_confinement = (
            confinement_time_data.t_ion_energy_confinement
        )
        self.data.physics.p_plasma_loss_mw = confinement_time_data.p_plasma_loss_mw

        self.data.physics.hfact_full_radiation = (
            confinement_time_data.hfact_full_radiation
        )
        self.data.physics.hfact_core_radiation = (
            confinement_time_data.hfact_core_radiation
        )
        self.data.physics.hfact_no_radiation = confinement_time_data.hfact_no_radiation

        # Total transport power from scaling law (MW)
        self.data.physics.p_electron_transport_loss_mw = _integrated_power(
            self.data.physics.pden_electron_transport_loss_mw,
            self.data.physics.vol_plasma,
        )
        self.data.physics.p_ion_transport_loss_mw = _integrated_power(
            self.data.physics.pden_ion_transport_loss_mw, self.data.physics.vol_plasma
        )

        # Calculate Volt-second requirements
        (
            self.data.physics.vs_plasma_internal,
            self.data.physics.ind_plasma,
            self.data.physics.vs_plasma_burn_required,
            self.data.physics.vs_plasma_ramp_required,
            self.data.physics.vs_plasma_ind_ramp,
            self.data.physics.vs_plasma_res_ramp,
            self.data.physics.vs_plasma_total_required,
            self.data.physics.v_plasma_loop_burn,
        ) = self.inductance.calculate_volt_second_requirements(
            self.data.physics.csawth,
            self.data.physics.eps,
            self.data.physics.f_c_plasma_inductive,
            self.data.physics.ejima_coeff,
            self.data.physics.kappa,
            self.data.physics.rmajor,
            self.data.physics.res_plasma,
            self.data.physics.plasma_current,
            self.data.times.t_plant_pulse_fusion_ramp,
            self.data.times.t_plant_pulse_burn,
            self.data.physics.ind_plasma_internal_norm,
        )

        self.data.physics.e_plasma_magnetic_stored = _magnetic_stored_energy(
            self.data.physics.ind_plasma, self.data.physics.plasma_current
        )

        # Calculate auxiliary physics related information
        sbar = 1.0e0
        (
            self.data.physics.burnup,
            self.data.physics.figmer,
            self.data.physics.fusrat,
            self.data.physics.molflow_plasma_fuelling_equilibrium,
            self.data.physics.rndfuel,
            self.data.physics.t_alpha_confinement,
            self.data.physics.f_t_alpha_energy_confinement,
        ) = self.phyaux(
            self.data.physics.aspect,
            self.data.physics.nd_plasma_fuel_ions_vol_avg,
            self.data.physics.fusden_total_vol_avg,
            self.data.physics.fusden_alpha_total_vol_avg,
            self.data.physics.plasma_current,
            sbar,
            self.data.physics.nd_plasma_alphas_thermal_vol_avg,
            self.data.physics.t_energy_confinement,
            self.data.physics.vol_plasma,
            self.data.physics.burnup_in,
            self.data.physics.tauratio,
        )

        self.data.physics.ntau, self.data.physics.nTtau = (
            self.confinement.calculate_double_and_triple_product(
                nd_plasma_electrons_vol_avg=self.data.physics.nd_plasma_electrons_vol_avg,
                t_energy_confinement=self.data.physics.t_energy_confinement,
                temp_plasma_electrons_vol_avg_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
            )
        )

        # Total transport power from scaling law (MW)
        self.data.physics.pscalingmw = _pscalingmw(
            self.data.physics.p_electron_transport_loss_mw,
            self.data.physics.p_ion_transport_loss_mw,
        )

        # ============================================================

        # Issue #1559 Infinities in
        # physics_module.dr_plasma_outboard_midplane_separatrix_separation when running
        # single null in a double null machine
        # C W Ashe
        self.data.physics.dr_plasma_outboard_midplane_separatrix_separation = (
            _separatrix_radial_separation(self.data.physics.f_p_div_lower_separatrix)
        )

        div_power_plits = calculate_brunner_divertor_power_splits(
            dr_outboard_midplane_sep=self.data.physics.dr_plasma_outboard_midplane_separatrix_separation,
            len_plasma_sol_outboard_power_decay=self.data.physics.len_sol_outboard_power_decay,
            len_plasma_sol_inboard_power_decay=self.data.physics.len_sol_inboard_power_decay,
        )

        self.data.physics.f_p_div_inboard_separatrix = (
            div_power_plits.f_p_div_inboard_separatrix
        )
        self.data.physics.f_p_div_outboard_separatrix = (
            div_power_plits.f_p_div_outboard_separatrix
        )
        self.data.physics.f_p_div_lower_inboard_separatrix = (
            div_power_plits.f_p_div_inboard_lower_separatrix
        )
        self.data.physics.f_p_div_lower_outboard_separatrix = (
            div_power_plits.f_p_div_outboard_lower_separatrix
        )
        self.data.physics.f_p_div_upper_inboard_separatrix = (
            div_power_plits.f_p_div_inboard_upper_separatrix
        )
        self.data.physics.f_p_div_upper_outboard_separatrix = (
            div_power_plits.f_p_div_outboard_upper_separatrix
        )

        self.data.physics.p_div_lower_inboard_separatrix_mw = _divertor_power(
            self.data.physics.f_p_div_lower_inboard_separatrix,
            self.data.physics.p_plasma_separatrix_mw,
        )

        self.data.physics.p_div_lower_outboard_separatrix_mw = _divertor_power(
            self.data.physics.f_p_div_lower_outboard_separatrix,
            self.data.physics.p_plasma_separatrix_mw,
        )

        self.data.physics.p_div_upper_inboard_separatrix_mw = _divertor_power(
            self.data.physics.f_p_div_upper_inboard_separatrix,
            self.data.physics.p_plasma_separatrix_mw,
        )

        self.data.physics.p_div_upper_outboard_separatrix_mw = _divertor_power(
            self.data.physics.f_p_div_upper_outboard_separatrix,
            self.data.physics.p_plasma_separatrix_mw,
        )

        # Calculate some derived quantities that may not have been defined earlier
        self.data.physics.p_plasma_heating_total_mw = (
            self.calculate_total_plasma_heating_power(
                f_p_alpha_plasma_deposited=self.data.physics.f_p_alpha_plasma_deposited,
                p_alpha_total_mw=self.data.physics.p_alpha_total_mw,
                p_non_alpha_charged_mw=self.data.physics.p_non_alpha_charged_mw,
                p_plasma_ohmic_mw=self.data.physics.p_plasma_ohmic_mw,
                p_hcd_injected_total_mw=self.data.current_drive.p_hcd_injected_total_mw,
            )
        )
        self.data.physics.p_plasma_heating_ions_mw = _calculate_total_ion_heating_power(
            p_alpha_heating_ions_mw=self.data.physics.p_alpha_heating_ions_mw,
            p_non_alpha_charged_mw=self.data.physics.p_non_alpha_charged_mw,
            p_hcd_injected_ions_mw=self.data.current_drive.p_hcd_injected_ions_mw,
            p_electron_ion_equilibration_mw=self.data.physics.p_ion_electron_equilibration_mw,
        )
        self.data.physics.p_plasma_heating_electrons_mw = _calculate_total_electron_heating_power(  # noqa: E501
            p_alpha_heating_electrons_mw=self.data.physics.p_alpha_heating_electrons_mw,
            p_non_alpha_charged_mw=self.data.physics.p_non_alpha_charged_mw,
            p_hcd_injected_electrons_mw=self.data.current_drive.p_hcd_injected_electrons_mw,
            p_plasma_ohmic_mw=self.data.physics.p_plasma_ohmic_mw,
        )
        self.data.physics.f_p_plasma_separatrix_rad = (
            self.exhaust.calculate_radiation_fraction(
                p_plasma_rad_mw=self.data.physics.p_plasma_rad_mw,
                p_plasma_heating_mw=self.data.physics.p_plasma_heating_total_mw,
            )
        )

        self.data.physics.rad_fraction_total = _total_radiation_fraction(
            self.data.physics.f_p_plasma_separatrix_rad,
            self.data.physics.rad_fraction_sol,
        )
        self.data.physics.pradsolmw = _divertor_power(
            self.data.physics.rad_fraction_sol, self.data.physics.p_plasma_separatrix_mw
        )

        if 78 in self.data.numerics.icc:
            po.write(
                self.outfile,
                (
                    "reinke t and fz, physics = "
                    f"{self.data.physics.temp_plasma_separatrix_electron_kev} , "
                    f"{self.data.reinke.fzmin}"
                ),
            )
            fgw = _greenwald_density_ratio(
                self.data.physics.nd_plasma_electron_max_array[6],
                self.data.physics.nd_plasma_electrons_vol_avg,
            )
            # calculate separatrix temperature, if Reinke criterion is used
            self.data.physics.temp_plasma_separatrix_electron_kev = reinke_tsep(
                self.data.physics.b_plasma_toroidal_on_axis,
                _lh_power_ratio(
                    self.data.physics.p_plasma_separatrix_mw,
                    self.data.physics.p_l_h_threshold_mw,
                ),
                self.data.physics.q95,
                self.data.physics.rmajor,
                self.data.physics.eps,
                fgw,
                self.data.physics.kappa,
                self.data.reinke.lhat,
            )

            if self.data.reinke.fzmin >= 1.0e0:
                logger.error(
                    "REINKE IMPURITY MODEL: fzmin is greater than or equal to 1.0, this"
                    " is at least notable"
                )

            impurity_frac = self.data.impurity_radiation.f_nd_impurity_electrons[
                self.data.reinke.impvardiv
            ]
            po.write(
                self.outfile,
                (
                    f" 'fzactual, frac, impvardiv = {self.data.reinke.fzactual},"
                    f" {impurity_frac},"
                    f" {self.data.reinke.impvardiv}"
                ),
            )

    @staticmethod
    def calculate_current_profile_index_wesson(qstar: float, q0: float) -> float:
        """Forward to :func:`_calculate_current_profile_index_wesson`."""
        return _calculate_current_profile_index_wesson(qstar, q0)

    def plasma_composition(self):
        """Calculates various plasma component fractional makeups.

        This subroutine determines the various plasma component fractional makeups.
        It is the replacement for the original routine betcom(), and is used in
        conjunction with the new impurity radiation model.

        This function performs the following calculations:
        - Determines the alpha ash portion.
        - Calculates the proton density.
        - Calculates the beam hot ion component.
        - Sums the ion densities for all impurity ions with charge greater than helium.
        - Ensures charge neutrality by adjusting the fuel portion.
        - Calculates the total ion density.
        - Sets the relative impurity densities for radiation calculations.
        - Calculates the effective charge.
        - Defines the Coulomb logarithm for ion-electron and electron-electron
          collisions.
        - Calculates the fraction of alpha energy to ions and electrons.
        - Calculates the average atomic masses of injected fuel species and neutral
          beams.
        - Calculates the density weighted mass and mass weighted plasma effective
          charge.

        Raises
        ------
        ProcessValueError
           If znfuel is negative
        """
        # Alpha ash portion
        self.data.physics.nd_plasma_alphas_thermal_vol_avg = (
            _nd_plasma_alphas_thermal_vol_avg(
                self.data.physics.nd_plasma_electrons_vol_avg,
                self.data.physics.f_nd_alpha_thermal_electron,
            )
        )

        # ======================================================================

        # Protons
        # This calculation will be wrong on the first call as the particle
        # production rates are evaluated later in the calling sequence
        # Issue #557 Allow f_nd_protium_electrons impurity to be specified:
        # 'f_nd_protium_electrons'
        # This will override the calculated value which is a minimum.
        if (
            self.data.physics.fusden_alpha_total_vol_avg < 1.0e-6
        ):  # not calculated yet...
            self.data.physics.nd_plasma_protons_vol_avg = _proton_density_initial(
                self.data.physics.f_nd_protium_electrons,
                self.data.physics.nd_plasma_electrons_vol_avg,
                self.data.physics.nd_plasma_alphas_thermal_vol_avg,
                self.data.physics.f_plasma_fuel_helium3,
            )  # rough estimate
        else:
            self.data.physics.nd_plasma_protons_vol_avg = _proton_density_from_fusion(
                self.data.physics.f_nd_protium_electrons,
                self.data.physics.nd_plasma_electrons_vol_avg,
                self.data.physics.nd_plasma_alphas_thermal_vol_avg,
                self.data.physics.fusden_plasma_protons_vol_avg,
                self.data.physics.fusden_alpha_total_vol_avg,
            )

        # ======================================================================

        # Beam hot ion component
        # If ignited, prevent beam fusion effects
        if (
            PlasmaIgnitionModel(self.data.physics.i_plasma_ignited)
            == PlasmaIgnitionModel.NON_IGNITED
        ):
            self.data.physics.nd_beam_ions = _nd_beam_ions(
                self.data.physics.nd_plasma_electrons_vol_avg,
                self.data.physics.f_nd_beam_electron,
            )
        else:
            self.data.physics.nd_beam_ions = 0.0

        # ======================================================================

        # Sum of Zi.ni for all impurity ions
        znimp = 0.0
        for species in IonSpecies:
            if not species.is_impurity:
                continue

            znimp += _impurity_charge_density(
                impurity_radiation.calculate_average_charge_at_temp(
                    imp_element_index=species.index,
                    temp_electron_kev=np.array([
                        self.data.physics.temp_plasma_electron_vol_avg_kev
                    ]),
                    data=self.data,
                ).squeeze(),
                self.data.impurity_radiation.f_nd_impurity_electrons[species.index],
                self.data.physics.nd_plasma_electrons_vol_avg,
            )

        # ======================================================================

        # Fuel portion - conserve charge neutrality
        # znfuel is the sum of Zi.ni for the three fuel ions
        znfuel = _fuel_charge_density(
            self.data.physics.nd_plasma_electrons_vol_avg,
            self.data.physics.nd_plasma_alphas_thermal_vol_avg,
            self.data.physics.nd_plasma_protons_vol_avg,
            self.data.physics.nd_beam_ions,
            znimp,
        )

        # Negative znfuel can occur during solution and is always fatal,
        # frequently resulting in a confusing bootstrap current error later.
        # Catch early and explicitly instead
        if znfuel < 0.0:
            raise ProcessValueError(f"znfuel is negative: {znfuel}")

        # ======================================================================

        # Fuel ion density, nd_plasma_fuel_ions_vol_avg
        # For D-T-He3 mix, nd_plasma_fuel_ions_vol_avg = nD + nT + nHe3, while znfuel
        # = nD + nT + 2*nHe3
        # So nd_plasma_fuel_ions_vol_avg = znfuel - nHe3 = znfuel
        # - f_plasma_fuel_helium3*nd_plasma_fuel_ions_vol_avg
        self.data.physics.nd_plasma_fuel_ions_vol_avg = _fuel_ion_density(
            znfuel, self.data.physics.f_plasma_fuel_helium3
        )

        # ======================================================================

        # Set hydrogen and helium relative impurity densities for
        # radiation calculations
        self.data.impurity_radiation.f_nd_impurity_electrons[
            IonSpecies.HYDROGEN.index
        ] = _hydrogen_density_fraction(
            self.data.physics.nd_plasma_protons_vol_avg,
            self.data.physics.f_plasma_fuel_deuterium,
            self.data.physics.f_plasma_fuel_tritium,
            self.data.physics.nd_plasma_fuel_ions_vol_avg,
            self.data.physics.nd_beam_ions,
            self.data.physics.nd_plasma_electrons_vol_avg,
        )

        self.data.impurity_radiation.f_nd_impurity_electrons[IonSpecies.HELIUM.index] = (
            _helium_density_fraction(
                self.data.physics.f_plasma_fuel_helium3,
                self.data.physics.nd_plasma_fuel_ions_vol_avg,
                self.data.physics.nd_plasma_electrons_vol_avg,
                self.data.physics.f_nd_alpha_thermal_electron,
            )
        )

        # ======================================================================

        # Total impurity density
        self.data.physics.nd_plasma_impurities_vol_avg = 0.0
        for species in IonSpecies:
            if species.is_impurity:
                self.data.physics.nd_plasma_impurities_vol_avg += _impurity_ion_density(
                    self.data.impurity_radiation.f_nd_impurity_electrons[species.index],
                    self.data.physics.nd_plasma_electrons_vol_avg,
                )

        # ======================================================================

        # Total ion density
        self.data.physics.nd_plasma_ions_total_vol_avg = _total_ion_density(
            self.data.physics.nd_plasma_fuel_ions_vol_avg,
            self.data.physics.nd_plasma_alphas_thermal_vol_avg,
            self.data.physics.nd_plasma_protons_vol_avg,
            self.data.physics.nd_beam_ions,
            self.data.physics.nd_plasma_impurities_vol_avg,
        )

        # ======================================================================

        # Set some relative impurity density variables
        # for the benefit of other routines
        self.data.physics.f_nd_plasma_carbon_electron = (
            self.data.impurity_radiation.f_nd_impurity_electrons[IonSpecies.CARBON.index]
        )
        self.data.physics.f_nd_plasma_oxygen_electron = (
            self.data.impurity_radiation.f_nd_impurity_electrons[IonSpecies.OXYGEN.index]
        )
        self.data.physics.f_nd_plasma_iron_argon_electron = _iron_argon_fraction(
            self.data.impurity_radiation.f_nd_impurity_electrons[IonSpecies.IRON.index],
            self.data.impurity_radiation.f_nd_impurity_electrons[IonSpecies.ARGON.index],
        )

        # ======================================================================

        # Effective charge
        # Calculation should be Σ(nᵢZᵢ²) / Σ(nᵢZᵢ),
        # but ne = Σ(nᵢZᵢ) through quasineutrality
        self.data.physics.n_charge_plasma_effective_vol_avg = 0.0
        for imp in range(N_ION_SPECIES):
            self.data.physics.n_charge_plasma_effective_vol_avg += (
                _effective_charge_contribution(
                    self.data.impurity_radiation.f_nd_impurity_electrons[imp],
                    impurity_radiation.calculate_average_charge_at_temp(
                        imp,
                        np.array([self.data.physics.temp_plasma_electron_vol_avg_kev]),
                        self.data,
                    ).squeeze(),
                )
            )

        # ======================================================================

        # Fraction of alpha energy to ions and electrons
        # From Max Fenstermacher
        # (used with electron and ion power balance equations only)
        # No consideration of pden_non_alpha_charged_mw here...

        # f_temp_plasma_electron_density_vol_avg now calculated in plasma_profiles,
        # after the very first call of plasma_composition; use old parabolic profile
        # estimate in this case.
        if self.data.physics.first_call == 1:
            pc = _parabolic_profile_factor(
                self.data.physics.alphan, self.data.physics.alphat
            )
            self.data.physics.first_call = 0
        else:
            pc = self.data.physics.f_temp_plasma_electron_density_vol_avg

        self.data.physics.f_p_alpha_electrons, self.data.physics.f_p_alpha_ions = (
            _alpha_energy_partition(
                self.data.physics.temp_plasma_electron_vol_avg_kev, pc
            )
        )

        # ======================================================================

        # Average atomic masses of injected fuel species
        self.data.physics.m_fuel_amu = _average_fuel_mass(
            self.data.physics.f_plasma_fuel_deuterium,
            self.data.physics.f_plasma_fuel_tritium,
            self.data.physics.f_plasma_fuel_helium3,
        )

        # ======================================================================

        # Average atomic masses of injected fuel species in the neutral beams
        # Only deuterium and tritium in the beams
        self.data.physics.m_beam_amu = _average_beam_mass(
            self.data.current_drive.f_beam_tritium
        )

        # ======================================================================

        # Average mass of all ions
        self.data.physics.m_ions_total_amu = _light_ion_mass_density(
            self.data.physics.m_fuel_amu,
            self.data.physics.nd_plasma_fuel_ions_vol_avg,
            self.data.physics.nd_plasma_alphas_thermal_vol_avg,
            self.data.physics.nd_plasma_protons_vol_avg,
            self.data.physics.m_beam_amu,
            self.data.physics.nd_beam_ions,
        )
        for species in IonSpecies:
            if not species.is_impurity:
                continue

            self.data.physics.m_ions_total_amu += _impurity_mass_density(
                self.data.physics.nd_plasma_electrons_vol_avg,
                self.data.impurity_radiation.f_nd_impurity_electrons[species.index],
                species.mass_amu,
            )

        # Commit the normalization in place, as with the preceding accumulation.
        self.data.physics.m_ions_total_amu /= (
            self.data.physics.nd_plasma_ions_total_vol_avg
        )

        # ======================================================================

        # Mass weighted plasma effective charge
        # Σ(Z²ᵢnᵢ) / mᵢ
        self.data.physics.n_charge_plasma_effective_mass_weighted_vol_avg = (
            _light_ion_mass_weighted_charge(
                (
                    self.data.physics.f_plasma_fuel_deuterium,
                    self.data.physics.f_plasma_fuel_tritium,
                    self.data.physics.f_plasma_fuel_helium3,
                ),
                self.data.physics.nd_plasma_fuel_ions_vol_avg,
                self.data.physics.nd_plasma_alphas_thermal_vol_avg,
                self.data.physics.nd_plasma_protons_vol_avg,
                self.data.current_drive.f_beam_tritium,
                self.data.physics.nd_beam_ions,
                self.data.physics.nd_plasma_electrons_vol_avg,
            )
        )
        for species in IonSpecies:
            if not species.is_impurity:
                continue

            self.data.physics.n_charge_plasma_effective_mass_weighted_vol_avg += (
                _impurity_mass_weighted_charge(
                    self.data.impurity_radiation.f_nd_impurity_electrons[species.index],
                    impurity_radiation.calculate_average_charge_at_temp(
                        imp_element_index=species.index,
                        temp_electron_kev=np.array([
                            self.data.physics.temp_plasma_electron_vol_avg_kev
                        ]),
                        data=self.data,
                    ).squeeze(),
                    species.mass_amu,
                )
            )

        # ======================================================================

    @staticmethod
    @nb.njit(cache=True)
    def phyaux(
        aspect: float,
        nd_plasma_fuel_ions_vol_avg: float,
        fusden_total_vol_avg: float,
        fusden_alpha_total_vol_avg: float,
        plasma_current: float,
        sbar: float,
        nd_plasma_alphas_thermal_vol_avg: float,
        t_energy_confinement: float,
        vol_plasma: float,
        burnup_in: float,
        tauratio: float,
    ) -> tuple[float, float, float, float, float, float, float]:
        """Forward to :func:`_phyaux`."""
        return _phyaux(
            aspect,
            (
                nd_plasma_fuel_ions_vol_avg,
                fusden_total_vol_avg,
                fusden_alpha_total_vol_avg,
                nd_plasma_alphas_thermal_vol_avg,
            ),
            plasma_current,
            sbar,
            (t_energy_confinement, tauratio),
            vol_plasma,
            burnup_in,
        )

    @staticmethod
    def plasma_ohmic_heating(
        f_c_plasma_inductive: float,
        kappa95: float,
        plasma_current: float,
        rmajor: float,
        rminor: float,
        temp_plasma_electron_density_weighted_kev: float,
        vol_plasma: float,
        zeff: float,
        plasma_res_factor: float,
        aspect: float,
    ) -> tuple[float, float, float, float]:
        """Calculate the ohmic heating power and related parameters.

        Parameters
        ----------
        f_c_plasma_inductive : float
            Fraction of plasma current driven inductively.
        kappa95 : float
            Plasma elongation at 95% surface.
        plasma_current : float
            Plasma current [A].
        rmajor : float
            Major radius [m].
        rminor : float
            Minor radius [m].
        temp_plasma_electron_density_weighted_kev : float
            Density weighted average electron temperature [keV].
        vol_plasma : float
            Plasma volume [m^3].
        zeff : float
            Plasma effective charge.
        plasma_res_factor : float
            Plasma resistivity pre-factor.
        aspect : float
            aspect ratio.

        Returns
        -------
        Tuple[float, float, float, float]
            Tuple containing:
            - pden_plasma_ohmic_mw (float): Ohmic heating power per unit
              volume [MW/m^3].
            - p_plasma_ohmic_mw (float): Total ohmic heating power [MW].
            - f_res_plasma_neo (float): Neo-classical resistivity enhancement factor.
            - res_plasma (float): Plasma resistance [ohm].

        References
        ----------
        - ITER Physics Design Guidelines
            1989 [IPDG89], N. A. Uckan et al,

        """
        f_res_plasma_neo, res_plasma = _plasma_resistance(
            kappa95,
            rmajor,
            rminor,
            temp_plasma_electron_density_weighted_kev,
            zeff,
            plasma_res_factor,
        )

        # Preserve the diagnostic on direct compatibility calls, before heating.
        if res_plasma <= 0.0:
            logger.error(
                f"Negative plasma resistance res_plasma. {res_plasma=} {aspect=}"
            )

        pden_plasma_ohmic_mw, p_plasma_ohmic_mw = _plasma_ohmic_power(
            f_c_plasma_inductive, plasma_current, res_plasma, vol_plasma
        )

        return pden_plasma_ohmic_mw, p_plasma_ohmic_mw, f_res_plasma_neo, res_plasma

    def outtim(self) -> None:
        """Output timing information."""
        po.oheadr(self.outfile, "Times")

        po.ovarre(
            self.outfile,
            "Initial charge time for CS from zero current (s)",
            "(t_plant_pulse_coil_precharge)",
            self.data.times.t_plant_pulse_coil_precharge,
        )
        po.ovarre(
            self.outfile,
            "Plasma current ramp-up time (s)",
            "(t_plant_pulse_plasma_current_ramp_up)",
            self.data.times.t_plant_pulse_plasma_current_ramp_up,
        )
        po.ovarre(
            self.outfile,
            "Heating time (s)",
            "(t_plant_pulse_fusion_ramp)",
            self.data.times.t_plant_pulse_fusion_ramp,
        )
        po.ovarre(
            self.outfile,
            "Burn time (s)",
            "(t_plant_pulse_burn)",
            self.data.times.t_plant_pulse_burn,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Reset time to zero current for CS (s)",
            "(t_plant_pulse_plasma_current_ramp_down)",
            self.data.times.t_plant_pulse_plasma_current_ramp_down,
        )
        po.ovarre(
            self.outfile,
            "Time between pulses (s)",
            "(t_plant_pulse_dwell)",
            self.data.times.t_plant_pulse_dwell,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total plant cycle time (s)",
            "(t_plant_pulse_total)",
            self.data.times.t_plant_pulse_total,
            "OP ",
        )

    def calculate_effective_charge_ionisation_profiles(self):
        """Calculate the effective charge profiles for ionisation calculations."""
        te_profile = self.plasma_profile.teprofile.profile_y
        charge_profiles = np.zeros((N_ION_SPECIES, len(te_profile)))
        if te_profile.size:
            # The interpolation wrapper reads PROCESS tables and calls Numba.
            for imp in range(N_ION_SPECIES):
                charge_profiles[imp] = (
                    impurity_radiation.calculate_average_charge_at_temp(
                        imp, te_profile, self.data
                    )
                )
            self.data.physics.n_charge_plasma_effective_profile = (
                _effective_charge_profile(
                    self.data.impurity_radiation.f_nd_impurity_electrons,
                    charge_profiles,
                    te_profile.dtype,
                )
            )
        else:
            self.data.physics.n_charge_plasma_effective_profile = np.zeros_like(
                te_profile
            )
        self.data.impurity_radiation.n_charge_impurity_profile = charge_profiles

    def output_plasma_power_balance(self):
        """Output the global, ion and electron plasma power balances.

        Imbalances are heating minus losses [MW]. Positive equilibration power
        transfers energy from electrons to ions. All values are reported as
        held by the model.
        """
        physics = self.data.physics

        # Global balance across the separatrix
        p_loss_mw = _p_loss_mw(
            self.data.current_drive.f_p_beam_orbit_loss,
            self.data.current_drive.p_beam_shine_through_mw,
        )
        p_plasma_out = _p_plasma_out(
            physics.p_plasma_separatrix_mw, p_loss_mw, physics.p_plasma_rad_mw
        )
        # Heating is already net of the escaped alpha power
        p_plasma_in = physics.p_plasma_heating_total_mw
        p_plasma_imbalance_mw = _power_imbalance(p_plasma_in, p_plasma_out)

        po.oshead(self.outfile, "Plasma Separatrix Balance")

        def header(title: str) -> None:
            po.ocmmnt(self.outfile, title)
            po.ocmmnt(self.outfile, "----------------------------")
            po.oblnkl(self.outfile)

        def value(description: str, name: str, number: float, flag: str = "OP ") -> None:
            po.ovarre(self.outfile, description, f"({name})", number, flag)

        po.ocmmnt(self.outfile, "IN")
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        value("Alpha power [MW]", "p_alpha_total_mw", physics.p_alpha_total_mw)
        value(
            "Fraction of alpha power deposited in plasma",
            "f_p_alpha_plasma_deposited",
            physics.f_p_alpha_plasma_deposited,
            "IP",
        )
        value(
            "Power from p, 3He, T products of DD and/or D-He3 fusion [MW]",
            "p_non_alpha_charged_mw",
            physics.p_non_alpha_charged_mw,
        )
        value(
            "Injected power [MW]",
            "p_hcd_injected_total_mw",
            self.data.current_drive.p_hcd_injected_total_mw,
        )
        value("Ohmic heating [MW]", "p_plasma_ohmic_mw", physics.p_plasma_ohmic_mw)
        po.oblnkl(self.outfile)
        value("TOTAL [MW]", "p_plasma_heating_total_mw", p_plasma_in)
        po.oblnkl(self.outfile)
        header("OUT")
        value(
            "Net power transported by electrons [MW]",
            "p_electron_transport_loss_mw",
            physics.p_electron_transport_loss_mw,
        )
        value(
            "Net power transported by ions [MW]",
            "p_ion_transport_loss_mw",
            physics.p_ion_transport_loss_mw,
        )
        value("Power lost by beam ions [MW]", "p_loss_mw", p_loss_mw)
        value(
            "Total radiation loss, including net loss by synchrotron radiation [MW]",
            "p_plasma_rad_mw",
            physics.p_plasma_rad_mw,
        )
        po.oblnkl(self.outfile)
        value("TOTAL [MW]", "p_plasma_out", p_plasma_out)
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        value(
            "Plasma power imbalance [MW]", "p_plasma_imbalance_mw", p_plasma_imbalance_mw
        )
        if abs(p_plasma_imbalance_mw) > 0.1:
            logger.error("Plasma power imbalance > 0.1 MW")

        # Ion balance
        p_ion_in = physics.p_plasma_heating_ions_mw
        p_ion_out = physics.p_ion_transport_loss_mw
        p_ion_imbalance_mw = _power_imbalance(p_ion_in, p_ion_out)

        po.oshead(self.outfile, "Ion power balance")
        header("IN")
        value(
            "Fraction of alpha power to ions", "f_p_alpha_ions", physics.f_p_alpha_ions
        )
        value(
            "Alpha heating of ions [MW]",
            "p_alpha_heating_ions_mw",
            physics.p_alpha_heating_ions_mw,
        )
        value(
            "Non-alpha charged particle heating [MW]",
            "p_non_alpha_charged_mw",
            physics.p_non_alpha_charged_mw,
        )
        value(
            "Injected power to ions [MW]",
            "p_hcd_injected_ions_mw",
            self.data.current_drive.p_hcd_injected_ions_mw,
        )
        value(
            "Electron-to-ion equilibration power [MW]",
            "p_ion_electron_equilibration_mw",
            physics.p_ion_electron_equilibration_mw,
        )
        po.oblnkl(self.outfile)
        value("TOTAL [MW]", "p_plasma_heating_ions_mw", p_ion_in)
        po.oblnkl(self.outfile)
        header("OUT")
        value(
            "Net power transported by ions [MW]",
            "p_ion_transport_loss_mw",
            physics.p_ion_transport_loss_mw,
        )
        po.oblnkl(self.outfile)
        value("TOTAL [MW]", "p_ion_out", p_ion_out)
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        value("Ion power imbalance [MW]", "p_ion_imbalance_mw", p_ion_imbalance_mw)

        # Electron balance
        p_electron_in = physics.p_plasma_heating_electrons_mw
        match ConfinementRadiationLossModel(physics.i_rad_loss):
            case ConfinementRadiationLossModel.FULL_RADIATION:
                p_electron_rad_name = "p_plasma_rad_mw"
                p_electron_rad_mw = physics.p_plasma_rad_mw
            case ConfinementRadiationLossModel.REDUCED_CORE_ONLY:
                p_electron_rad_name = "p_plasma_core_rad_reduced_mw"
                p_electron_rad_mw = physics.p_plasma_core_rad_reduced_mw
            case _:
                p_electron_rad_name = "p_plasma_rad_mw"
                p_electron_rad_mw = 0.0
        p_electron_out = (
            physics.p_electron_transport_loss_mw
            + physics.p_ion_electron_equilibration_mw
            + p_electron_rad_mw
        )
        p_electron_imbalance_mw = _power_imbalance(p_electron_in, p_electron_out)

        po.oshead(self.outfile, "Electron power balance")
        header("IN")
        value(
            "Fraction of alpha power to electrons",
            "f_p_alpha_electrons",
            physics.f_p_alpha_electrons,
        )
        value(
            "Alpha heating of electrons [MW]",
            "p_alpha_heating_electrons_mw",
            physics.p_alpha_heating_electrons_mw,
        )
        value(
            "Non-alpha charged particle heating [MW]",
            "p_non_alpha_charged_mw",
            physics.p_non_alpha_charged_mw,
        )
        value(
            "Injected power to electrons [MW]",
            "p_hcd_injected_electrons_mw",
            self.data.current_drive.p_hcd_injected_electrons_mw,
        )
        value("Ohmic heating [MW]", "p_plasma_ohmic_mw", physics.p_plasma_ohmic_mw)
        po.oblnkl(self.outfile)
        value("TOTAL [MW]", "p_plasma_heating_electrons_mw", p_electron_in)
        po.oblnkl(self.outfile)
        header("OUT")
        value(
            "Net power transported by electrons [MW]",
            "p_electron_transport_loss_mw",
            physics.p_electron_transport_loss_mw,
        )
        value(
            "Electron-to-ion equilibration power [MW]",
            "p_ion_electron_equilibration_mw",
            physics.p_ion_electron_equilibration_mw,
        )
        value(
            "Radiation loss in electron balance [MW]",
            p_electron_rad_name,
            p_electron_rad_mw,
        )
        po.oblnkl(self.outfile)
        value("TOTAL [MW]", "p_electron_out", p_electron_out)
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        value(
            "Electron power imbalance [MW]",
            "p_electron_imbalance_mw",
            p_electron_imbalance_mw,
        )

    def outplas(self):
        """Subroutine to output the plasma physics information
        self.outfile : input integer : Fortran output unit identifier
        This routine writes the plasma physics information
        to a file, in a tidy format.
        """
        # Dimensionless plasma parameters. See reference below.
        self.data.physics.nu_star = _normalized_collisionality(
            self.data.physics.dlamie,
            (
                self.data.physics.vol_plasma,
                self.data.physics.rmajor,
                self.data.physics.eps,
                self.data.physics.kappa,
            ),
            self.data.physics.b_plasma_toroidal_on_axis,
            self.data.physics.nd_plasma_electron_line,
            self.data.physics.e_plasma_beta,
            self.data.physics.plasma_current,
        )

        self.data.physics.rho_star = _normalized_gyroradius(
            self.data.physics.m_ions_total_amu,
            self.data.physics.e_plasma_beta,
            self.data.physics.vol_plasma,
            self.data.physics.nd_plasma_electron_line,
            self.data.physics.b_plasma_toroidal_on_axis,
            self.data.physics.eps,
            self.data.physics.rmajor,
        )

        self.data.physics.beta_mcdonald = _mcdonald_beta(
            self.data.physics.e_plasma_beta,
            self.data.physics.vol_plasma,
            self.data.physics.b_plasma_toroidal_on_axis,
        )

        self.geometry.output()

        self.current.output()
        if self.data.stellarator.istell == StellaratorModel.DISABLED:
            self.fields.output()

        # Output beta information
        self.beta.output_beta_information()

        self.output_temperature_density_profile_info()
        po.oblnkl(self.outfile)

        if self.data.stellarator.istell == StellaratorModel.DISABLED:
            self.density_limit.output()

        self.plasma_reactions.output()

        self.plasma_radiation.output()

        if (
            PlasmaIgnitionModel(self.data.physics.i_plasma_ignited)
            == PlasmaIgnitionModel.IGNITED
        ):
            po.ocmmnt(self.outfile, "  (Injected power only used for start-up phase)")

        # Global power imbalance output #4233
        po.oheadr(self.outfile, "Plasma Power Balance")
        po.ocmmnt(
            self.outfile,
            "See Figure in https://ukaea.github.io/PROCESS/physics-models/plasma_power_balance",
        )
        self.output_plasma_power_balance()

        po.oshead(self.outfile, "Power balance for reactor")
        p_reactor_in = _p_reactor_in(
            self.data.physics.p_fusion_total_mw,
            self.data.fwbs.p_blkt_multiplication_mw,
            self.data.current_drive.p_hcd_injected_total_mw,
            self.data.physics.p_plasma_ohmic_mw,
            self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
            self.data.heat_transport.p_div_coolant_pump_mw,
        )
        p_reactor_out = _p_reactor_out(
            self.data.heat_transport.p_plant_primary_heat_mw,
            self.data.heat_transport.p_div_secondary_heat_mw,
            self.data.heat_transport.p_shld_secondary_heat_mw,
            self.data.fwbs.p_tf_nuclear_heat_mw,
            self.data.fwbs.p_fw_hcd_nuclear_heat_mw,
            self.data.fwbs.p_fw_hcd_rad_total_mw,
        )
        p_reactor_imbalance_mw = _power_imbalance(p_reactor_in, p_reactor_out)
        po.ocmmnt(self.outfile, "IN")
        po.ovarre(
            self.outfile,
            "Fusion power (MW)",
            "(p_fusion_total_mw)",
            self.data.physics.p_fusion_total_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Energy multiplication in blanket and shield (MW)",
            "(p_blkt_multiplication_mw)",
            self.data.fwbs.p_blkt_multiplication_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Injected power (MW)",
            "(p_hcd_injected_total_mw)",
            self.data.current_drive.p_hcd_injected_total_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Ohmic heating (MW)",
            "(p_plasma_ohmic_mw)",
            self.data.physics.p_plasma_ohmic_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Power deposited by pump in coolant for FW and blanket circuit (MW)",
            "(p_fw_blkt_coolant_pump_mw)",
            self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Power deposited by pump in coolant for divertor circuit (MW)",
            "(p_div_coolant_pump_mw)",
            self.data.heat_transport.p_div_coolant_pump_mw,
            "OP ",
        )
        po.ovarre(self.outfile, "TOTAL (MW)", "(p_reactor_in)", p_reactor_in, "OP ")
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "OUT")
        po.ovarre(
            self.outfile,
            "Total primary thermal power used for electricity production (MW)",
            "(p_plant_primary_heat_mw)",
            self.data.heat_transport.p_plant_primary_heat_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Divertor thermal power not used for electricity production (MW)",
            "(p_div_secondary_heat_mw)",
            self.data.heat_transport.p_div_secondary_heat_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Shield thermal power not used for electricity production (MW)",
            "(p_shld_secondary_heat_mw)",
            self.data.heat_transport.p_shld_secondary_heat_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Nuclear heating in TF coils (MW)",
            "(p_tf_nuclear_heat_mw)",
            self.data.fwbs.p_tf_nuclear_heat_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Nuclear heating in H&CD systems and diagnostics (MW)",
            "(p_fw_hcd_nuclear_heat_mw)",
            self.data.fwbs.p_fw_hcd_nuclear_heat_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Radiation heat deposited in H&CD systems and diagnostics  (MW)",
            "(p_fw_hcd_rad_total_mw)",
            self.data.fwbs.p_fw_hcd_rad_total_mw,
            "OP ",
        )
        po.ovarre(self.outfile, "TOTAL (MW)", "(p_reactor_out)", p_reactor_out, "OP ")
        po.ovarre(
            self.outfile,
            "Reactor power imbalance (MW)",
            "(p_reactor_imbalance_mw)",
            p_reactor_imbalance_mw,
            "OP ",
        )
        if abs(p_reactor_imbalance_mw) > 0.1:
            logger.error("Reactor power imbalance > 0.1 MW")

        po.oshead(self.outfile, "Electrical power balance")
        p_electric_demand = _p_electric_demand(
            self.data.heat_transport.p_plant_electric_net_mw,
            self.data.heat_transport.p_tf_electric_supplies_mw,
            self.data.pf_coil.p_pf_electric_supplies_mw,
            self.data.heat_transport.p_hcd_electric_total_mw,
            self.data.heat_transport.p_coolant_pump_elec_total_mw,
            (
                self.data.heat_transport.vachtmw,
                self.data.heat_transport.p_cryo_plant_electric_mw,
                self.data.heat_transport.p_tritium_plant_electric_mw,
                self.data.heat_transport.fachtmw,
            ),
        )
        p_electric_imbalance = _power_imbalance(
            self.data.heat_transport.p_plant_electric_gross_mw, p_electric_demand
        )
        po.ocmmnt(self.outfile, "GENERATION")
        po.ovarre(
            self.outfile,
            "Gross electric output (MW)",
            "(p_plant_electric_gross_mw)",
            self.data.heat_transport.p_plant_electric_gross_mw,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "PURPOSE")
        po.ovarre(
            self.outfile,
            "Net electric exported (MW)",
            "(p_plant_electric_net_mw)",
            self.data.heat_transport.p_plant_electric_net_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "TF coils electric power (MW)",
            "(p_tf_electric_supplies_mw)",
            self.data.heat_transport.p_tf_electric_supplies_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "PF coils electric power (MW)",
            "(p_pf_electric_supplies_mw)",
            self.data.pf_coil.p_pf_electric_supplies_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Heating and current drive electric power  (MW)",
            "(p_hcd_electric_total_mw)",
            self.data.heat_transport.p_hcd_electric_total_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Primary coolant pump electric power (MW)",
            "(p_coolant_pump_elec_total_mw)",
            self.data.heat_transport.p_coolant_pump_elec_total_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Vacuum pumps electric power (MW)",
            "(vachtmw)",
            self.data.heat_transport.vachtmw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Cryoplant electric power (MW)",
            "(p_cryo_plant_electric_mw)",
            self.data.heat_transport.p_cryo_plant_electric_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Tritium plant electric power (MW)",
            "(p_tritium_plant_elec_mw)",
            self.data.heat_transport.p_tritium_plant_electric_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "All other internal electric power requirements (MW)",
            "(fachtmw)",
            self.data.heat_transport.fachtmw,
            "OP ",
        )
        po.ovarre(
            self.outfile, "TOTAL (MW)", "(p_electric_demand)", p_electric_demand, "OP "
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Electric power imbalance (MW)",
            "(p_electric_imbalance)",
            p_electric_imbalance,
            "OP ",
        )
        if abs(p_electric_imbalance) > 0.1:
            logger.error("Electric power imbalance > 0.1 MW")

        po.oshead(self.outfile, "Power balance for power plant")
        po.ocmmnt(self.outfile, "IN")
        p_plant_in_mw = _p_plant_in_mw(
            self.data.physics.p_fusion_total_mw, self.data.fwbs.p_blkt_multiplication_mw
        )
        p_plant_out_mw = _p_plant_out_mw(
            self.data.heat_transport.p_plant_electric_net_mw,
            self.data.power.p_turbine_loss_mw,
            self.data.heat_transport.p_plant_secondary_heat_mw,
        )
        p_plant_imbalance_mw = _power_imbalance(p_plant_in_mw, p_plant_out_mw)
        po.ovarre(
            self.outfile,
            "Fusion power (MW)",
            "(p_fusion_total_mw)",
            self.data.physics.p_fusion_total_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Energy multiplication in blanket and shield (MW)",
            "(p_blkt_multiplication_mw)",
            self.data.fwbs.p_blkt_multiplication_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile, "TOTAL (MW)", "(p_nuclear_total_mw)", p_plant_in_mw, "OP "
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "OUT")
        po.ovarre(
            self.outfile,
            "Net electric (MW)",
            "(p_plant_electric_net_mw)",
            self.data.heat_transport.p_plant_electric_net_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Heat rejected by main power conversion circuit (MW)",
            "(p_turbine_loss_mw)",
            self.data.power.p_turbine_loss_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Heat rejected by other circuits (secondary heat) (MW)",
            "(p_plant_secondary_heat_mw)",
            self.data.heat_transport.p_plant_secondary_heat_mw,
            "OP ",
        )
        po.ovarre(self.outfile, "TOTAL (MW)", "(p_plant_out_mw)", p_plant_out_mw, "OP ")
        po.ovarre(
            self.outfile,
            "Power plant overall imbalance (MW)",
            "(p_plant_imbalance_mw)",
            p_plant_imbalance_mw,
            "OP ",
        )
        if abs(p_plant_imbalance_mw) > 0.1:
            logger.error("Power plant overall imbalance > 0.1 MW")

        self.exhaust.output()

        self.scrape_off_layer.output()

        if self.data.stellarator.istell == StellaratorModel.DISABLED:
            self.plasma_transition.output()

        self.confinement.output_confinement_time_info()

        if self.data.stellarator.istell == StellaratorModel.DISABLED:
            # Issues 363 Output dimensionless plasma parameters MDK
            po.osubhd(self.outfile, "Dimensionless plasma parameters")
            po.ocmmnt(self.outfile, "For definitions see")
            po.ocmmnt(
                self.outfile,
                "Recent progress on the development and analysis of the ITPA global "
                "H-mode confinement database",
            )
            po.ocmmnt(
                self.outfile,
                "D.C. McDonald et al, 2007 Nuclear Fusion v47, 147. "
                "(nu_star missing 1/mu0)",
            )
            po.ovarre(
                self.outfile,
                "Normalized plasma pressure beta as defined by McDonald et al",
                "(beta_mcdonald)",
                self.data.physics.beta_mcdonald,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Normalized ion Larmor radius",
                "(rho_star)",
                self.data.physics.rho_star,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Normalized collisionality",
                "(nu_star)",
                self.data.physics.nu_star,
                "OP ",
            )

            po.oblnkl(self.outfile)

            self.inductance.output_volt_second_information()
        if self.data.stellarator.istell == StellaratorModel.DISABLED:
            self.plasma_bootstrap_current.output()
            self.dia_current.output()

        po.oheadr(self.outfile, "Plasma Fuelling")
        po.ovarre(
            self.outfile,
            "Ratio of He and pellet particle confinement times",
            "(tauratio)",
            self.data.physics.tauratio,
        )
        po.ovarre(
            self.outfile,
            "Fuelling rate (nucleus-pairs/s)",
            "(molflow_plasma_fuelling)",
            self.data.physics.molflow_plasma_fuelling,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Fuelling rate required for equilibrium (nucleus-pairs/s)",
            "(molflow_plasma_fuelling_equilibrium)",
            self.data.physics.molflow_plasma_fuelling_equilibrium,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Fuel burn-up rate (reactions/s)",
            "(rndfuel)",
            self.data.physics.rndfuel,
            "OP ",
        )
        po.ovarre(
            self.outfile, "Burn-up fraction", "(burnup)", self.data.physics.burnup, "OP "
        )

        if 78 in self.data.numerics.icc:
            po.osubhd(self.outfile, "Reinke Criterion :")
            po.ovarre(
                self.outfile,
                "index of impurity to be iterated for divertor detachment",
                "(impvardiv)",
                self.data.reinke.impvardiv,
            )
            po.ovarre(
                self.outfile,
                "Minimum Impurity fraction from Reinke",
                "(fzmin)",
                self.data.reinke.fzmin,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Actual Impurity fraction",
                "(fzactual)",
                self.data.reinke.fzactual,
            )

    def output_temperature_density_profile_info(self) -> None:
        """Output information about plasma temperature and density profiles."""
        po.oheadr(self.outfile, "Plasma Density and Temperature Profiles")
        po.ovarre(
            self.outfile,
            "Number of radial points in plasma profiles",
            "(n_plasma_profile_elements)",
            self.data.physics.n_plasma_profile_elements,
        )
        po.ovarre(
            self.outfile,
            "Plasma profile model selected",
            "(i_plasma_pedestal)",
            self.data.physics.i_plasma_pedestal,
        )
        po.ocmmnt(
            self.outfile,
            f"Plasma profile model selected: "
            f"{PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal).description}",
        )

        if (
            PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal)
            == PlasmaProfileShapeType.PEDESTAL_PROFILE
        ) and (
            self.data.physics.nd_plasma_electron_on_axis
            < self.data.physics.nd_plasma_pedestal_electron
        ):
            logger.error("Central density is less than pedestal density")
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.osubhd(self.outfile, "Temperature:")
        po.ovarre(
            self.outfile,
            "Temperature profile index (αₜ)",
            "(alphat)",
            self.data.physics.alphat,
        )
        po.ovarre(
            self.outfile,
            "Temperature profile index beta (βₜ)",
            "(tbeta)",
            self.data.physics.tbeta,
        )
        po.oblnkl(self.outfile)

        if (
            PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal)
            == PlasmaProfileShapeType.PEDESTAL_PROFILE
        ):
            po.ovarre(
                self.outfile,
                "Temperature pedestal r/a location (ρₜ,pedestal)",
                "(radius_plasma_pedestal_temp_norm)",
                self.data.physics.radius_plasma_pedestal_temp_norm,
            )

            po.ovarre(
                self.outfile,
                "Electron temperature pedestal height (Tₑ,pedestal) [keV]",
                "(temp_plasma_pedestal_electron_kev)",
                self.data.physics.temp_plasma_pedestal_electron_kev,
            )
            if 78 in self.data.numerics.icc:
                po.ovarre(
                    self.outfile,
                    "Electron temperature at separatrix (Tₑ,ₛₑₚ) [keV]",
                    "(temp_plasma_separatrix_electron_kev)",
                    self.data.physics.temp_plasma_separatrix_electron_kev,
                    "OP ",
                )
            else:
                po.ovarre(
                    self.outfile,
                    "Electron temperature at separatrix (Tₑ,ₛₑₚ) [keV]",
                    "(temp_plasma_separatrix_electron_kev)",
                    self.data.physics.temp_plasma_separatrix_electron_kev,
                )
            po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Volume averaged electron temperature (⟨Tₑ⟩) [keV]",
            "(temp_plasma_electron_vol_avg_kev)",
            self.data.physics.temp_plasma_electron_vol_avg_kev,
        )
        po.ovarre(
            self.outfile,
            "Electron temperature on axis (Tₑ,₀) [keV]",
            "(temp_plasma_electron_on_axis_kev)",
            self.data.physics.temp_plasma_electron_on_axis_kev,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Ratio of electron temperature on axis to volume averaged (Tₑ₀/⟨Tₑ⟩)",
            "(f_temp_plasma_electron_on_axis_vol_avg)",
            self.data.physics.f_temp_plasma_electron_on_axis_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Line averaged electron temperature [keV]",
            "(temp_plasma_electron_line_avg_kev)",
            self.data.physics.temp_plasma_electron_line_avg_kev,
        )
        po.ovarre(
            self.outfile,
            "Volume averaged density weighted electron temperature (⟨Tₑ⟩ₙ) [keV]",
            "(temp_plasma_electron_density_weighted_kev)",
            self.data.physics.temp_plasma_electron_density_weighted_kev,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Ratio of electron density weighted to volume averaged temperature",
            "(f_temp_plasma_electron_density_vol_avg)",
            self.data.physics.f_temp_plasma_electron_density_vol_avg,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Ratio of ion to electron volume-averaged temperature (⟨Tᵢ⟩/⟨Tₑ⟩)",
            "(f_temp_plasma_ion_electron)",
            self.data.physics.f_temp_plasma_ion_electron,
            "IP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Volume averaged ion temperature (⟨Tᵢ⟩) [keV]",
            "(temp_plasma_ion_vol_avg_kev)",
            self.data.physics.temp_plasma_ion_vol_avg_kev,
        )
        po.ovarre(
            self.outfile,
            "Ion temperature on axis (Tᵢ,₀) [keV]",
            "(temp_plasma_ion_on_axis_kev)",
            self.data.physics.temp_plasma_ion_on_axis_kev,
            "OP ",
        )
        if (
            PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal)
            == PlasmaProfileShapeType.PEDESTAL_PROFILE
        ):
            po.ovarre(
                self.outfile,
                "Ion temperature pedestal (Tᵢ,pedestal) [keV]",
                "(temp_plasma_pedestal_ion_kev)",
                self.data.physics.temp_plasma_pedestal_ion_kev,
            )
            po.ovarre(
                self.outfile,
                "Ion temperature at separatrix (Tᵢ,ₛₑₚ) [keV]",
                "(temp_plasma_separatrix_ion_kev)",
                self.data.physics.temp_plasma_separatrix_ion_kev,
            )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")

        po.osubhd(self.outfile, "Density:")
        po.ovarre(
            self.outfile,
            "Density profile factor (αₙ)",
            "(alphan)",
            self.data.physics.alphan,
        )
        po.oblnkl(self.outfile)
        if (
            self.data.physics.i_plasma_pedestal
            == PlasmaProfileShapeType.PEDESTAL_PROFILE
        ):
            po.ovarre(
                self.outfile,
                "Pedestal and separatrix density model selected",
                "(i_nd_plasma_pedestal_separatrix)",
                self.data.physics.i_nd_plasma_pedestal_separatrix,
            )
            po.ocmmnt(
                self.outfile,
                f"Pedestal and separatrix values set by: "
                f"{DensityProfilePedestalType(self.data.physics.i_nd_plasma_pedestal_separatrix).description}",
            )
            po.oblnkl(self.outfile)

            po.ovarre(
                self.outfile,
                "Density pedestal r/a location (ρₙ,pedestal)",
                "(radius_plasma_pedestal_density_norm)",
                self.data.physics.radius_plasma_pedestal_density_norm,
            )

            if (
                self.data.physics.i_nd_plasma_pedestal_separatrix
                == DensityProfilePedestalType.USER_INPUT
            ):
                po.ovarre(
                    self.outfile,
                    "Electron density pedestal height (nₑ_pedestal) [/m³]",
                    "(nd_plasma_pedestal_electron)",
                    self.data.physics.nd_plasma_pedestal_electron,
                )
                po.ovarre(
                    self.outfile,
                    "Electron separatrix density (nₑ,ₛₑₚ) [/m³]",
                    "(nd_plasma_separatrix_electron)",
                    self.data.physics.nd_plasma_separatrix_electron,
                )
                po.ovarre(
                    self.outfile,
                    "Pedestal Greenwald fraction",
                    "(f_nd_plasma_pedestal_greenwald)",
                    self.data.physics.f_nd_plasma_pedestal_greenwald,
                    "OP ",
                )
                po.ovarre(
                    self.outfile,
                    "Separatrix Greenwald fraction",
                    "(f_nd_plasma_separatrix_greenwald)",
                    self.data.physics.f_nd_plasma_separatrix_greenwald,
                    "OP ",
                )

            elif (
                self.data.physics.i_nd_plasma_pedestal_separatrix
                == DensityProfilePedestalType.GREENWALD_FRACTION
            ):
                po.ovarre(
                    self.outfile,
                    "Electron density pedestal height (nₑ_pedestal) [/m³]",
                    "(nd_plasma_pedestal_electron)",
                    self.data.physics.nd_plasma_pedestal_electron,
                    "OP ",
                )
                po.ovarre(
                    self.outfile,
                    "Electron separatrix density (nₑ,ₛₑₚ) [/m³]",
                    "(nd_plasma_separatrix_electron)",
                    self.data.physics.nd_plasma_separatrix_electron,
                    "OP ",
                )
                po.ovarre(
                    self.outfile,
                    "Pedestal Greenwald fraction",
                    "(f_nd_plasma_pedestal_greenwald)",
                    self.data.physics.f_nd_plasma_pedestal_greenwald,
                )
                po.ovarre(
                    self.outfile,
                    "Separatrix Greenwald fraction",
                    "(f_nd_plasma_separatrix_greenwald)",
                    self.data.physics.f_nd_plasma_separatrix_greenwald,
                )

            po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Volume averaged electron number density (⟨nₑ⟩) [/m³]",
            "(nd_plasma_electrons_vol_avg)",
            self.data.physics.nd_plasma_electrons_vol_avg,
        )
        po.ovarre(
            self.outfile,
            "Electron number density on axis (nₑ₀) [/m³]",
            "(nd_plasma_electron_on_axis)",
            self.data.physics.nd_plasma_electron_on_axis,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Line-averaged electron number density (ñₑ) [/m³]",
            "(nd_plasma_electron_line)",
            self.data.physics.nd_plasma_electron_line,
            "OP ",
        )
        if self.data.stellarator.istell == StellaratorModel.DISABLED:
            po.ovarre(
                self.outfile,
                "Greenwald fraction (f_GW)",
                "(f_nd_plasma_greenwald)",
                self.data.physics.f_nd_plasma_greenwald,
                "OP ",
            )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total ion volume averaged number density (⟨nᵢ⟩) [/m³]",
            "(nd_plasma_ions_total_vol_avg)",
            self.data.physics.nd_plasma_ions_total_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Fuel ion volume averaged number density (⟨n_fuel⟩) [/m³]",
            "(nd_plasma_fuel_ions_vol_avg)",
            self.data.physics.nd_plasma_fuel_ions_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total impurity volume averaged number density with Z > 2 (⟨nᵢₘₚ⟩) [/m³]",
            "(nd_plasma_impurities_vol_avg)",
            self.data.physics.nd_plasma_impurities_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Thermalised alpha volume averaged number density (⟨n_αₜₕ⟩) [/m³]",
            "(nd_plasma_alphas_thermal_vol_avg)",
            self.data.physics.nd_plasma_alphas_thermal_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Thermalised alpha to electron number density ratio (⟨n_αₜₕ⟩/⟨nₑ⟩)",
            "(f_nd_alpha_thermal_electron)",
            self.data.physics.f_nd_alpha_thermal_electron,
        )
        po.ovarre(
            self.outfile,
            "Proton volume averaged number density (⟨nₚ⟩) [/m³]",
            "(nd_plasma_protons_vol_avg)",
            self.data.physics.nd_plasma_protons_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Proton to electron volume averaged number density ratio (⟨nₚ⟩/⟨nₑ⟩)",
            "(f_nd_protium_electrons)",
            self.data.physics.f_nd_protium_electrons,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Hot beam ion volume averaged number density (⟨n_beam⟩) [/m³]",
            "(nd_beam_ions)",
            self.data.physics.nd_beam_ions,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Hot beam ion to electron number density ratio (⟨n_beam⟩/⟨nₑ⟩)",
            "(f_nd_beam_electron)",
            self.data.physics.f_nd_beam_electron,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")

        po.osubhd(self.outfile, "Pressure:")

        po.ovarre(
            self.outfile,
            "Pressure profile index (αₚ)",
            "(alphap)",
            self.data.physics.alphap,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Plasma thermal pressure on axis (p₀) [Pa]",
            "(pres_plasma_thermal_on_axis)",
            self.data.physics.pres_plasma_thermal_on_axis,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Volume averaged plasma thermal pressure (⟨p⟩) [Pa]",
            "(pres_plasma_thermal_vol_avg)",
            self.data.physics.pres_plasma_thermal_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Central to volume averaged plasma thermal pressure ratio (p₀/⟨p⟩)",
            "(f_pres_plasma_thermal_on_axis_vol_avg)",
            self.data.physics.f_pres_plasma_thermal_on_axis_vol_avg,
            "OP ",
        )
        if (
            self.data.physics.i_plasma_pedestal
            == PlasmaProfileShapeType.PEDESTAL_PROFILE
        ):
            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Plasma thermal pressure at pedestal (p_ped) [Pa]",
                "(pres_plasma_pedestal_thermal)",
                self.data.physics.pres_plasma_pedestal_thermal,
            )
            po.ovarre(
                self.outfile,
                "Plasma thermal pressure at separatrix (pₛₑₚ) [Pa]",
                "(pres_plasma_separatrix_thermal)",
                self.data.physics.pres_plasma_separatrix_thermal,
            )

        # As array output is not currently supported, each element is output as a float
        # instance
        # Output plasma pressure profiles to mfile
        for i in range(len(self.data.physics.pres_plasma_thermal_total_profile)):
            po.ovarre(
                self.mfile,
                f"Total plasma pressure at point {i}",
                f"(pres_plasma_thermal_total_profile{i})",
                self.data.physics.pres_plasma_thermal_total_profile[i],
            )
        for i in range(len(self.data.physics.pres_plasma_electron_profile)):
            po.ovarre(
                self.mfile,
                f"Total plasma electron pressure at point {i}",
                f"(pres_plasma_electron_profile{i})",
                self.data.physics.pres_plasma_electron_profile[i],
            )
        for i in range(len(self.data.physics.pres_plasma_ion_total_profile)):
            po.ovarre(
                self.mfile,
                f"Total plasma ion pressure at point {i}",
                f"(pres_plasma_ion_total_profile{i})",
                self.data.physics.pres_plasma_ion_total_profile[i],
            )
        for i in range(len(self.data.physics.pres_plasma_fuel_profile)):
            po.ovarre(
                self.mfile,
                f"Total plasma fuel pressure at point {i}",
                f"(pres_plasma_fuel_profile{i})",
                self.data.physics.pres_plasma_fuel_profile[i],
            )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")

        po.osubhd(self.outfile, "Stored thermal energies (Wₜₕ):")

        po.ovarre(
            self.outfile,
            "Total plasma thermal energy [J]",
            "(e_plasma_thermal_total)",
            self.data.physics.e_plasma_thermal_total,
            "OP ",
        )
        for i in range(len(self.data.physics.eden_plasma_thermal_profile)):
            po.ovarre(
                self.mfile,
                f"Total plasma thermal energy density at point {i}",
                f"(eden_plasma_thermal_profile{i})",
                self.data.physics.eden_plasma_thermal_profile[i],
            )
        for i in range(len(self.data.physics.e_plasma_thermal_profile)):
            po.ovarre(
                self.mfile,
                f"Total plasma thermal energy at point {i}",
                f"(e_plasma_thermal_profile{i})",
                self.data.physics.e_plasma_thermal_profile[i],
            )
        po.ovarre(
            self.outfile,
            "Plasma thermal energy in electrons [J]",
            "(e_plasma_electrons_thermal)",
            self.data.physics.e_plasma_electrons_thermal,
            "OP ",
        )
        for i in range(len(self.data.physics.eden_plasma_electrons_thermal_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma thermal energy density in electrons at point {i}",
                f"(eden_plasma_electrons_thermal_profile{i})",
                self.data.physics.eden_plasma_electrons_thermal_profile[i],
                "OP ",
            )
        for i in range(len(self.data.physics.e_plasma_electrons_thermal_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma thermal energy in electrons at point {i}",
                f"(e_plasma_electrons_thermal_profile{i})",
                self.data.physics.e_plasma_electrons_thermal_profile[i],
                "OP ",
            )

        po.ovarre(
            self.outfile,
            "Plasma thermal energy in ions [J]",
            "(e_plasma_ions_thermal)",
            self.data.physics.e_plasma_ions_thermal,
            "OP ",
        )
        for i in range(len(self.data.physics.eden_plasma_ions_thermal_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma thermal energy density in ions at point {i}",
                f"(eden_plasma_ions_thermal_profile{i})",
                self.data.physics.eden_plasma_ions_thermal_profile[i],
                "OP ",
            )
        for i in range(len(self.data.physics.e_plasma_ions_thermal_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma thermal energy in ions at point {i}",
                f"(e_plasma_ions_thermal_profile{i})",
                self.data.physics.e_plasma_ions_thermal_profile[i],
                "OP ",
            )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Volume averaged plasma thermal energy density [J/m³]",
            "(eden_plasma_thermal_vol_avg)",
            self.data.physics.eden_plasma_thermal_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Volume averaged plasma thermal energy density in electrons [J/m³]",
            "(eden_plasma_electrons_thermal_vol_avg)",
            self.data.physics.eden_plasma_electrons_thermal_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Volume averaged plasma thermal energy density in ions [J/m³]",
            "(eden_plasma_ions_thermal_vol_avg)",
            self.data.physics.eden_plasma_ions_thermal_vol_avg,
            "OP ",
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        po.ocmmnt(self.outfile, "Impurities:")
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "Plasma ion densities / electron density:")
        po.oblnkl(self.outfile)

        for imp in range(N_ION_SPECIES):
            str1 = IonSpecies(imp).symbol + " concentration"
            str2 = f"(f_nd_impurity_electrons({imp + 1:02}))"
            # MDK Add output flag for H which is calculated.
            if imp == 0:
                po.ovarre(
                    self.outfile,
                    str1,
                    str2,
                    self.data.impurity_radiation.f_nd_impurity_electrons[imp],
                    "OP ",
                )
            else:
                po.ovarre(
                    self.outfile,
                    str1,
                    str2,
                    self.data.impurity_radiation.f_nd_impurity_electrons[imp],
                )
                if self.data.impurity_radiation.f_nd_impurity_electrons[imp] != 0.0:  # noqa: RUF069
                    for i in range(self.data.physics.n_plasma_profile_elements):
                        po.ovarre(
                            self.mfile,
                            str1 + f" at point {i}",
                            f"(f_nd_impurity_electrons{imp}_{i})",
                            _impurity_profile_density(
                                self.data.impurity_radiation.f_nd_impurity_electrons[
                                    imp
                                ],
                                self.plasma_profile.neprofile.profile_y[i],
                            ),
                            "OP ",
                        )

        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Volume averaged plasma effective charge (⟨Zₑ⟩)",
            "(n_charge_plasma_effective_vol_avg)",
            self.data.physics.n_charge_plasma_effective_vol_avg,
            "OP ",
        )
        for i in range(len(self.data.physics.n_charge_plasma_effective_profile)):
            po.ovarre(
                self.mfile,
                "Effective charge at point",
                f"(n_charge_plasma_effective_profile{i})",
                self.data.physics.n_charge_plasma_effective_profile[i],
                "OP ",
            )

        for imp in range(N_ION_SPECIES):
            for i in range(self.data.physics.n_plasma_profile_elements):
                po.ovarre(
                    self.mfile,
                    "Impurity charge at point",
                    f"(n_charge_plasma_profile{imp}_{i})",
                    self.data.impurity_radiation.n_charge_impurity_profile[imp][i],
                    "OP ",
                )

        po.ovarre(
            self.outfile,
            "Volume averaged mass-weighted plasma effective charge (⟨Zₑ⟩ₘ)",
            "(n_charge_plasma_effective_mass_weighted_vol_avg)",
            self.data.physics.n_charge_plasma_effective_mass_weighted_vol_avg,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "Masses:")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Average mass of all ions (amu)",
            "(m_ions_total_amu)",
            self.data.physics.m_ions_total_amu,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total mass of all ions in plasma (kg)",
            "(m_plasma_ions_total)",
            self.data.physics.m_plasma_ions_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Average mass of all fuel ions (amu)",
            "(m_fuel_amu)",
            self.data.physics.m_fuel_amu,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total mass of all fuel ions in plasma (kg)",
            "(m_plasma_fuel_ions)",
            self.data.physics.m_plasma_fuel_ions,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Average mass of all beam ions (amu)",
            "(m_beam_amu)",
            self.data.physics.m_beam_amu,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total mass of all alpha particles in plasma (kg)",
            "(m_plasma_alpha)",
            self.data.physics.m_plasma_alpha,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total mass of all electrons in plasma (kg)",
            "(m_plasma_electron)",
            self.data.physics.m_plasma_electron,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total mass of the plasma (kg)",
            "(m_plasma)",
            self.data.physics.m_plasma,
            "OP ",
        )

        # Issue 558 - addition of constraint 76 to limit the value of
        # nd_plasma_separatrix_electron, in proportion with the ballooning parameter
        # and Greenwald density
        if 76 in self.data.numerics.icc:
            po.ovarre(
                self.outfile,
                "Critical ballooning parameter value",
                "(alpha_crit)",
                self.data.physics.alpha_crit,
            )
            po.ovarre(
                self.outfile,
                "Critical electron density at separatrix (/m3)",
                "(nd_plasma_separatrix_electron_eich_max)",
                self.data.physics.nd_plasma_separatrix_electron_eich_max,
            )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_plasma_masses(
        m_fuel_amu: float,
        m_ions_total_amu: float,
        nd_plasma_ions_total_vol_avg: float,
        nd_plasma_fuel_ions_vol_avg: float,
        nd_plasma_alphas_thermal_vol_avg: float,
        vol_plasma: float,
        nd_plasma_electrons_vol_avg: float,
    ) -> tuple[float, float, float, float, float]:
        """Forward to :func:`_calculate_plasma_masses`."""
        return _calculate_plasma_masses(
            m_fuel_amu,
            m_ions_total_amu,
            nd_plasma_ions_total_vol_avg,
            nd_plasma_fuel_ions_vol_avg,
            nd_plasma_alphas_thermal_vol_avg,
            vol_plasma,
            nd_plasma_electrons_vol_avg,
        )

    @staticmethod
    def calculate_total_plasma_heating_power(
        f_p_alpha_plasma_deposited: float,
        p_alpha_total_mw: float,
        p_non_alpha_charged_mw: float,
        p_plasma_ohmic_mw: float,
        p_hcd_injected_total_mw: float,
    ) -> float:
        """Forward to :func:`_calculate_total_plasma_heating_power`."""
        return _calculate_total_plasma_heating_power(
            f_p_alpha_plasma_deposited,
            p_alpha_total_mw,
            p_non_alpha_charged_mw,
            p_plasma_ohmic_mw,
            p_hcd_injected_total_mw,
        )

    @staticmethod
    def calaculate_stored_thermal_energy(
        vol_plasma: float,
        nd_plasma_vol_avg: float,
        temp_plasma_density_weighted_vol_avg_kev: float,
    ) -> tuple[float, float]:
        """Forward to :func:`_calculate_stored_thermal_energy`."""
        return _calculate_stored_thermal_energy(
            vol_plasma, nd_plasma_vol_avg, temp_plasma_density_weighted_vol_avg_kev
        )

    def calculate_stored_thermal_energy_profiles(self) -> None:
        """Calculate the per-point electron thermal energy profile.

        Each entry is the shell contribution 2*vol_plasma*e(rho)*rho*dx, so that
        np.cumsum() of the profile converges to e_plasma_electrons_thermal (matching
        the rho-weighted volume integral used for the volume-averaged quantities).
        """
        self.data.physics.eden_plasma_electrons_thermal_profile, _ = (
            self.calaculate_stored_thermal_energy(
                vol_plasma=1.0,
                nd_plasma_vol_avg=self.plasma_profile.neprofile.profile_y,
                temp_plasma_density_weighted_vol_avg_kev=self.plasma_profile.teprofile.profile_y,
            )
        )

        self.data.physics.eden_plasma_ions_thermal_profile, _ = (
            self.calaculate_stored_thermal_energy(
                vol_plasma=1.0,
                nd_plasma_vol_avg=_ion_density_profile(
                    self.plasma_profile.neprofile.profile_y,
                    self.data.physics.nd_plasma_ions_total_vol_avg,
                    self.data.physics.nd_plasma_electrons_vol_avg,
                ),
                temp_plasma_density_weighted_vol_avg_kev=_ion_temperature_profile(
                    self.plasma_profile.teprofile.profile_y,
                    self.data.physics.f_temp_plasma_ion_electron,
                ),
            )
        )

        self.data.physics.eden_plasma_thermal_profile = _total_thermal_energy(
            self.data.physics.eden_plasma_electrons_thermal_profile,
            self.data.physics.eden_plasma_ions_thermal_profile,
        )

        self.data.physics.e_plasma_electrons_thermal_profile = (
            calculate_profile_shell_contributions(
                profile_x=self.plasma_profile.teprofile.profile_x,
                profile_y=self.data.physics.eden_plasma_electrons_thermal_profile,
                vol_plasma=self.data.physics.vol_plasma,
                profile_dx=self.plasma_profile.teprofile.profile_dx,
            )
        )

        self.data.physics.e_plasma_ions_thermal_profile = (
            calculate_profile_shell_contributions(
                profile_x=self.plasma_profile.teprofile.profile_x,
                profile_y=self.data.physics.eden_plasma_ions_thermal_profile,
                vol_plasma=self.data.physics.vol_plasma,
                profile_dx=self.plasma_profile.teprofile.profile_dx,
            )
        )

        self.data.physics.e_plasma_thermal_profile = _total_thermal_energy(
            self.data.physics.e_plasma_electrons_thermal_profile,
            self.data.physics.e_plasma_ions_thermal_profile,
        )


def res_diff_time(rmajor, res_plasma, kappa95):
    """Calculates resistive diffusion time

    Parameters
    ----------
    rmajor :
        Plasma major radius [m].
    res_plasma :
        Plasma resistivity [Ohms].
    kappa95 :
        Plasma elongation at 95% flux surface.

    """
    return 2 * constants.RMU0 * rmajor / (res_plasma * kappa95)


def reinke_tsep(b_plasma_toroidal_on_axis, flh, qstar, rmajor, eps, fgw, kappa, lhat):
    """Calculate the upstream separatrix electron temperature [keV].

    Uses Reinke's scaling (see issue #707).
    M.L. Reinke 2017 Nucl. Fusion 57 034004

    Parameters
    ----------
    ---------_
    b_plasma_toroidal_on_axis :
        Toroidal field on axis [T].
    flh :
        Fraction of Psep/P_LH.
    qstar :
        Safety factor similar to q95 (see #707).
    rmajor :
        Major radius [m].
    eps :
        Inverse aspect ratio.
    fgw :
        Dimensionless density ratio raised to the power 0.21. PROCESS supplies
        the Greenwald density limit divided by the volume-averaged electron density.
    kappa :
        Elongation.
    lhat :
        Connection length factor.
    """
    kappa_0 = 2.0e3  # Stangeby W/m/eV^(7/2)

    return (
        (
            b_plasma_toroidal_on_axis**0.72
            * flh**0.29
            * fgw**0.21
            * qstar**0.08
            * rmajor**0.33
        )
        * (eps**0.15 * (1.0 + kappa**2.0) ** 0.34)
        * (lhat**0.29 * kappa_0 ** (-0.29) * 0.285)
    )


@unique
class BetaNormMaxModel(IntEnum):
    """Beta norm max (β_N_max) model types"""

    USER_INPUT = (0, "User Input")
    WESSON = (1, "Wesson Scaling")
    ORIGINAL_SCALING = (2, "Original Scaling")
    MENARD = (3, "Menard Scaling")
    THOLERUS = (4, "tholerus Scaling")
    STAMBAUGH = (5, "Stambaugh Scaling")

    def __new__(cls, value: int, full_name: str):
        """Create a new instance of BetaNormMaxModel."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._full_name_ = full_name
        return obj

    @DynamicClassAttribute
    def full_name(self):
        """The full name of the beta norm max model."""
        return self._full_name_


@unique
class BetaComponentLimits(IntEnum):
    """Beta component to apply limit types"""

    TOTAL = (0, "Total Beta")
    THERMAL = (1, "Thermal Beta")
    THERMAL_AND_BEAM = (2, "Thermal and Beam Beta")
    TOROIDAL = (3, "Toroidal Beta")

    def __new__(cls, value: int, full_name: str):
        """Create a new instance of BetaComponentLimits."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._full_name_ = full_name
        return obj

    @DynamicClassAttribute
    def full_name(self):
        """The full name of the beta component limit."""
        return self._full_name_


@nb.njit(cache=True)
def _calculate_plasma_beta(
    pres_plasma: float | np.ndarray, b_field: float | np.ndarray
) -> float | np.ndarray:
    """Calculate the plasma beta (β) for a given pressure and field.

    Plasma beta is the ratio of plasma pressure to magnetic pressure.

    Parameters
    ----------
    pres_plasma : float | np.ndarray
        Plasma pressure [Pa].
    b_field : float | np.ndarray
        Magnetic field strength [T].

    Returns
    -------
    float | np.ndarray
        The plasma beta [dimensionless].
    """
    return 2 * constants.RMU0 * pres_plasma / (b_field**2)


@nb.njit(cache=True)
def _calculate_beta_norm_max_wesson(ind_plasma_internal_norm: float) -> float:
    """Calculate the Wesson normalsied beta upper limit.

    Parameters
    ----------
    ind_plasma_internal_norm : float
        Plasma normalised internal inductance.


    Returns
    -------
    float
        The Wesson normalised beta upper limit.

    Notes
    -----
         - It is recommended to use this method with the other Wesson relations
           for normalsied internal inductance and current profile index.
         - This fit is derived from the DIII-D database for β_N >= 2.5

    References
    ----------
         - Wesson, J. (2011) Tokamaks. 4th Edition, 2011 Oxford Science
           Publications, International Series of Monographs on Physics, Volume 149.

         - T. T. S et al., “Profile Optimization and High Beta Discharges and
           Stability of High Elongation Plasmas in the DIII-D Tokamak,” Osti.gov,
           Oct. 1990. https://www.osti.gov/biblio/6194284 (accessed Dec. 19, 2024).

    """
    return 4 * ind_plasma_internal_norm


@nb.njit(cache=True)
def _calculate_beta_norm_max_original(eps: float) -> float:
    """Calculate the original scaling law normalsied beta upper limit.

    Parameters
    ----------
    eps : float
        Plasma normalised internal inductance.

    Returns
    -------
    float

    References
    ----------
        The original scaling law normalised beta upper limit.

    """
    return 2.7 * (1.0 + 5.0 * eps**3.5)


@nb.njit(cache=True)
def _calculate_beta_norm_max_menard(eps: float) -> float:
    """Calculate the Menard normalsied beta upper limit.

    Parameters
    ----------
    eps : float
        Plasma normalised internal inductance.

    Returns
    -------
    float
        The Menard normalised beta upper limit.

    Notes
    -----
        - Found as a reasonable fit to the computed no wall limit at f_BS ≈ 50%
        - Uses maximum κ data from NSTX at A = 1.45, A = 1.75. Along with record
          β_T data from DIII-D at A = 2.9 and high κ.

    References
    ----------
        - J. E. Menard et al., “Fusion nuclear science facilities and pilot plants
          based on the spherical tokamak,” Nuclear Fusion, vol. 56, no. 10,
          p. 106023, Aug. 2016, doi: https://doi.org/10.1088/0029-5515/56/10/106023.

    """
    return 3.12 + 3.5 * eps**1.7


@nb.njit(cache=True)
def _calculate_beta_norm_max_tholerus(
    c_beta: float, pres_plasma_on_axis: float, pres_plasma_vol_avg: float
) -> float:
    """Calculate the E. Tholerus normalized beta upper limit.

    Parameters
    ----------
    c_beta : float
        Pressure peaking factor coefficient.
    pres_plasma_on_axis : float
        Central plasma pressure [Pa].
    pres_plasma_vol_avg : float
        Volume-averaged plasma pressure [Pa].
    c_beta : float

    pres_plasma_on_axis : float

    pres_plasma_vol_avg : float


    Returns
    -------
    float
        The E. Tholerus normalized beta upper limit.

    Notes
    -----
        - This method calculates the normalized beta upper limit based on the
          pressure peaking factor (Fp), which is defined as the ratio of the peak
          pressure to the average pressure.
        - The formula is derived from operational space studies of flat-top plasma
          in the STEP power plant.

    References
    ----------
        - E. Tholerus et al., “Flat-top plasma operational space of the STEP
          power plant,” Nuclear Fusion, Aug. 2024,
          doi: https://doi.org/10.1088/1741-4326/ad6ea2.

    """
    return 3.7 + (
        (c_beta / (pres_plasma_on_axis / pres_plasma_vol_avg))
        * (12.5 - 3.5 * (pres_plasma_on_axis / pres_plasma_vol_avg))
    )


@nb.njit(cache=True)
def _calculate_beta_norm_max_stambaugh(
    f_c_plasma_bootstrap: float, kappa: float, aspect: float
) -> float:
    """Calculate the Stambaugh normalized beta upper limit.

    Parameters
    ----------
    f_c_plasma_bootstrap : float
        Bootstrap current fraction.
    kappa : float
        Plasma separatrix elongation.
    aspect : float
        Plasma aspect ratio.


    Returns
    -------
    float
        The Stambaugh normalized beta upper limit.

    Notes
    -----
        - This method calculates the normalized beta upper limit based on the
          Stambaugh scaling.
        - The formula is derived from empirical fits to high-performance,
          steady-state tokamak equilibria.

    References
    ----------
        - R. D. Stambaugh et al., “Fusion Nuclear Science Facility Candidates,”
          Fusion Science and Technology, vol. 59, no. 2, pp. 279-307, Feb. 2011,
          doi: https://doi.org/10.13182/fst59-279.

        - Y. R. Lin-Liu and R. D. Stambaugh, “Optimum equilibria for high
          performance, steady state tokamaks,” Nuclear Fusion, vol. 44, no. 4,
          pp. 548-554, Mar. 2004, doi: https://doi.org/10.1088/0029-5515/44/4/009.

    """
    return (
        f_c_plasma_bootstrap
        * 10
        * (-0.7748 + (1.2869 * kappa) - (0.2921 * kappa**2) + (0.0197 * kappa**3))
        / (aspect**0.5523 * np.tanh((1.8524 + (0.2319 * kappa)) / aspect**0.6163))
    )


@nb.njit(cache=True)
def _calculate_normalised_beta(
    beta: float, rminor: float, c_plasma: float, b_field: float
) -> float:
    """Calculate normalised beta (β_N).

    Parameters
    ----------
    beta : float
        Plasma beta (fraction).
    rminor : float
        Plasma minor radius [m].
    c_plasma : float
        Plasma current [A].
    b_field : float
        Magnetic field [T].

    Returns
    -------
    float
        Normalised beta.

    Notes
    -----
    - 1.0e8 is a conversion factor to get beta_N in standard units, as plasma
      current is normally in MA and beta is in percentage instead of fraction.

    """
    return 1.0e8 * (beta * rminor * b_field) / c_plasma


@nb.njit(cache=True)
def _calculate_plasma_energy_from_beta(
    beta: float, b_field: float, vol_plasma: float
) -> float:
    """Calculate plasma thermal energy from beta.

    E_plasma = 1.5 * β * B² / (2 * μ_0) * V

    Parameters
    ----------
    beta : float
        Plasma beta (fraction).
    b_field : float
        Magnetic field [T].
    vol_plasma : float
        Plasma volume [m³].

    Returns
    -------
    float
        Plasma energy [J].
    """
    return (1.5e0 * beta * b_field**2) / (2.0e0 * constants.RMU0) * vol_plasma


@nb.njit(cache=True)
def _calculate_beta_limit_from_norm(
    b_plasma_toroidal_on_axis: float,
    beta_norm_max: float,
    plasma_current: float,
    rminor: float,
) -> float:
    """Calculate the maximum allowed beta (β) from a given normalised (β_N).

    This subroutine calculates the beta limit using the algorithm documented in
    AEA FUS 172.
    The limit applies to beta defined with respect to the total B-field.
    Switch i_beta_component determines which components of beta to include.

    Parameters
    ----------
    b_plasma_toroidal_on_axis : float
        Toroidal B-field on plasma axis [T].
    beta_norm_max : float
        Troyon-like g coefficient.
    plasma_current : float
        Plasma current [A].
    rminor : float
        Plasma minor axis [m].

    Returns
    -------
    float
        Beta limit as defined below.

    Notes
    -----
        - If i_beta_component = 0, then the limit is applied to the total beta.
        - If i_beta_component = 1, then the limit is applied to the thermal
          beta only.
        - If i_beta_component = 2, then the limit is applied to the thermal
          + neutral beam beta components.
        - If i_beta_component = 3, then the limit is applied to the toroidal beta.

        - The default value for the g coefficient is beta_norm_max = 3.5.

    References
    ----------
        - F. Troyon et.al,  “Beta limit in tokamaks. Experimental and computational
          status,” Plasma Physics and Controlled Fusion, vol. 30, no. 11,
          pp. 1597-1609, Oct. 1988,doi: https://doi.org/10.1088/0741-3335/30/11/019.

        - T.C.Hender et.al., 'Physics Assessment of the European Reactor Study',
          AEA FUS 172, 1992
    """
    # Multiplied by 0.01 to convert from % to fraction
    return (
        0.01
        * beta_norm_max
        * (plasma_current / 1.0e6)
        / (rminor * b_plasma_toroidal_on_axis)
    )


@nb.njit(cache=True)
def _calculate_poloidal_beta(
    b_plasma_total: float, b_plasma_poloidal_average: float, beta: float
) -> float:
    """Calculates total poloidal beta (β_p)

    Parameters
    ----------
    b_plasma_poloidal_average : float
        The average poloidal magnetic field of the plasma [T].
    beta : float
        The plasma beta, a dimensionless parameter representing the ratio of plasma
        pressure to magnetic pressure.

    Returns
    -------
    float
        The calculated total poloidal beta.

    References
    ----------
    - J.P. Freidberg, "Plasma physics and fusion energy",
     Cambridge University Press (2007) Page 270 ISBN 0521851076

    """
    return beta * (b_plasma_total / b_plasma_poloidal_average) ** 2


@nb.njit(cache=True)
def _external_plasma_inductance(eps: float, kappa: float, rmajor: float) -> float:
    """Return external inductance (H), Hirshman and Neilson (1986).

    See The Physics of Fluids 29, 790-793, doi:10.1063/1.865934.
    """
    aeps = (1.0 + 1.81 * np.sqrt(eps) + 2.05 * eps) * np.log(8.0 / eps) - (
        2.0 + 9.25 * np.sqrt(eps) - 1.21 * eps
    )
    beps = 0.73 * np.sqrt(eps) * (1.0 + 2.0 * eps**4 - 6.0 * eps**5 + 3.7 * eps**6)
    return rmajor * constants.RMU0 * aeps * (1.0 - eps) / (1.0 - eps + beps * kappa)


@nb.njit(cache=True)
def _calculate_volt_second_requirements(
    csawth: float,
    geometry: tuple[float, float, float],
    current_fractions: tuple[float, float],
    res_plasma: float,
    plasma_current: float,
    timing: tuple[float, float],
    ind_plasma_internal_norm: float,
) -> tuple[float, float, float, float, float, float, float, float]:
    """Return internal flux, total inductance, five fluxes, and loop voltage.

    Fluxes are in Wb, inductance in H, and voltage in V. geometry is
    (eps, kappa, rmajor in m), current_fractions is (inductive, Ejima),
    and timing is (fusion ramp, burn), both in seconds.

    See Ejima et al. (1982), doi:10.1088/0029-5515/22/10/006, and Jardin
    et al. (1994), doi:10.1088/0029-5515/34/8/i07.
    """
    eps, kappa, rmajor = geometry
    t_plant_pulse_fusion_ramp, t_plant_pulse_burn = timing
    f_c_plasma_inductive, ejima_coeff = current_fractions
    ind_plasma_internal = constants.RMU0 * rmajor * ind_plasma_internal_norm / 2.0
    vs_plasma_internal = ind_plasma_internal * plasma_current
    # Start-up resistive component, ITER formula without the 10 V-s add-on.
    vs_res_ramp = ejima_coeff * constants.RMU0 * plasma_current * rmajor
    ind_plasma_external = _external_plasma_inductance(eps, kappa, rmajor)
    ind_plasma_total = ind_plasma_external + ind_plasma_internal
    vs_self_ind_ramp = ind_plasma_total * plasma_current
    vs_plasma_ramp_required = vs_res_ramp + vs_self_ind_ramp
    v_plasma_loop_burn = plasma_current * res_plasma * f_c_plasma_inductive
    # Account for MHD sawtooth effects during flat-top.
    v_burn_resistive = v_plasma_loop_burn * csawth
    # First-iteration burn time may be incorrect for a pulsed reactor.
    vs_plasma_burn_required = v_burn_resistive * (
        t_plant_pulse_fusion_ramp + t_plant_pulse_burn
    )
    vs_plasma_total_required = vs_plasma_ramp_required + vs_plasma_burn_required
    return (
        vs_plasma_internal,
        ind_plasma_total,
        vs_plasma_burn_required,
        vs_plasma_ramp_required,
        vs_self_ind_ramp,
        vs_res_ramp,
        vs_plasma_total_required,
        v_plasma_loop_burn,
    )


@nb.njit(cache=True)
def _calculate_normalised_internal_inductance_iter_3(
    b_plasma_poloidal_vol_avg: float, c_plasma: float, vol_plasma: float, rmajor: float
) -> float:
    """Calculate the normalised internal inductance using ITER-3 scaling lᵢ(3).

    Parameters
    ----------
    b_plasma_poloidal_vol_avg : float
        Volume-averaged poloidal magnetic field [T].
    c_plasma : float
        Plasma current [A].
    vol_plasma : float
        Plasma volume [m^3].
    rmajor : float
        Plasma major radius [m].

    Returns
    -------
    float
        The lᵢ(3) normalised internal inductance.

    References
    ----------
        - T. C. Luce, D. A. Humphreys, G. L. Jackson, and W. M. Solomon,
        “Inductive flux usage and its optimization in tokamak operation,”
        Nuclear Fusion, vol. 54, no. 9, p. 093005, Jul. 2014,
        doi: https://doi.org/10.1088/0029-5515/54/9/093005.

        - G. L. Jackson et al., “ITER startup studies in the DIII-D tokamak,”
        Nuclear Fusion, vol. 48, no. 12, p. 125002, Nov. 2008,
        doi: https://doi.org/10.1088/0029-5515/48/12/125002.

    """
    return (
        2
        * vol_plasma
        * b_plasma_poloidal_vol_avg**2
        / (constants.RMU0**2 * c_plasma**2 * rmajor)
    )


@nb.njit(cache=True)
def _calculate_internal_inductance_menard(kappa: float) -> float:
    """Calculate the Menard plasma normalized internal inductance.

    Parameters
    ----------
    kappa : float
        Plasma separatrix elongation.

    Returns
    -------
    float
        The Menard plasma normalised internal inductance.

    Notes
    -----
        - This relation is based off of data from NSTX for l_i in the range of
          0.4-0.85. This model is only recommended to be used for ST's with
          kappa > 2.5

    References
    ----------
        - J. E. Menard et al., “Fusion nuclear science facilities and pilot plants
          based on the spherical tokamak,” Nuclear Fusion, vol. 56, no. 10,
          p. 106023, Aug. 2016, doi: https://doi.org/10.1088/0029-5515/56/10/106023.

    """
    return 3.4 - kappa


@nb.njit(cache=True)
def _calculate_internal_inductance_wesson(alphaj: float) -> float:
    """Calculate the Wesson plasma normalized internal inductance.

    Parameters
    ----------
    alphaj : float
        Current profile index.

    Returns
    -------
    float
        The Wesson plasma normalised internal inductance.

    Notes
    -----
        - It is recommended to use this method with the other Wesson relations for
          normalised beta and current profile index.
        - This relation is only true for the cyclindrical plasma approximation with
          parabolic profiles.

    References
    ----------
        - Wesson, J. (2011) Tokamaks. 4th Edition, 2011 Oxford Science Publications,
        International Series of Monographs on Physics, Volume 149.

    """
    return np.log(1.65 + 0.89 * alphaj)


@nb.njit(cache=True)
def _fast_alpha_thermal_beta(
    b_plasma_poloidal_average: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electrons_vol_avg: float,
    nd_plasma_ions_total_vol_avg: float,
    temp_plasma_electron_density_weighted_kev: float,
    temp_plasma_ion_density_weighted_kev: float,
) -> float:
    """Return thermal beta for the fast-alpha scaling."""
    return (
        2.0
        * constants.RMU0
        * constants.KILOELECTRON_VOLT
        * (
            nd_plasma_electrons_vol_avg * temp_plasma_electron_density_weighted_kev
            + nd_plasma_ions_total_vol_avg * temp_plasma_ion_density_weighted_kev
        )
        / (b_plasma_toroidal_on_axis**2 + b_plasma_poloidal_average**2)
    )


@nb.njit(cache=True)
def _fast_alpha_ipdg89(
    nd_plasma_fuel_ions_vol_avg: float,
    nd_plasma_electrons_vol_avg: float,
    temp_plasma_electron_density_weighted_kev: float,
    temp_plasma_ion_density_weighted_kev: float,
) -> float:
    """Return the IPDG89 fast-alpha scaling factor."""
    return min(
        0.3,
        0.29
        * (nd_plasma_fuel_ions_vol_avg / nd_plasma_electrons_vol_avg) ** 2
        * (
            (
                temp_plasma_electron_density_weighted_kev
                + temp_plasma_ion_density_weighted_kev
            )
            / 20.0
            - 0.37
        ),
    )


@nb.njit(cache=True)
def _fast_alpha_ward(
    nd_plasma_fuel_ions_vol_avg: float,
    nd_plasma_electrons_vol_avg: float,
    temp_plasma_electron_density_weighted_kev: float,
    temp_plasma_ion_density_weighted_kev: float,
) -> float:
    """Return the Ward fast-alpha scaling factor."""
    return min(
        0.30,
        0.26
        * (nd_plasma_fuel_ions_vol_avg / nd_plasma_electrons_vol_avg) ** 2
        * np.sqrt(
            max(
                0.0,
                (
                    (
                        temp_plasma_electron_density_weighted_kev
                        + temp_plasma_ion_density_weighted_kev
                    )
                    / 20.0
                    - 0.65
                ),
            )
        ),
    )


@nb.njit(cache=True)
def _scale_fast_alpha_beta(
    beta_thermal: float,
    fact: float,
    pden_alpha_total_vol_avg_mw: float,
    pden_plasma_alpha_vol_avg_mw: float,
) -> float:
    """Return fast-alpha beta from thermal beta and alpha power densities."""
    fact = max(fact, 0.0)
    fact2 = pden_alpha_total_vol_avg_mw / pden_plasma_alpha_vol_avg_mw
    return beta_thermal * fact * fact2


def _refer_beta_to_field(beta: float, b_total: float, b_component: float) -> float:
    """Refer beta to a component magnetic field."""
    return beta * (b_total / b_component) ** 2


def _total_beta(
    beta_thermal_vol_avg: float, beta_fast_alpha: float, beta_beam: float
) -> float:
    """Sum the thermal, fast-alpha and beam beta components."""
    return beta_thermal_vol_avg + beta_fast_alpha + beta_beam


def _toroidal_beta(
    beta_total_vol_avg: float, b_plasma_total: float, b_plasma_toroidal_on_axis: float
) -> float:
    """Multiply total beta by the squared total-to-on-axis toroidal field ratio."""
    return beta_total_vol_avg * b_plasma_total**2 / b_plasma_toroidal_on_axis**2


def _inverse_aspect_scaled_beta(beta_poloidal_vol_avg: float, eps: float) -> float:
    """Scale poloidal beta by inverse aspect ratio."""
    return beta_poloidal_vol_avg * eps


def _mirror_profile(profile: np.ndarray) -> np.ndarray:
    """Reflect the radial profile, retaining both samples at the axis."""
    return np.concatenate([profile[::-1], profile])


def _toroidal_beta_profile(
    pres_profile_total: np.ndarray, b_plasma_toroidal_profile: np.ndarray
) -> np.ndarray:
    """Calculate radial beta from local total pressure and toroidal field."""
    return np.array([
        _calculate_plasma_beta(
            pres_plasma=pres_profile_total[i], b_field=b_plasma_toroidal_profile[i]
        )
        for i in range(len(b_plasma_toroidal_profile))
    ])


def _fast_particle_beta_fraction(
    beta_fast_alpha: float, beta_beam: float, beta_thermal_vol_avg: float
) -> float:
    """Return the ratio of fast-particle beta to thermal beta."""
    return (beta_fast_alpha + beta_beam) / beta_thermal_vol_avg


class PlasmaBeta(Model):
    """Class to hold plasma beta calculations for plasma processing."""

    def __init__(self):
        self.outfile = constants.NOUT
        self.mfile = constants.MFILE

    def output(self):
        """PlasmaBeta model doesn't have any output"""

    @staticmethod
    def get_beta_norm_max_value(
        model: BetaNormMaxModel, physics_data: PhysicsData
    ) -> float:
        """Get the beta norm max value (β_N_max) for the specified model.

        Parameters
        ----------
        model : BetaNormMaxModel

        physics_data : PhysicsData
            Data structure object containing physics data.
        """
        model_map = {
            BetaNormMaxModel.USER_INPUT: physics_data.beta_norm_max,
            BetaNormMaxModel.WESSON: physics_data.beta_norm_max_wesson,
            BetaNormMaxModel.ORIGINAL_SCALING: physics_data.beta_norm_max_original_scaling,  # noqa: E501
            BetaNormMaxModel.MENARD: physics_data.beta_norm_max_menard,
            BetaNormMaxModel.THOLERUS: physics_data.beta_norm_max_tholerus,
            BetaNormMaxModel.STAMBAUGH: physics_data.beta_norm_max_stambaugh,
        }
        return model_map[model]

    def run(self):
        """Calculate plasma beta values.

        Raises
        ------
        ProcessValueError
             If an illegal value of i_beta_norm_max is provided.

        """
        # Thermal beta is derived directly from the current plasma state.
        self.data.physics.beta_thermal_vol_avg = self.calculate_plasma_beta(
            pres_plasma=(
                _density_weighted_thermal_pressure(
                    self.data.physics.nd_plasma_electrons_vol_avg,
                    self.data.physics.temp_plasma_electron_density_weighted_kev,
                    self.data.physics.nd_plasma_ions_total_vol_avg,
                    self.data.physics.temp_plasma_ion_density_weighted_kev,
                )
            ),
            b_field=self.data.physics.b_plasma_total,
        )

        # Fast-alpha beta is calculated here so all tokamak beta calculations are
        # owned by PlasmaBeta.run(). The stellarator also calls the compatibility
        # adapter directly with its own numerical operands and model selection.
        self.data.physics.beta_fast_alpha = self.fast_alpha_beta(
            b_plasma_poloidal_average=self.data.physics.b_plasma_surface_poloidal_average,
            b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
            nd_plasma_electrons_vol_avg=self.data.physics.nd_plasma_electrons_vol_avg,
            nd_plasma_fuel_ions_vol_avg=self.data.physics.nd_plasma_fuel_ions_vol_avg,
            nd_plasma_ions_total_vol_avg=self.data.physics.nd_plasma_ions_total_vol_avg,
            temp_plasma_electron_density_weighted_kev=self.data.physics.temp_plasma_electron_density_weighted_kev,
            temp_plasma_ion_density_weighted_kev=self.data.physics.temp_plasma_ion_density_weighted_kev,
            pden_alpha_total_vol_avg_mw=self.data.physics.pden_alpha_total_vol_avg_mw,
            pden_plasma_alpha_vol_avg_mw=self.data.physics.pden_plasma_alpha_vol_avg_mw,
            i_beta_fast_alpha=self.data.physics.i_beta_fast_alpha,
            f_plasma_fuel_deuterium=self.data.physics.f_plasma_fuel_deuterium,
        )

        # Total beta is derived from the thermal and fast-particle components.
        self.data.physics.beta_total_vol_avg = _total_beta(
            self.data.physics.beta_thermal_vol_avg,
            self.data.physics.beta_fast_alpha,
            self.data.physics.beta_beam,
        )

        # -----------------------------------------------------
        # Normalised Beta Limit
        # -----------------------------------------------------

        # Normalised beta from Troyon beta limit
        self.data.physics.beta_norm_total = self.calculate_normalised_beta(
            beta=self.data.physics.beta_total_vol_avg,
            rminor=self.data.physics.rminor,
            c_plasma=self.data.physics.plasma_current,
            b_field=self.data.physics.b_plasma_toroidal_on_axis,
        )

        # Define beta_norm_max calculations

        self.data.physics.beta_norm_max_wesson = self.calculate_beta_norm_max_wesson(
            ind_plasma_internal_norm=self.data.physics.ind_plasma_internal_norm
        )

        # Original scaling law
        self.data.physics.beta_norm_max_original_scaling = (
            self.calculate_beta_norm_max_original(eps=self.data.physics.eps)
        )

        # J. Menard scaling law
        self.data.physics.beta_norm_max_menard = self.calculate_beta_norm_max_menard(
            eps=self.data.physics.eps
        )

        # E. Tholerus scaling law
        self.data.physics.beta_norm_max_tholerus = self.calculate_beta_norm_max_tholerus(
            c_beta=self.data.physics.c_beta,
            pres_plasma_on_axis=self.data.physics.pres_plasma_thermal_on_axis,
            pres_plasma_vol_avg=self.data.physics.pres_plasma_thermal_vol_avg,
        )

        # R. D. Stambaugh scaling law
        self.data.physics.beta_norm_max_stambaugh = (
            self.calculate_beta_norm_max_stambaugh(
                f_c_plasma_bootstrap=self.data.current_drive.f_c_plasma_bootstrap,
                kappa=self.data.physics.kappa,
                aspect=self.data.physics.aspect,
            )
        )

        # Calculate beta_norm_max based on i_beta_norm_max
        try:
            model = BetaNormMaxModel(int(self.data.physics.i_beta_norm_max))
            self.data.physics.beta_norm_max = self.get_beta_norm_max_value(
                model, self.data.physics
            )
        except ValueError:
            raise ProcessValueError(
                "Illegal value of i_beta_norm_max",
                i_beta_norm_max=self.data.physics.i_beta_norm_max,
            ) from None

        # calculate_beta_limit() returns the beta_vol_avg_max for beta
        self.data.physics.beta_vol_avg_max = self.calculate_beta_limit_from_norm(
            b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
            beta_norm_max=self.data.physics.beta_norm_max,
            plasma_current=self.data.physics.plasma_current,
            rminor=self.data.physics.rminor,
        )

        # -----------------------------------------------------
        # Derived beta components
        # -----------------------------------------------------

        self.data.physics.beta_toroidal_vol_avg = _toroidal_beta(
            self.data.physics.beta_total_vol_avg,
            self.data.physics.b_plasma_total,
            self.data.physics.b_plasma_toroidal_on_axis,
        )

        # Calculate self.data.physics.beta poloidal [-]
        self.data.physics.beta_poloidal_vol_avg = self.calculate_poloidal_beta(
            b_plasma_total=self.data.physics.b_plasma_total,
            b_plasma_poloidal_average=self.data.physics.b_plasma_surface_poloidal_average,
            beta=self.data.physics.beta_total_vol_avg,
        )

        self.data.physics.beta_poloidal_eps = _inverse_aspect_scaled_beta(
            self.data.physics.beta_poloidal_vol_avg, self.data.physics.eps
        )

        self.data.physics.beta_thermal_poloidal_vol_avg = _refer_beta_to_field(
            self.data.physics.beta_thermal_vol_avg,
            self.data.physics.b_plasma_total,
            self.data.physics.b_plasma_surface_poloidal_average,
        )

        self.data.physics.beta_thermal_toroidal_vol_avg = _refer_beta_to_field(
            self.data.physics.beta_thermal_vol_avg,
            self.data.physics.b_plasma_total,
            self.data.physics.b_plasma_toroidal_on_axis,
        )

        # =======================================================

        # Mirror the pressure profiles to match the doubled toroidal field profile
        self.data.physics.beta_thermal_toroidal_profile = _toroidal_beta_profile(
            _mirror_profile(self.data.physics.pres_plasma_thermal_total_profile),
            self.data.physics.b_plasma_toroidal_profile,
        )

        # =======================================================

        self.data.physics.beta_norm_thermal = self.calculate_normalised_beta(
            beta=self.data.physics.beta_thermal_vol_avg,
            rminor=self.data.physics.rminor,
            c_plasma=self.data.physics.plasma_current,
            b_field=self.data.physics.b_plasma_toroidal_on_axis,
        )

        self.data.physics.beta_norm_toroidal = _refer_beta_to_field(
            self.data.physics.beta_norm_total,
            self.data.physics.b_plasma_total,
            self.data.physics.b_plasma_toroidal_on_axis,
        )

        self.data.physics.beta_norm_poloidal = _refer_beta_to_field(
            self.data.physics.beta_norm_total,
            self.data.physics.b_plasma_total,
            self.data.physics.b_plasma_surface_poloidal_average,
        )

        self.data.physics.f_beta_alpha_beam_thermal = _fast_particle_beta_fraction(
            self.data.physics.beta_fast_alpha,
            self.data.physics.beta_beam,
            self.data.physics.beta_thermal_vol_avg,
        )

        # Plasma thermal energy derived from the thermal beta
        self.data.physics.e_plasma_beta_thermal = self.calculate_plasma_energy_from_beta(
            beta=self.data.physics.beta_thermal_vol_avg,
            b_field=self.data.physics.b_plasma_total,
            vol_plasma=self.data.physics.vol_plasma,
        )

        # Plasma thermal energy derived from the total beta
        self.data.physics.e_plasma_beta = self.calculate_plasma_energy_from_beta(
            beta=self.data.physics.beta_total_vol_avg,
            b_field=self.data.physics.b_plasma_total,
            vol_plasma=self.data.physics.vol_plasma,
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_plasma_beta(
        pres_plasma: float | np.ndarray, b_field: float | np.ndarray
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_plasma_beta`."""
        return _calculate_plasma_beta(pres_plasma, b_field)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_beta_norm_max_wesson(ind_plasma_internal_norm: float) -> float:
        """Forward to :func:`_calculate_beta_norm_max_wesson`."""
        return _calculate_beta_norm_max_wesson(ind_plasma_internal_norm)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_beta_norm_max_original(eps: float) -> float:
        """Forward to :func:`_calculate_beta_norm_max_original`."""
        return _calculate_beta_norm_max_original(eps)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_beta_norm_max_menard(eps: float) -> float:
        """Forward to :func:`_calculate_beta_norm_max_menard`."""
        return _calculate_beta_norm_max_menard(eps)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_beta_norm_max_tholerus(
        c_beta: float, pres_plasma_on_axis: float, pres_plasma_vol_avg: float
    ) -> float:
        """Forward to :func:`_calculate_beta_norm_max_tholerus`."""
        return _calculate_beta_norm_max_tholerus(
            c_beta, pres_plasma_on_axis, pres_plasma_vol_avg
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_beta_norm_max_stambaugh(
        f_c_plasma_bootstrap: float, kappa: float, aspect: float
    ) -> float:
        """Forward to :func:`_calculate_beta_norm_max_stambaugh`."""
        return _calculate_beta_norm_max_stambaugh(f_c_plasma_bootstrap, kappa, aspect)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_normalised_beta(
        beta: float, rminor: float, c_plasma: float, b_field: float
    ) -> float:
        """Forward to :func:`_calculate_normalised_beta`."""
        return _calculate_normalised_beta(beta, rminor, c_plasma, b_field)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_plasma_energy_from_beta(
        beta: float, b_field: float, vol_plasma: float
    ) -> float:
        """Forward to :func:`_calculate_plasma_energy_from_beta`."""
        return _calculate_plasma_energy_from_beta(beta, b_field, vol_plasma)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_beta_limit_from_norm(
        b_plasma_toroidal_on_axis: float,
        beta_norm_max: float,
        plasma_current: float,
        rminor: float,
    ) -> float:
        """Forward to :func:`_calculate_beta_limit_from_norm`."""
        return _calculate_beta_limit_from_norm(
            b_plasma_toroidal_on_axis, beta_norm_max, plasma_current, rminor
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_poloidal_beta(
        b_plasma_total: float, b_plasma_poloidal_average: float, beta: float
    ) -> float:
        """Forward to :func:`_calculate_poloidal_beta`."""
        return _calculate_poloidal_beta(b_plasma_total, b_plasma_poloidal_average, beta)

    @staticmethod
    @nb.njit(cache=True)
    def fast_alpha_beta(
        b_plasma_poloidal_average: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electrons_vol_avg: float,
        nd_plasma_fuel_ions_vol_avg: float,
        nd_plasma_ions_total_vol_avg: float,
        temp_plasma_electron_density_weighted_kev: float,
        temp_plasma_ion_density_weighted_kev: float,
        pden_alpha_total_vol_avg_mw: float,
        pden_plasma_alpha_vol_avg_mw: float,
        i_beta_fast_alpha: int,
        f_plasma_fuel_deuterium: float,
    ) -> float:
        """Calculate the fast alpha beta (β_fast_alpha) component.

        This function computes the fast alpha beta contribution based on the provided
        plasma parameters.

        Parameters
        ----------
        b_plasma_poloidal_average : float
            Poloidal field [T].
        b_plasma_toroidal_on_axis : float
            Toroidal field on axis [T].
        nd_plasma_electrons_vol_avg : float
            Electron density [m⁻³].
        nd_plasma_fuel_ions_vol_avg : float
            Fuel ion density [m⁻³].
        nd_plasma_ions_total_vol_avg : float
            Total ion density [m⁻³].
        temp_plasma_electron_density_weighted_kev : float
            Density-weighted electron temperature [keV].
        temp_plasma_ion_density_weighted_kev : float
            Density-weighted ion temperature [keV].
        pden_alpha_total_vol_avg_mw : float
            Alpha power per unit volume, from beams and plasma [MW/m³].
        pden_plasma_alpha_vol_avg_mw : float
            Alpha power per unit volume just from plasma [MW/m³].
        i_beta_fast_alpha : int
            Switch for fast alpha pressure method.
        f_plasma_fuel_deuterium : float
            Plasma deuterium fuel fraction.

        Returns
        -------
        float
            Fast alpha beta component.

        Notes
        -----
            - For IPDG89 scaling applicability is Z_eff = 1.5, T_i/T_e = 1,
            〈T〉 = 5-20 keV


        References
        ----------
        - N.A. Uckan and ITER Physics Group, 'ITER Physics Design Guidelines: 1989',
        https://inis.iaea.org/collection/NCLCollectionStore/_Public/21/068/21068960.pdf

        - Uckan, N. A., Tolliver, J. S., Houlberg, W. A., and Attenberger, S. E.
        Influence of fast alpha diffusion and thermal alpha buildup on tokamak
        reactor performance. United States: N. p., 1987.
        Web.https://www.osti.gov/servlets/purl/5611706

        """
        # Determine average fast alpha density
        if f_plasma_fuel_deuterium < 1.0:
            beta_thermal = _fast_alpha_thermal_beta(
                b_plasma_poloidal_average,
                b_plasma_toroidal_on_axis,
                nd_plasma_electrons_vol_avg,
                nd_plasma_ions_total_vol_avg,
                temp_plasma_electron_density_weighted_kev,
                temp_plasma_ion_density_weighted_kev,
            )

            # jlion: This "fact" model is heavily flawed for smaller temperatures!
            # It is unphysical for a stellarator (high n low T)
            # IPDG89 fast alpha scaling
            if i_beta_fast_alpha == 0:
                fact = _fast_alpha_ipdg89(
                    nd_plasma_fuel_ions_vol_avg,
                    nd_plasma_electrons_vol_avg,
                    temp_plasma_electron_density_weighted_kev,
                    temp_plasma_ion_density_weighted_kev,
                )

            # Modified scaling, D J Ward
            else:
                fact = _fast_alpha_ward(
                    nd_plasma_fuel_ions_vol_avg,
                    nd_plasma_electrons_vol_avg,
                    temp_plasma_electron_density_weighted_kev,
                    temp_plasma_ion_density_weighted_kev,
                )

            beta_fast_alpha = _scale_fast_alpha_beta(
                beta_thermal,
                fact,
                pden_alpha_total_vol_avg_mw,
                pden_plasma_alpha_vol_avg_mw,
            )

        else:  # negligible alpha production, alpha_power_density = p_beam_alpha_mw = 0
            beta_fast_alpha = 0.0

        return beta_fast_alpha

    def output_beta_information(self):
        """Output beta information to file."""
        po.oheadr(self.outfile, "Plasma Beta:")

        po.ovarre(
            self.outfile,
            "Beta component for limits",
            "(i_beta_component)",
            self.data.physics.i_beta_component,
        )
        po.ocmmnt(
            self.outfile,
            f"Beta component model selected for limit: "
            f"{BetaComponentLimits(self.data.physics.i_beta_component).full_name} ",
        )
        po.oblnkl(self.outfile)
        match BetaComponentLimits(self.data.physics.i_beta_component):
            case BetaComponentLimits.TOTAL:
                po.ovarre(
                    self.outfile,
                    "Upper limit on volume averaged total beta (⟨β⟩<)",
                    "(beta_vol_avg_max)",
                    self.data.physics.beta_vol_avg_max,
                    "OP ",
                )
            case BetaComponentLimits.THERMAL:
                po.ovarre(
                    self.outfile,
                    "Upper limit on volume averaged thermal beta (⟨βₜₕ⟩<)",
                    "(beta_vol_avg_max)",
                    self.data.physics.beta_vol_avg_max,
                    "OP ",
                )
            case BetaComponentLimits.THERMAL_AND_BEAM:
                po.ovarre(
                    self.outfile,
                    "Upper limit on volume averaged thermal + NB beta (⟨βₜₕ+βₙᵦ⟩<)",
                    "(beta_vol_avg_max)",
                    self.data.physics.beta_vol_avg_max,
                    "OP ",
                )
            case BetaComponentLimits.TOROIDAL:
                po.ovarre(
                    self.outfile,
                    "Upper limit on volume averaged toroidal beta (⟨βₜ⟩<)",
                    "(beta_vol_avg_max)",
                    self.data.physics.beta_vol_avg_max,
                    "OP ",
                )

        po.ovarre(
            self.outfile,
            "Volume averaged total plasma beta (⟨β⟩)",
            "(beta_total_vol_avg)",
            self.data.physics.beta_total_vol_avg,
        )
        if self.data.physics.i_beta_component == BetaComponentLimits.TOTAL:
            po.ovarre(
                self.outfile,
                "Lower limit on volume averaged total beta (⟨β⟩>)",
                "(beta_vol_avg_min)",
                self.data.physics.beta_vol_avg_min,
                "IP",
            )
        elif self.data.physics.i_beta_component == BetaComponentLimits.THERMAL:
            po.ovarre(
                self.outfile,
                "Lower limit on volume averaged thermal beta (⟨βₜₕ⟩>)",
                "(beta_vol_avg_min)",
                self.data.physics.beta_vol_avg_min,
                "IP",
            )
        else:
            po.ovarre(
                self.outfile,
                "Lower limit on volume averaged thermal + NB beta (⟨βₜₕ+βₙᵦ⟩>)",
                "(beta_vol_avg_min)",
                self.data.physics.beta_vol_avg_min,
                "IP",
            )
        po.ovarre(
            self.outfile,
            "Upper limit on volume averaged poloidal beta (⟨βₚ⟩<)",
            "(beta_poloidal_max)",
            self.data.constraints.beta_poloidal_max,
            "IP",
        )
        po.ovarre(
            self.outfile,
            "Volume averaged poloidal beta (⟨βₚ⟩)",
            "(beta_poloidal_vol_avg)",
            self.data.physics.beta_poloidal_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Volume averaged toroidal beta (⟨βₜ⟩)",
            "(beta_toroidal_vol_avg)",
            self.data.physics.beta_toroidal_vol_avg,
            "OP ",
        )
        for i in range(len(self.data.physics.beta_thermal_toroidal_profile)):
            po.ovarre(
                self.mfile,
                f"Beta toroidal profile at point {i}",
                f"beta_thermal_toroidal_profile{i}",
                self.data.physics.beta_thermal_toroidal_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Fast alpha beta (β_alpha)",
            "(beta_fast_alpha)",
            self.data.physics.beta_fast_alpha,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Neutral Beam ion beta (β_beam)",
            "(beta_beam)",
            self.data.physics.beta_beam,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Ratio of fast alpha and beam beta to thermal beta",
            "(f_beta_alpha_beam_thermal)",
            self.data.physics.f_beta_alpha_beam_thermal,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Volume averaged thermal beta (⟨βₜₕ⟩)",
            "(beta_thermal_vol_avg)",
            self.data.physics.beta_thermal_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Thermal poloidal beta (⟨βₚₜₕ⟩)",
            "(beta_thermal_poloidal_vol_avg)",
            self.data.physics.beta_thermal_poloidal_vol_avg,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Thermal toroidal beta (⟨βₜₕ⟩)",
            "(beta_thermal_toroidal_vol_avg)",
            self.data.physics.beta_thermal_toroidal_vol_avg,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Poloidal beta and inverse aspect ratio (βₚε)",
            "(beta_poloidal_eps)",
            self.data.physics.beta_poloidal_eps,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Poloidal beta and inverse aspect ratio upper limit (βₚε_max)",
            "(beta_poloidal_eps_max)",
            self.data.physics.beta_poloidal_eps_max,
        )
        po.osubhd(self.outfile, "Normalised Beta (βₙ) Information :")

        po.ovarre(
            self.outfile,
            "Maximum normalised beta model",
            "(i_beta_norm_max)",
            self.data.physics.i_beta_norm_max,
        )
        po.ocmmnt(
            self.outfile,
            f"Maximum normalised beta model selected: "
            f"{BetaNormMaxModel(self.data.physics.i_beta_norm_max).full_name} ",
        )
        po.oblnkl(self.outfile)

        if self.data.stellarator.istell == StellaratorModel.DISABLED:
            if (
                BetaNormMaxModel(self.data.physics.i_beta_norm_max)
                != BetaNormMaxModel.USER_INPUT
            ):
                po.ovarre(
                    self.outfile,
                    "Beta g coefficient (βₙ<)",
                    "(beta_norm_max)",
                    self.data.physics.beta_norm_max,
                    "OP ",
                )
            else:
                po.ovarre(
                    self.outfile,
                    "Beta g coefficient (βₙ<)",
                    "(beta_norm_max)",
                    self.data.physics.beta_norm_max,
                )
            po.ovarre(
                self.outfile,
                "Normalised total beta (βₙ)",
                "(beta_norm_total)",
                self.data.physics.beta_norm_total,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Normalised thermal beta (βₙₜₕ)",
                "(beta_norm_thermal) ",
                self.data.physics.beta_norm_thermal,
                "OP ",
            )

            po.ovarre(
                self.outfile,
                "Normalised toroidal beta (βₙₜ)",
                "(beta_norm_toroidal) ",
                self.data.physics.beta_norm_toroidal,
                "OP ",
            )

            po.ovarre(
                self.outfile,
                "Normalised poloidal beta (βₙₚ)",
                "(beta_norm_poloidal) ",
                self.data.physics.beta_norm_poloidal,
                "OP ",
            )

            po.osubhd(self.outfile, "Maximum normalised beta scalings :")
            po.ovarre(
                self.outfile,
                "J. Wesson normalised beta upper limit (βₙ<)",
                "(beta_norm_max_wesson) ",
                self.data.physics.beta_norm_max_wesson,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Original normalised beta upper limit (βₙ<)",
                "(beta_norm_max_original_scaling) ",
                self.data.physics.beta_norm_max_original_scaling,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "J. Menard normalised beta upper limit (βₙ<)",
                "(beta_norm_max_menard) ",
                self.data.physics.beta_norm_max_menard,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "E. tholerus normalised beta upper limit (βₙ<)",
                "(beta_norm_max_tholerus) ",
                self.data.physics.beta_norm_max_tholerus,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "R. Stambaugh normalised beta upper limit (βₙ<)",
                "(beta_norm_max_stambaugh) ",
                self.data.physics.beta_norm_max_stambaugh,
                "OP ",
            )

        po.osubhd(self.outfile, "Plasma energies derived from beta :")
        po.ovarre(
            self.outfile,
            "Plasma thermal energy derived from thermal beta (J)",
            "(e_plasma_beta_thermal) ",
            self.data.physics.e_plasma_beta_thermal,
            "OP",
        )

        po.ovarre(
            self.outfile,
            "Plasma thermal energy derived from the total beta (J)",
            "(e_plasma_beta)",
            self.data.physics.e_plasma_beta,
            "OP",
        )

        po.oblnkl(self.outfile)


@unique
class IndInternalNormModel(IntEnum):
    """Normalised internal inductance (lᵢ) model types"""

    USER_INPUT = (0, "User Input")
    WESSON = (1, "Wesson scaling")
    MENARD = (2, "Menard scaling")

    def __new__(cls, value: int, full_name: str):
        """Create a new instance of the IndInternalNormModel enum."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._full_name_ = full_name
        return obj

    @DynamicClassAttribute
    def full_name(self):
        """The full name of the normalised internal inductance model."""
        return self._full_name_


class PlasmaInductance(Model):
    """Class to hold plasma inductance calculations for plasma processing."""

    def __init__(self):
        self.outfile = constants.NOUT
        self.mfile = constants.MFILE

    def output(self):
        """PlasmaInductance model has no output"""

    def run(self):
        """Calculate plasma inductance parameters.

        Raises
        ------
        ProcessValueError
            If an illegal value of i_ind_plasma_internal_norm is provided.

        """
        self.data.physics.ind_plasma_internal_norm_wesson = (
            self.calculate_internal_inductance_wesson(alphaj=self.data.physics.alphaj)
        )

        # Spherical Tokamak relation for internal inductance
        # Menard et al. (2016), Nuclear Fusion, 56, 106023
        self.data.physics.ind_plasma_internal_norm_menard = (
            self.calculate_internal_inductance_menard(kappa=self.data.physics.kappa)
        )

        self.data.physics.ind_plasma_internal_norm_iter_3 = self.calculate_normalised_internal_inductance_iter_3(  # noqa: E501
            b_plasma_poloidal_vol_avg=self.data.physics.b_plasma_surface_poloidal_average,
            c_plasma=self.data.physics.plasma_current,
            vol_plasma=self.data.physics.vol_plasma,
            rmajor=self.data.physics.rmajor,
        )

        # Calculate ind_plasma_internal_norm based on i_ind_plasma_internal_norm
        try:
            model = IndInternalNormModel(
                int(self.data.physics.i_ind_plasma_internal_norm)
            )
            self.data.physics.ind_plasma_internal_norm = (
                self.get_ind_internal_norm_value(model)
            )
        except ValueError:
            raise ProcessValueError(
                "Illegal value of i_ind_plasma_internal_norm",
                i_ind_plasma_internal_norm=self.data.physics.i_ind_plasma_internal_norm,
            ) from None

    def get_ind_internal_norm_value(self, model: IndInternalNormModel) -> float:
        """Get the normalised internal inductance (l_i) for the specified model.

        Parameters
        ----------
        model : IndInternalNormModel
        """
        model_map = {
            IndInternalNormModel.USER_INPUT: self.data.physics.ind_plasma_internal_norm,
            IndInternalNormModel.WESSON: self.data.physics.ind_plasma_internal_norm_wesson,  # noqa: E501
            IndInternalNormModel.MENARD: self.data.physics.ind_plasma_internal_norm_menard,  # noqa: E501
        }
        return model_map[model]

    @staticmethod
    @nb.njit(cache=True)
    def calculate_volt_second_requirements(
        csawth: float,
        eps: float,
        f_c_plasma_inductive: float,
        ejima_coeff: float,
        kappa: float,
        rmajor: float,
        res_plasma: float,
        plasma_current: float,
        t_plant_pulse_fusion_ramp: float,
        t_plant_pulse_burn: float,
        ind_plasma_internal_norm: float,
    ) -> tuple[float, float, float, float, float, float]:
        """Forward to :func:`_calculate_volt_second_requirements`."""
        return _calculate_volt_second_requirements(
            csawth,
            (eps, kappa, rmajor),
            (f_c_plasma_inductive, ejima_coeff),
            res_plasma,
            plasma_current,
            (t_plant_pulse_fusion_ramp, t_plant_pulse_burn),
            ind_plasma_internal_norm,
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_normalised_internal_inductance_iter_3(
        b_plasma_poloidal_vol_avg: float,
        c_plasma: float,
        vol_plasma: float,
        rmajor: float,
    ) -> float:
        """Forward to :func:`_calculate_normalised_internal_inductance_iter_3`."""
        return _calculate_normalised_internal_inductance_iter_3(
            b_plasma_poloidal_vol_avg, c_plasma, vol_plasma, rmajor
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_internal_inductance_menard(kappa: float) -> float:
        """Forward to :func:`_calculate_internal_inductance_menard`."""
        return _calculate_internal_inductance_menard(kappa)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_internal_inductance_wesson(alphaj: float) -> float:
        """Forward to :func:`_calculate_internal_inductance_wesson`."""
        return _calculate_internal_inductance_wesson(alphaj)

    def output_volt_second_information(self):
        """Output volt-second information to file."""
        po.oheadr(self.outfile, "Plasma Volt-Second Requirements:")
        po.ovarre(
            self.outfile,
            "Total plasma volt-seconds required for pulse (Wb)",
            "(vs_plasma_total_required)",
            self.data.physics.vs_plasma_total_required,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total plasma inductive flux consumption for plasma current ramp-up (Wb)",
            "(vs_plasma_ind_ramp)",
            self.data.physics.vs_plasma_ind_ramp,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Plasma resistive flux consumption for plasma current ramp-up (Wb)",
            "(vs_plasma_res_ramp)",
            self.data.physics.vs_plasma_res_ramp,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total flux consumption for plasma current ramp-up (Wb)",
            "(vs_plasma_ramp_required)",
            self.data.physics.vs_plasma_ramp_required,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Ejima coefficient (Cₑⱼᵢₘₐ)",
            "(ejima_coeff)",
            self.data.physics.ejima_coeff,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Internal plasma V-s",
            "(vs_plasma_internal)",
            self.data.physics.vs_plasma_internal,
        )

        po.ovarre(
            self.outfile,
            "Plasma volt-seconds needed for flat-top (heat + burn times) (Wb)",
            "(vs_plasma_burn_required)",
            self.data.physics.vs_plasma_burn_required,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Plasma loop voltage during burn (Vₗₒₒₚ) (V)",
            "(v_plasma_loop_burn)",
            self.data.physics.v_plasma_loop_burn,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Coefficient for sawtooth effects on burn V-s requirement",
            "(csawth)",
            self.data.physics.csawth,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Plasma resistance (Ω) (ohm)",
            "(res_plasma)",
            self.data.physics.res_plasma,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Plasma resistive diffusion time (τᵣₑₛ) (s)",
            "(t_plasma_res_diffusion)",
            self.data.physics.t_plasma_res_diffusion,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Plasma inductance (H)",
            "(ind_plasma)",
            self.data.physics.ind_plasma,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Plasma magnetic energy stored (J)",
            "(e_plasma_magnetic_stored)",
            self.data.physics.e_plasma_magnetic_stored,
            "OP ",
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Normalised internal inductance model used",
            "(i_ind_plasma_internal_norm)",
            self.data.physics.i_ind_plasma_internal_norm,
        )
        po.ocmmnt(
            self.outfile,
            f"Normalised internal inductance model selected: "
            f"{IndInternalNormModel(self.data.physics.i_ind_plasma_internal_norm).full_name} ",  # noqa: E501
        )
        po.ovarre(
            self.outfile,
            "Plasma normalised internal inductance (lᵢ)",
            "(ind_plasma_internal_norm)",
            self.data.physics.ind_plasma_internal_norm,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "Plasma normalised internal inductance scalings:")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "J. Wesson plasma normalised internal inductance",
            "(ind_plasma_internal_norm_wesson)",
            self.data.physics.ind_plasma_internal_norm_wesson,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "J. Menard plasma normalised internal inductance",
            "(ind_plasma_internal_norm_menard)",
            self.data.physics.ind_plasma_internal_norm_menard,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "ITER lᵢ(3) plasma normalised internal inductance",
            "(ind_plasma_internal_norm_iter_3)",
            self.data.physics.ind_plasma_internal_norm_iter_3,
            "OP ",
        )

        po.oblnkl(self.outfile)


@nb.njit(cache=True)
def _calculate_debye_length(
    temp_plasma_species_kev: float | np.ndarray, nd_plasma_species: float | np.ndarray
) -> float | np.ndarray:
    """Calculate the Debye length for a plasma.

    Parameters
    ----------
    temp_plasma_species_kev : float | np.ndarray
        Species temperature in keV.
    nd_plasma_species : float | np.ndarray
        Species number density [/m^3].

    Returns
    -------
    float | np.ndarray
        Debye length in meters.

    """
    return (
        (constants.EPSILON0 * temp_plasma_species_kev * constants.KILOELECTRON_VOLT)
        / (nd_plasma_species * constants.ELECTRON_CHARGE**2)
    ) ** 0.5


@nb.njit(cache=True)
def _calculate_lorentz_factor(velocity: float | np.ndarray) -> float | np.ndarray:
    """Calculate the Lorentz factor for a given velocity.

    Parameters
    ----------
    velocity : float | np.ndarray
        Velocity in m/s.

    Returns
    -------
    float | np.ndarray
        Lorentz factor [dimensionless].

    """
    return 1 / (1 - (velocity / constants.SPEED_LIGHT) ** 2) ** 0.5


@nb.njit(cache=True)
def _calculate_relativistic_particle_speed(
    e_kinetic: float | np.ndarray, mass: float
) -> float | np.ndarray:
    """Calculate the speed of a particle given its kinetic energy and mass using
    relativistic mechanics.

    Parameters
    ----------
    e_kinetic : float | np.ndarray
        Kinetic energy in Joules.
    mass : float
        Mass of the particle in kg.

    Returns
    -------
    float | np.ndarray
        Speed of the particle in m/s.

    """
    return (
        constants.SPEED_LIGHT
        * (1 - (1 / ((e_kinetic / (mass * constants.SPEED_LIGHT**2)) + 1) ** 2)) ** 0.5
    )


@nb.njit(cache=True)
def _calculate_coulomb_log_from_impact(
    impact_param_max: float, impact_param_min: float
) -> float:
    """Calculate the Coulomb logarithm from maximum and minimum impact parameters.

    Parameters
    ----------
    impact_param_max : float
        Maximum impact parameter in meters.
    impact_param_min : float
        Minimum impact parameter in meters.

    Returns
    -------
    float
        Coulomb logarithm [dimensionless].

    """
    return np.log(impact_param_max / impact_param_min)


@nb.njit(cache=True)
def _calculate_classical_distance_of_closest_approach(
    charge1: float, charge2: float, m_reduced: float, vel_relative: float | np.ndarray
) -> float | np.ndarray:
    """Calculate the classical distance of closest approach for two charged
    particles.

    Parameters
    ----------
    charge1 :
        Charge of particle 1 in units of elementary charge.
    charge2 :
        Charge of particle 2 in units of elementary charge.
    m_reduced :
        Reduced mass of the two-particle system in kg.
    vel_relative :
        Relative velocity of the two particles in m/s.

    Returns
    -------
    float | np.ndarray
        Distance of closest approach in meters.
    """
    return (charge1 * charge2 * constants.ELECTRON_CHARGE**2) / (
        2 * np.pi * constants.EPSILON0 * m_reduced * vel_relative**2
    )


@nb.njit(cache=True)
def _calculate_debroglie_wavelength(
    mass: float, velocity: float | np.ndarray
) -> float | np.ndarray:
    """Calculate the de Broglie wavelength of a particle.

    Parameters
    ----------
    mass : float
        Mass of the particle in kg.
    velocity : float | np.ndarray
        Velocity of the particle in m/s.

    Returns
    -------
    float | np.ndarray
        De Broglie wavelength in meters.


    Note
    ----
    - Reduced Planck constant (h-bar) is used in the calculation as this is for
      scattering.

    """
    return (constants.PLANCK_CONSTANT / (2 * np.pi)) / (mass * velocity)


@nb.njit(cache=True)
def _calculate_plasma_frequency(
    nd_particle: float | np.ndarray, m_particle: float, z_particle: float
) -> float | np.ndarray:
    """Calculate the plasma frequency for a particle species.

    Parameters
    ----------
    nd_particle : float | np.ndarray
        Number density of the particle species [/m^3].
    m_particle : float
        Mass of the particle species [kg].
    z_particle : float
        Charge state of the particle species [dimensionless].

    Returns
    -------
    float | np.ndarray
        Plasma frequency in Hz.

    """
    return np.sqrt(
        (nd_particle * z_particle**2 * constants.ELECTRON_CHARGE**2)
        / (m_particle * constants.EPSILON0)
    ) / (2 * np.pi)


@nb.njit(cache=True)
def _calculate_larmor_frequency(
    b_field: float | np.ndarray, m_particle: float, z_particle: float
) -> float | np.ndarray:
    """Calculate the Larmor frequency for a particle species.

    Parameters
    ----------
    b_field : float | np.ndarray
        Magnetic field strength [T].
    m_particle : float
        Mass of the particle species [kg].
    z_particle : float
        Charge state of the particle species [dimensionless].

    Returns
    -------
    float | np.ndarray
        Larmor frequency in Hz.

    """
    return (z_particle * constants.ELECTRON_CHARGE * b_field) / (2 * np.pi * m_particle)


@nb.njit(cache=True)
def _calculate_upper_hybrid_frequency(
    freq_plasma: float | np.ndarray, freq_larmor: float | np.ndarray
) -> float | np.ndarray:
    """Calculate the upper hybrid frequency for a particle species.

    Parameters
    ----------
    freq_plasma : float | np.ndarray
        Plasma frequency of the particle species [Hz].
    freq_larmor : float | np.ndarray
        Larmor frequency of the particle species [Hz].

    Returns
    -------
    float | np.ndarray
        Upper hybrid frequency in Hz.
    """
    return np.sqrt(freq_plasma**2 + freq_larmor**2)


@nb.njit(cache=True)
def _calculate_larmor_radius(
    vel_perp: float | np.ndarray, freq_larmor: float
) -> float | np.ndarray:
    """Calculate the Larmor radius for a particle species.

    Parameters
    ----------
    vel_perp : float | np.ndarray
        Perpendicular velocity of the particle to the magnetic field [m/s].
    freq_larmor : float
        Larmor frequency of the particle [Hz].

    Returns
    -------
    float | np.ndarray
        Larmor radius in meters.
    """
    return vel_perp / (freq_larmor)


@nb.njit(cache=True)
def _calculate_reduced_mass(mass1: float, mass2: float) -> float:
    """
    Calculate the reduced mass of two particles.

    Parameters
    ----------
    mass1 :
        Mass of particle 1 [kg].
    mass2 :
        Mass of particle 2 [kg].

    Returns
    -------
        Reduced mass [kg].
    """
    return (mass1 * mass2) / (mass1 + mass2)


@nb.njit(cache=True)
def _calculate_average_relative_velocity(
    velocity_1: float | np.ndarray, velocity_2: float | np.ndarray
) -> float | np.ndarray:
    """
    Calculate the average relative velocity between two particles.

    Parameters
    ----------
    velocity_1 :
        Velocity of particle 1 [m/s].
    velocity_2 :
        Velocity of particle 2 [m/s].

    Returns
    -------
        Average relative velocity [m/s].
    """
    return np.sqrt(velocity_1**2 + velocity_2**2)


@nb.njit(cache=True)
def _calculate_electron_electron_collision_time(
    temp_plasma_electron_kev: float | np.ndarray,
    nd_plasma_electrons: float | np.ndarray,
    plasma_coulomb_log_electron_electron: float | np.ndarray,
) -> float | np.ndarray:
    """Calculate the electron-electron collision time for a plasma (τₑₑ).

    Parameters
    ----------
    temp_plasma_electron_kev : float | np.ndarray
        Electron temperature in keV.
    nd_plasma_electrons : float | np.ndarray
        Electron density [m^-3].
    plasma_coulomb_log_electron_electron : float | np.ndarray
        Coulomb logarithm for electron-electron collisions.

    Returns
    -------
    float | np.ndarray
        Electron-electron collision time [s].
    """
    return (
        12
        * np.sqrt(2)
        * np.pi**1.5
        * constants.EPSILON0**2
        * constants.ELECTRON_MASS**0.5
        * (temp_plasma_electron_kev * constants.KILOELECTRON_VOLT) ** 1.5
    ) / (
        plasma_coulomb_log_electron_electron
        * constants.ELECTRON_CHARGE**4
        * nd_plasma_electrons
    )


@nb.njit(cache=True)
def _calculate_electron_ion_equilibration_time(
    temp_plasma_electron_kev: float | np.ndarray,
    temp_plasma_ion_kev: float | np.ndarray,
    nd_plasma_ions: float | np.ndarray,
    plasma_coulomb_log_electron_ion: float | np.ndarray,
    m_ion: float,
    n_charge_ion: float = 1.0,
) -> float | np.ndarray:
    """
    Calculate the Landau-Spitzer electron-ion equilibration time (τ_eq).

    Parameters
    ----------
    temp_plasma_electron_kev :
        Electron temperature [keV].
    temp_plasma_ion_kev :
        Ion temperature [keV].
    nd_plasma_ions :
        Ion density [m⁻³].
    plasma_coulomb_log_electron_ion :
        Coulomb logarithm for electron-ion collisions (Λₑᵢ) [-].
    m_ion :
        Ion mass [kg].
    n_charge_ion :
        Charge number [Z] of the ion. Default is 1.0.

    Returns
    -------
    :
        Equilibration time (τ_eq) [s].

    Notes
    -----
    - Uses the classical, weakly coupled, Maxwellian expression for one ion species.
    - The equilibration time is the characteristic time for energy exchange between
    electrons and ions in a plasma, leading to thermal equilibrium.
    - It is the characteristic timescale required for two different particle species
    to share heat and reach thermal equilibrium.
    """
    return (
        3
        * (4 * np.pi * constants.EPSILON0) ** 2.0
        * m_ion
        * (constants.ELECTRON_MASS)
        * (
            (
                (temp_plasma_electron_kev * constants.KILOELECTRON_VOLT)
                / constants.ELECTRON_MASS
            )
            + ((temp_plasma_ion_kev * constants.KILOELECTRON_VOLT) / m_ion)
        )
        ** 1.5
    ) / (
        (8 * np.sqrt(2 * np.pi))
        * nd_plasma_ions
        * n_charge_ion**2
        * plasma_coulomb_log_electron_ion
        * constants.ELECTRON_CHARGE**4
    )


@nb.jit(nopython=True, cache=True)
def _calculate_ion_electron_equilibration_power_density(
    nd_electrons: float | np.ndarray,
    temp_plasma_electron_kev: float | np.ndarray,
    temp_plasma_ion_kev: float | np.ndarray,
    t_plasma_ion_electron_equilibration: float | np.ndarray,
) -> float | np.ndarray:
    """Routine to find the equilibration power density between the
    ions and electrons (Pₑᵢ) in the plasma.

    Parameters
    ----------
    nd_electrons :
        Electron density [m⁻³].
    temp_plasma_electron_kev :
        Electron temperature [keV].
    temp_plasma_ion_kev :
        Ion temperature [keV].
    t_plasma_ion_electron_equilibration :
        Ion-electron equilibration time [s].

    Returns
    -------
    :
        Electron-to-ion equilibration power density (Pₑᵢ) [W/m³]; positive when
        electrons heat ions.

    """
    return (
        (3 / 2)
        * nd_electrons
        * constants.KILOELECTRON_VOLT
        * (
            (temp_plasma_electron_kev - temp_plasma_ion_kev)
            / t_plasma_ion_electron_equilibration
        )
    )


def calculate_total_ion_electron_equilibration_power_density(
    nd_electrons: float,
    temp_plasma_electron_kev: float,
    temp_plasma_ion_kev: float,
    nd_deuterons: float,
    nd_tritons: float,
    nd_thermal_alphas: float,
    plasma_coulomb_log_electron_ion: float,
) -> float:
    """Calculate D, T and thermal-alpha equilibration power density.

    Densities are in m^-3, temperatures are in keV, and the Coulomb logarithm
    is dimensionless. All three species use the supplied Coulomb logarithm and
    ion temperature. A species with zero density contributes zero.

    Returns the power density in MW/m^3, positive for energy transfer from electrons
    to ions (opposite to the sign convention of :func:`rether`). Evaluating
    this function at volume-averaged inputs is not a volume average of the
    local power density. Impurities and other ion species are not included.

    Parameters
    ----------
    nd_electrons :
        Electron density [m⁻³].
    temp_plasma_electron_kev :
        Electron temperature [keV].
    temp_plasma_ion_kev :
        Ion temperature [keV].
    nd_deuterons :
        Deuteron density [m⁻³].
    nd_tritons :
        Triton density [m⁻³].
    nd_thermal_alphas :
        Thermal alpha density [m⁻³].
    plasma_coulomb_log_electron_ion :
        Coulomb logarithm for electron-ion interactions.

    Returns
    -------
    float
        Total ion-electron equilibration power density [MW/m³].

    Raises
    ------
    ProcessValueError
        If any of the input densities or temperatures are invalid.

    """
    if not math.isfinite(nd_electrons) or nd_electrons <= 0:
        raise ProcessValueError("Electron density must be finite and positive.")
    if (
        not math.isfinite(temp_plasma_electron_kev)
        or temp_plasma_electron_kev <= 0
        or not math.isfinite(temp_plasma_ion_kev)
        or temp_plasma_ion_kev < 0
    ):
        raise ProcessValueError(
            "Electron temperature must be positive and ion temperature non-negative."
        )
    if (
        not math.isfinite(plasma_coulomb_log_electron_ion)
        or plasma_coulomb_log_electron_ion <= 0
    ):
        raise ProcessValueError("Coulomb logarithm must be finite and positive.")

    species = (
        (nd_deuterons, constants.DEUTERON_MASS, 1.0),
        (nd_tritons, constants.TRITON_MASS, 1.0),
        (nd_thermal_alphas, constants.ALPHA_MASS, 2.0),
    )
    total_power_density = 0.0
    for density, mass, charge in species:
        if not math.isfinite(density) or density < 0:
            raise ProcessValueError("Ion densities must be finite and non-negative.")
        if density == 0:
            continue
        equilibration_time = _calculate_electron_ion_equilibration_time(
            temp_plasma_electron_kev,
            temp_plasma_ion_kev,
            density,
            plasma_coulomb_log_electron_ion,
            mass,
            charge,
        )
        total_power_density += _calculate_ion_electron_equilibration_power_density(
            nd_electrons,
            temp_plasma_electron_kev,
            temp_plasma_ion_kev,
            equilibration_time,
        )

    return total_power_density / 1e6


@nb.njit(cache=True)
def _calculate_electron_ion_collision_time(
    temp_plasma_electron_kev: float | np.ndarray,
    nd_plasma_ions: float | np.ndarray,
    plasma_coulomb_log_electron_ion: float | np.ndarray,
    n_charge_ion: float = 1.0,
) -> float | np.ndarray:
    """Calculate the electron-ion collision time for a plasma (τₑᵢ).

    Parameters
    ----------
    temp_plasma_electron_kev : float | np.ndarray
        Electron temperature in keV.
    nd_plasma_ions : float | np.ndarray
        Ion density [m^-3].
    plasma_coulomb_log_electron_ion : float | np.ndarray
        Coulomb logarithm for electron-ion collisions.
    n_charge_ion : float
        Charge number (Z) of the ion.

    Returns
    -------
    float | np.ndarray
        Electron-ion collision time [s].
    """
    return (
        12
        * np.pi**1.5
        * constants.EPSILON0**2
        * constants.ELECTRON_MASS**0.5
        * (temp_plasma_electron_kev * constants.KILOELECTRON_VOLT) ** 1.5
    ) / (
        np.sqrt(2)
        * nd_plasma_ions
        * n_charge_ion**2
        * plasma_coulomb_log_electron_ion
        * constants.ELECTRON_CHARGE**4
    )


@nb.njit(cache=True)
def _calculate_spitzer_ion_slowing_down_time(
    m_ion: float,
    plasma_coulomb_log_electron_ion: float | np.ndarray,
    temp_plasma_electrons_kev: float | np.ndarray,
    nd_plasma_electrons: float | np.ndarray,
    n_charge_ion: float = 1.0,
) -> float | np.ndarray:
    """
    Calculate the Spitzer slowing down time for ions in a plasma.

    Parameters
    ----------
    m_ion : float
        Mass of the ion [kg].
    plasma_coulomb_log_electron_ion : float | np.ndarray
        Coulomb logarithm for electron-ion collisions.
    temp_plasma_electrons_kev : float | np.ndarray
        Electron temperature in keV.
    nd_plasma_electrons : float | np.ndarray
        Electron density [m^-3].
    n_charge_ion : float
        Charge number (Z) of the ion.

    Returns
    -------
    float | np.ndarray
        Spitzer slowing down time [s].
    """
    return (
        (3 * (2 * np.pi) ** 1.5 * constants.EPSILON0**2)
        * (m_ion * (temp_plasma_electrons_kev * constants.KILOELECTRON_VOLT) ** 1.5)
        / (
            nd_plasma_electrons
            * constants.ELECTRON_CHARGE**4
            * plasma_coulomb_log_electron_ion
            * n_charge_ion**2
            * np.sqrt(constants.ELECTRON_MASS)
        )
    )


@nb.njit(cache=True)
def _calculate_spitzer_resistivity(
    n_charge: int,
    electron_ion_coulomb_log: float | np.ndarray,
    temp_plasma_electron_kev: float | np.ndarray,
) -> float | np.ndarray:
    """
    Calculate the classical Spitzer resistivity (η) for a plasma.

    Parameters
    ----------
    n_charge : int
        Charge number (Z) of the ion.
    electron_ion_coulomb_log : float | np.ndarray
        Coulomb logarithm for electron-ion collisions.
    temp_plasma_electron_kev : float | np.ndarray
        Electron temperature in keV.

    Returns
    -------
    float | np.ndarray
        Spitzer resistivity (Ohm m).
    """
    return (
        (4 * np.sqrt(2 * np.pi) / 3)
        * (1 / (4 * np.pi * constants.EPSILON0) ** 2)
        * (
            n_charge
            * constants.ELECTRON_CHARGE**2
            * constants.ELECTRON_MASS**0.5
            * electron_ion_coulomb_log
        )
        / (temp_plasma_electron_kev * constants.KILOELECTRON_VOLT) ** 1.5
    )


def _kev_to_joules(temperature: float | np.ndarray) -> float | np.ndarray:
    """Convert keV per particle to J."""
    return temperature * constants.KILOELECTRON_VOLT


def _collision_frequency(collision_time: float | np.ndarray) -> float | np.ndarray:
    """Convert collision time (s) to frequency (Hz)."""
    return 1 / collision_time


def _mean_free_path(
    collision_time: float | np.ndarray, speed: float | np.ndarray
) -> float | np.ndarray:
    """Return the particle mean free path (m)."""
    return collision_time * speed


def _angular_frequency(frequency: float | np.ndarray) -> float | np.ndarray:
    """Convert cyclic frequency (Hz) to angular frequency (rad/s)."""
    return frequency * (2 * np.pi)


def _species_density(
    electron_density: float | np.ndarray,
    fuel_fraction: float,
    fuel_density: float,
    mean_electron_density: float,
) -> float | np.ndarray:
    """Return the local fuel species density (m⁻³)."""
    return electron_density * fuel_fraction * (fuel_density / mean_electron_density)


def _thermal_alpha_density(
    electron_density: float | np.ndarray,
    alpha_density: float,
    mean_electron_density: float,
) -> float | np.ndarray:
    """Scale electron density by the mean thermal-alpha density fraction."""
    return electron_density * (alpha_density / mean_electron_density)


def _isotropic_perpendicular_speed(speed: float | np.ndarray) -> float | np.ndarray:
    """Return perpendicular speed (m/s) for isotropic motion."""
    return np.sqrt(2 * speed**2)


def _coulomb_log_for_pair(
    debye_length: float,
    velocity_1: float,
    velocity_2: float,
    mass_1: float,
    mass_2: float,
    charge_2: int,
) -> float:
    """Return the Coulomb logarithm for a singly charged first species."""
    return _calculate_coulomb_log_from_impact(
        impact_param_max=debye_length,
        impact_param_min=max(
            _calculate_classical_distance_of_closest_approach(
                charge1=1,
                charge2=charge_2,
                m_reduced=_calculate_reduced_mass(mass_1, mass_2),
                vel_relative=_calculate_average_relative_velocity(
                    velocity_1, velocity_2
                ),
            ),
            _calculate_debroglie_wavelength(
                mass=_calculate_reduced_mass(mass_1, mass_2),
                velocity=_calculate_average_relative_velocity(velocity_1, velocity_2),
            ),
        ),
    )


def _coulomb_log_profile(
    debye_length: np.ndarray,
    velocity_1: np.ndarray,
    velocity_2: np.ndarray,
    mass_1: float,
    mass_2: float,
    charge_2: int,
) -> np.ndarray:
    """Evaluate a pair's Coulomb logarithm at each Debye-length sample."""
    return np.array([
        _coulomb_log_for_pair(
            debye_length[i], velocity_1[i], velocity_2[i], mass_1, mass_2, charge_2
        )
        for i in range(len(debye_length))
    ])


class DetailedPhysics(Model):
    """Class to hold detailed physics models for plasma processing."""

    def __init__(self, plasma_profile: PlasmaProfile):
        self.outfile = constants.NOUT
        self.mfile = constants.MFILE
        self.plasma_profile = plasma_profile

    def output(self):
        """Run and output detailed physics calculations."""
        self.run()
        self.output_detailed_physics()

    def run(self):
        """Run detailed physics calculations."""
        # ---------------------------
        #  Debye length calculation
        # ---------------------------

        self.data.physics.len_plasma_debye_electron_vol_avg = self.calculate_debye_length(  # noqa: E501
            temp_plasma_species_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
            nd_plasma_species=self.data.physics.nd_plasma_electrons_vol_avg,
        )

        self.data.physics.len_plasma_debye_electron_profile = (
            self.calculate_debye_length(
                temp_plasma_species_kev=self.plasma_profile.teprofile.profile_y,
                nd_plasma_species=self.plasma_profile.neprofile.profile_y,
            )
        )

        # ============================
        # Particle relativistic speeds
        # ============================

        self.data.physics.vel_plasma_electron_profile = (
            self.calculate_relativistic_particle_speed(
                e_kinetic=_kev_to_joules(self.plasma_profile.teprofile.profile_y),
                mass=constants.ELECTRON_MASS,
            )
        )

        self.data.physics.vel_plasma_electron_vol_avg = (
            self.calculate_relativistic_particle_speed(
                e_kinetic=_kev_to_joules(
                    self.data.physics.temp_plasma_electron_vol_avg_kev
                ),
                mass=constants.ELECTRON_MASS,
            )
        )

        self.data.physics.vel_plasma_deuteron_profile = (
            self.calculate_relativistic_particle_speed(
                e_kinetic=_kev_to_joules(self.plasma_profile.tiprofile.profile_y),
                mass=constants.DEUTERON_MASS,
            )
        )

        self.data.physics.vel_plasma_deuteron_vol_avg = (
            self.calculate_relativistic_particle_speed(
                e_kinetic=_kev_to_joules(self.data.physics.temp_plasma_ion_vol_avg_kev),
                mass=constants.DEUTERON_MASS,
            )
        )

        self.data.physics.vel_plasma_triton_profile = (
            self.calculate_relativistic_particle_speed(
                e_kinetic=_kev_to_joules(self.plasma_profile.tiprofile.profile_y),
                mass=constants.TRITON_MASS,
            )
        )

        self.data.physics.vel_plasma_triton_vol_avg = (
            self.calculate_relativistic_particle_speed(
                e_kinetic=_kev_to_joules(self.data.physics.temp_plasma_ion_vol_avg_kev),
                mass=constants.TRITON_MASS,
            )
        )

        self.data.physics.vel_plasma_alpha_thermal_profile = (
            self.calculate_relativistic_particle_speed(
                e_kinetic=_kev_to_joules(self.plasma_profile.tiprofile.profile_y),
                mass=constants.ALPHA_MASS,
            )
        )

        self.data.physics.vel_plasma_alpha_thermal_vol_avg = (
            self.calculate_relativistic_particle_speed(
                e_kinetic=_kev_to_joules(self.data.physics.temp_plasma_ion_vol_avg_kev),
                mass=constants.ALPHA_MASS,
            )
        )

        self.data.physics.vel_plasma_alpha_birth = (
            self.calculate_relativistic_particle_speed(
                e_kinetic=constants.DT_ALPHA_ENERGY, mass=constants.ALPHA_MASS
            )
        )

        # ============================
        # Plasma frequencies
        # ============================

        self.data.physics.freq_plasma_electron_vol_avg = self.calculate_plasma_frequency(
            nd_particle=self.data.physics.nd_plasma_electrons_vol_avg,
            m_particle=constants.ELECTRON_MASS,
            z_particle=1.0,
        )

        self.data.physics.freq_plasma_electron_profile = self.calculate_plasma_frequency(
            nd_particle=self.plasma_profile.neprofile.profile_y,
            m_particle=constants.ELECTRON_MASS,
            z_particle=1.0,
        )

        # ============================
        # Larmor frequencies
        # ============================

        self.data.physics.freq_plasma_larmor_toroidal_electron_vol_avg = (
            self.calculate_larmor_frequency(
                b_field=self.data.physics.b_plasma_toroidal_on_axis,
                m_particle=constants.ELECTRON_MASS,
                z_particle=1.0,
            )
        )

        self.data.physics.freq_plasma_larmor_toroidal_electron_profile = (
            self.calculate_larmor_frequency(
                b_field=self.data.physics.b_plasma_toroidal_profile,
                m_particle=constants.ELECTRON_MASS,
                z_particle=1.0,
            )
        )

        self.data.physics.freq_plasma_larmor_toroidal_deuteron_vol_avg = (
            self.calculate_larmor_frequency(
                b_field=self.data.physics.b_plasma_toroidal_on_axis,
                m_particle=constants.DEUTERON_MASS,
                z_particle=1.0,
            )
        )

        self.data.physics.freq_plasma_larmor_toroidal_deuteron_profile = (
            self.calculate_larmor_frequency(
                b_field=self.data.physics.b_plasma_toroidal_profile,
                m_particle=constants.DEUTERON_MASS,
                z_particle=1.0,
            )
        )

        self.data.physics.freq_plasma_larmor_toroidal_triton_vol_avg = (
            self.calculate_larmor_frequency(
                b_field=self.data.physics.b_plasma_toroidal_on_axis,
                m_particle=constants.TRITON_MASS,
                z_particle=1.0,
            )
        )

        self.data.physics.freq_plasma_larmor_toroidal_triton_profile = (
            self.calculate_larmor_frequency(
                b_field=self.data.physics.b_plasma_toroidal_profile,
                m_particle=constants.TRITON_MASS,
                z_particle=1.0,
            )
        )

        # ============================
        # Upper hybrid frequencies
        # ============================

        self.data.physics.freq_plasma_upper_hybrid_vol_avg = self.calculate_upper_hybrid_frequency(  # noqa: E501
            freq_plasma=self.data.physics.freq_plasma_electron_vol_avg,
            freq_larmor=self.data.physics.freq_plasma_larmor_toroidal_electron_vol_avg,
        )

        self.data.physics.freq_plasma_upper_hybrid_profile = self.calculate_upper_hybrid_frequency(  # noqa: E501
            freq_plasma=_mirror_profile(self.data.physics.freq_plasma_electron_profile),
            freq_larmor=self.data.physics.freq_plasma_larmor_toroidal_electron_profile,
        )

        # ============================
        # Larmor radii
        # ============================

        # Since isotropic (v⟂)² = 2(v)² for a Maxwellian distribution,
        # we can use the total velocity to calculate the Larmor radius for an isotropic
        # profile
        self.data.physics.radius_plasma_deuteron_toroidal_larmor_isotropic_vol_avg = (
            self.calculate_larmor_radius(
                vel_perp=_isotropic_perpendicular_speed(
                    self.data.physics.vel_plasma_deuteron_vol_avg
                ),
                freq_larmor=_angular_frequency(
                    self.data.physics.freq_plasma_larmor_toroidal_deuteron_vol_avg
                ),
            )
        )

        # Since isotropic (v⟂)² = 2(v)² for a Maxwellian distribution,
        # we can use the total velocity to calculate the Larmor radius for an isotropic
        # profile
        self.data.physics.radius_plasma_deuteron_toroidal_larmor_isotropic_profile = (
            self.calculate_larmor_radius(
                vel_perp=_isotropic_perpendicular_speed(
                    _mirror_profile(self.data.physics.vel_plasma_deuteron_profile)
                ),
                freq_larmor=_angular_frequency(
                    self.data.physics.freq_plasma_larmor_toroidal_deuteron_profile
                ),
            )
        )

        # Since isotropic (v⟂)² = 2(v)² for a Maxwellian distribution,
        # we can use the total velocity to calculate the Larmor radius for an isotropic
        # profile
        self.data.physics.radius_plasma_triton_toroidal_larmor_isotropic_vol_avg = (
            self.calculate_larmor_radius(
                vel_perp=_isotropic_perpendicular_speed(
                    self.data.physics.vel_plasma_triton_vol_avg
                ),
                freq_larmor=_angular_frequency(
                    self.data.physics.freq_plasma_larmor_toroidal_triton_vol_avg
                ),
            )
        )

        # Since isotropic (v⟂)² = 2(v)² for a Maxwellian distribution,
        # we can use the total velocity to calculate the Larmor radius for an isotropic
        # profile
        self.data.physics.radius_plasma_triton_toroidal_larmor_isotropic_profile = (
            self.calculate_larmor_radius(
                vel_perp=_isotropic_perpendicular_speed(
                    _mirror_profile(self.data.physics.vel_plasma_triton_profile)
                ),
                freq_larmor=_angular_frequency(
                    self.data.physics.freq_plasma_larmor_toroidal_triton_profile
                ),
            )
        )

        # ============================
        # Coulomb logarithm
        # ============================

        self.data.physics.plasma_coulomb_log_electron_electron_vol_avg = (
            _coulomb_log_for_pair(
                self.data.physics.len_plasma_debye_electron_vol_avg,
                self.data.physics.vel_plasma_electron_vol_avg,
                self.data.physics.vel_plasma_electron_vol_avg,
                constants.ELECTRON_MASS,
                constants.ELECTRON_MASS,
                1,
            )
        )

        self.data.physics.plasma_coulomb_log_electron_electron_profile = (
            _coulomb_log_profile(
                self.data.physics.len_plasma_debye_electron_profile,
                self.data.physics.vel_plasma_electron_profile,
                self.data.physics.vel_plasma_electron_profile,
                constants.ELECTRON_MASS,
                constants.ELECTRON_MASS,
                1,
            )
        )

        self.data.physics.plasma_coulomb_log_electron_deuteron_vol_avg = (
            _coulomb_log_for_pair(
                self.data.physics.len_plasma_debye_electron_vol_avg,
                self.data.physics.vel_plasma_electron_vol_avg,
                self.data.physics.vel_plasma_deuteron_vol_avg,
                constants.ELECTRON_MASS,
                constants.DEUTERON_MASS,
                1,
            )
        )

        self.data.physics.plasma_coulomb_log_electron_deuteron_profile = (
            _coulomb_log_profile(
                self.data.physics.len_plasma_debye_electron_profile,
                self.data.physics.vel_plasma_deuteron_profile,
                self.data.physics.vel_plasma_electron_profile,
                constants.DEUTERON_MASS,
                constants.ELECTRON_MASS,
                1,
            )
        )

        self.data.physics.plasma_coulomb_log_electron_triton_vol_avg = (
            _coulomb_log_for_pair(
                self.data.physics.len_plasma_debye_electron_vol_avg,
                self.data.physics.vel_plasma_electron_vol_avg,
                self.data.physics.vel_plasma_triton_vol_avg,
                constants.ELECTRON_MASS,
                constants.TRITON_MASS,
                1,
            )
        )

        self.data.physics.plasma_coulomb_log_electron_triton_profile = (
            _coulomb_log_profile(
                self.data.physics.len_plasma_debye_electron_profile,
                self.data.physics.vel_plasma_triton_profile,
                self.data.physics.vel_plasma_electron_profile,
                constants.TRITON_MASS,
                constants.ELECTRON_MASS,
                1,
            )
        )

        self.data.physics.plasma_coulomb_log_deuteron_triton_vol_avg = (
            _coulomb_log_for_pair(
                self.data.physics.len_plasma_debye_electron_vol_avg,
                self.data.physics.vel_plasma_deuteron_vol_avg,
                self.data.physics.vel_plasma_triton_vol_avg,
                constants.DEUTERON_MASS,
                constants.TRITON_MASS,
                1,
            )
        )

        self.data.physics.plasma_coulomb_log_deuteron_triton_profile = (
            _coulomb_log_profile(
                self.data.physics.len_plasma_debye_electron_profile,
                self.data.physics.vel_plasma_triton_profile,
                self.data.physics.vel_plasma_deuteron_profile,
                constants.TRITON_MASS,
                constants.DEUTERON_MASS,
                1,
            )
        )

        self.data.physics.plasma_coulomb_log_electron_alpha_thermal_vol_avg = (
            _coulomb_log_for_pair(
                self.data.physics.len_plasma_debye_electron_vol_avg,
                self.data.physics.vel_plasma_electron_vol_avg,
                self.data.physics.vel_plasma_alpha_thermal_vol_avg,
                constants.ELECTRON_MASS,
                constants.ALPHA_MASS,
                IonSpecies.HELIUM.full_ion_charge,
            )
        )

        self.data.physics.plasma_coulomb_log_electron_alpha_thermal_profile = (
            _coulomb_log_profile(
                self.data.physics.len_plasma_debye_electron_profile,
                self.data.physics.vel_plasma_electron_profile,
                self.data.physics.vel_plasma_alpha_thermal_profile,
                constants.ELECTRON_MASS,
                constants.ALPHA_MASS,
                2,
            )
        )

        # ============================
        # Collision times
        # ============================

        self.data.physics.t_plasma_electron_electron_collision_vol_avg = self.calculate_electron_electron_collision_time(  # noqa: E501
            temp_plasma_electron_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
            nd_plasma_electrons=self.data.physics.nd_plasma_electrons_vol_avg,
            plasma_coulomb_log_electron_electron=self.data.physics.plasma_coulomb_log_electron_electron_vol_avg,
        )

        self.data.physics.t_plasma_electron_electron_collision_profile = self.calculate_electron_electron_collision_time(  # noqa: E501
            temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
            nd_plasma_electrons=self.plasma_profile.neprofile.profile_y,
            plasma_coulomb_log_electron_electron=self.data.physics.plasma_coulomb_log_electron_electron_profile,
        )

        self.data.physics.t_plasma_electron_deuteron_collision_vol_avg = self.calculate_electron_ion_collision_time(  # noqa: E501
            temp_plasma_electron_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
            nd_plasma_ions=(
                _species_density(
                    self.data.physics.nd_plasma_electrons_vol_avg,
                    self.data.physics.f_plasma_fuel_deuterium,
                    self.data.physics.nd_plasma_fuel_ions_vol_avg,
                    self.data.physics.nd_plasma_electrons_vol_avg,
                )
            ),
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_deuteron_vol_avg,
            n_charge_ion=1,
        )

        self.data.physics.t_plasma_electron_deuteron_collision_profile = self.calculate_electron_ion_collision_time(  # noqa: E501
            temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
            nd_plasma_ions=(
                _species_density(
                    self.plasma_profile.neprofile.profile_y,
                    self.data.physics.f_plasma_fuel_deuterium,
                    self.data.physics.nd_plasma_fuel_ions_vol_avg,
                    self.data.physics.nd_plasma_electrons_vol_avg,
                )
            ),
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_deuteron_profile,
            n_charge_ion=1,
        )

        self.data.physics.t_plasma_electron_triton_collision_vol_avg = self.calculate_electron_ion_collision_time(  # noqa: E501
            temp_plasma_electron_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
            nd_plasma_ions=(
                _species_density(
                    self.data.physics.nd_plasma_electrons_vol_avg,
                    self.data.physics.f_plasma_fuel_tritium,
                    self.data.physics.nd_plasma_fuel_ions_vol_avg,
                    self.data.physics.nd_plasma_electrons_vol_avg,
                )
            ),
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_triton_vol_avg,
            n_charge_ion=1,
        )

        self.data.physics.t_plasma_electron_triton_collision_profile = self.calculate_electron_ion_collision_time(  # noqa: E501
            temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
            nd_plasma_ions=(
                _species_density(
                    self.plasma_profile.neprofile.profile_y,
                    self.data.physics.f_plasma_fuel_tritium,
                    self.data.physics.nd_plasma_fuel_ions_vol_avg,
                    self.data.physics.nd_plasma_electrons_vol_avg,
                )
            ),
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_triton_profile,
            n_charge_ion=1,
        )

        self.data.physics.t_plasma_electron_alpha_thermal_collision_vol_avg = self.calculate_electron_ion_collision_time(  # noqa: E501
            temp_plasma_electron_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
            nd_plasma_ions=(
                _thermal_alpha_density(
                    self.data.physics.nd_plasma_electrons_vol_avg,
                    self.data.physics.nd_plasma_alphas_thermal_vol_avg,
                    self.data.physics.nd_plasma_electrons_vol_avg,
                )
            ),
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_alpha_thermal_vol_avg,
            n_charge_ion=2,
        )

        self.data.physics.t_plasma_electron_alpha_thermal_collision_profile = self.calculate_electron_ion_collision_time(  # noqa: E501
            temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
            nd_plasma_ions=(
                _thermal_alpha_density(
                    self.plasma_profile.neprofile.profile_y,
                    self.data.physics.nd_plasma_alphas_thermal_vol_avg,
                    self.data.physics.nd_plasma_electrons_vol_avg,
                )
            ),
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_alpha_thermal_profile,
            n_charge_ion=2,
        )

        # ============================
        # Collision frequencies
        # ============================

        self.data.physics.freq_plasma_electron_electron_collision_vol_avg = (
            _collision_frequency(
                self.data.physics.t_plasma_electron_electron_collision_vol_avg
            )
        )

        self.data.physics.freq_plasma_electron_electron_collision_profile = (
            _collision_frequency(
                self.data.physics.t_plasma_electron_electron_collision_profile
            )
        )

        self.data.physics.freq_plasma_electron_deuteron_collision_vol_avg = (
            _collision_frequency(
                self.data.physics.t_plasma_electron_deuteron_collision_vol_avg
            )
        )

        self.data.physics.freq_plasma_electron_deuteron_collision_profile = (
            _collision_frequency(
                self.data.physics.t_plasma_electron_deuteron_collision_profile
            )
        )

        self.data.physics.freq_plasma_electron_triton_collision_vol_avg = (
            _collision_frequency(
                self.data.physics.t_plasma_electron_triton_collision_vol_avg
            )
        )

        self.data.physics.freq_plasma_electron_triton_collision_profile = (
            _collision_frequency(
                self.data.physics.t_plasma_electron_triton_collision_profile
            )
        )

        self.data.physics.freq_plasma_electron_alpha_thermal_collision_vol_avg = (
            _collision_frequency(
                self.data.physics.t_plasma_electron_alpha_thermal_collision_vol_avg
            )
        )

        self.data.physics.freq_plasma_electron_alpha_thermal_collision_profile = (
            _collision_frequency(
                self.data.physics.t_plasma_electron_alpha_thermal_collision_profile
            )
        )

        # ============================
        # Mean free paths
        # ============================

        self.data.physics.len_plasma_electron_electron_mean_free_path_vol_avg = (
            _mean_free_path(
                self.data.physics.t_plasma_electron_electron_collision_vol_avg,
                self.data.physics.vel_plasma_electron_vol_avg,
            )
        )

        self.data.physics.len_plasma_electron_electron_mean_free_path_profile = (
            _mean_free_path(
                self.data.physics.t_plasma_electron_electron_collision_profile,
                self.data.physics.vel_plasma_electron_profile,
            )
        )

        self.data.physics.len_plasma_electron_deuteron_mean_free_path_vol_avg = (
            _mean_free_path(
                self.data.physics.t_plasma_electron_deuteron_collision_vol_avg,
                self.data.physics.vel_plasma_electron_vol_avg,
            )
        )

        self.data.physics.len_plasma_electron_deuteron_mean_free_path_profile = (
            _mean_free_path(
                self.data.physics.t_plasma_electron_deuteron_collision_profile,
                self.data.physics.vel_plasma_electron_profile,
            )
        )

        self.data.physics.len_plasma_electron_triton_mean_free_path_vol_avg = (
            _mean_free_path(
                self.data.physics.t_plasma_electron_triton_collision_vol_avg,
                self.data.physics.vel_plasma_electron_vol_avg,
            )
        )

        self.data.physics.len_plasma_electron_triton_mean_free_path_profile = (
            _mean_free_path(
                self.data.physics.t_plasma_electron_triton_collision_profile,
                self.data.physics.vel_plasma_electron_profile,
            )
        )

        self.data.physics.len_plasma_electron_alpha_thermal_mean_free_path_vol_avg = (
            _mean_free_path(
                self.data.physics.t_plasma_electron_alpha_thermal_collision_vol_avg,
                self.data.physics.vel_plasma_electron_vol_avg,
            )
        )

        self.data.physics.len_plasma_electron_alpha_thermal_mean_free_path_profile = (
            _mean_free_path(
                self.data.physics.t_plasma_electron_alpha_thermal_collision_profile,
                self.data.physics.vel_plasma_electron_profile,
            )
        )

        # ============================
        # Spitzer slow down time
        # ============================

        self.data.physics.t_plasma_electron_alpha_spitzer_slow_vol_avg = self.calculate_spitzer_ion_slowing_down_time(  # noqa: E501
            m_ion=constants.ALPHA_MASS,
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_alpha_thermal_vol_avg,
            temp_plasma_electrons_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
            nd_plasma_electrons=self.data.physics.nd_plasma_electrons_vol_avg,
            n_charge_ion=2,
        )

        self.data.physics.t_plasma_electron_alpha_spitzer_slow_profile = self.calculate_spitzer_ion_slowing_down_time(  # noqa: E501
            m_ion=constants.ALPHA_MASS,
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_alpha_thermal_profile,
            temp_plasma_electrons_kev=self.plasma_profile.teprofile.profile_y,
            nd_plasma_electrons=self.plasma_profile.neprofile.profile_y,
            n_charge_ion=2,
        )

        # ============================
        # Resistivites
        # ============================

        self.data.physics.res_plasma_fuel_spitzer_vol_avg = self.calculate_spitzer_resistivity(  # noqa: E501
            n_charge=1,
            electron_ion_coulomb_log=self.data.physics.plasma_coulomb_log_electron_deuteron_vol_avg,
            temp_plasma_electron_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
        )

        self.data.physics.res_plasma_fuel_spitzer_profile = self.calculate_spitzer_resistivity(  # noqa: E501
            n_charge=1,
            electron_ion_coulomb_log=self.data.physics.plasma_coulomb_log_electron_deuteron_profile,
            temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
        )

        # ================================
        # Ion-electron equilibration times
        # ================================

        self.data.physics.t_plasma_electron_deuteron_equilibration_profile = self.calculate_electron_ion_equilibration_time(  # noqa: E501
            temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
            temp_plasma_ion_kev=self.plasma_profile.tiprofile.profile_y,
            nd_plasma_ions=(
                self.plasma_profile.neprofile.profile_y
                * self.data.physics.f_plasma_fuel_deuterium
                * (
                    self.data.physics.nd_plasma_fuel_ions_vol_avg
                    / self.data.physics.nd_plasma_electrons_vol_avg
                )
            ),
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_deuteron_profile,
            m_ion=constants.DEUTERON_MASS,
            n_charge_ion=IonSpecies.HYDROGEN.full_ion_charge,
        )

        self.data.physics.t_plasma_electron_triton_equilibration_profile = self.calculate_electron_ion_equilibration_time(  # noqa: E501
            temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
            temp_plasma_ion_kev=self.plasma_profile.tiprofile.profile_y,
            nd_plasma_ions=(
                self.plasma_profile.neprofile.profile_y
                * self.data.physics.f_plasma_fuel_tritium
                * (
                    self.data.physics.nd_plasma_fuel_ions_vol_avg
                    / self.data.physics.nd_plasma_electrons_vol_avg
                )
            ),
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_triton_profile,
            m_ion=constants.TRITON_MASS,
            n_charge_ion=IonSpecies.HYDROGEN.full_ion_charge,
        )

        self.data.physics.t_plasma_electron_alpha_thermal_equilibration_profile = self.calculate_electron_ion_equilibration_time(  # noqa: E501
            temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
            temp_plasma_ion_kev=self.plasma_profile.tiprofile.profile_y,
            nd_plasma_ions=(
                self.plasma_profile.neprofile.profile_y
                * (
                    self.data.physics.nd_plasma_alphas_thermal_vol_avg
                    / self.data.physics.nd_plasma_electrons_vol_avg
                )
            ),
            plasma_coulomb_log_electron_ion=self.data.physics.plasma_coulomb_log_electron_alpha_thermal_profile,
            m_ion=constants.ALPHA_MASS,
            n_charge_ion=IonSpecies.HELIUM.full_ion_charge,
        )

        # ==========================================
        # Ion-electron equilibration power densities
        # ==========================================

        self.data.physics.pden_electron_deuteron_equilibration_profile_mw = (
            self.calculate_ion_electron_equilibration_power_density(
                temp_plasma_ion_kev=self.plasma_profile.tiprofile.profile_y,
                temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
                nd_plasma_electrons=self.plasma_profile.neprofile.profile_y,
                t_plasma_ion_electron_equilibration=self.data.physics.t_plasma_electron_deuteron_equilibration_profile,
            )
            / 1.0e6
        )

        self.data.physics.pden_electron_triton_equilibration_profile_mw = (
            self.calculate_ion_electron_equilibration_power_density(
                temp_plasma_ion_kev=self.plasma_profile.tiprofile.profile_y,
                temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
                nd_plasma_electrons=self.plasma_profile.neprofile.profile_y,
                t_plasma_ion_electron_equilibration=self.data.physics.t_plasma_electron_triton_equilibration_profile,
            )
            / 1.0e6
        )

        self.data.physics.pden_electron_alpha_thermal_equilibration_profile_mw = (
            self.calculate_ion_electron_equilibration_power_density(
                temp_plasma_ion_kev=self.plasma_profile.tiprofile.profile_y,
                temp_plasma_electron_kev=self.plasma_profile.teprofile.profile_y,
                nd_plasma_electrons=self.plasma_profile.neprofile.profile_y,
                t_plasma_ion_electron_equilibration=self.data.physics.t_plasma_electron_alpha_thermal_equilibration_profile,
            )
            / 1.0e6
        )

        self.data.physics.pden_ion_electron_equilibration_profile_mw = (
            self.data.physics.pden_electron_deuteron_equilibration_profile_mw
            + self.data.physics.pden_electron_triton_equilibration_profile_mw
            + self.data.physics.pden_electron_alpha_thermal_equilibration_profile_mw
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_debye_length(
        temp_plasma_species_kev: float | np.ndarray,
        nd_plasma_species: float | np.ndarray,
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_debye_length`."""
        return _calculate_debye_length(temp_plasma_species_kev, nd_plasma_species)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_lorentz_factor(velocity: float | np.ndarray) -> float | np.ndarray:
        """Forward to :func:`_calculate_lorentz_factor`."""
        return _calculate_lorentz_factor(velocity)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_relativistic_particle_speed(
        e_kinetic: float | np.ndarray, mass: float
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_relativistic_particle_speed`."""
        return _calculate_relativistic_particle_speed(e_kinetic, mass)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_coulomb_log_from_impact(
        impact_param_max: float, impact_param_min: float
    ) -> float:
        """Forward to :func:`_calculate_coulomb_log_from_impact`."""
        return _calculate_coulomb_log_from_impact(impact_param_max, impact_param_min)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_classical_distance_of_closest_approach(
        charge1: float,
        charge2: float,
        m_reduced: float,
        vel_relative: float | np.ndarray,
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_classical_distance_of_closest_approach`."""
        return _calculate_classical_distance_of_closest_approach(
            charge1, charge2, m_reduced, vel_relative
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_debroglie_wavelength(
        mass: float, velocity: float | np.ndarray
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_debroglie_wavelength`."""
        return _calculate_debroglie_wavelength(mass, velocity)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_plasma_frequency(
        nd_particle: float | np.ndarray, m_particle: float, z_particle: float
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_plasma_frequency`."""
        return _calculate_plasma_frequency(nd_particle, m_particle, z_particle)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_larmor_frequency(
        b_field: float | np.ndarray, m_particle: float, z_particle: float
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_larmor_frequency`."""
        return _calculate_larmor_frequency(b_field, m_particle, z_particle)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_upper_hybrid_frequency(
        freq_plasma: float | np.ndarray, freq_larmor: float | np.ndarray
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_upper_hybrid_frequency`."""
        return _calculate_upper_hybrid_frequency(freq_plasma, freq_larmor)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_larmor_radius(
        vel_perp: float | np.ndarray, freq_larmor: float
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_larmor_radius`."""
        return _calculate_larmor_radius(vel_perp, freq_larmor)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_reduced_mass(mass1: float, mass2: float) -> float:
        """Forward to :func:`_calculate_reduced_mass`."""
        return _calculate_reduced_mass(mass1, mass2)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_average_relative_velocity(
        velocity_1: float | np.ndarray, velocity_2: float | np.ndarray
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_average_relative_velocity`."""
        return _calculate_average_relative_velocity(velocity_1, velocity_2)

    @staticmethod
    @nb.njit(cache=True)
    def calculate_electron_electron_collision_time(
        temp_plasma_electron_kev: float | np.ndarray,
        nd_plasma_electrons: float | np.ndarray,
        plasma_coulomb_log_electron_electron: float | np.ndarray,
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_electron_electron_collision_time`."""
        return _calculate_electron_electron_collision_time(
            temp_plasma_electron_kev,
            nd_plasma_electrons,
            plasma_coulomb_log_electron_electron,
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_electron_ion_equilibration_time(
        temp_plasma_electron_kev: float | np.ndarray,
        temp_plasma_ion_kev: float | np.ndarray,
        nd_plasma_ions: float | np.ndarray,
        plasma_coulomb_log_electron_ion: float | np.ndarray,
        m_ion: float,
        n_charge_ion: float = 1.0,
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_electron_ion_equilibration_time`."""
        return _calculate_electron_ion_equilibration_time(
            temp_plasma_electron_kev=temp_plasma_electron_kev,
            temp_plasma_ion_kev=temp_plasma_ion_kev,
            nd_plasma_ions=nd_plasma_ions,
            plasma_coulomb_log_electron_ion=plasma_coulomb_log_electron_ion,
            m_ion=m_ion,
            n_charge_ion=n_charge_ion,
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_ion_electron_equilibration_power_density(
        temp_plasma_ion_kev: float | np.ndarray,
        temp_plasma_electron_kev: float | np.ndarray,
        nd_plasma_electrons: float | np.ndarray,
        t_plasma_ion_electron_equilibration: float | np.ndarray,
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_ion_electron_equilibration_power_density`."""
        return _calculate_ion_electron_equilibration_power_density(
            nd_electrons=nd_plasma_electrons,
            temp_plasma_electron_kev=temp_plasma_electron_kev,
            temp_plasma_ion_kev=temp_plasma_ion_kev,
            t_plasma_ion_electron_equilibration=t_plasma_ion_electron_equilibration,
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_electron_ion_collision_time(
        temp_plasma_electron_kev: float | np.ndarray,
        nd_plasma_ions: float | np.ndarray,
        plasma_coulomb_log_electron_ion: float | np.ndarray,
        n_charge_ion: float = 1.0,
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_electron_ion_collision_time`."""
        return _calculate_electron_ion_collision_time(
            temp_plasma_electron_kev,
            nd_plasma_ions,
            plasma_coulomb_log_electron_ion,
            n_charge_ion,
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_spitzer_ion_slowing_down_time(
        m_ion: float,
        plasma_coulomb_log_electron_ion: float | np.ndarray,
        temp_plasma_electrons_kev: float | np.ndarray,
        nd_plasma_electrons: float | np.ndarray,
        n_charge_ion: float = 1.0,
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_spitzer_ion_slowing_down_time`."""
        return _calculate_spitzer_ion_slowing_down_time(
            m_ion,
            plasma_coulomb_log_electron_ion,
            temp_plasma_electrons_kev,
            nd_plasma_electrons,
            n_charge_ion,
        )

    @staticmethod
    @nb.njit(cache=True)
    def calculate_spitzer_resistivity(
        n_charge: int,
        electron_ion_coulomb_log: float | np.ndarray,
        temp_plasma_electron_kev: float | np.ndarray,
    ) -> float | np.ndarray:
        """Forward to :func:`_calculate_spitzer_resistivity`."""
        return _calculate_spitzer_resistivity(
            n_charge, electron_ion_coulomb_log, temp_plasma_electron_kev
        )

    def output_detailed_physics(self):
        """Outputs detailed physics variables to file."""
        po.oheadr(self.outfile, "Detailed Plasma")

        po.osubhd(self.outfile, "Debye lengths:")

        po.ovarre(
            self.outfile,
            "Plasma volume averaged electron Debye length (⟨λ_D⟩) (m)",
            "(len_plasma_debye_electron_vol_avg)",
            self.data.physics.len_plasma_debye_electron_vol_avg,
            "OP ",
        )
        for i in range(len(self.data.physics.len_plasma_debye_electron_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma electron Debye length at point {i}",
                f"(len_plasma_debye_electron_profile{i})",
                self.data.physics.len_plasma_debye_electron_profile[i],
            )

        po.osubhd(self.outfile, "Larmor radii:")

        po.ovarre(
            self.outfile,
            "Volume averaged deuteron isotropic toroidal Larmor radius (m)",
            "(radius_plasma_deuteron_toroidal_larmor_isotropic_vol_avg)",
            self.data.physics.radius_plasma_deuteron_toroidal_larmor_isotropic_vol_avg,
        )

        for i in range(
            len(
                self.data.physics.radius_plasma_deuteron_toroidal_larmor_isotropic_profile
            )
        ):
            po.ovarre(
                self.mfile,
                f"Plasma deuteron isotropic Larmor radius at point {i}",
                f"(radius_plasma_deuteron_toroidal_larmor_isotropic_profile{i})",
                self.data.physics.radius_plasma_deuteron_toroidal_larmor_isotropic_profile[
                    i
                ],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged triton isotropic toroidal Larmor radius (m)",
            "(radius_plasma_triton_toroidal_larmor_isotropic_vol_avg)",
            self.data.physics.radius_plasma_triton_toroidal_larmor_isotropic_vol_avg,
        )

        for i in range(
            len(self.data.physics.radius_plasma_triton_toroidal_larmor_isotropic_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Plasma triton isotropic Larmor radius at point {i}",
                f"(radius_plasma_triton_toroidal_larmor_isotropic_profile{i})",
                self.data.physics.radius_plasma_triton_toroidal_larmor_isotropic_profile[
                    i
                ],
            )

        po.osubhd(self.outfile, "Velocities:")

        po.ovarre(
            self.outfile,
            "Volume averaged electron thermal velocity (m/s)",
            "(vel_plasma_electron_vol_avg)",
            self.data.physics.vel_plasma_electron_vol_avg,
        )

        for i in range(len(self.data.physics.vel_plasma_electron_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma electron thermal velocity at point {i}",
                f"(vel_plasma_electron_profile{i})",
                self.data.physics.vel_plasma_electron_profile[i],
            )
        po.ovarre(
            self.outfile,
            "Volume averaged deuteron thermal velocity (m/s)",
            "(vel_plasma_deuteron_vol_avg)",
            self.data.physics.vel_plasma_deuteron_vol_avg,
        )

        for i in range(len(self.data.physics.vel_plasma_deuteron_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma deuteron thermal velocity at point {i}",
                f"(vel_plasma_deuteron_profile{i})",
                self.data.physics.vel_plasma_deuteron_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged triton thermal velocity (m/s)",
            "(vel_plasma_triton_vol_avg)",
            self.data.physics.vel_plasma_triton_vol_avg,
        )

        for i in range(len(self.data.physics.vel_plasma_triton_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma triton thermal velocity at point {i}",
                f"(vel_plasma_triton_profile{i})",
                self.data.physics.vel_plasma_triton_profile[i],
            )
        po.ovarre(
            self.outfile,
            "Volume averaged alpha thermal velocity (m/s)",
            "(vel_plasma_alpha_thermal_vol_avg)",
            self.data.physics.vel_plasma_alpha_thermal_vol_avg,
        )
        for i in range(len(self.data.physics.vel_plasma_alpha_thermal_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma alpha thermal velocity at point {i}",
                f"(vel_plasma_alpha_thermal_profile{i})",
                self.data.physics.vel_plasma_alpha_thermal_profile[i],
            )
        po.ovarre(
            self.outfile,
            "Plasma alpha birth velocity (m/s)",
            "(vel_plasma_alpha_birth)",
            self.data.physics.vel_plasma_alpha_birth,
        )

        po.osubhd(self.outfile, "Frequencies:")

        po.ovarre(
            self.outfile,
            "Volume averaged electron plasma frequency (ωₚₑ) (Hz)",
            "(freq_plasma_electron_vol_avg)",
            self.data.physics.freq_plasma_electron_vol_avg,
        )

        for i in range(len(self.data.physics.freq_plasma_electron_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma electron frequency at point {i}",
                f"(freq_plasma_electron_profile{i})",
                self.data.physics.freq_plasma_electron_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron toroidal Larmor frequency (ωc) (Hz)",
            "(freq_plasma_larmor_toroidal_electron_vol_avg)",
            self.data.physics.freq_plasma_larmor_toroidal_electron_vol_avg,
        )

        for i in range(
            len(self.data.physics.freq_plasma_larmor_toroidal_electron_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Plasma electron toroidal Larmor frequency at point {i}",
                f"(freq_plasma_larmor_toroidal_electron_profile{i})",
                self.data.physics.freq_plasma_larmor_toroidal_electron_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged deuteron toroidal Larmor frequency (ωc) (Hz)",
            "(freq_plasma_larmor_toroidal_deuteron_vol_avg)",
            self.data.physics.freq_plasma_larmor_toroidal_deuteron_vol_avg,
        )

        for i in range(
            len(self.data.physics.freq_plasma_larmor_toroidal_deuteron_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Plasma deuteron toroidal Larmor frequency at point {i}",
                f"(freq_plasma_larmor_toroidal_deuteron_profile{i})",
                self.data.physics.freq_plasma_larmor_toroidal_deuteron_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged triton toroidal Larmor frequency (ωc) (Hz)",
            "(freq_plasma_larmor_toroidal_triton_vol_avg)",
            self.data.physics.freq_plasma_larmor_toroidal_triton_vol_avg,
        )

        for i in range(
            len(self.data.physics.freq_plasma_larmor_toroidal_triton_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Plasma triton toroidal Larmor frequency at point {i}",
                f"(freq_plasma_larmor_toroidal_triton_profile{i})",
                self.data.physics.freq_plasma_larmor_toroidal_triton_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron upper hybrid frequency (ωₕ) (Hz)",
            "(freq_plasma_upper_hybrid_vol_avg)",
            self.data.physics.freq_plasma_upper_hybrid_vol_avg,
        )

        for i in range(len(self.data.physics.freq_plasma_upper_hybrid_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma upper hybrid frequency at point {i}",
                f"(freq_plasma_upper_hybrid_profile{i})",
                self.data.physics.freq_plasma_upper_hybrid_profile[i],
            )

        po.osubhd(self.outfile, "Coulomb Logarithms:")

        po.ovarre(
            self.outfile,
            "Volume averaged electron-electron Coulomb log (Λₑₑ)",
            "(plasma_coulomb_log_electron_electron_vol_avg)",
            self.data.physics.plasma_coulomb_log_electron_electron_vol_avg,
            "OP ",
        )

        for i in range(
            len(self.data.physics.plasma_coulomb_log_electron_electron_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-electron Coulomb log at point {i}",
                f"(plasma_coulomb_log_electron_electron_profile{i})",
                self.data.physics.plasma_coulomb_log_electron_electron_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-deuteron Coulomb log (ΛₑD)",
            "(plasma_coulomb_log_electron_deuteron_vol_avg)",
            self.data.physics.plasma_coulomb_log_electron_deuteron_vol_avg,
            "OP ",
        )

        for i in range(
            len(self.data.physics.plasma_coulomb_log_electron_deuteron_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-deuteron Coulomb log at point {i}",
                f"(plasma_coulomb_log_electron_deuteron_profile{i})",
                self.data.physics.plasma_coulomb_log_electron_deuteron_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-triton Coulomb log (ΛₑT)",
            "(plasma_coulomb_log_electron_triton_vol_avg)",
            self.data.physics.plasma_coulomb_log_electron_triton_vol_avg,
            "OP ",
        )

        for i in range(
            len(self.data.physics.plasma_coulomb_log_electron_triton_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-triton Coulomb log at point {i}",
                f"(plasma_coulomb_log_electron_triton_profile{i})",
                self.data.physics.plasma_coulomb_log_electron_triton_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged deuteron-triton Coulomb log (Λ_DT)",
            "(plasma_coulomb_log_deuteron_triton_vol_avg)",
            self.data.physics.plasma_coulomb_log_deuteron_triton_vol_avg,
            "OP ",
        )

        for i in range(
            len(self.data.physics.plasma_coulomb_log_deuteron_triton_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Deuteron-triton Coulomb log at point {i}",
                f"(plasma_coulomb_log_deuteron_triton_profile{i})",
                self.data.physics.plasma_coulomb_log_deuteron_triton_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-alpha thermal Coulomb log (Λₑαₜₕ)",
            "(plasma_coulomb_log_electron_alpha_thermal_vol_avg)",
            self.data.physics.plasma_coulomb_log_electron_alpha_thermal_vol_avg,
            "OP ",
        )

        for i in range(
            len(self.data.physics.plasma_coulomb_log_electron_alpha_thermal_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-alpha thermal Coulomb log at point {i}",
                f"(plasma_coulomb_log_electron_alpha_thermal_profile{i})",
                self.data.physics.plasma_coulomb_log_electron_alpha_thermal_profile[i],
            )

        po.osubhd(self.outfile, "Collision Times:")

        po.ovarre(
            self.outfile,
            "Volume averaged electron-electron collision time (τₑₑ) (s)",
            "(t_plasma_electron_electron_collision_vol_avg)",
            self.data.physics.t_plasma_electron_electron_collision_vol_avg,
            "OP ",
        )

        for i in range(
            len(self.data.physics.t_plasma_electron_electron_collision_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-electron collision time at point {i}",
                f"(t_plasma_electron_electron_collision_profile{i})",
                self.data.physics.t_plasma_electron_electron_collision_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-deuteron collision time (τₑD) (s)",
            "(t_plasma_electron_deuteron_collision_vol_avg)",
            self.data.physics.t_plasma_electron_deuteron_collision_vol_avg,
            "OP ",
        )

        for i in range(
            len(self.data.physics.t_plasma_electron_deuteron_collision_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-deuteron collision time at point {i}",
                f"(t_plasma_electron_deuteron_collision_profile{i})",
                self.data.physics.t_plasma_electron_deuteron_collision_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-triton collision time (τₑT) (s)",
            "(t_plasma_electron_triton_collision_vol_avg)",
            self.data.physics.t_plasma_electron_triton_collision_vol_avg,
            "OP ",
        )

        for i in range(
            len(self.data.physics.t_plasma_electron_triton_collision_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-triton collision time at point {i}",
                f"(t_plasma_electron_triton_collision_profile{i})",
                self.data.physics.t_plasma_electron_triton_collision_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-alpha thermal collision time (τₑαₜₕ) (s)",
            "(t_plasma_electron_alpha_thermal_collision_vol_avg)",
            self.data.physics.t_plasma_electron_alpha_thermal_collision_vol_avg,
            "OP ",
        )

        for i in range(
            len(self.data.physics.t_plasma_electron_alpha_thermal_collision_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-alpha thermal collision time at point {i}",
                f"(t_plasma_electron_alpha_thermal_collision_profile{i})",
                self.data.physics.t_plasma_electron_alpha_thermal_collision_profile[i],
            )

        po.osubhd(self.outfile, "Collision Frequencies:")

        po.ovarre(
            self.outfile,
            "Volume averaged electron-electron collision frequency (Hz)",
            "(freq_plasma_electron_electron_collision_vol_avg)",
            self.data.physics.freq_plasma_electron_electron_collision_vol_avg,
        )

        for i in range(
            len(self.data.physics.freq_plasma_electron_electron_collision_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-electron collision frequency at point {i}",
                f"(freq_plasma_electron_electron_collision_profile{i})",
                self.data.physics.freq_plasma_electron_electron_collision_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-deuteron collision frequency (Hz)",
            "(freq_plasma_electron_deuteron_collision_vol_avg)",
            self.data.physics.freq_plasma_electron_deuteron_collision_vol_avg,
        )

        for i in range(
            len(self.data.physics.freq_plasma_electron_deuteron_collision_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-deuteron collision frequency at point {i}",
                f"(freq_plasma_electron_deuteron_collision_profile{i})",
                self.data.physics.freq_plasma_electron_deuteron_collision_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-triton collision frequency (Hz)",
            "(freq_plasma_electron_triton_collision_vol_avg)",
            self.data.physics.freq_plasma_electron_triton_collision_vol_avg,
        )

        for i in range(
            len(self.data.physics.freq_plasma_electron_triton_collision_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-triton collision frequency at point {i}",
                f"(freq_plasma_electron_triton_collision_profile{i})",
                self.data.physics.freq_plasma_electron_triton_collision_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-alpha thermal collision frequency (Hz)",
            "(freq_plasma_electron_alpha_thermal_collision_vol_avg)",
            self.data.physics.freq_plasma_electron_alpha_thermal_collision_vol_avg,
        )

        for i in range(
            len(self.data.physics.freq_plasma_electron_alpha_thermal_collision_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-alpha thermal collision frequency at point {i}",
                f"(freq_plasma_electron_alpha_thermal_collision_profile{i})",
                self.data.physics.freq_plasma_electron_alpha_thermal_collision_profile[
                    i
                ],
            )

        po.osubhd(self.outfile, "Mean Free Paths:")

        po.ovarre(
            self.outfile,
            "Volume averaged electron-electron mean free path (λₑₑ) (m)",
            "(len_plasma_electron_electron_mean_free_path_vol_avg)",
            self.data.physics.len_plasma_electron_electron_mean_free_path_vol_avg,
        )

        for i in range(
            len(self.data.physics.len_plasma_electron_electron_mean_free_path_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-electron mean free path at point {i}",
                f"(len_plasma_electron_electron_mean_free_path_profile{i})",
                self.data.physics.len_plasma_electron_electron_mean_free_path_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-deuteron mean free path (λₑD) (m)",
            "(len_plasma_electron_deuteron_mean_free_path_vol_avg)",
            self.data.physics.len_plasma_electron_deuteron_mean_free_path_vol_avg,
        )

        for i in range(
            len(self.data.physics.len_plasma_electron_deuteron_mean_free_path_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-deuteron mean free path at point {i}",
                f"(len_plasma_electron_deuteron_mean_free_path_profile{i})",
                self.data.physics.len_plasma_electron_deuteron_mean_free_path_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-triton mean free path (λₑT) (m)",
            "(len_plasma_electron_triton_mean_free_path_vol_avg)",
            self.data.physics.len_plasma_electron_triton_mean_free_path_vol_avg,
        )

        for i in range(
            len(self.data.physics.len_plasma_electron_triton_mean_free_path_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-triton mean free path at point {i}",
                f"(len_plasma_electron_triton_mean_free_path_profile{i})",
                self.data.physics.len_plasma_electron_triton_mean_free_path_profile[i],
            )

        po.ovarre(
            self.outfile,
            "Volume averaged electron-alpha thermal mean free path (λₑα) (m)",
            "(len_plasma_electron_alpha_thermal_mean_free_path_vol_avg)",
            self.data.physics.len_plasma_electron_alpha_thermal_mean_free_path_vol_avg,
        )

        for i in range(
            len(
                self.data.physics.len_plasma_electron_alpha_thermal_mean_free_path_profile
            )
        ):
            po.ovarre(
                self.mfile,
                f"Electron-alpha thermal mean free path at point {i}",
                f"(len_plasma_electron_alpha_thermal_mean_free_path_profile{i})",
                self.data.physics.len_plasma_electron_alpha_thermal_mean_free_path_profile[
                    i
                ],
            )

        po.osubhd(self.outfile, "Spitzer slowing down times:")

        po.ovarre(
            self.outfile,
            "Volume averaged electron-alpha Spitzer slowing down time (s)",
            "(t_plasma_electron_alpha_spitzer_slow_vol_avg)",
            self.data.physics.t_plasma_electron_alpha_spitzer_slow_vol_avg,
        )

        for i in range(
            len(self.data.physics.t_plasma_electron_alpha_spitzer_slow_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-alpha Spitzer slowing down time at point {i}",
                f"(t_plasma_electron_alpha_spitzer_slow_profile{i})",
                self.data.physics.t_plasma_electron_alpha_spitzer_slow_profile[i],
            )

        po.osubhd(self.outfile, "Equilibration Times:")

        for i in range(
            len(self.data.physics.t_plasma_electron_deuteron_equilibration_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-deuteron equilibration time at point {i}",
                f"(t_plasma_electron_deuteron_equilibration_profile{i})",
                self.data.physics.t_plasma_electron_deuteron_equilibration_profile[i],
            )

        for i in range(
            len(self.data.physics.t_plasma_electron_triton_equilibration_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-triton equilibration time at point {i}",
                f"(t_plasma_electron_triton_equilibration_profile{i})",
                self.data.physics.t_plasma_electron_triton_equilibration_profile[i],
            )

        for i in range(
            len(self.data.physics.t_plasma_electron_alpha_thermal_equilibration_profile)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-alpha equilibration time at point {i}",
                f"(t_plasma_electron_alpha_thermal_equilibration_profile{i})",
                self.data.physics.t_plasma_electron_alpha_thermal_equilibration_profile[
                    i
                ],
            )

        po.osubhd(self.outfile, "Equilibration Power Densities:")

        for i in range(
            len(self.data.physics.pden_electron_deuteron_equilibration_profile_mw)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-deuteron equilibration power density at point {i}",
                f"(pden_electron_deuteron_equilibration_profile_mw{i})",
                self.data.physics.pden_electron_deuteron_equilibration_profile_mw[i],
            )

        for i in range(
            len(self.data.physics.pden_electron_triton_equilibration_profile_mw)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-triton equilibration power density at point {i}",
                f"(pden_electron_triton_equilibration_profile_mw{i})",
                self.data.physics.pden_electron_triton_equilibration_profile_mw[i],
            )

        for i in range(
            len(self.data.physics.pden_electron_alpha_thermal_equilibration_profile_mw)
        ):
            po.ovarre(
                self.mfile,
                f"Electron-alpha equilibration power density at point {i}",
                f"(pden_electron_alpha_thermal_equilibration_profile_mw{i})",
                self.data.physics.pden_electron_alpha_thermal_equilibration_profile_mw[
                    i
                ],
            )

        for i in range(
            len(self.data.physics.pden_ion_electron_equilibration_profile_mw)
        ):
            po.ovarre(
                self.mfile,
                f"Ion-electron equilibration power density at point {i}",
                f"(pden_ion_electron_equilibration_profile_mw{i})",
                self.data.physics.pden_ion_electron_equilibration_profile_mw[i],
            )

        po.osubhd(self.outfile, "Resistivities:")

        po.ovarre(
            self.outfile,
            "Volume averaged plasma fuel Spitzer resistivity (η) (Ohm m)",
            "(res_plasma_fuel_spitzer_vol_avg)",
            self.data.physics.res_plasma_fuel_spitzer_vol_avg,
        )

        for i in range(len(self.data.physics.res_plasma_fuel_spitzer_profile)):
            po.ovarre(
                self.mfile,
                f"Plasma Spitzer resistivity at point {i}",
                f"(res_plasma_fuel_spitzer_profile{i})",
                self.data.physics.res_plasma_fuel_spitzer_profile[i],
            )
