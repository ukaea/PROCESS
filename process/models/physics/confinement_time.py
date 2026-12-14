"""Confinement time model calculations and definitions."""

import logging
from dataclasses import dataclass

import numpy as np
from scipy.optimize import root_scalar

from process.core import constants
from process.core import process_output as po
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.physics_variables import (
    N_CONFINEMENT_SCALINGS,
    ConfinementMode,
    ConfinementRadiationLossModel,
    ConfinementTimeModel,
    PlasmaIgnitionModel,
)
from process.data_structure.stellarator_variables import StellaratorModel
from process.models.physics.plasma_geometry import PlasmaGeom

logger = logging.getLogger(__name__)


def _plasma_heating_power(
    f_p_alpha_plasma_deposited: float,
    p_alpha_total_mw: float,
    p_non_alpha_charged_mw: float,
    p_plasma_ohmic_mw: float,
) -> float:
    """Return the deposited alpha, non-alpha and Ohmic heating power in MW."""
    return (
        f_p_alpha_plasma_deposited * p_alpha_total_mw
        + p_non_alpha_charged_mw
        + p_plasma_ohmic_mw
    )


def _add_auxiliary_heating(
    p_plasma_heating_mw: float, p_hcd_injected_total_mw: float
) -> float:
    """Add the injected auxiliary heating power in MW."""
    return p_plasma_heating_mw + p_hcd_injected_total_mw


def _floor_loss_power(p_plasma_loss_mw: float) -> float:
    """Apply the 1 kW lower bound to the loss power in MW."""
    return max(p_plasma_loss_mw, 1.0e-3)


def _loss_power_after_radiation(
    p_plasma_heating_mw: float, pden_radiation_mw: float, vol_plasma: float
) -> float:
    """Subtract the resolved radiation density times the volume and floor the loss."""
    return _floor_loss_power(p_plasma_heating_mw - pden_radiation_mw * vol_plasma)


def _scaling_density_and_current(
    nd_plasma_electron_line: float,
    nd_plasma_electrons_vol_avg: float,
    plasma_current: float,
) -> tuple[float, float, float, float]:
    """Return scaled line densities (10²⁰, 10¹⁹ /m³), volume density and current (MA)."""
    return (
        nd_plasma_electron_line * 1.0e-20,
        nd_plasma_electron_line * 1.0e-19,
        nd_plasma_electrons_vol_avg / 1.0e20,
        plasma_current / 1.0e6,
    )


def _minimum_iter_89_confinement_time(t_iter_89p: float, t_iter_89_0: float) -> float:
    """Return the smaller of the ITER 89 power and offset-linear predictions."""
    return min(t_iter_89p, t_iter_89_0)


def _hybrid_prefers_petty08(aspect: float) -> bool:
    """Test the high-aspect-ratio limit of the Menard hybrid law."""
    return (1.0e0 / aspect) <= 0.4e0


def _hybrid_prefers_nstx(aspect: float) -> bool:
    """Test the low-aspect-ratio limit of the Menard hybrid law."""
    return (1.0e0 / aspect) >= 0.6e0


def _hybrid_nstx_weight(aspect: float) -> float:
    """Return the NSTX weight of the linear interpolation in inverse aspect ratio."""
    return ((1.0e0 / aspect) - 0.4e0) / (0.6e0 - 0.4e0)


def _hybrid_petty08_weight(aspect: float) -> float:
    """Return the Petty08 weight of the linear interpolation in inverse aspect ratio."""
    return (0.6e0 - (1.0e0 / aspect)) / (0.6e0 - 0.4e0)


def _apply_confinement_factor(factor: float, t_confinement: float) -> float:
    """Multiply a confinement time in seconds by a dimensionless factor."""
    return factor * t_confinement


def _sum_hybrid_contributions(
    t_nstx_weighted: float, t_petty08_weighted: float
) -> float:
    """Add the two weighted confinement times in seconds."""
    return t_nstx_weighted + t_petty08_weighted


def _equivalent_h_factor(t_corrected: float, t_alternative_scaling: float) -> float:
    """Return the H-factor reproducing the corrected time under another loss power."""
    return t_corrected / t_alternative_scaling


def _transport_and_global_confinement(
    eden_plasma_ions_thermal_vol_avg: float,
    eden_plasma_electrons_thermal_vol_avg: float,
    t_ion_energy_confinement: float,
    t_electron_energy_confinement: float,
) -> tuple[float, float, float]:
    """Return ion and electron transport losses (MW/m³) and the global time (s)."""
    # Transport losses are the ion and electron thermal energies per volume divided
    # by their confinement times. The thermal energy densities are in J/m³.
    pden_ion_transport_loss_mw = (
        eden_plasma_ions_thermal_vol_avg / t_ion_energy_confinement
    ) / 1e6  # Convert from W/m³ to MW/m³
    pden_electron_transport_loss_mw = (
        eden_plasma_electrons_thermal_vol_avg / t_electron_energy_confinement
    ) / 1e6  # Convert from W/m³ to MW/m³

    ratio = eden_plasma_ions_thermal_vol_avg / eden_plasma_electrons_thermal_vol_avg
    t_energy_confinement = (ratio + 1.0e0) / (
        ratio / t_ion_energy_confinement + 1.0e0 / t_electron_energy_confinement
    )
    return (
        pden_ion_transport_loss_mw,
        pden_electron_transport_loss_mw,
        t_energy_confinement,
    )


def _beta_energy_confinement(e_plasma_beta: float, p_plasma_loss_mw: float) -> float:
    """Return the time (s) from beta-derived stored energy (J) and loss power (MW)."""
    return (e_plasma_beta / 1e6) / p_plasma_loss_mw


def _calculate_double_and_triple_product(
    nd_plasma_electrons_vol_avg: float,
    temp_plasma_electrons_vol_avg_kev: float,
    t_energy_confinement: float,
) -> tuple[float, float]:
    """Return the plasma double (s/m³) and triple (keV s/m³) products.

    Parameters
    ----------
    nd_plasma_electrons_vol_avg :
        Volume averaged electron density [m⁻³].
    temp_plasma_electrons_vol_avg_kev :
        Volume averaged electron temperature [keV].
    t_energy_confinement :
        Energy confinement time [s].
    """
    ntau = t_energy_confinement * nd_plasma_electrons_vol_avg
    nTtau = ntau * temp_plasma_electrons_vol_avg_kev
    return ntau, nTtau


def _power_balance_residual(
    pden_electron_transport_loss_mw: float,
    pden_ion_transport_loss_mw: float,
    f_p_alpha_plasma_deposited: float,
    pden_alpha_total_vol_avg_mw: float,
    pden_non_alpha_charged_mw: float,
    pden_plasma_ohmic_mw: float,
) -> float:
    """Return the transport minus fusion and Ohmic heating density (MW/m³)."""
    return (
        pden_electron_transport_loss_mw
        + pden_ion_transport_loss_mw
        - f_p_alpha_plasma_deposited * pden_alpha_total_vol_avg_mw
        - pden_non_alpha_charged_mw
        - pden_plasma_ohmic_mw
    )


def _subtract_auxiliary_power_density(
    residual: float, p_hcd_injected_total_mw: float, vol_plasma: float
) -> float:
    """Subtract injected heating power per unit volume from the residual (MW/m³)."""
    return residual - (p_hcd_injected_total_mw / vol_plasma)


def _add_radiation_power_density(residual: float, pden_radiation_mw: float) -> float:
    """Add the resolved radiation power density to the residual (MW/m³)."""
    return residual + pden_radiation_mw


@dataclass(slots=True, frozen=True)
class ConfinementTimeData:
    """Dataclass to hold confinement time model calculation parameters."""

    pden_electron_transport_loss_mw: float
    """Electron transport loss power density in MW."""
    pden_ion_transport_loss_mw: float
    """Ion transport loss power density in MW."""
    t_electron_energy_confinement: float
    """Electron energy confinement time in seconds."""
    t_ion_energy_confinement: float
    """Ion energy confinement time in seconds."""
    t_plasma_energy_confinement: float
    """Plasma energy confinement time in seconds."""
    p_plasma_loss_mw: float
    """Total plasma loss power in MW."""
    hfact_full_radiation: float
    """Full radiation corrected H factor on energy confinement times"""
    hfact_core_radiation: float
    """Core radiation corrected H factor on energy confinement times"""
    hfact_no_radiation: float
    """No radiation corrected H factor on energy confinement times"""


class PlasmaConfinementTime(Model):
    """Class to calculate plasma confinement time using various empirical scaling laws"""

    def __init__(self):
        self.outfile = constants.NOUT
        self.mfile = constants.MFILE

    def output(self):
        """PlasmaConfinementTime model doesn't have any output"""

    def run(self):
        """PlasmaConfinementTime model doesn't need to be run"""

    def calculate_confinement_time(  # noqa: PLR0917
        self,
        m_fuel_amu: float,
        p_alpha_total_mw: float,
        aspect: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electrons_vol_avg: float,
        nd_plasma_electron_line: float,
        eps: float,
        hfact: float,
        i_confinement_time: int,
        i_plasma_ignited: int,
        kappa: float,
        kappa95: float,
        p_non_alpha_charged_mw: float,
        p_hcd_injected_total_mw: float,
        plasma_current: float,
        pden_plasma_core_rad_reduced_vol_avg_mw: float,
        rmajor: float,
        rminor: float,
        temp_plasma_electron_density_weighted_kev: float,
        q95: float,
        qstar: float,
        vol_plasma: float,
        zeff: float,
        eden_plasma_electrons_thermal_vol_avg: float,
        eden_plasma_ions_thermal_vol_avg: float,
    ) -> ConfinementTimeData:
        """Calculate the confinement times and the transport power loss terms.

        Parameters
        ----------
        m_fuel_amu :
            Average mass of fuel [amu].
        p_alpha_total_mw :
            Alpha particle power [MW].
        aspect :
            Aspect ratio [-].
        b_plasma_toroidal_on_axis :
            Toroidal field on axis [T].
        nd_plasma_electrons_vol_avg :
            Volume averaged electron density [/m³].
        nd_plasma_electron_line :
            Line-averaged electron density [/m³].
        eps :
            Inverse aspect ratio [-].
        hfact :
            H factor on energy confinement scalings [-].
        i_confinement_time :
            Switch for energy confinement scaling to use [-].
        i_plasma_ignited :
            Switch for ignited calculation [-].
        kappa :
            Plasma elongation [-].
        kappa95 :
            Plasma elongation at 95% surface [-].
        p_non_alpha_charged_mw :
            Non-alpha charged particle fusion power [MW].
        p_hcd_injected_total_mw :
            Auxiliary power to ions and electrons [MW].
        plasma_current :
            Plasma current [A].
        pden_plasma_core_rad_reduced_vol_avg_mw :
            Total reduced core radiation power [MW/m³].
        q95 :
            Edge safety factor (tokamaks), or rotational transform iotabar
            (stellarators) [-].
        qstar :
            Equivalent cylindrical edge safety factor [-].
        rmajor :
            Plasma major radius [m].
        rminor :
            Plasma minor radius [m].
        temp_plasma_electron_density_weighted_kev :
            Density weighted average electron temperature [keV].
        vol_plasma :
            Plasma volume [m³].
        zeff :
            Plasma effective charge [-].
        eden_plasma_electrons_thermal_vol_avg :
            Volume averaged electron thermal energy density [J/m³].
        eden_plasma_ions_thermal_vol_avg :
            Volume averaged ion thermal energy density [J/m³].

        Returns
        -------
        ConfinementTimeData
            Dataclass containing confinement time model calculation parameters.

        Raises
        ------
        ProcessValueError
            If an illegal value is provided for i_confinement_time or i_rad_loss.

        """
        # ========================================================================

        # Calculate heating power (MW)
        p_plasma_heating_mw = _plasma_heating_power(
            self.data.physics.f_p_alpha_plasma_deposited,
            p_alpha_total_mw,
            p_non_alpha_charged_mw,
            self.data.physics.p_plasma_ohmic_mw,
        )

        # If the device is not ignited, add the injected auxiliary power
        if PlasmaIgnitionModel(i_plasma_ignited) == PlasmaIgnitionModel.NON_IGNITED:
            p_plasma_heating_mw = _add_auxiliary_heating(
                p_plasma_heating_mw, p_hcd_injected_total_mw
            )

        p_plasma_loss_full_radiation_mw = _loss_power_after_radiation(
            p_plasma_heating_mw, self.data.physics.pden_plasma_rad_vol_avg_mw, vol_plasma
        )
        p_plasma_loss_core_radiation_mw = _loss_power_after_radiation(
            p_plasma_heating_mw, pden_plasma_core_rad_reduced_vol_avg_mw, vol_plasma
        )
        p_plasma_loss_no_radiation_mw = _floor_loss_power(p_plasma_heating_mw)

        # Include the radiation as a loss term based on radiation model
        match ConfinementRadiationLossModel(int(self.data.physics.i_rad_loss)):
            case ConfinementRadiationLossModel.FULL_RADIATION:
                p_plasma_loss_mw = p_plasma_loss_full_radiation_mw
            case ConfinementRadiationLossModel.REDUCED_CORE_ONLY:
                p_plasma_loss_mw = p_plasma_loss_core_radiation_mw
            case ConfinementRadiationLossModel.NO_RADIATION:
                p_plasma_loss_mw = p_plasma_loss_no_radiation_mw
            case _:
                raise ProcessValueError(
                    "Illegal value for i_rad_loss",
                    i_rad_loss=self.data.physics.i_rad_loss,
                )

        # ========================================================================

        (nd_plasma_electron_line_20, nd_plasma_electron_line_19, n20, cur_plasma_ma) = (
            _scaling_density_and_current(
                nd_plasma_electron_line, nd_plasma_electrons_vol_avg, plasma_current
            )
        )

        # Separatrix kappa defined with plasma volume for IPB scalings
        # Updated version of kappa used by the IPB98 scalings correction in:

        # Otto Kardaun, N. K. Thomsen, and Alexander Chudnovskiy,
        # “Corrections to a sequence of papers in Nuclear Fusion,” Nuclear Fusion,
        # vol. 48, no. 9, pp. 099801099801, Aug. 2008,
        # doi: https://doi.org/10.1088/0029-5515/48/9/099801.

        self.data.physics.kappa_ipb = PlasmaGeom.calculate_iter_physics_basis_elongation(
            vol_plasma=vol_plasma, rmajor=rmajor, rminor=rminor
        )

        # Calling adapter: resolve the scaling on each evaluation, reading only
        # the model inputs required by the selected law.
        def scaling_time(p_plasma_loss_mw: float) -> float:
            match ConfinementTimeModel(i_confinement_time):
                # ====================================================================

                # User defined confinement time
                case ConfinementTimeModel.USER_INPUT:
                    # t_electron_energy_confinement is an input
                    t_global_confinement_scaling = self.data.physics.tauee_in

                # ====================================================================

                # Neo-Alcator(NA) OH scaling
                case ConfinementTimeModel.NEO_ALCATOR:
                    # t_electron_energy_confinement is an input
                    t_global_confinement_scaling = self.neo_alcator_confinement_time(
                        n20, rminor, rmajor, qstar
                    )

                # ====================================================================

                # "Mirnov"-like scaling (H-mode)
                case ConfinementTimeModel.MIRNOV:  # Mirnov scaling (H-mode)
                    t_global_confinement_scaling = self.mirnov_confinement_time(
                        rminor, kappa95, cur_plasma_ma
                    )

                # ====================================================================

                # Merezhkin-Mukhovatov (MM) OH/L-mode scaling
                case ConfinementTimeModel.MEREZHKIN_MUHKOVATOV:
                    t_global_confinement_scaling = (
                        self.merezhkin_muhkovatov_confinement_time(
                            rmajor,
                            rminor,
                            kappa95,
                            qstar,
                            nd_plasma_electron_line_20,
                            m_fuel_amu,
                            temp_plasma_electron_density_weighted_kev,
                        )
                    )

                # ====================================================================

                # Shimomura (S) optimized H-mode scaling
                case ConfinementTimeModel.SHIMOMURA:
                    t_global_confinement_scaling = self.shimomura_confinement_time(
                        rmajor, rminor, b_plasma_toroidal_on_axis, kappa95, m_fuel_amu
                    )

                # ====================================================================

                # Kaye-Goldston scaling (L-mode)
                case ConfinementTimeModel.KAYE_GOLDSTON:
                    t_global_confinement_scaling = self.kaye_goldston_confinement_time(
                        cur_plasma_ma,
                        rmajor,
                        rminor,
                        kappa,
                        nd_plasma_electron_line_20,
                        b_plasma_toroidal_on_axis,
                        m_fuel_amu,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # ITER Power scaling - ITER 89-P (L-mode)
                case ConfinementTimeModel.ITER_89P:
                    t_global_confinement_scaling = self.iter_89p_confinement_time(
                        cur_plasma_ma,
                        rmajor,
                        rminor,
                        kappa,
                        nd_plasma_electron_line_20,
                        b_plasma_toroidal_on_axis,
                        m_fuel_amu,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # ITER Offset linear scaling - ITER 89-O (L-mode)
                case ConfinementTimeModel.ITER_89_0:
                    t_global_confinement_scaling = self.iter_89_0_confinement_time(
                        cur_plasma_ma,
                        rmajor,
                        rminor,
                        kappa,
                        nd_plasma_electron_line_20,
                        b_plasma_toroidal_on_axis,
                        m_fuel_amu,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Rebut-Lallia offset linear scaling (L-mode)
                case ConfinementTimeModel.REBUT_LALLIA:
                    t_global_confinement_scaling = self.rebut_lallia_confinement_time(
                        rminor,
                        rmajor,
                        kappa,
                        m_fuel_amu,
                        cur_plasma_ma,
                        zeff,
                        nd_plasma_electron_line_20,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Goldston scaling (L-mode)
                case ConfinementTimeModel.GOLDSTON:  # Goldston scaling (L-mode)
                    t_global_confinement_scaling = self.goldston_confinement_time(
                        cur_plasma_ma,
                        rmajor,
                        rminor,
                        kappa95,
                        m_fuel_amu,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # T-10 scaling (L-mode)
                case ConfinementTimeModel.T_10:
                    t_global_confinement_scaling = self.t10_confinement_time(
                        nd_plasma_electron_line_20,
                        rmajor,
                        qstar,
                        b_plasma_toroidal_on_axis,
                        rminor,
                        kappa95,
                        p_plasma_loss_mw,
                        zeff,
                        cur_plasma_ma,
                    )

                # ====================================================================

                # JAERI / Odajima-Shimomura L-mode scaling
                case ConfinementTimeModel.JAERI:  # JAERI scaling
                    t_global_confinement_scaling = self.jaeri_confinement_time(
                        kappa95,
                        rminor,
                        m_fuel_amu,
                        n20,
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        rmajor,
                        qstar,
                        zeff,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Kaye "big"  L-mode scaling (based only on big tokamak data)
                case ConfinementTimeModel.KAYE_BIG:
                    t_global_confinement_scaling = self.kaye_big_confinement_time(
                        rmajor,
                        rminor,
                        b_plasma_toroidal_on_axis,
                        kappa95,
                        cur_plasma_ma,
                        n20,
                        m_fuel_amu,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # ITER H90-P H-mode scaling
                case ConfinementTimeModel.ITER_H90_P:
                    t_global_confinement_scaling = self.iter_h90_p_confinement_time(
                        cur_plasma_ma,
                        rmajor,
                        rminor,
                        kappa,
                        nd_plasma_electron_line_20,
                        b_plasma_toroidal_on_axis,
                        m_fuel_amu,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Minimum of ITER 89-P and ITER 89-O
                case ConfinementTimeModel.MINIMUM_OF_ITER_89P_AND_ITER_89_0:
                    t_global_confinement_scaling = _minimum_iter_89_confinement_time(
                        self.iter_89p_confinement_time(
                            cur_plasma_ma,
                            rmajor,
                            rminor,
                            kappa,
                            nd_plasma_electron_line_20,
                            b_plasma_toroidal_on_axis,
                            m_fuel_amu,
                            p_plasma_loss_mw,
                        ),
                        self.iter_89_0_confinement_time(
                            cur_plasma_ma,
                            rmajor,
                            rminor,
                            kappa,
                            nd_plasma_electron_line_20,
                            b_plasma_toroidal_on_axis,
                            m_fuel_amu,
                            p_plasma_loss_mw,
                        ),
                    )

                # ====================================================================

                # Riedel scaling (L-mode)
                case ConfinementTimeModel.RIEDEL_L:
                    t_global_confinement_scaling = self.riedel_l_confinement_time(
                        cur_plasma_ma,
                        rmajor,
                        rminor,
                        kappa95,
                        nd_plasma_electron_line_20,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Christiansen et al scaling (L-mode)
                case ConfinementTimeModel.CHRISTIANSEN:
                    t_global_confinement_scaling = self.christiansen_confinement_time(
                        cur_plasma_ma,
                        rmajor,
                        rminor,
                        kappa95,
                        nd_plasma_electron_line_20,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                        m_fuel_amu,
                    )

                # ====================================================================

                # Lackner-Gottardi scaling (L-mode)
                case ConfinementTimeModel.LACKNER_GOTTARDI:
                    t_global_confinement_scaling = (
                        self.lackner_gottardi_confinement_time(
                            cur_plasma_ma,
                            rmajor,
                            rminor,
                            kappa95,
                            nd_plasma_electron_line_20,
                            b_plasma_toroidal_on_axis,
                            p_plasma_loss_mw,
                        )
                    )

                # ====================================================================

                # Neo-Kaye scaling (L-mode)
                case ConfinementTimeModel.NEO_KAYE:
                    t_global_confinement_scaling = self.neo_kaye_confinement_time(
                        cur_plasma_ma,
                        rmajor,
                        rminor,
                        kappa95,
                        nd_plasma_electron_line_20,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Riedel scaling (H-mode)
                case ConfinementTimeModel.RIEDEL_H:
                    t_global_confinement_scaling = self.riedel_h_confinement_time(
                        cur_plasma_ma,
                        rmajor,
                        rminor,
                        kappa95,
                        nd_plasma_electron_line_20,
                        b_plasma_toroidal_on_axis,
                        m_fuel_amu,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Amended version of ITER H90-P law
                case ConfinementTimeModel.ITER_H90_P_AMENDED:
                    t_global_confinement_scaling = (
                        self.iter_h90_p_amended_confinement_time(
                            cur_plasma_ma,
                            b_plasma_toroidal_on_axis,
                            m_fuel_amu,
                            rmajor,
                            p_plasma_loss_mw,
                            kappa,
                        )
                    )

                # ====================================================================

                # Sudo et al. scaling (stellarators/heliotron)
                case ConfinementTimeModel.SUDO_ET_AL:
                    t_global_confinement_scaling = self.sudo_et_al_confinement_time(
                        rmajor,
                        rminor,
                        nd_plasma_electron_line_20,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Gyro-reduced Bohm scaling
                case ConfinementTimeModel.GYRO_REDUCED_BOHM:
                    t_global_confinement_scaling = (
                        self.gyro_reduced_bohm_confinement_time(
                            b_plasma_toroidal_on_axis,
                            nd_plasma_electron_line_20,
                            p_plasma_loss_mw,
                            rminor,
                            rmajor,
                        )
                    )

                # ====================================================================

                # Lackner-Gottardi stellarator scaling
                case ConfinementTimeModel.LACKNER_GOTTARDI_STELLARATOR:
                    t_global_confinement_scaling = (
                        self.lackner_gottardi_stellarator_confinement_time(
                            rmajor,
                            rminor,
                            nd_plasma_electron_line_20,
                            b_plasma_toroidal_on_axis,
                            p_plasma_loss_mw,
                            q95,
                        )
                    )

                # ====================================================================

                # ITER_93 ELM-free H-mode scaling
                case ConfinementTimeModel.ITER_93H:
                    t_global_confinement_scaling = self.iter_93h_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                        m_fuel_amu,
                        rmajor,
                        nd_plasma_electron_line_20,
                        aspect,
                        kappa,
                    )

                # ====================================================================

                # ELM-free: ITERH-97P
                case ConfinementTimeModel.ITER_H97P:
                    t_global_confinement_scaling = self.iter_h97p_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                        nd_plasma_electron_line_19,
                        rmajor,
                        aspect,
                        kappa,
                        m_fuel_amu,
                    )

                # ====================================================================

                # ELMy: ITERH-97P(y)
                case ConfinementTimeModel.ITER_H97P_ELMY:
                    t_global_confinement_scaling = self.iter_h97p_elmy_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                        nd_plasma_electron_line_19,
                        rmajor,
                        aspect,
                        kappa,
                        m_fuel_amu,
                    )

                # ====================================================================

                # ITER-96P (= ITER-97L) L-mode scaling
                case ConfinementTimeModel.ITER_96P:
                    t_global_confinement_scaling = self.iter_96p_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        kappa95,
                        rmajor,
                        aspect,
                        nd_plasma_electron_line_19,
                        m_fuel_amu,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Valovic modified ELMy-H mode scaling
                # WARNING: No reference found; this may not be its real name.
                case ConfinementTimeModel.VALOVIC_ELMY:
                    t_global_confinement_scaling = self.valovic_elmy_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        m_fuel_amu,
                        rmajor,
                        rminor,
                        kappa,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Kaye PPPL Workshop April 1998 L-mode scaling
                # WARNING: No reference found; this may not be its real name.
                case ConfinementTimeModel.KAYE:
                    t_global_confinement_scaling = self.kaye_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        kappa,
                        rmajor,
                        aspect,
                        nd_plasma_electron_line_19,
                        m_fuel_amu,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # ITERH-PB98P(y), ELMy H-mode scaling
                # WARNING: No reference found; this may not be its real name.
                case ConfinementTimeModel.ITER_PB98P_Y:
                    t_global_confinement_scaling = self.iter_pb98py_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        p_plasma_loss_mw,
                        rmajor,
                        self.data.physics.kappa_ipb,
                        aspect,
                        m_fuel_amu,
                    )

                # ====================================================================

                # IPB98(y), ELMy H-mode scaling
                case ConfinementTimeModel.IPB98_Y:
                    t_global_confinement_scaling = self.iter_ipb98y_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        p_plasma_loss_mw,
                        rmajor,
                        kappa,
                        aspect,
                        m_fuel_amu,
                    )

                # ====================================================================

                # IPB98(y,1), ELMy H-mode scaling
                case ConfinementTimeModel.ITER_IPB98Y1:
                    t_global_confinement_scaling = self.iter_ipb98y1_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        p_plasma_loss_mw,
                        rmajor,
                        self.data.physics.kappa_ipb,
                        aspect,
                        m_fuel_amu,
                    )

                # ====================================================================

                # IPB98(y,2), ELMy H-mode scaling
                case ConfinementTimeModel.ITER_IPB98Y2:
                    t_global_confinement_scaling = self.iter_ipb98y2_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        p_plasma_loss_mw,
                        rmajor,
                        self.data.physics.kappa_ipb,
                        aspect,
                        m_fuel_amu,
                    )

                # ====================================================================

                # IPB98(y,3), ELMy H-mode scaling
                case ConfinementTimeModel.ITER_IPB98Y3:
                    t_global_confinement_scaling = self.iter_ipb98y3_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        p_plasma_loss_mw,
                        rmajor,
                        self.data.physics.kappa_ipb,
                        aspect,
                        m_fuel_amu,
                    )

                # ====================================================================

                # IPB98(y,4), ELMy H-mode scaling
                case ConfinementTimeModel.ITER_IPB98Y4:
                    t_global_confinement_scaling = self.iter_ipb98y4_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        p_plasma_loss_mw,
                        rmajor,
                        self.data.physics.kappa_ipb,
                        aspect,
                        m_fuel_amu,
                    )

                # ====================================================================

                # ISS95 stellarator scaling
                case ConfinementTimeModel.ISS95_STELLARATOR:
                    # dummy argument q95 is actual argument iotabar for stellarators
                    iotabar = q95
                    t_global_confinement_scaling = (
                        self.iss95_stellarator_confinement_time(
                            rminor,
                            rmajor,
                            nd_plasma_electron_line_19,
                            b_plasma_toroidal_on_axis,
                            p_plasma_loss_mw,
                            iotabar,
                        )
                    )

                # ====================================================================

                # ISS04 stellarator scaling
                case ConfinementTimeModel.ISS04_STELLARATOR:
                    # dummy argument q95 is actual argument iotabar for stellarators
                    iotabar = q95
                    t_global_confinement_scaling = (
                        self.iss04_stellarator_confinement_time(
                            rminor,
                            rmajor,
                            nd_plasma_electron_line_19,
                            b_plasma_toroidal_on_axis,
                            p_plasma_loss_mw,
                            iotabar,
                        )
                    )

                # ====================================================================

                # DS03 beta-independent H-mode scaling
                case ConfinementTimeModel.DS03:
                    t_global_confinement_scaling = self.ds03_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        p_plasma_loss_mw,
                        rmajor,
                        kappa95,
                        aspect,
                        m_fuel_amu,
                    )

                # ====================================================================

                #  Murari "Non-power law" scaling
                case ConfinementTimeModel.MURARI:
                    t_global_confinement_scaling = self.murari_confinement_time(
                        cur_plasma_ma,
                        rmajor,
                        self.data.physics.kappa_ipb,
                        nd_plasma_electron_line_19,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Petty08, beta independent dimensionless scaling
                case ConfinementTimeModel.PETTY08:
                    t_global_confinement_scaling = self.petty08_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        p_plasma_loss_mw,
                        rmajor,
                        self.data.physics.kappa_ipb,
                        aspect,
                    )

                # ====================================================================

                # Lang high density relevant confinement scaling
                case ConfinementTimeModel.LANG_HIGH_DENSITY:
                    t_global_confinement_scaling = (
                        self.lang_high_density_confinement_time(
                            plasma_current,
                            b_plasma_toroidal_on_axis,
                            nd_plasma_electron_line,
                            p_plasma_loss_mw,
                            rmajor,
                            rminor,
                            q95,
                            qstar,
                            aspect,
                            m_fuel_amu,
                            self.data.physics.kappa_ipb,
                        )
                    )

                # ====================================================================

                # Hubbard 2017 I-mode confinement time scaling - nominal
                case ConfinementTimeModel.HUBBARD_NOMINAL:
                    t_global_confinement_scaling = self.hubbard_nominal_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_20,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Hubbard 2017 I-mode confinement time scaling - lower
                case ConfinementTimeModel.HUBBARD_LOWER:
                    t_global_confinement_scaling = self.hubbard_lower_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_20,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Hubbard 2017 I-mode confinement time scaling - upper
                case ConfinementTimeModel.HUBBARD_UPPER:
                    t_global_confinement_scaling = self.hubbard_upper_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_20,
                        p_plasma_loss_mw,
                    )

                # ====================================================================

                # Menard NSTX, ELMy H-mode scaling
                case ConfinementTimeModel.MENARD_NSTX:
                    t_global_confinement_scaling = self.menard_nstx_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        p_plasma_loss_mw,
                        rmajor,
                        self.data.physics.kappa_ipb,
                        aspect,
                        m_fuel_amu,
                    )

                # ====================================================================

                # Menard NSTX-Petty08 Hybrid
                case ConfinementTimeModel.MENARD_NSTX_PETTY08_HYBRID:
                    t_global_confinement_scaling = (
                        self.menard_nstx_petty08_hybrid_confinement_time(
                            cur_plasma_ma,
                            b_plasma_toroidal_on_axis,
                            nd_plasma_electron_line_19,
                            p_plasma_loss_mw,
                            rmajor,
                            self.data.physics.kappa_ipb,
                            aspect,
                            m_fuel_amu,
                        )
                    )

                # ====================================================================

                # NSTX gyro-Bohm (Buxton)
                case ConfinementTimeModel.NSTX_GYRO_BOHM:
                    t_global_confinement_scaling = self.nstx_gyro_bohm_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                        rmajor,
                        nd_plasma_electron_line_20,
                    )

                # ====================================================================

                # ITPA20 H-mode scaling
                case ConfinementTimeModel.ITPA20:
                    t_global_confinement_scaling = self.itpa20_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        nd_plasma_electron_line_19,
                        p_plasma_loss_mw,
                        rmajor,
                        self.data.physics.triang,
                        self.data.physics.kappa_ipb,
                        eps,
                        self.data.physics.m_ions_total_amu,
                    )

                # ====================================================================

                # ITPA20-IL confinement time scaling
                case ConfinementTimeModel.ITPA20_IL:
                    t_global_confinement_scaling = self.itpa20_il_confinement_time(
                        cur_plasma_ma,
                        b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw,
                        nd_plasma_electron_line_19,
                        self.data.physics.m_ions_total_amu,
                        rmajor,
                        self.data.physics.triang,
                        self.data.physics.kappa_ipb,
                    )

                # ====================================================================
                # NCST spherical tokamak L-mode confinement time scaling
                case ConfinementTimeModel.NCST:
                    t_global_confinement_scaling = self.ncst_confinement_time(
                        cur_plasma_ma=cur_plasma_ma,
                        b_plasma_toroidal_on_axis=b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw=p_plasma_loss_mw,
                        nd_plasma_electron_line_19=nd_plasma_electron_line_19,
                    )

                # ====================================================================

                # Paz-Soldan negative triangularity confinement time scaling
                case ConfinementTimeModel.PAZ_SOLDAN_NT:
                    t_global_confinement_scaling = self.paz_soldan_nt_confinement_time(
                        cur_plasma_ma=cur_plasma_ma,
                        b_plasma_toroidal_on_axis=b_plasma_toroidal_on_axis,
                        p_plasma_loss_mw=p_plasma_loss_mw,
                        nd_plasma_electron_line_19=nd_plasma_electron_line_19,
                    )

                # ====================================================================

                case _:
                    raise ProcessValueError(
                        "Illegal value for i_confinement_time",
                        i_confinement_time=i_confinement_time,
                    )

            return t_global_confinement_scaling

        t_global_confinement_scaling = scaling_time(p_plasma_loss_mw)

        def equivalent_h_factor(loss_power_mw: float) -> float:
            # Equal powers do not need a second scaling evaluation.
            if loss_power_mw == p_plasma_loss_mw:
                return hfact
            return _equivalent_h_factor(
                _apply_confinement_factor(hfact, t_global_confinement_scaling),
                scaling_time(loss_power_mw),
            )

        hfact_full_radiation = equivalent_h_factor(p_plasma_loss_full_radiation_mw)
        hfact_core_radiation = equivalent_h_factor(p_plasma_loss_core_radiation_mw)
        hfact_no_radiation = equivalent_h_factor(p_plasma_loss_no_radiation_mw)

        # Apply H-factor correction to chosen scaling
        t_electron_energy_confinement = _apply_confinement_factor(
            hfact, t_global_confinement_scaling
        )
        t_ion_energy_confinement = t_electron_energy_confinement

        (
            pden_ion_transport_loss_mw,
            pden_electron_transport_loss_mw,
            t_energy_confinement,
        ) = _transport_and_global_confinement(
            eden_plasma_ions_thermal_vol_avg,
            eden_plasma_electrons_thermal_vol_avg,
            t_ion_energy_confinement,
            t_electron_energy_confinement,
        )

        # For comparison directly calculate the confinement time from the stored energy
        # calculated from the total plasma beta and the loss power used above.
        self.data.physics.t_energy_confinement_beta = _beta_energy_confinement(
            self.data.physics.e_plasma_beta, p_plasma_loss_mw
        )

        return ConfinementTimeData(
            pden_electron_transport_loss_mw=pden_electron_transport_loss_mw,
            pden_ion_transport_loss_mw=pden_ion_transport_loss_mw,
            t_electron_energy_confinement=t_electron_energy_confinement,
            t_ion_energy_confinement=t_ion_energy_confinement,
            t_plasma_energy_confinement=t_energy_confinement,
            p_plasma_loss_mw=p_plasma_loss_mw,
            hfact_full_radiation=hfact_full_radiation,
            hfact_core_radiation=hfact_core_radiation,
            hfact_no_radiation=hfact_no_radiation,
        )

    @staticmethod
    def calculate_double_and_triple_product(
        nd_plasma_electrons_vol_avg: float,
        temp_plasma_electrons_vol_avg_kev: float,
        t_energy_confinement: float,
    ) -> tuple[float, float]:
        """Return the plasma double and triple products."""
        return _calculate_double_and_triple_product(
            nd_plasma_electrons_vol_avg,
            temp_plasma_electrons_vol_avg_kev,
            t_energy_confinement,
        )

    def find_other_h_factors(self, i_confinement_time: int) -> float:
        """Function to find H-factor for the equivalent confinement time in other
        scalings.

        Parameters
        ----------
        i_confinement_time : int
            Index of the confinement time scaling to use.

        Returns
        -------
        float
            The calculated H-factor.

        """

        def fhz(hfact: float) -> float:
            """Function used to find power balance.

            Parameters
            ----------
            hfact :
                H-factor to be used in the calculation.


            Returns
            -------
            :
                The difference between the calculated power and the required power for
                balance.

            """
            confinement_time_data = self.calculate_confinement_time(
                m_fuel_amu=self.data.physics.m_fuel_amu,
                p_alpha_total_mw=self.data.physics.p_alpha_total_mw,
                aspect=self.data.physics.aspect,
                b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
                nd_plasma_electrons_vol_avg=self.data.physics.nd_plasma_electrons_vol_avg,
                nd_plasma_electron_line=self.data.physics.nd_plasma_electron_line,
                eps=self.data.physics.eps,
                hfact=hfact,
                i_confinement_time=i_confinement_time,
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

            # At power balance, fhz is zero.
            fhz_value = _power_balance_residual(
                confinement_time_data.pden_electron_transport_loss_mw,
                confinement_time_data.pden_ion_transport_loss_mw,
                self.data.physics.f_p_alpha_plasma_deposited,
                self.data.physics.pden_alpha_total_vol_avg_mw,
                self.data.physics.pden_non_alpha_charged_mw,
                self.data.physics.pden_plasma_ohmic_mw,
            )

            # Take into account whether injected power is included in tau_e calculation
            # (i.e. whether device is ignited)
            if (
                PlasmaIgnitionModel(self.data.physics.i_plasma_ignited)
                == PlasmaIgnitionModel.NON_IGNITED
            ):
                fhz_value = _subtract_auxiliary_power_density(
                    fhz_value,
                    self.data.current_drive.p_hcd_injected_total_mw,
                    self.data.physics.vol_plasma,
                )

            # Include the radiation power if requested
            match ConfinementRadiationLossModel(self.data.physics.i_rad_loss):
                case ConfinementRadiationLossModel.FULL_RADIATION:
                    fhz_value = _add_radiation_power_density(
                        fhz_value, self.data.physics.pden_plasma_rad_vol_avg_mw
                    )
                case ConfinementRadiationLossModel.REDUCED_CORE_ONLY:
                    fhz_value = _add_radiation_power_density(
                        fhz_value,
                        self.data.physics.pden_plasma_core_rad_reduced_vol_avg_mw,
                    )

            return fhz_value

        return root_scalar(fhz, bracket=(0.01, 150), xtol=0.001).root

    def output_confinement_time_info(self):
        """Output confinement time information to the outfile.

        This method writes out detailed information about plasma energy
        confinement time calculations and scaling laws.
        """
        po.oheadr(self.outfile, "Plasma Energy Confinement")

        if (
            PlasmaIgnitionModel(self.data.physics.i_plasma_ignited)
            == PlasmaIgnitionModel.IGNITED
        ):
            po.ocmmnt(
                self.outfile,
                "Device is assumed to be ignited for the calculation of confinement "
                "time",
            )
            po.oblnkl(self.outfile)

        tauelaw = ConfinementTimeModel(self.data.physics.i_confinement_time).full_name

        po.ocmmnt(self.outfile, f"Confinement scaling law: {tauelaw}")

        po.ovarre(
            self.outfile,
            "Confinement scaling law",
            "(tauelaw)",
            f'"{tauelaw.strip().split(" ")[0]}"',
        )

        po.ovarre(
            self.outfile, "Confinement H factor", "(hfact)", self.data.physics.hfact
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Full radiation corrected H factor",
            "(hfact_full_radiation)",
            self.data.physics.hfact_full_radiation,
        )
        po.ovarre(
            self.outfile,
            "Core radiation corrected H factor",
            "(hfact_core_radiation)",
            self.data.physics.hfact_core_radiation,
        )
        po.ovarre(
            self.outfile,
            "No radiation corrected H factor",
            "(hfact_no_radiation)",
            self.data.physics.hfact_no_radiation,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Global thermal energy confinement time, from scaling (τₑ) (s)",
            "(t_energy_confinement)",
            self.data.physics.t_energy_confinement,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Directly calculated total energy confinement time (τₑᵦ) (s)",
            "(t_energy_confinement_beta)",
            self.data.physics.t_energy_confinement_beta,
            "OP ",
        )
        po.ocmmnt(
            self.outfile,
            "(Total thermal energy derived from total plasma beta / loss power)",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Ion energy confinement time, from scaling (s)",
            "(t_ion_energy_confinement)",
            self.data.physics.t_ion_energy_confinement,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Electron energy confinement time, from scaling (s)",
            "(t_electron_energy_confinement)",
            self.data.physics.t_electron_energy_confinement,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Fusion double product (nτ) (s/m³)",
            "(ntau)",
            self.data.physics.ntau,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Lawson Triple product (nTτ) (keV s/m³)",
            "(nTtau)",
            self.data.physics.nTtau,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Transport loss power assumed in scaling law (MW)",
            "(p_plasma_loss_mw)",
            self.data.physics.p_plasma_loss_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Switch for radiation loss term usage in power balance",
            "(i_rad_loss)",
            self.data.physics.i_rad_loss,
        )
        model = ConfinementRadiationLossModel(self.data.physics.i_rad_loss)

        if model == ConfinementRadiationLossModel.FULL_RADIATION:
            po.ovarre(
                self.outfile,
                "Radiation power subtracted from plasma heating power balance (MW)",
                "",
                self.data.physics.p_plasma_rad_mw,
                "OP ",
            )
        elif model == ConfinementRadiationLossModel.REDUCED_CORE_ONLY:
            po.ovarre(
                self.outfile,
                "Radiation power subtracted from plasma heating power balance (MW)",
                "",
                self.data.physics.p_plasma_core_rad_reduced_mw,
                "OP ",
            )
        else:  # NO_RADIATION
            po.ovarre(
                self.outfile,
                "Radiation power subtracted from plasma heating power balance (MW)",
                "",
                0.0e0,
            )

        po.ocmmnt(self.outfile, f"  (Radiation correction: {model.description})")

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Alpha particle confinement time (τ_α) (s)",  # noqa: RUF001
            "(t_alpha_confinement)",
            self.data.physics.t_alpha_confinement,
            "OP ",
        )
        # Note alpha confinement time is no longer equal to fuel particle
        # confinement time.
        po.ovarre(
            self.outfile,
            "Alpha particle to energy confinement time ratio (τ_α/τₑ)",  # noqa: RUF001
            "(f_t_alpha_energy_confinement)",
            self.data.physics.f_t_alpha_energy_confinement,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Lower limit on f_t_alpha_energy_confinement ((τ_α/τₑ)>)",  # noqa: RUF001
            "(f_t_alpha_energy_confinement_min)",
            self.data.constraints.f_t_alpha_energy_confinement_min,
        )
        po.oblnkl(self.outfile)

        # Plot table of al the H-factor scalings and coparison values
        self.output_confinement_comparison(istell=self.data.stellarator.istell)

    def output_confinement_comparison(self, istell: int):
        """Routine to calculate ignition margin for different confinement scalings and
        equivalent confinement times for H=1.

        This routine calculates the ignition margin at the final point with different
        scalings and outputs the results to a file.

        The output includes:
        - Energy confinement times
        - Required H-factors for power balance

        The routine iterates over a range of confinement times, skipping the first user
        input and a specific index (25). For each confinement time, it calculates
        various parameters related to confinement and ignition using the
        `calculate_confinement_time` method. It then calculates the H-factor for when
        the plasma is ignited using the `find_other_h_factors` method and writes the
        results to the output file.

        Output format:
        - Header: "Energy confinement times, and required H-factors :"
        - Columns: "Scaling law", "Confinement time [s]", "H-factor for power balance"

        Methods used:
        - `calculate_confinement_time`: Calculates confinement-related parameters.
        - `find_other_h_factors`: Calculates the H-factor for a given confinement time.

        Parameters
        ----------
        istell :
            Indicator for stellarator (0 for tokamak, >=1 for stellarator).

        """
        po.oheadr(self.outfile, "Energy confinement times, and required H-factors :")
        po.ocmmnt(
            self.outfile,
            f"{'':>2}{'Scaling law':<27}{'Electron confinement time [s]':<32}"
            f"Equivalent H-factor for",
        )
        po.ocmmnt(self.outfile, f"{'':>38}{'for H = 1':<23}same confinement time")
        po.oblnkl(self.outfile)

        # List of key values for stellarator scalings
        stellarator_scalings = [
            scaling.value
            for scaling in ConfinementTimeModel
            if ConfinementTimeModel(scaling) == ConfinementMode.STELLARATOR
        ]

        # Plot all of the confinement scalings for comparison when H = 1
        # Start from range 1 as the first i_confinement_time is a user input
        # If stellarator, use the stellarator scalings
        for i_confinement_time in (
            range(1, N_CONFINEMENT_SCALINGS)
            if istell == StellaratorModel.DISABLED
            else stellarator_scalings
        ):
            if i_confinement_time == 25:
                continue

            confinement_time_data = self.calculate_confinement_time(
                m_fuel_amu=self.data.physics.m_fuel_amu,
                p_alpha_total_mw=self.data.physics.p_alpha_total_mw,
                aspect=self.data.physics.aspect,
                b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
                nd_plasma_electrons_vol_avg=self.data.physics.nd_plasma_electrons_vol_avg,
                nd_plasma_electron_line=self.data.physics.nd_plasma_electron_line,
                eps=self.data.physics.eps,
                hfact=1.0,
                i_confinement_time=i_confinement_time,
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

            try:
                # Calculate the H-factor for the same confinement time in other scalings
                self.data.physics.hfac[i_confinement_time - 1] = (
                    self.find_other_h_factors(i_confinement_time)
                )
            except ValueError:
                # This is only used for a table in the OUT.DAT so if it fails
                # just write a NaN--its not worth crashing PROCESS over.
                self.data.physics.hfac[i_confinement_time - 1] = np.nan

            scaling_name = ConfinementTimeModel(i_confinement_time).full_name

            po.ocmmnt(
                self.outfile,
                f"{'':>2}{scaling_name:<38}"
                f"{confinement_time_data.t_plasma_energy_confinement:<28.3f}"
                f"{self.data.physics.hfac[i_confinement_time - 1]:.3f}",
            )

        po.oblnkl(self.outfile)
        po.ostars(self.outfile, 110)

    @staticmethod
    def neo_alcator_confinement_time(
        dene20: float, rminor: float, rmajor: float, qstar: float
    ) -> float:
        """Return the confinement time from :func:`_neo_alcator_confinement_time`."""
        return _neo_alcator_confinement_time(dene20, rminor, rmajor, qstar)

    @staticmethod
    def mirnov_confinement_time(
        rminor: float, kappa95: float, cur_plasma_ma: float
    ) -> float:
        """Return the confinement time from :func:`_mirnov_confinement_time`."""
        return _mirnov_confinement_time(rminor, kappa95, cur_plasma_ma)

    @staticmethod
    def merezhkin_muhkovatov_confinement_time(
        rmajor: float,
        rminor: float,
        kappa95: float,
        qstar: float,
        nd_plasma_electron_line_20: float,
        afuel: float,
        ten: float,
    ) -> float:
        """Return the Merezhkin-Muhkovatov confinement time."""
        return _merezhkin_muhkovatov_confinement_time(
            rmajor, rminor, kappa95, qstar, nd_plasma_electron_line_20, afuel, ten
        )

    @staticmethod
    def shimomura_confinement_time(
        rmajor: float,
        rminor: float,
        b_plasma_toroidal_on_axis: float,
        kappa95: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_shimomura_confinement_time`."""
        return _shimomura_confinement_time(
            rmajor, rminor, b_plasma_toroidal_on_axis, kappa95, afuel
        )

    @staticmethod
    def kaye_goldston_confinement_time(
        kappa95: float,
        cur_plasma_ma: float,
        n20: float,
        rmajor: float,
        afuel: float,
        b_plasma_toroidal_on_axis: float,
        rminor: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_kaye_goldston_confinement_time`."""
        return _kaye_goldston_confinement_time(
            kappa95,
            cur_plasma_ma,
            n20,
            rmajor,
            afuel,
            b_plasma_toroidal_on_axis,
            rminor,
            p_plasma_loss_mw,
        )

    @staticmethod
    def iter_89p_confinement_time(
        cur_plasma_ma: float,
        rmajor: float,
        rminor: float,
        kappa: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        afuel: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_89p_confinement_time`."""
        return _iter_89p_confinement_time(
            cur_plasma_ma,
            rmajor,
            rminor,
            kappa,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            afuel,
            p_plasma_loss_mw,
        )

    @staticmethod
    def iter_89_0_confinement_time(
        cur_plasma_ma: float,
        rmajor: float,
        rminor: float,
        kappa: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        afuel: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_89_0_confinement_time`."""
        return _iter_89_0_confinement_time(
            cur_plasma_ma,
            rmajor,
            rminor,
            kappa,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            afuel,
            p_plasma_loss_mw,
        )

    @staticmethod
    def rebut_lallia_confinement_time(
        rminor: float,
        rmajor: float,
        kappa: float,
        afuel: float,
        cur_plasma_ma: float,
        zeff: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_rebut_lallia_confinement_time`."""
        return _rebut_lallia_confinement_time(
            rminor,
            rmajor,
            kappa,
            afuel,
            cur_plasma_ma,
            zeff,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
        )

    @staticmethod
    def goldston_confinement_time(
        cur_plasma_ma: float,
        rmajor: float,
        rminor: float,
        kappa95: float,
        afuel: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_goldston_confinement_time`."""
        return _goldston_confinement_time(
            cur_plasma_ma, rmajor, rminor, kappa95, afuel, p_plasma_loss_mw
        )

    @staticmethod
    def t10_confinement_time(
        nd_plasma_electron_line_20: float,
        rmajor: float,
        qstar: float,
        b_plasma_toroidal_on_axis: float,
        rminor: float,
        kappa95: float,
        p_plasma_loss_mw: float,
        zeff: float,
        cur_plasma_ma: float,
    ) -> float:
        """Return the confinement time from :func:`_t10_confinement_time`."""
        return _t10_confinement_time(
            nd_plasma_electron_line_20,
            rmajor,
            qstar,
            b_plasma_toroidal_on_axis,
            rminor,
            kappa95,
            p_plasma_loss_mw,
            zeff,
            cur_plasma_ma,
        )

    @staticmethod
    def jaeri_confinement_time(
        kappa95: float,
        rminor: float,
        afuel: float,
        n20: float,
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        rmajor: float,
        qstar: float,
        zeff: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_jaeri_confinement_time`."""
        return _jaeri_confinement_time(
            kappa95,
            rminor,
            afuel,
            n20,
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            rmajor,
            qstar,
            zeff,
            p_plasma_loss_mw,
        )

    @staticmethod
    def kaye_big_confinement_time(
        rmajor: float,
        rminor: float,
        b_plasma_toroidal_on_axis: float,
        kappa95: float,
        cur_plasma_ma: float,
        n20: float,
        afuel: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_kaye_big_confinement_time`."""
        return _kaye_big_confinement_time(
            rmajor,
            rminor,
            b_plasma_toroidal_on_axis,
            kappa95,
            cur_plasma_ma,
            n20,
            afuel,
            p_plasma_loss_mw,
        )

    @staticmethod
    def iter_h90_p_confinement_time(
        cur_plasma_ma: float,
        rmajor: float,
        rminor: float,
        kappa: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        afuel: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_h90_p_confinement_time`."""
        return _iter_h90_p_confinement_time(
            cur_plasma_ma,
            rmajor,
            rminor,
            kappa,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            afuel,
            p_plasma_loss_mw,
        )

    @staticmethod
    def riedel_l_confinement_time(
        cur_plasma_ma: float,
        rmajor: float,
        rminor: float,
        kappa95: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_riedel_l_confinement_time`."""
        return _riedel_l_confinement_time(
            cur_plasma_ma,
            rmajor,
            rminor,
            kappa95,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
        )

    @staticmethod
    def christiansen_confinement_time(
        cur_plasma_ma: float,
        rmajor: float,
        rminor: float,
        kappa95: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_christiansen_confinement_time`."""
        return _christiansen_confinement_time(
            cur_plasma_ma,
            rmajor,
            rminor,
            kappa95,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            afuel,
        )

    @staticmethod
    def lackner_gottardi_confinement_time(
        cur_plasma_ma: float,
        rmajor: float,
        rminor: float,
        kappa95: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the Lackner-Gottardi confinement time."""
        return _lackner_gottardi_confinement_time(
            cur_plasma_ma,
            rmajor,
            rminor,
            kappa95,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
        )

    @staticmethod
    def neo_kaye_confinement_time(
        cur_plasma_ma: float,
        rmajor: float,
        rminor: float,
        kappa95: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_neo_kaye_confinement_time`."""
        return _neo_kaye_confinement_time(
            cur_plasma_ma,
            rmajor,
            rminor,
            kappa95,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
        )

    @staticmethod
    def riedel_h_confinement_time(
        cur_plasma_ma: float,
        rmajor: float,
        rminor: float,
        kappa95: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        afuel: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_riedel_h_confinement_time`."""
        return _riedel_h_confinement_time(
            cur_plasma_ma,
            rmajor,
            rminor,
            kappa95,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            afuel,
            p_plasma_loss_mw,
        )

    @staticmethod
    def iter_h90_p_amended_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        afuel: float,
        rmajor: float,
        p_plasma_loss_mw: float,
        kappa: float,
    ) -> float:
        """Return the amended ITER H90-P confinement time."""
        return _iter_h90_p_amended_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            afuel,
            rmajor,
            p_plasma_loss_mw,
            kappa,
        )

    @staticmethod
    def sudo_et_al_confinement_time(
        rmajor: float,
        rminor: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_sudo_et_al_confinement_time`."""
        return _sudo_et_al_confinement_time(
            rmajor,
            rminor,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
        )

    @staticmethod
    def gyro_reduced_bohm_confinement_time(
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_20: float,
        p_plasma_loss_mw: float,
        rminor: float,
        rmajor: float,
    ) -> float:
        """Return the gyro-reduced Bohm confinement time."""
        return _gyro_reduced_bohm_confinement_time(
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_20,
            p_plasma_loss_mw,
            rminor,
            rmajor,
        )

    @staticmethod
    def lackner_gottardi_stellarator_confinement_time(
        rmajor: float,
        rminor: float,
        nd_plasma_electron_line_20: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        q: float,
    ) -> float:
        """Return the Lackner-Gottardi stellarator confinement time."""
        return _lackner_gottardi_stellarator_confinement_time(
            rmajor,
            rminor,
            nd_plasma_electron_line_20,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            q,
        )

    @staticmethod
    def iter_93h_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        afuel: float,
        rmajor: float,
        nd_plasma_electron_line_20: float,
        aspect: float,
        kappa: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_93h_confinement_time`."""
        return _iter_93h_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            afuel,
            rmajor,
            nd_plasma_electron_line_20,
            aspect,
            kappa,
        )

    @staticmethod
    def iter_h97p_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        nd_plasma_electron_line_19: float,
        rmajor: float,
        aspect: float,
        kappa: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_h97p_confinement_time`."""
        return _iter_h97p_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            nd_plasma_electron_line_19,
            rmajor,
            aspect,
            kappa,
            afuel,
        )

    @staticmethod
    def iter_h97p_elmy_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        nd_plasma_electron_line_19: float,
        rmajor: float,
        aspect: float,
        kappa: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_h97p_elmy_confinement_time`."""
        return _iter_h97p_elmy_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            nd_plasma_electron_line_19,
            rmajor,
            aspect,
            kappa,
            afuel,
        )

    @staticmethod
    def iter_96p_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        kappa95: float,
        rmajor: float,
        aspect: float,
        nd_plasma_electron_line_19: float,
        afuel: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_96p_confinement_time`."""
        return _iter_96p_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            kappa95,
            rmajor,
            aspect,
            nd_plasma_electron_line_19,
            afuel,
            p_plasma_loss_mw,
        )

    @staticmethod
    def valovic_elmy_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        afuel: float,
        rmajor: float,
        rminor: float,
        kappa: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_valovic_elmy_confinement_time`."""
        return _valovic_elmy_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            afuel,
            rmajor,
            rminor,
            kappa,
            p_plasma_loss_mw,
        )

    @staticmethod
    def kaye_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        kappa: float,
        rmajor: float,
        aspect: float,
        nd_plasma_electron_line_19: float,
        afuel: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_kaye_confinement_time`."""
        return _kaye_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            kappa,
            rmajor,
            aspect,
            nd_plasma_electron_line_19,
            afuel,
            p_plasma_loss_mw,
        )

    @staticmethod
    def iter_pb98py_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        kappa: float,
        aspect: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_pb98py_confinement_time`."""
        return _iter_pb98py_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            p_plasma_loss_mw,
            rmajor,
            kappa,
            aspect,
            afuel,
        )

    @staticmethod
    def iter_ipb98y_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        kappa: float,
        aspect: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_ipb98y_confinement_time`."""
        return _iter_ipb98y_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            p_plasma_loss_mw,
            rmajor,
            kappa,
            aspect,
            afuel,
        )

    @staticmethod
    def iter_ipb98y1_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        kappa_ipb: float,
        aspect: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_ipb98y1_confinement_time`."""
        return _iter_ipb98y1_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            p_plasma_loss_mw,
            rmajor,
            kappa_ipb,
            aspect,
            afuel,
        )

    @staticmethod
    def iter_ipb98y2_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        kappa_ipb: float,
        aspect: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_ipb98y2_confinement_time`."""
        return _iter_ipb98y2_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            p_plasma_loss_mw,
            rmajor,
            kappa_ipb,
            aspect,
            afuel,
        )

    @staticmethod
    def iter_ipb98y3_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        kappa_ipb: float,
        aspect: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_ipb98y3_confinement_time`."""
        return _iter_ipb98y3_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            p_plasma_loss_mw,
            rmajor,
            kappa_ipb,
            aspect,
            afuel,
        )

    @staticmethod
    def iter_ipb98y4_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        kappa_ipb: float,
        aspect: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_iter_ipb98y4_confinement_time`."""
        return _iter_ipb98y4_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            p_plasma_loss_mw,
            rmajor,
            kappa_ipb,
            aspect,
            afuel,
        )

    @staticmethod
    def iss95_stellarator_confinement_time(
        rminor: float,
        rmajor: float,
        nd_plasma_electron_line_19: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        iotabar: float,
    ) -> float:
        """Return the ISS95 stellarator confinement time."""
        return _iss95_stellarator_confinement_time(
            rminor,
            rmajor,
            nd_plasma_electron_line_19,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            iotabar,
        )

    @staticmethod
    def iss04_stellarator_confinement_time(
        rminor: float,
        rmajor: float,
        nd_plasma_electron_line_19: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        iotabar: float,
    ) -> float:
        """Return the ISS04 stellarator confinement time."""
        return _iss04_stellarator_confinement_time(
            rminor,
            rmajor,
            nd_plasma_electron_line_19,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            iotabar,
        )

    @staticmethod
    def ds03_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        kappa95: float,
        aspect: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_ds03_confinement_time`."""
        return _ds03_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            p_plasma_loss_mw,
            rmajor,
            kappa95,
            aspect,
            afuel,
        )

    @staticmethod
    def murari_confinement_time(
        cur_plasma_ma: float,
        rmajor: float,
        kappa_ipb: float,
        nd_plasma_electron_line_19: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_murari_confinement_time`."""
        return _murari_confinement_time(
            cur_plasma_ma,
            rmajor,
            kappa_ipb,
            nd_plasma_electron_line_19,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
        )

    @staticmethod
    def petty08_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        kappa_ipb: float,
        aspect: float,
    ) -> float:
        """Return the confinement time from :func:`_petty08_confinement_time`."""
        return _petty08_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            p_plasma_loss_mw,
            rmajor,
            kappa_ipb,
            aspect,
        )

    @staticmethod
    def lang_high_density_confinement_time(
        plasma_current: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        rminor: float,
        q: float,
        qstar: float,
        aspect: float,
        afuel: float,
        kappa_ipb: float,
    ) -> float:
        """Return the Lang high-density confinement time."""
        return _lang_high_density_confinement_time(
            plasma_current,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line,
            p_plasma_loss_mw,
            rmajor,
            rminor,
            q,
            qstar,
            aspect,
            afuel,
            kappa_ipb,
        )

    @staticmethod
    def hubbard_nominal_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_20: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_hubbard_nominal_confinement_time`."""
        return _hubbard_nominal_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_20,
            p_plasma_loss_mw,
        )

    @staticmethod
    def hubbard_lower_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_20: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_hubbard_lower_confinement_time`."""
        return _hubbard_lower_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_20,
            p_plasma_loss_mw,
        )

    @staticmethod
    def hubbard_upper_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_20: float,
        p_plasma_loss_mw: float,
    ) -> float:
        """Return the confinement time from :func:`_hubbard_upper_confinement_time`."""
        return _hubbard_upper_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_20,
            p_plasma_loss_mw,
        )

    @staticmethod
    def menard_nstx_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        kappa_ipb: float,
        aspect: float,
        afuel: float,
    ) -> float:
        """Return the confinement time from :func:`_menard_nstx_confinement_time`."""
        return _menard_nstx_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            p_plasma_loss_mw,
            rmajor,
            kappa_ipb,
            aspect,
            afuel,
        )

    @classmethod
    def menard_nstx_petty08_hybrid_confinement_time(
        cls,
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        kappa_ipb: float,
        aspect: float,
        afuel: float,
    ) -> float:
        """Calculate the Menard NSTX-Petty hybrid confinement time

        Parameters
        ----------
        cur_plasma_ma :
            Plasma current [MA].
        b_plasma_toroidal_on_axis :
            Toroidal magnetic field [T].
        nd_plasma_electron_line_19 :
            Line averaged electron density [10¹⁹ m⁻³].
        p_plasma_loss_mw :
            Net Heating power [MW].
        rmajor :
            Plasma major radius [m].
        kappa_ipb :
            IPB specific plasma separatrix elongation [-].
        aspect :
            Aspect ratio [-].
        afuel :
            Fuel atomic mass number [-].

        Returns
        -------
        :
            float: Menard NSTX-Petty hybrid confinement time [s].

        Notes
        -----
            - Assuming a linear interpolation in (1/aspect) between the two scalings

        References
        ----------
        [1] J. E. Menard, “Compact steady-state tokamak performance dependence on
            magnet and core physics limits,”
            Philosophical Transactions of the Royal Society A, vol. 377, no. 2141,
            pp. 20170440-20170440, Feb. 2019,
            doi: https://doi.org/10.1098/rsta.2017.0440.
        """
        # Resolve the class-bound scaling methods only when needed, including
        # overrides. The interval tests and interpolation arithmetic are numerical.
        if _hybrid_prefers_petty08(aspect):
            return cls.petty08_confinement_time(
                cur_plasma_ma,
                b_plasma_toroidal_on_axis,
                nd_plasma_electron_line_19,
                p_plasma_loss_mw,
                rmajor,
                kappa_ipb,
                aspect,
            )

        if _hybrid_prefers_nstx(aspect):
            return cls.menard_nstx_confinement_time(
                cur_plasma_ma,
                b_plasma_toroidal_on_axis,
                nd_plasma_electron_line_19,
                p_plasma_loss_mw,
                rmajor,
                kappa_ipb,
                aspect,
                afuel,
            )
        return _sum_hybrid_contributions(
            _apply_confinement_factor(
                _hybrid_nstx_weight(aspect),
                cls.menard_nstx_confinement_time(
                    cur_plasma_ma,
                    b_plasma_toroidal_on_axis,
                    nd_plasma_electron_line_19,
                    p_plasma_loss_mw,
                    rmajor,
                    kappa_ipb,
                    aspect,
                    afuel,
                ),
            ),
            _apply_confinement_factor(
                _hybrid_petty08_weight(aspect),
                cls.petty08_confinement_time(
                    cur_plasma_ma,
                    b_plasma_toroidal_on_axis,
                    nd_plasma_electron_line_19,
                    p_plasma_loss_mw,
                    rmajor,
                    kappa_ipb,
                    aspect,
                ),
            ),
        )

    @staticmethod
    def nstx_gyro_bohm_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        nd_plasma_electron_line_20: float,
    ) -> float:
        """Return the confinement time from :func:`_nstx_gyro_bohm_confinement_time`."""
        return _nstx_gyro_bohm_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            rmajor,
            nd_plasma_electron_line_20,
        )

    @staticmethod
    def itpa20_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        nd_plasma_electron_line_19: float,
        p_plasma_loss_mw: float,
        rmajor: float,
        triang: float,
        kappa_ipb: float,
        eps: float,
        aion: float,
    ) -> float:
        """Return the confinement time from :func:`_itpa20_confinement_time`."""
        return _itpa20_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            nd_plasma_electron_line_19,
            p_plasma_loss_mw,
            rmajor,
            triang,
            kappa_ipb,
            eps,
            aion,
        )

    @staticmethod
    def itpa20_il_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        nd_plasma_electron_line_19: float,
        aion: float,
        rmajor: float,
        triang: float,
        kappa_ipb: float,
    ) -> float:
        """Return the confinement time from :func:`_itpa20_il_confinement_time`."""
        return _itpa20_il_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            nd_plasma_electron_line_19,
            aion,
            rmajor,
            triang,
            kappa_ipb,
        )

    @staticmethod
    def ncst_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        nd_plasma_electron_line_19: float,
    ) -> float:
        """Return the confinement time from :func:`_ncst_confinement_time`."""
        return _ncst_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            nd_plasma_electron_line_19,
        )

    @staticmethod
    def paz_soldan_nt_confinement_time(
        cur_plasma_ma: float,
        b_plasma_toroidal_on_axis: float,
        p_plasma_loss_mw: float,
        nd_plasma_electron_line_19: float,
    ) -> float:
        """Return the confinement time from :func:`_paz_soldan_nt_confinement_time`."""
        return _paz_soldan_nt_confinement_time(
            cur_plasma_ma,
            b_plasma_toroidal_on_axis,
            p_plasma_loss_mw,
            nd_plasma_electron_line_19,
        )


def _neo_alcator_confinement_time(
    dene20: float, rminor: float, rmajor: float, qstar: float
) -> float:
    """Calculate the Neo-Alcator(NA) OH scaling confinement time

    Parameters
    ----------
    dene20 :
        Volume averaged electron density [10²⁰ m⁻³].
    rminor :
        Plasma minor radius [m].
    rmajor :
        Plasma major radius [m].
    qstar :
        Equivalent cylindrical edge safety factor [-].

    Returns
    -------
    :
        float: Neo-Alcator confinement time [s].


    References
    ----------
    [1] N. A. Uckan, International Atomic Energy Agency, Vienna (Austria) and
        ITER Physics Group, "ITER physics design guidelines: 1989", no. No. 10.
        Feb. 1990.
    """
    return 0.07e0 * dene20 * rminor * rmajor * rmajor * qstar


def _mirnov_confinement_time(
    rminor: float, kappa95: float, cur_plasma_ma: float
) -> float:
    """Calculate the Mirnov scaling (H-mode) confinement time

    Parameters
    ----------
    rminor :
        Plasma minor radius [m].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    cur_plasma_ma :
        Plasma current [MA].

    Returns
    -------
    :
        float: Mirnov scaling confinement time [s].

    References
    ----------
    [1] N. A. Uckan, International Atomic Energy Agency, Vienna (Austria) and
        ITER Physics Group, "ITER physics design guidelines: 1989", no. No. 10.
        Feb. 1990.
    """
    return 0.2e0 * rminor * np.sqrt(kappa95) * cur_plasma_ma


def _merezhkin_muhkovatov_confinement_time(
    rmajor: float,
    rminor: float,
    kappa95: float,
    qstar: float,
    nd_plasma_electron_line_20: float,
    afuel: float,
    ten: float,
) -> float:
    """Calculate the Merezhkin-Mukhovatov (MM) OH/L-mode scaling confinement time

    Parameters
    ----------
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    qstar :
        Equivalent cylindrical edge safety factor [-].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    afuel :
        Fuel atomic mass number [-].
    ten :
        Electron temperature [keV].

    Returns
    -------
    :
        float: Merezhkin-Mukhovatov confinement time [s].


    References
    ----------
    [1] N. A. Uckan, International Atomic Energy Agency, Vienna (Austria)and
        ITER Physics Group, "ITER physics design guidelines: 1989", no. No. 10.
        Feb. 1990.
    """
    return (
        3.5e-3
        * rmajor**2.75e0
        * rminor**0.25e0
        * kappa95**0.125e0
        * qstar
        * nd_plasma_electron_line_20
        * np.sqrt(afuel)
        / np.sqrt(ten / 10.0e0)
    )


def _shimomura_confinement_time(
    rmajor: float,
    rminor: float,
    b_plasma_toroidal_on_axis: float,
    kappa95: float,
    afuel: float,
) -> float:
    """Calculate the  Shimomura (S) optimized H-mode scaling confinement time

    Parameters
    ----------
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: Shimomura confinement time [s].

    References
    ----------
    [1] N. A. Uckan, International Atomic Energy Agency, Vienna (Austria)and
        ITER Physics Group, "ITER physics design guidelines: 1989", no. No. 10.
        Feb. 1990.
    """
    return (
        0.045e0
        * rmajor
        * rminor
        * b_plasma_toroidal_on_axis
        * np.sqrt(kappa95)
        * np.sqrt(afuel)
    )


def _kaye_goldston_confinement_time(
    kappa95: float,
    cur_plasma_ma: float,
    n20: float,
    rmajor: float,
    afuel: float,
    b_plasma_toroidal_on_axis: float,
    rminor: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Kaye-Goldston (KG) L-mode scaling confinement time

    Parameters
    ----------
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    cur_plasma_ma :
        Plasma current [MA].
    n20 :
        Volume averaged electron density [10²⁰ m⁻³].
    rmajor :
        Plasma major radius [m].
    afuel :
        Fuel atomic mass number [-].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    rminor :
        Plasma minor radius [m].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Kaye-Goldston confinement time [s].

    Notes
    -----
    - An isotope correction factor (M_i/1.5)^0.5 is added to the original
    scaling to reflect the fact that the empirical fits to the data were
    from experiments with H and D  mixture, M_i = 1.5

    References
    ----------
    [1] N. A. Uckan, International Atomic Energy Agency, Vienna (Austria)and
        ITER Physics Group, "ITER physics design guidelines: 1989", no. No. 10.
        Feb. 1990.
    """
    return (
        0.055e0
        * kappa95**0.28e0
        * cur_plasma_ma**1.24e0
        * n20**0.26e0
        * rmajor**1.65e0
        * np.sqrt(afuel / 1.5e0)
        / (b_plasma_toroidal_on_axis**0.09e0 * rminor**0.49e0 * p_plasma_loss_mw**0.58e0)
    )


def _iter_89p_confinement_time(
    cur_plasma_ma: float,
    rmajor: float,
    rminor: float,
    kappa: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    afuel: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the ITER Power scaling - ITER 89-P (L-mode) confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa :
        Plasma elongation [-].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    afuel :
        Fuel atomic mass number [-].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: ITER 89-P confinement time [s].


    References
    ----------
    [1] T.C.Hender et.al., 'Physics Assessment of the European Reactor Study',
        AEA FUS 172, 1992

    [2] N. A. Uckan, International Atomic Energy Agency, Vienna (Austria)and
        ITER Physics Group, "ITER physics design guidelines: 1989", no. No. 10.
        Feb. 1990.
    """
    return (
        0.048e0
        * cur_plasma_ma**0.85e0
        * rmajor**1.2e0
        * rminor**0.3e0
        * np.sqrt(kappa)
        * nd_plasma_electron_line_20**0.1e0
        * b_plasma_toroidal_on_axis**0.2e0
        * np.sqrt(afuel)
        / np.sqrt(p_plasma_loss_mw)
    )


def _iter_89_0_confinement_time(
    cur_plasma_ma: float,
    rmajor: float,
    rminor: float,
    kappa: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    afuel: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the ITER Offset linear scaling - ITER 89-O (L-mode) confinement
      time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa :
        Plasma elongation [-].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    afuel :
        Fuel atomic mass number [-].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: ITER 89-O confinement time [s].

    References
    ----------
    [1] T.C.Hender et.al., 'Physics Assessment of the European Reactor Study',
        AEA FUS 172, 1992
    """
    term1 = (
        0.04e0
        * cur_plasma_ma**0.5e0
        * rmajor**0.3e0
        * rminor**0.8e0
        * kappa**0.6e0
        * afuel**0.5e0
    )
    term2 = (
        0.064e0
        * cur_plasma_ma**0.8e0
        * rmajor**1.6e0
        * rminor**0.6e0
        * kappa**0.5e0
        * nd_plasma_electron_line_20**0.6e0
        * b_plasma_toroidal_on_axis**0.35e0
        * afuel**0.2e0
        / p_plasma_loss_mw
    )
    return term1 + term2


def _rebut_lallia_confinement_time(
    rminor: float,
    rmajor: float,
    kappa: float,
    afuel: float,
    cur_plasma_ma: float,
    zeff: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Rebut-Lallia offset linear scaling (L-mode) confinement time

    Parameters
    ----------
    rminor :
        Plasma minor radius [m].
    rmajor :
        Plasma major radius [m].
    kappa :
        Plasma elongation at 95% flux surface [-].
    afuel :
        Fuel atomic mass number [-].
    cur_plasma_ma :
        Plasma current [MA].
    zeff :
        Effective charge [-].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Rebut-Lallia confinement time [s].


    References
    ----------
    [1] T.C.Hender et.al., 'Physics Assessment of the European Reactor Study',
        AEA FUS 172, 1992
    """
    rll = (rminor**2 * rmajor * kappa) ** (1.0e0 / 3.0e0)
    term1 = 1.2e-2 * cur_plasma_ma * rll**1.5e0 / np.sqrt(zeff)
    term2 = (
        0.146e0
        * nd_plasma_electron_line_20**0.75e0
        * np.sqrt(cur_plasma_ma)
        * np.sqrt(b_plasma_toroidal_on_axis)
        * rll**2.75e0
        * zeff**0.25e0
        / p_plasma_loss_mw
    )
    return 1.65e0 * np.sqrt(afuel / 2.0e0) * (term1 + term2)


def _goldston_confinement_time(
    cur_plasma_ma: float,
    rmajor: float,
    rminor: float,
    kappa95: float,
    afuel: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Goldston scaling (L-mode) confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    afuel :
        Fuel atomic mass number [-].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Goldston confinement time [s].

    References
    ----------
    [1] N. A. Uckan, International Atomic Energy Agency, Vienna (Austria)and
        ITER Physics Group, "ITER physics design guidelines: 1989", no. No. 10.
        Feb. 1990.
    """
    return (
        0.037e0
        * cur_plasma_ma
        * rmajor**1.75e0
        * rminor ** (-0.37e0)
        * np.sqrt(kappa95)
        * np.sqrt(afuel / 1.5e0)
        / np.sqrt(p_plasma_loss_mw)
    )


def _t10_confinement_time(
    nd_plasma_electron_line_20: float,
    rmajor: float,
    qstar: float,
    b_plasma_toroidal_on_axis: float,
    rminor: float,
    kappa95: float,
    p_plasma_loss_mw: float,
    zeff: float,
    cur_plasma_ma: float,
) -> float:
    """Calculate the T-10 scaling confinement time

    Parameters
    ----------
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    rmajor :
        Plasma major radius [m].
    qstar :
        Equivalent cylindrical edge safety factor [-].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    rminor :
        Plasma minor radius [m].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    p_plasma_loss_mw :
        Net Heating power [MW].
    zeff :
        Effective charge [-].
    cur_plasma_ma :
        Plasma current [MA].

    Returns
    -------
    :
        float: T-10 confinement time [s].

    References
    ----------
    [1] N. A. Uckan, International Atomic Energy Agency, Vienna (Austria)and
        ITER Physics Group, "ITER physics design guidelines: 1989", no. No. 10.
        Feb. 1990.
    """
    denfac = (
        nd_plasma_electron_line_20 * rmajor * qstar / (1.3e0 * b_plasma_toroidal_on_axis)
    )
    denfac = min(1.0e0, denfac)
    return (
        0.095e0
        * rmajor
        * rminor
        * b_plasma_toroidal_on_axis
        * np.sqrt(kappa95)
        * denfac
        / p_plasma_loss_mw**0.4e0
        * (zeff**2 * cur_plasma_ma**4 / (rmajor * rminor * qstar**3 * kappa95**1.5e0))
        ** 0.08e0
    )


def _jaeri_confinement_time(
    kappa95: float,
    rminor: float,
    afuel: float,
    n20: float,
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    rmajor: float,
    qstar: float,
    zeff: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the JAERI / Odajima-Shimomura L-mode scaling confinement time

    Parameters
    ----------
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    rminor :
        Plasma minor radius [m].
    afuel :
        Fuel atomic mass number [-].
    n20 :
        Volume averaged electron density [10²⁰ m⁻³].
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    rmajor :
        Plasma major radius [m].
    qstar :
        Equivalent cylindrical edge safety factor [-].
    zeff :
        Effective charge [-].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: JAERI confinement time [s].

    References
    ----------
    [1] N. A. Uckan, International Atomic Energy Agency, Vienna (Austria) and
        ITER Physics Group, "ITER physics design guidelines: 1989", no. No. 10.
        Feb. 1990.
    """
    gjaeri = (
        zeff**0.4e0
        * ((15.0e0 - zeff) / 20.0e0) ** 0.6e0
        * (3.0e0 * qstar * (qstar + 5.0e0) / ((qstar + 2.0e0) * (qstar + 7.0e0)))
        ** 0.6e0
    )
    return (
        0.085e0 * kappa95 * rminor**2 * np.sqrt(afuel)
        + 0.069e0
        * n20**0.6e0
        * cur_plasma_ma
        * b_plasma_toroidal_on_axis**0.2e0
        * rminor**0.4e0
        * rmajor**1.6e0
        * np.sqrt(afuel)
        * gjaeri
        * kappa95**0.2e0
        / p_plasma_loss_mw
    )


def _kaye_big_confinement_time(
    rmajor: float,
    rminor: float,
    b_plasma_toroidal_on_axis: float,
    kappa95: float,
    cur_plasma_ma: float,
    n20: float,
    afuel: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Kaye-Big scaling confinement time

    Parameters
    ----------
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    cur_plasma_ma :
        Plasma current [MA].
    n20 :
        Volume averaged electron density [10²⁰ m⁻³].
    afuel :
        Fuel atomic mass number [-].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Kaye-Big confinement time [s].


    References
    ----------
    [1] N. A. Uckan, International Atomic Energy Agency, Vienna (Austria) and
        ITER Physics Group, "ITER physics design guidelines: 1989", no. No. 10.
        Feb. 1990.
    """
    return (
        0.105e0
        * np.sqrt(rmajor)
        * rminor**0.8e0
        * b_plasma_toroidal_on_axis**0.3e0
        * kappa95**0.25e0
        * cur_plasma_ma**0.85e0
        * n20**0.1e0
        * np.sqrt(afuel)
        / np.sqrt(p_plasma_loss_mw)
    )


def _iter_h90_p_confinement_time(
    cur_plasma_ma: float,
    rmajor: float,
    rminor: float,
    kappa: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    afuel: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the ITER H-mode scaling - ITER H90-P confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa :
        Plasma elongation [-].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    afuel :
        Fuel atomic mass number [-].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: ITER H90-P confinement time [s].


    References
    ----------
    [1] T.C.Hender et.al., 'Physics Assessment of the European Reactor Study',
        AEA FUS 172, 1992
    """
    return (
        0.064e0
        * cur_plasma_ma**0.87e0
        * rmajor**1.82e0
        * rminor ** (-0.12e0)
        * kappa**0.35e0
        * nd_plasma_electron_line_20**0.09e0
        * b_plasma_toroidal_on_axis**0.15e0
        * np.sqrt(afuel)
        / np.sqrt(p_plasma_loss_mw)
    )


def _riedel_l_confinement_time(
    cur_plasma_ma: float,
    rmajor: float,
    rminor: float,
    kappa95: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Riedel scaling (L-mode) confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Riedel confinement time [s].

    References
    ----------
    [1] T.C.Hender et.al., 'Physics Assessment of the European Reactor Study',
        AEA FUS 172, 1992
    """
    return (
        0.044e0
        * cur_plasma_ma**0.93e0
        * rmajor**1.37e0
        * rminor ** (-0.049e0)
        * kappa95**0.588e0
        * nd_plasma_electron_line_20**0.078e0
        * b_plasma_toroidal_on_axis**0.152e0
        / p_plasma_loss_mw**0.537e0
    )


def _christiansen_confinement_time(
    cur_plasma_ma: float,
    rmajor: float,
    rminor: float,
    kappa95: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    afuel: float,
) -> float:
    """Calculate the Christiansen et al scaling (L-mode) confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: Christiansen confinement time [s].

    References
    ----------
    [1] T.C.Hender et.al., 'Physics Assessment of the European Reactor Study',
        AEA FUS 172, 1992
    """
    return (
        0.24e0
        * cur_plasma_ma**0.79e0
        * rmajor**0.56e0
        * rminor**1.46e0
        * kappa95**0.73e0
        * nd_plasma_electron_line_20**0.41e0
        * b_plasma_toroidal_on_axis**0.29e0
        / (p_plasma_loss_mw**0.79e0 * afuel**0.02e0)
    )


def _lackner_gottardi_confinement_time(
    cur_plasma_ma: float,
    rmajor: float,
    rminor: float,
    kappa95: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Lackner-Gottardi scaling (L-mode) confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Lackner-Gottardi confinement time [s].

    References
    ----------
    [1] T.C.Hender et.al., 'Physics Assessment of the European Reactor Study',
        AEA FUS 172, 1992
    """
    qhat = (
        (1.0e0 + kappa95**2)
        * rminor**2
        * b_plasma_toroidal_on_axis
        / (0.4e0 * cur_plasma_ma * rmajor)
    )
    return (
        0.12e0
        * cur_plasma_ma**0.8e0
        * rmajor**1.8e0
        * rminor**0.4e0
        * kappa95
        * (1.0e0 + kappa95) ** (-0.8e0)
        * nd_plasma_electron_line_20**0.6e0
        * qhat**0.4e0
        / p_plasma_loss_mw**0.6e0
    )


def _neo_kaye_confinement_time(
    cur_plasma_ma: float,
    rmajor: float,
    rminor: float,
    kappa95: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Neo-Kaye scaling (L-mode) confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Neo-Kaye confinement time [s].


    References
    ----------
    [1] T.C.Hender et.al., 'Physics Assessment of the European Reactor Study',
        AEA FUS 172, 1992
    """
    return (
        0.063e0
        * cur_plasma_ma**1.12e0
        * rmajor**1.3e0
        * rminor ** (-0.04e0)
        * kappa95**0.28e0
        * nd_plasma_electron_line_20**0.14e0
        * b_plasma_toroidal_on_axis**0.04e0
        / p_plasma_loss_mw**0.59e0
    )


def _riedel_h_confinement_time(
    cur_plasma_ma: float,
    rmajor: float,
    rminor: float,
    kappa95: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    afuel: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Riedel scaling (H-mode) confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    afuel :
        Fuel atomic mass number [-].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Riedel H-mode confinement time [s].

    References
    ----------
    [1] T.C.Hender et.al., 'Physics Assessment of the European Reactor Study',
        AEA FUS 172, 1992
    """
    return (
        0.1e0
        * np.sqrt(afuel)
        * cur_plasma_ma**0.884e0
        * rmajor**1.24e0
        * rminor ** (-0.23e0)
        * kappa95**0.317e0
        * b_plasma_toroidal_on_axis**0.207e0
        * nd_plasma_electron_line_20**0.105e0
        / p_plasma_loss_mw**0.486e0
    )


def _iter_h90_p_amended_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    afuel: float,
    rmajor: float,
    p_plasma_loss_mw: float,
    kappa: float,
) -> float:
    """Calculate the amended ITER H90-P confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    afuel :
        Fuel atomic mass number [-].
    rmajor :
        Plasma major radius [m].
    p_plasma_loss_mw :
        Net Heating power [MW].
    kappa :
        Plasma elongation [-].

    Returns
    -------
    :
        float: Amended ITER H90-P confinement time [s].

    References
    ----------
    [1] J. P. Christiansen et al., “Global energy confinement H-mode database
        for ITER,” Nuclear Fusion, vol. 32, no. 2, pp. 291-338, Feb. 1992,
        doi: https://doi.org/10.1088/0029-5515/32/2/i11.
    """
    return (
        0.082e0
        * cur_plasma_ma**1.02e0
        * b_plasma_toroidal_on_axis**0.15e0
        * np.sqrt(afuel)
        * rmajor**1.60e0
        / (p_plasma_loss_mw**0.47e0 * kappa**0.19e0)
    )


def _sudo_et_al_confinement_time(
    rmajor: float,
    rminor: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Sudo et al. scaling confinement time

    Parameters
    ----------
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Sudo et al. confinement time [s].

    References
    ----------
    [1] S. Sudo et al., “Scalings of energy confinement and density limit in
        stellarator/heliotron devices,” Nuclear Fusion, vol. 30, no. 1,
        pp. 11-21, Jan. 1990, doi: https://doi.org/10.1088/0029-5515/30/1/002.
    """
    return (
        0.17e0
        * rmajor**0.75e0
        * rminor**2
        * nd_plasma_electron_line_20**0.69e0
        * b_plasma_toroidal_on_axis**0.84e0
        * p_plasma_loss_mw ** (-0.58e0)
    )


def _gyro_reduced_bohm_confinement_time(
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_20: float,
    p_plasma_loss_mw: float,
    rminor: float,
    rmajor: float,
) -> float:
    """Calculate the Gyro-reduced Bohm scaling confinement time

    Parameters
    ----------
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rminor :
        Plasma minor radius [m].
    rmajor :
        Plasma major radius [m].

    Returns
    -------
    :
        float: Gyro-reduced Bohm confinement time [s].

    References
    ----------
    [1] Goldston, R. J., H. Biglari, and G. W. Hammett. "E x B/B 2 vs. μ B/B as
        the Cause of Transport in Tokamaks." Bull. Am. Phys. Soc 34 (1989): 1964.
    """
    return (
        0.25e0
        * b_plasma_toroidal_on_axis**0.8e0
        * nd_plasma_electron_line_20**0.6e0
        * p_plasma_loss_mw ** (-0.6e0)
        * rminor**2.4e0
        * rmajor**0.6e0
    )


def _lackner_gottardi_stellarator_confinement_time(
    rmajor: float,
    rminor: float,
    nd_plasma_electron_line_20: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    q: float,
) -> float:
    """Calculate the Lackner-Gottardi stellarator scaling confinement time

    Parameters
    ----------
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].
    q :
        Edge safety factor [-].

    Returns
    -------
    :
        float: Lackner-Gottardi stellarator confinement time [s].

    References
    ----------
    [1] K. Lackner and N. A. O. Gottardi, “Tokamak confinement in relation to
        plateau scaling,” Nuclear Fusion, vol. 30, no. 4, pp. 767-770, Apr. 1990,
        doi: https://doi.org/10.1088/0029-5515/30/4/018.
    """
    return (
        0.17e0
        * rmajor
        * rminor**2
        * nd_plasma_electron_line_20**0.6e0
        * b_plasma_toroidal_on_axis**0.8e0
        * p_plasma_loss_mw ** (-0.6e0)
        * q**0.4e0
    )


def _iter_93h_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    afuel: float,
    rmajor: float,
    nd_plasma_electron_line_20: float,
    aspect: float,
    kappa: float,
) -> float:
    """Calculate the ITER-93H scaling ELM-free confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].
    afuel :
        Fuel atomic mass number [-].
    rmajor :
        Plasma major radius [m].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    aspect :
        Aspect ratio [-].
    kappa :
        Plasma elongation [-].

    Returns
    -------
    :
        float: ITER-93H confinement time [s].

    References
    ----------
    [1] K. Thomsen et al., “ITER H mode confinement database update,”
        vol. 34, no. 1, pp. 131-167, Jan. 1994,
        doi: https://doi.org/10.1088/0029-5515/34/1/i10.
    """
    return (
        0.036e0
        * cur_plasma_ma**1.06e0
        * b_plasma_toroidal_on_axis**0.32e0
        * p_plasma_loss_mw ** (-0.67e0)
        * afuel**0.41e0
        * rmajor**1.79e0
        * nd_plasma_electron_line_20**0.17e0
        * aspect**0.11e0
        * kappa**0.66e0
    )


def _iter_h97p_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    nd_plasma_electron_line_19: float,
    rmajor: float,
    aspect: float,
    kappa: float,
    afuel: float,
) -> float:
    """Calculate the ELM-free ITER H-mode scaling - ITER H97-P confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    rmajor :
        Plasma major radius [m].
    aspect :
        Aspect ratio [-].
    kappa :
        Plasma elongation [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: ITER H97-P confinement time [s].

    References
    ----------
    [1] I. C. Database and M. W. G. (presented Cordey), “Energy confinement
        scaling and the extrapolation to ITER,”
        Plasma Physics and Controlled Fusion, vol. 39, no. 12B, pp. B115-B127,
        Dec. 1997, doi: https://doi.org/10.1088/0741-3335/39/12b/009.
    """
    return (
        0.031e0
        * cur_plasma_ma**0.95e0
        * b_plasma_toroidal_on_axis**0.25e0
        * p_plasma_loss_mw ** (-0.67e0)
        * nd_plasma_electron_line_19**0.35e0
        * rmajor**1.92e0
        * aspect ** (-0.08e0)
        * kappa**0.63e0
        * afuel**0.42e0
    )


def _iter_h97p_elmy_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    nd_plasma_electron_line_19: float,
    rmajor: float,
    aspect: float,
    kappa: float,
    afuel: float,
) -> float:
    """Calculate the ELMy ITER H-mode scaling - ITER H97-P(y) confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    rmajor :
        Plasma major radius [m].
    aspect :
        Aspect ratio [-].
    kappa :
        Plasma elongation [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: ITER H97-P(y) confinement time [s].

    References
    ----------
    [1] I. C. Database and M. W. G. (presented Cordey), “Energy confinement
        scaling and the extrapolation to ITER,”
        Plasma Physics and Controlled Fusion, vol. 39, no. 12B, pp. B115-B127,
        Dec. 1997, doi: https://doi.org/10.1088/0741-3335/39/12b/009.

    [2] International Atomic Energy Agency, Vienna (Austria), "Technical basis
        for the ITER final design report, cost review and safety analysis (FDR)",
        no.16. Dec. 1998.
    """
    return (
        0.029e0
        * cur_plasma_ma**0.90e0
        * b_plasma_toroidal_on_axis**0.20e0
        * p_plasma_loss_mw ** (-0.66e0)
        * nd_plasma_electron_line_19**0.40e0
        * rmajor**2.03e0
        * aspect ** (-0.19e0)
        * kappa**0.92e0
        * afuel**0.2e0
    )


def _iter_96p_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    kappa95: float,
    rmajor: float,
    aspect: float,
    nd_plasma_electron_line_19: float,
    afuel: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the ITER-96P (= ITER-97L) L-mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    rmajor :
        Plasma major radius [m].
    aspect :
        Aspect ratio [-].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    afuel :
        Fuel atomic mass number [-].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: ITER-96P confinement time [s].

    Notes
    -----
        - The thermal energy confinement time is given below

    References
    ----------
    [1] S. B. Kaye et al., “ITER L mode confinement database,”
        Nuclear Fusion, vol. 37, no. 9, pp. 1303-1328, Sep. 1997,
        doi: https://doi.org/10.1088/0029-5515/37/9/i10.
    """
    return (
        0.023e0
        * cur_plasma_ma**0.96e0
        * b_plasma_toroidal_on_axis**0.03e0
        * kappa95**0.64e0
        * rmajor**1.83e0
        * aspect**0.06e0
        * nd_plasma_electron_line_19**0.40e0
        * afuel**0.20e0
        * p_plasma_loss_mw ** (-0.73e0)
    )


def _valovic_elmy_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    afuel: float,
    rmajor: float,
    rminor: float,
    kappa: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Valovic modified ELMy-H mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    afuel :
        Fuel atomic mass number [-].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    kappa :
        Plasma elongation [-].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Valovic modified ELMy-H mode confinement time [s].
    """
    return (
        0.067e0
        * cur_plasma_ma**0.9e0
        * b_plasma_toroidal_on_axis**0.17e0
        * nd_plasma_electron_line_19**0.45e0
        * afuel**0.05e0
        * rmajor**1.316e0
        * rminor**0.79e0
        * kappa**0.56e0
        * p_plasma_loss_mw ** (-0.68e0)
    )


def _kaye_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    kappa: float,
    rmajor: float,
    aspect: float,
    nd_plasma_electron_line_19: float,
    afuel: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Kaye PPPL Workshop April 1998 L-mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    kappa :
        Plasma elongation [-].
    rmajor :
        Plasma major radius [m].
    aspect :
        Aspect ratio [-].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    afuel :
        Fuel atomic mass number [-].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Kaye PPPL Workshop confinement time [s].

    References
    ----------
    [1] Kaye PPPL Workshop April 1998
    """
    return (
        0.021e0
        * cur_plasma_ma**0.81e0
        * b_plasma_toroidal_on_axis**0.14e0
        * kappa**0.7e0
        * rmajor**2.01e0
        * aspect ** (-0.18e0)
        * nd_plasma_electron_line_19**0.47e0
        * afuel**0.25e0
        * p_plasma_loss_mw ** (-0.73e0)
    )


def _iter_pb98py_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    kappa: float,
    aspect: float,
    afuel: float,
) -> float:
    """Calculate the ITERH-PB98P(y) ELMy H-mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    kappa :
        Plasma separatrix elongation [-].
    aspect :
        Aspect ratio [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: ITERH-PB98P(y) ELMy H-mode confinement time [s].
    """
    return (
        0.0615e0
        * cur_plasma_ma**0.9e0
        * b_plasma_toroidal_on_axis**0.1e0
        * nd_plasma_electron_line_19**0.4e0
        * p_plasma_loss_mw ** (-0.66e0)
        * rmajor**2
        * kappa**0.75e0
        * aspect ** (-0.66e0)
        * afuel**0.2e0
    )


def _iter_ipb98y_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    kappa: float,
    aspect: float,
    afuel: float,
) -> float:
    """Calculate the IPB98(y) ELMy H-mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    kappa :
        IPB sprcific plasma separatrix elongation [-].
    aspect :
        Aspect ratio [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: IPB98(y) ELMy H-mode confinement time [s].

    Notes
    -----
        - Unlike the other IPB98 scaling laws, the IPB98(y) scaling law uses the
          true separatrix elongation.
        - See correction paper below for more information

    References
    ----------
    [1] I. P. E. G. on C. Transport, I. P. E. G. on C. Database, and I. P. B.
        Editors, “Chapter 2: Plasma confinement and transport,” Nuclear Fusion,
        vol. 39, no. 12, pp. 2175-2249, Dec. 1999,
        doi: https://doi.org/10.1088/0029-5515/39/12/302.

    [2] Otto Kardaun, N. K. Thomsen, and Alexander Chudnovskiy, “Corrections to a
        sequence of papers in Nuclear Fusion,” Nuclear Fusion, vol. 48, no. 9,
        pp. 099801-099801, Aug. 2008,
        doi: https://doi.org/10.1088/0029-5515/48/9/099801.
    """
    return (
        0.0365e0
        * cur_plasma_ma**0.97e0
        * b_plasma_toroidal_on_axis**0.08e0
        * nd_plasma_electron_line_19**0.41e0
        * p_plasma_loss_mw ** (-0.63e0)
        * rmajor**1.93e0
        * kappa**0.67e0
        * aspect ** (-0.23e0)
        * afuel**0.2e0
    )


def _iter_ipb98y1_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    kappa_ipb: float,
    aspect: float,
    afuel: float,
) -> float:
    """Calculate the IPB98(y,1) ELMy H-mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    kappa_ipb :
        IPB specific plasma separatrix elongation [-].
    aspect :
        Aspect ratio [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: IPB98(y,1) ELMy H-mode confinement time [s].

    Notes
    -----
        - See correction paper below for more information about the re-definition
          of the elongation used.

    References
    ----------
    [1] I. P. E. G. on C. Transport, I. P. E. G. on C. Database, and I. P. B.
        Editors, “Chapter 2: Plasma confinement and transport,” Nuclear Fusion,
        vol. 39, no. 12, pp. 2175-2249, Dec. 1999,
        doi: https://doi.org/10.1088/0029-5515/39/12/302.

    [2] Otto Kardaun, N. K. Thomsen, and Alexander Chudnovskiy, “Corrections to a
        sequence of papers in Nuclear Fusion,” Nuclear Fusion, vol. 48, no. 9,
        pp. 099801-099801, Aug. 2008,
        doi: https://doi.org/10.1088/0029-5515/48/9/099801.
    """
    return (
        0.0503e0
        * cur_plasma_ma**0.91e0
        * b_plasma_toroidal_on_axis**0.15e0
        * nd_plasma_electron_line_19**0.44e0
        * p_plasma_loss_mw ** (-0.65e0)
        * rmajor**2.05e0
        * kappa_ipb**0.72e0
        * aspect ** (-0.57e0)
        * afuel**0.13e0
    )


def _iter_ipb98y2_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    kappa_ipb: float,
    aspect: float,
    afuel: float,
) -> float:
    """Calculate the IPB98(y,2) ELMy H-mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    kappa_ipb :
        IPB specific plasma separatrix elongation [-].
    aspect :
        Aspect ratio [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: IPB98(y,2) ELMy H-mode confinement time [s].

    Notes
    -----
        - See correction paper below for more information about the re-definition
          of the elongation used.

    References
    ----------
    [1] I. P. E. G. on C. Transport, I. P. E. G. on C. Database, and I. P. B.
        Editors, “Chapter 2: Plasma confinement and transport,” Nuclear Fusion,
        vol. 39, no. 12, pp. 2175-2249, Dec. 1999,
        doi: https://doi.org/10.1088/0029-5515/39/12/302.

    [2] Otto Kardaun, N. K. Thomsen, and Alexander Chudnovskiy, “Corrections to a
        sequence of papers in Nuclear Fusion,” Nuclear Fusion, vol. 48, no. 9,
        pp. 099801-099801, Aug. 2008,
        doi: https://doi.org/10.1088/0029-5515/48/9/099801.
    """
    return (
        0.0562e0
        * cur_plasma_ma**0.93e0
        * b_plasma_toroidal_on_axis**0.15e0
        * nd_plasma_electron_line_19**0.41e0
        * p_plasma_loss_mw ** (-0.69e0)
        * rmajor**1.97e0
        * kappa_ipb**0.78e0
        * aspect ** (-0.58e0)
        * afuel**0.19e0
    )


def _iter_ipb98y3_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    kappa_ipb: float,
    aspect: float,
    afuel: float,
) -> float:
    """Calculate the IPB98(y,3) ELMy H-mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    kappa_ipb :
        IPB specific plasma separatrix elongation [-].
    aspect :
        Aspect ratio [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: IPB98(y,3) ELMy H-mode confinement time [s].

    Notes
    -----
        - See correction paper below for more information about the re-definition
          of the elongation used.

    References
    ----------
    [1] I. P. E. G. on C. Transport, I. P. E. G. on C. Database, and I. P. B.
        Editors, “Chapter 2: Plasma confinement and transport,” Nuclear Fusion,
        vol. 39, no. 12, pp. 2175-2249, Dec. 1999,
        doi: https://doi.org/10.1088/0029-5515/39/12/302.

    [2] Otto Kardaun, N. K. Thomsen, and Alexander Chudnovskiy, “Corrections to a
        sequence of papers in Nuclear Fusion,” Nuclear Fusion, vol. 48, no. 9,
        pp. 099801-099801, Aug. 2008,
        doi: https://doi.org/10.1088/0029-5515/48/9/099801.
    """
    return (
        0.0564e0
        * cur_plasma_ma**0.88e0
        * b_plasma_toroidal_on_axis**0.07e0
        * nd_plasma_electron_line_19**0.40e0
        * p_plasma_loss_mw ** (-0.69e0)
        * rmajor**2.15e0
        * kappa_ipb**0.78e0
        * aspect ** (-0.64e0)
        * afuel**0.20e0
    )


def _iter_ipb98y4_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    kappa_ipb: float,
    aspect: float,
    afuel: float,
) -> float:
    """Calculate the IPB98(y,4) ELMy H-mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    kappa_ipb :
        IPB specific plasma separatrix elongation [-].
    aspect :
        Aspect ratio [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: IPB98(y,4) ELMy H-mode confinement time [s].

    Notes
    -----
        - See correction paper below for more information about the re-definition
          of the elongation used.

    References
    ----------
    [1] I. P. E. G. on C. Transport, I. P. E. G. on C. Database, and I. P. B.
        Editors, “Chapter 2: Plasma confinement and transport,” Nuclear Fusion,
        vol. 39, no. 12, pp. 2175-2249, Dec. 1999,
        doi: https://doi.org/10.1088/0029-5515/39/12/302.

    [2] Otto Kardaun, N. K. Thomsen, and Alexander Chudnovskiy, “Corrections to a
        sequence of papers in Nuclear Fusion,” Nuclear Fusion, vol. 48, no. 9,
        pp. 099801-099801, Aug. 2008,
        doi: https://doi.org/10.1088/0029-5515/48/9/099801.
    """
    return (
        0.0587e0
        * cur_plasma_ma**0.85e0
        * b_plasma_toroidal_on_axis**0.29e0
        * nd_plasma_electron_line_19**0.39e0
        * p_plasma_loss_mw ** (-0.70e0)
        * rmajor**2.08e0
        * kappa_ipb**0.76e0
        * aspect ** (-0.69e0)
        * afuel**0.17e0
    )


def _iss95_stellarator_confinement_time(
    rminor: float,
    rmajor: float,
    nd_plasma_electron_line_19: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    iotabar: float,
) -> float:
    """Calculate the ISS95 stellarator scaling confinement time

    Parameters
    ----------
    rminor :
        Plasma minor radius [m].
    rmajor :
        Plasma major radius [m].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].
    iotabar :
        Rotational transform [-].

    Returns
    -------
    :
        float: ISS95 stellarator confinement time [s].

    References
    ----------
    [1] U. Stroth et al., “Energy confinement scaling from the international
        stellarator database,” vol. 36, no. 8, pp. 1063-1077, Aug. 1996,
        doi: https://doi.org/10.1088/0029-5515/36/8/i11.
    """
    return (
        0.079e0
        * rminor**2.21e0
        * rmajor**0.65e0
        * nd_plasma_electron_line_19**0.51e0
        * b_plasma_toroidal_on_axis**0.83e0
        * p_plasma_loss_mw ** (-0.59e0)
        * iotabar**0.4e0
    )


def _iss04_stellarator_confinement_time(
    rminor: float,
    rmajor: float,
    nd_plasma_electron_line_19: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    iotabar: float,
) -> float:
    """Calculate the ISS04 stellarator scaling confinement time

    Parameters
    ----------
    rminor :
        Plasma minor radius [m].
    rmajor :
        Plasma major radius [m].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].
    iotabar :
        Rotational transform [-].

    Returns
    -------
    :
        float: ISS04 stellarator confinement time [s].

    References
    ----------
    [1] H. Yamada et al., “Characterization of energy confinement in net-current
        free plasmas using the extended International Stellarator Database,”
        vol. 45, no. 12, pp. 1684-1693, Nov. 2005,
        doi: https://doi.org/10.1088/0029-5515/45/12/024.
    """
    return (
        0.134e0
        * rminor**2.28e0
        * rmajor**0.64e0
        * nd_plasma_electron_line_19**0.54e0
        * b_plasma_toroidal_on_axis**0.84e0
        * p_plasma_loss_mw ** (-0.61e0)
        * iotabar**0.41e0
    )


def _ds03_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    kappa95: float,
    aspect: float,
    afuel: float,
) -> float:
    """Calculate the DS03 beta-independent H-mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    kappa95 :
        Plasma elongation at 95% flux surface [-].
    aspect :
        Aspect ratio [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: DS03 beta-independent H-mode confinement time [s].

    References
    ----------
    [1] T. C. Luce, C. C. Petty, and J. G. Cordey, “Application of dimensionless
        parameter scaling techniques to the design and interpretation of magnetic
        fusion experiments,” Plasma Physics and Controlled Fusion, vol. 50, no. 4,
        p. 043001, Mar. 2008, doi: https://doi.org/10.1088/0741-3335/50/4/043001.
    """
    return (
        0.028e0
        * cur_plasma_ma**0.83e0
        * b_plasma_toroidal_on_axis**0.07e0
        * nd_plasma_electron_line_19**0.49e0
        * p_plasma_loss_mw ** (-0.55e0)
        * rmajor**2.11e0
        * kappa95**0.75e0
        * aspect ** (-0.3e0)
        * afuel**0.14e0
    )


def _murari_confinement_time(
    cur_plasma_ma: float,
    rmajor: float,
    kappa_ipb: float,
    nd_plasma_electron_line_19: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Murari H-mode energy confinement scaling time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    rmajor :
        Plasma major radius [m].
    kappa_ipb :
        IPB specific plasma separatrix elongation [-].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Murari confinement time [s].

    Notes
    -----
        - This scaling uses the IPB defintiion of elongation, see reference for
          more information.

    References
    ----------
    [1] A. Murari, E. Peluso, Michela Gelfusa, I. Lupelli, and P. Gaudio,
         “A new approach to the formulation and validation of scaling expressions
         for plasma confinement in tokamaks,” Nuclear Fusion, vol. 55, no. 7,
         pp. 073009-073009, Jun. 2015,
         doi: https://doi.org/10.1088/0029-5515/55/7/073009.

    [2] Otto Kardaun, N. K. Thomsen, and Alexander Chudnovskiy,
        “Corrections to a sequence of papers in Nuclear Fusion,” Nuclear Fusion,
        vol. 48, no. 9, pp. 099801-099801, Aug. 2008,
        doi: https://doi.org/10.1088/0029-5515/48/9/099801.
    """
    return (
        0.0367
        * cur_plasma_ma**1.006
        * rmajor**1.731
        * kappa_ipb**1.450
        * p_plasma_loss_mw ** (-0.735)
        * (
            nd_plasma_electron_line_19**0.448
            / (
                1.0
                + np.exp(
                    -9.403
                    * (nd_plasma_electron_line_19 / b_plasma_toroidal_on_axis) ** -1.365
                )
            )
        )
    )


def _petty08_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    kappa_ipb: float,
    aspect: float,
) -> float:
    """Calculate the beta independent dimensionless Petty08 confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    kappa_ipb :
        IPB specific plasma separatrix elongation [-].
    aspect :
        Aspect ratio [-].

    Returns
    -------
    :
        float: Petty08 confinement time [s].

    Notes
    -----
        - This scaling uses the IPB defintiion of elongation, see reference for
          more information.

    References
    ----------
    [1] C. C. Petty, “Sizing up plasmas using dimensionless parameters,”
        Physics of Plasmas, vol. 15, no. 8, Aug. 2008,
        doi: https://doi.org/10.1063/1.2961043.

    [2] Otto Kardaun, N. K. Thomsen, and Alexander Chudnovskiy,
        “Corrections to a sequence of papers in Nuclear Fusion,” Nuclear Fusion,
        vol. 48, no. 9, pp. 099801-099801, Aug. 2008,
        doi: https://doi.org/10.1088/0029-5515/48/9/099801.
    """
    return (
        0.052e0
        * cur_plasma_ma**0.75e0
        * b_plasma_toroidal_on_axis**0.3e0
        * nd_plasma_electron_line_19**0.32e0
        * p_plasma_loss_mw ** (-0.47e0)
        * rmajor**2.09e0
        * kappa_ipb**0.88e0
        * aspect ** (-0.84e0)
    )


def _lang_high_density_confinement_time(
    plasma_current: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    rminor: float,
    q: float,
    qstar: float,
    aspect: float,
    afuel: float,
    kappa_ipb: float,
) -> float:
    """Calculate the high density relevant confinement time

    Parameters
    ----------
    plasma_current :
        Plasma current [A].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line :
        Line averaged electron density [m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    q :
        Safety factor [-].
    qstar :
        Equivalent cylindrical edge safety factor [-].
    aspect :
        Aspect ratio [-].
    afuel :
        Fuel atomic mass number [-].
    kappa_ipb :
        Plasma elongation at 95% flux surface [-].

    Returns
    -------
    :
        float: High density relevant confinement time [s].

    References
    ----------
    [1] P. T. Lang, C. Angioni, R. M. M. Dermott, R. Fischer, and H. Zohm,
        “Pellet Induced High Density Phases during ELM Suppression in
        ASDEX Upgrade,” 24th IAEA Conference Fusion Energy, 2012, Oct. 2012,
        Available: https://www.researchgate.net/publication/274456104_Pellet_Induced_High_Density_Phases_during_ELM_Suppression_in_ASDEX_Upgrade
    """
    qratio = q / qstar
    n_gw = 1.0e14 * plasma_current / (np.pi * rminor * rminor)
    nratio = nd_plasma_electron_line / n_gw
    return (
        6.94e-7
        * plasma_current**1.3678e0
        * b_plasma_toroidal_on_axis**0.12e0
        * nd_plasma_electron_line**0.032236e0
        * (p_plasma_loss_mw * 1.0e6) ** (-0.74e0)
        * rmajor**1.2345e0
        * kappa_ipb**0.37e0
        * aspect**2.48205e0
        * afuel**0.2e0
        * qratio**0.77e0
        * aspect ** (-0.9e0 * np.log(aspect))
        * nratio ** (-0.22e0 * np.log(nratio))
    )


def _hubbard_nominal_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_20: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Hubbard 2017 I-mode confinement time scaling - nominal

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Hubbard confinement time [s].

    References
    ----------
    [1] A. E. Hubbard et al., “Physics and performance of the I-mode regime over
        an expanded operating space on Alcator C-Mod,” Nuclear Fusion, vol. 57,
        no. 12, p. 126039, Oct. 2017,
        doi: https://doi.org/10.1088/1741-4326/aa8570.
    """
    return (
        0.014e0
        * cur_plasma_ma**0.68e0
        * b_plasma_toroidal_on_axis**0.77e0
        * nd_plasma_electron_line_20**0.02e0
        * p_plasma_loss_mw ** (-0.29e0)
    )


def _hubbard_lower_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_20: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Hubbard 2017 I-mode confinement time scaling - lower

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Hubbard confinement time [s].

    References
    ----------
    [1] A. E. Hubbard et al., “Physics and performance of the I-mode regime over
        an expanded operating space on Alcator C-Mod,” Nuclear Fusion, vol. 57,
        no. 12, p. 126039, Oct. 2017,
        doi: https://doi.org/10.1088/1741-4326/aa8570.
    """
    return (
        0.014e0
        * cur_plasma_ma**0.60e0
        * b_plasma_toroidal_on_axis**0.70e0
        * nd_plasma_electron_line_20 ** (-0.03e0)
        * p_plasma_loss_mw ** (-0.33e0)
    )


def _hubbard_upper_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_20: float,
    p_plasma_loss_mw: float,
) -> float:
    """Calculate the Hubbard 2017 I-mode confinement time scaling - upper

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].

    Returns
    -------
    :
        float: Hubbard confinement time [s].

    References
    ----------
    [1] A. E. Hubbard et al., “Physics and performance of the I-mode regime over
        an expanded operating space on Alcator C-Mod,” Nuclear Fusion, vol. 57,
        no. 12, p. 126039, Oct. 2017,
        doi: https://doi.org/10.1088/1741-4326/aa8570.
    """
    return (
        0.014e0
        * cur_plasma_ma**0.76e0
        * b_plasma_toroidal_on_axis**0.84e0
        * nd_plasma_electron_line_20**0.07
        * p_plasma_loss_mw ** (-0.25e0)
    )


def _menard_nstx_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    kappa_ipb: float,
    aspect: float,
    afuel: float,
) -> float:
    """Calculate the Menard NSTX ELMy H-mode scaling confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Line averaged electron density [10¹⁹ m⁻³].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    kappa_ipb :
        IPB specific plasma separatrix elongation [-].
    aspect :
        Aspect ratio [-].
    afuel :
        Fuel atomic mass number [-].

    Returns
    -------
    :
        float: Menard NSTX ELMy H-mode confinement time [s].

    Notes
    -----
        - "The leading NSTX conﬁnement scaling coefﬁcient is chosen such that the
           ITER and ST energy conﬁnement times are identical for a reference NSTX
           scenario"

        - Assumes IPB98(y,2) exponents are applicable where the ST exponents are
          not yet determined, i.e. the species mass, major radius, inverse aspect
          ratio and elongation. Hence here we use the IPB98(y,2) definition of
          elongation.

    References
    ----------
    [1] J. E. Menard, “Compact steady-state tokamak performance dependence on
        magnet and core physics limits,”
        Philosophical Transactions of the Royal Society A, vol. 377, no. 2141,
        pp. 20170440-20170440, Feb. 2019,
        doi: https://doi.org/10.1098/rsta.2017.0440.
    """
    return (
        0.095e0
        * cur_plasma_ma**0.57e0
        * b_plasma_toroidal_on_axis**1.08e0
        * nd_plasma_electron_line_19**0.44e0
        * p_plasma_loss_mw ** (-0.73e0)
        * rmajor**1.97e0
        * kappa_ipb**0.78e0
        * aspect ** (-0.58e0)
        * afuel**0.19e0
    )


def _nstx_gyro_bohm_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    nd_plasma_electron_line_20: float,
) -> float:
    """Calculate the NSTX gyro-Bohm confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Net Heating power [MW].
    rmajor :
        Plasma major radius [m].
    nd_plasma_electron_line_20 :
        Line averaged electron density [10²⁰ m⁻³].

    Returns
    -------
    :
        float: NSTX gyro-Bohm confinement time [s].

    References
    ----------
    [1] P. F. Buxton, L. Connor, A. E. Costley, Mikhail Gryaznevich, and
        S. McNamara, “On the energy confinement time in spherical tokamaks:
        implications for the design of pilot plants and fusion reactors,”
        vol. 61, no. 3, pp. 035006-035006, Jan. 2019,
        doi: https://doi.org/10.1088/1361-6587/aaf7e5.
    """
    return (
        0.21e0
        * cur_plasma_ma**0.54e0
        * b_plasma_toroidal_on_axis**0.91e0
        * p_plasma_loss_mw ** (-0.38e0)
        * rmajor**2.14e0
        * nd_plasma_electron_line_20 ** (-0.05e0)
    )


def _itpa20_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    nd_plasma_electron_line_19: float,
    p_plasma_loss_mw: float,
    rmajor: float,
    triang: float,
    kappa_ipb: float,
    eps: float,
    aion: float,
) -> float:
    """Calculate the ITPA20 Issue #3164 confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    nd_plasma_electron_line_19 :
        Central line-averaged electron density [10¹⁹ m⁻³].
    p_plasma_loss_mw :
        Thermal power lost due to transport through the LCFS [MW].
    rmajor :
        Plasma major radius [m].
    triang :
        Triangularity [-].
    kappa_ipb :
        IPB specific plasma separatrix elongation [-].
    eps :
        Inverse aspect ratio [-].
    aion :
        Average mass of all ions [amu].

    Returns
    -------
    :
        float: ITPA20 confinement time [s].

    Notes
    -----
        - Mass term is the effective mass of the plasma, so we assume the total
          ion mass here
        - This scaling uses the IPB defintiion of elongation, see reference for
          more information.

    References
    ----------
    [1] G. Verdoolaege et al., “The updated ITPA global H-mode confinement
        database: description and analysis,” Nuclear Fusion, vol. 61, no. 7,
        pp. 076006-076006, Jan. 2021,
        doi: https://doi.org/10.1088/1741-4326/abdb91.
    """
    return (
        0.0534
        * cur_plasma_ma**0.976
        * b_plasma_toroidal_on_axis**0.218
        * nd_plasma_electron_line_19**0.2442
        * p_plasma_loss_mw ** (-0.6687)
        * rmajor**1.710
        * (1 + triang) ** 0.362
        * kappa_ipb**0.799
        * eps**0.354
        * aion**0.195
    )


def _itpa20_il_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    nd_plasma_electron_line_19: float,
    aion: float,
    rmajor: float,
    triang: float,
    kappa_ipb: float,
) -> float:
    """Calculate the ITPA20-IL Issue #1852 confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Thermal power lost due to transport through the LCFS [MW].
    nd_plasma_electron_line_19 :
        Central line-averaged electron density [10¹⁹ m⁻³].
    aion :
        Average mass of all ions [amu].
    rmajor :
        Plasma major radius [m].
    triang :
        Triangularity [-].
    kappa_ipb :
        IPB specific plasma separatrix elongation [-].

    Returns
    -------
    :
        float: ITPA20-IL confinement time [s].

    Notes
    -----
        - Mass term is the effective mass of the plasma, so we assume the total
          ion mass here
        - This scaling uses the IPB defintiion of elongation, see reference for
          more information.

    References
    ----------
    [1] T. Luda et al., “Validation of a full-plasma integrated modeling approach
        on ASDEX Upgrade,” Nuclear Fusion, vol. 61, no. 12, pp. 126048-126048,
        Nov. 2021, doi: https://doi.org/10.1088/1741-4326/ac3293.
    """
    return (
        0.0670
        * cur_plasma_ma**1.291
        * b_plasma_toroidal_on_axis**-0.134
        * nd_plasma_electron_line_19**0.1473
        * p_plasma_loss_mw ** (-0.6442)
        * rmajor**1.194
        * (1 + triang) ** 0.560
        * kappa_ipb**0.673
        * aion**0.302
    )


def _ncst_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    nd_plasma_electron_line_19: float,
) -> float:
    """Calculate the NCST spherical tokamak L-mode confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Thermal power lost due to transport through the LCFS [MW].
    nd_plasma_electron_line_19 :
        Central line-averaged electron density [10¹⁹ m⁻³].

    Returns
    -------
    :
        float: NCST confinement time [s].

    Notes
    -----
    - The electron density used to derive the scaling was measured locally
    at a normalised minor radius of approximately 0.9. The central
    line-averaged electron density is used here as the closest available
    PROCESS quantity.

    References
    ----------
    [1] Y. Chen et al., “Energy confinement scaling in the NCST spherical
        tokamak,” AIP Advances, vol. 16, no. 3, pp. 035043-035043,
        Mar. 2026, doi: https://doi.org/10.1063/5.0311657.
    """
    return (
        0.11
        * cur_plasma_ma**0.33
        * b_plasma_toroidal_on_axis**1.03
        * p_plasma_loss_mw ** (-0.07)
        * nd_plasma_electron_line_19 ** (-0.01)
    )


def _paz_soldan_nt_confinement_time(
    cur_plasma_ma: float,
    b_plasma_toroidal_on_axis: float,
    p_plasma_loss_mw: float,
    nd_plasma_electron_line_19: float,
) -> float:
    """Calculate the Paz-Soldan negative triangularity confinement time

    Parameters
    ----------
    cur_plasma_ma :
        Plasma current [MA].
    b_plasma_toroidal_on_axis :
        Toroidal magnetic field [T].
    p_plasma_loss_mw :
        Thermal power lost due to transport through the LCFS [MW].
    nd_plasma_electron_line_19 :
        Central line-averaged electron density [10¹⁹ m⁻³].

    Returns
    -------
        float: Paz-Soldan negative triangularity confinement time [s]

    References
    ----------
    [1] Priyansh Lunia, A.O. Nelson, and C. Paz-Soldan, "Energy Confinement
        Time Scaling Law Derived from Paz-Soldan NF 2024",
        doi: https://arxiv.org/abs/2509.04279v2
    """
    return (
        0.0821
        * cur_plasma_ma**1.02
        * b_plasma_toroidal_on_axis**0.11
        * nd_plasma_electron_line_19**0.51
        * p_plasma_loss_mw ** (-0.91)
    )
