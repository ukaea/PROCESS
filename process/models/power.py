"""Module containing the Power class for fusion reactor power calculations."""

import logging
import math
from enum import IntEnum, unique
from functools import reduce
from operator import add

import numpy as np
import scipy as sp

from process.core import constants
from process.core import process_output as po
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.blanket_variables import BlktModelTypes
from process.data_structure.pfcoil_variables import NGC2, CSUseModel, PFConductorModel
from process.models.pulse import PulseTimings


@unique
class PumpingPowerModelTypes(IntEnum):
    """Pumping power model types for `i_p_coolant_pumping` in `fwbs_variables`"""

    USER_INPUT = 0
    FRACTION_OF_HEAT = 1
    CALCULATE_PRESSURE_DROP = 2
    INPUT_PRESSURE_DROP = 3


logger = logging.getLogger(__name__)


@unique
class ElectricConversionModelTypes(IntEnum):
    """Enum for thermal to electric power conversion model types."""

    CCFE_HCPB_VALUE = 0
    CCFE_HCPB_VALUE_WITH_DIVERTOR = 1
    USER_INPUT = 2
    STEAM_RANKINE_CYCLE = 3
    SUPERCRITICAL_CO2_BRAYTON_CYCLE = 4


def _tf_bus_area(c_tf_turn: float, j_tf_bus: float) -> float:
    """Calculate tf bus area."""
    return c_tf_turn / j_tf_bus


def _tf_resistive_bus_resistance(
    rho_tf_bus: float, len_tf_bus: float, a_tf_bus: float
) -> float:
    """Calculate tf resistive bus resistance."""
    return rho_tf_bus * len_tf_bus / a_tf_bus


def _tf_bus_mass(len_tf_bus: float, a_tf_bus: float) -> float:
    """Calculate tf bus mass."""
    return len_tf_bus * a_tf_bus * constants.DEN_COPPER


def _tf_resistive_system_resistance(
    n_tf_coils: float,
    res_tf_leg: float,
    p_cp_resistive: float,
    c_tf_total: float,
    tfbusres: float,
) -> float:
    """Calculate tf resistive system resistance."""
    return n_tf_coils * res_tf_leg + (p_cp_resistive / c_tf_total**2) + tfbusres


def _tf_steady_voltage_kv(
    res_tf_system_total: float, c_tf_turn: float, n_tf_coils: float
) -> float:
    """Calculate tf steady voltage kv."""
    return 1.0e-3 * res_tf_system_total * c_tf_turn / n_tf_coils


def _tf_bus_power_mw(c_tf_turn: float, tfbusres: float) -> float:
    """Calculate tf bus power mw."""
    return 1.0e-6 * c_tf_turn**2 * tfbusres


def _tf_resistive_power_mw(
    p_cp_resistive_mw: float,
    p_tf_leg_resistive_mw: float,
    tfbusmw: float,
    tfreacmw: float,
    p_tf_joints_resistive_mw: float,
) -> float:
    """Calculate tf resistive power mw."""
    return (
        p_cp_resistive_mw
        + p_tf_leg_resistive_mw
        + tfbusmw
        + tfreacmw
        + p_tf_joints_resistive_mw
    )


def _tf_wall_plug_mw(tfcmw: float, etatf: float) -> float:
    """Calculate tf wall plug mw."""
    return tfcmw / etatf


def _tf_stored_energy_per_coil_mj(
    e_tf_magnetic_stored_total_gj: float, n_tf_coils: float
) -> float:
    """Calculate tf stored energy per coil mj."""
    return e_tf_magnetic_stored_total_gj / n_tf_coils * 1.0e3


def _pf_bus_length(rmajor: float) -> float:
    """Calculate pf bus length."""
    return 8.0e0 * rmajor + 140.0e0


def _pf_circuit_count(n_pf_cs_plasma_circuits: float) -> float:
    """Calculate pf circuit count."""
    return (n_pf_cs_plasma_circuits - 2) + 6.0e0


def _pf_total_bus_length(pfbusl: float, pfckts: float) -> float:
    """Calculate total PF bus length [m]."""
    return pfbusl * pfckts


def _pf_electric_supply_mw(ohmic_mw: float, etapsu: float, loss_mw: float) -> float:
    """Combine wall-plug ohmic power and PF pulse losses [MW]."""
    return ohmic_mw / etapsu + loss_mw


def _watts_to_mw(power_w: float) -> float:
    """Convert a power in W to MW."""
    return 1.0e-6 * power_w


def _tf_current_ka(c_tf_turn: float) -> float:
    """Convert TF current from A to kA."""
    return 1.0e-3 * c_tf_turn


def _tf_charge_system(
    itfka: float,
    rmajor: float,
    ntfc: int,
    ettfmj: float,
    rptfc: float,
    rho_tf_bus: float,
) -> tuple[float, ...]:
    """Calculate TF inductance and bus quantities from the coil geometry."""
    ncpbkr = 1.0e0  # coils per circuit breaker
    djmka = 0.125e0  # design bus current density, kA/cm2
    #  Stored energy of all TF coils, MJ
    ettfc = ntfc * ettfmj

    #  Inductance of all TF coils, Henries
    ltfth = 2.0e0 * ettfc / itfka**2

    #  Number of circuit breakers
    ntfbkr = ntfc / ncpbkr

    #  Inductance per TF coil, Henries
    lptfcs = ltfth / ntfc

    #  Aluminium bus section area, sq cm
    albusa = itfka / djmka

    #  Total TF system bus length, m
    len_tf_bus = (
        8.0e0 * np.pi * rmajor
        + (1.0e0 + ntfbkr) * (12.0e0 * rmajor + 80.0e0)
        + 0.2e0 * itfka * np.sqrt(ntfc * rptfc * 1000.0e0)
    )

    #  Aluminium bus weight, tonnes
    albuswt = 2.7e0 * albusa * len_tf_bus / 1.0e4

    #  Total resistance of TF bus, ohms
    # rtfbus = 2.62e-4 * len_tf_bus / albusa
    rtfbus = rho_tf_bus * len_tf_bus / (albusa / 10000)

    #  Total voltage drop across TF bus, volts
    vtfbus = 1000.0e0 * itfka * rtfbus

    #  Total resistance of the TF coils, ohms
    rcoils = ntfc * rptfc

    return (
        ettfc,
        ltfth,
        ntfbkr,
        lptfcs,
        albusa,
        len_tf_bus,
        albuswt,
        rtfbus,
        vtfbus,
        rcoils,
        djmka,
    )


def _tf_charge_supply(
    itfka: float,
    rtfbus: float,
    rcoils: float,
    ltfth: float,
    tchghr: float,
    module_factor: float,
) -> tuple[float, ...]:
    """Calculate charge voltage, module ratings and supply ratings [kW]."""
    rtfps = 1.05e0  # power supply rating factor
    #  Total impedance, ohms
    ztotal = rtfbus + rcoils + ltfth / (3600.0e0 * tchghr)

    #  Charging voltage for the TF coils, volts
    tfcv = 1000.0e0 * itfka * ztotal

    #  Number of TF power modules
    ntfpm = (itfka * module_factor) / 5.0e0

    #  TF coil power module voltage, volts
    tfpmv = rtfps * tfcv / module_factor

    #  TF coil power supply voltage, volts
    tfpsv = rtfps * tfcv

    #  Power supply current, kA
    tfpska = rtfps * itfka

    #  TF power module current, kA
    tfpmka = rtfps * itfka / (ntfpm / module_factor)

    #  TF power module power, kW
    tfpmkw = tfpmv * tfpmka

    #  Available DC power for charging the TF coils, kW
    tfckw = tfpmkw * ntfpm

    #  Peak AC power needed to charge coils, kW
    tfackw = tfckw / 0.9e0

    return tfcv, ntfpm, tfpsv, tfpska, tfpmkw, tfckw, tfackw


def _tf_sc_dump(
    itfka: float,
    v_tf_coil_dump_quench_kv: float,
    lptfcs: float,
    rptfc: float,
    ntfbkr: float,
    ettfc: float,
) -> tuple[float, ...]:
    """Calculate the sc TF dump circuit quantities."""
    ncpbkr = 1.0e0  # coils per circuit breaker
    #  Resistance of dump resistor, ohms
    r1dump = 1.0e0 * v_tf_coil_dump_quench_kv * ncpbkr / itfka

    #  Time constant, s
    ttfsec = lptfcs * ncpbkr / (r1dump * 1.0e0 + rptfc * 0.0e0)

    #  Number of dump resistors
    ndumpr = ntfbkr * 4.0e0

    #  Peak power to a dump resistor during quench, MW
    r1ppmw = 1.0e0 * r1dump * (itfka / 2.0e0) ** 2

    #  Energy to dump resistor during quench, MJ
    r1emj = 1.0e0 * ettfc / (ndumpr + 0.0001e0)

    return r1dump, ttfsec, ndumpr, r1ppmw, r1emj


def _tf_resistive_dump(
    itfka: float,
    v_tf_coil_dump_quench_kv: float,
    lptfcs: float,
    rptfc: float,
    ntfbkr: float,
    ettfc: float,
) -> tuple[float, ...]:
    """Calculate the resistive TF dump circuit quantities."""
    ncpbkr = 1.0e0  # coils per circuit breaker
    #  Resistance of dump resistor, ohms
    r1dump = 0.0e0 * v_tf_coil_dump_quench_kv * ncpbkr / itfka

    #  Time constant, s
    ttfsec = lptfcs * ncpbkr / (r1dump * 0.0e0 + rptfc * 1.0e0)

    #  Number of dump resistors
    ndumpr = ntfbkr * 4.0e0

    #  Peak power to a dump resistor during quench, MW
    r1ppmw = 0.0e0 * r1dump * (itfka / 2.0e0) ** 2

    #  Energy to dump resistor during quench, MJ
    r1emj = 0.0e0 * ettfc / (ndumpr + 0.0001e0)

    return r1dump, ttfsec, ndumpr, r1ppmw, r1emj


def _tf_conversion_space(
    ntfpm: float,
    tfpmkw: float,
    ntfbkr: float,
    dump_voltage_current: float,
    tfackw: float,
    load_centre_kv: float,
    dump_resistors: tuple[float, float],
) -> tuple[float, float, float]:
    """Calculate floor areas [m2] and building volume [m3]."""
    ndumpr, r1emj = dump_resistors
    fspc1 = 0.15e0  # power supply floor space coefficient
    fspc2 = 0.8e0  # circuit breaker floor space coefficient
    fspc3 = 0.4e0  # load centre floor space coefficient
    #  Building space:
    #  Power modules floor space, m2
    part1 = fspc1 * ntfpm * tfpmkw**0.667e0

    #  Circuit breakers floor space, m2
    part2 = fspc2 * ntfbkr * dump_voltage_current**0.667e0

    #  Load centres floor space, m2
    part3 = fspc3 * (tfackw / load_centre_kv) ** 0.667e0

    #  Power conversion building floor area, m2
    tfcfsp = part1 + part2 + part3

    #  Dump resistor floor area, m2
    drarea = 0.5e0 * ndumpr * (1.0e0 + r1emj) ** 0.667e0

    #  Total TF coil power conversion building volume, m3
    tfcbv = 6.0e0 * tfcfsp

    return tfcfsp, drarea, tfcbv


def _tf_peak_power(
    ntfc: int, rptfc: float, rtfbus: float, itfka: float, ltfth: float, tchghr: float
) -> tuple[float, float]:
    """Calculate peak resistive and inductive TF demands [MVA]."""
    #  Total TF coil peak resistive power demand, MVA
    rpower = (ntfc * rptfc + rtfbus) * itfka**2

    #  Total TF coil peak inductive power demand, MVA
    xpower = ltfth / (3600.0e0 * tchghr) * itfka**2

    return rpower, xpower


def _tf_ac_inductive_mw(xpower: float) -> float:
    """Calculate AC inductive demand [MW]."""
    return xpower / 0.9e0


def _tf_sc_supply_mw(rpower: float, etatf: float) -> float:
    """Calculate steady-state AC TF supply demand [MW]."""
    return 0.0e0 + rpower / etatf


def _tf_dump_voltage_current(v_tf_coil_dump_quench_kv: float, itfka: float) -> float:
    """Calculate quench voltage times current for breaker sizing."""
    return v_tf_coil_dump_quench_kv * itfka


def _pf_loss_storage_j(e_pf_delta_j: float, f_p_pf_energy_store_loss: float) -> float:
    """
    Energy storage loss over an interval [J]

    Loss = f_p_pf_energy_store_loss * |ΔE_PF|
    Ref: M. Kovari, "PF power supplies accounting 2, Issue #972"

    Parameters
    ----------
    e_pf_delta_j : float
        change in stored poloidal magnetic energy over interval [J]
    f_p_pf_energy_store_loss : float

    Returns
    -------
    float
        energy storage electrical loss over interval [J]
    """
    return f_p_pf_energy_store_loss * abs(e_pf_delta_j)


def _pf_loss_power_supply_j(
    idx_time_interval: int,
    n_pf_cs_plasma_circuits: int,
    c_pf_coil_turn: np.ndarray,
    ind_pf_cs_plasma_mutual: np.ndarray,
    f_p_pf_psu_loss: float,
) -> float:
    """
    Power supply conversion loss over interval idx_time_interval
    -> idx_time_interval+1 [J]
    Implements: sum_i (k_ps/2) * | (I_i[n+1] + I_i[n])
    * sum_j M_ij (I_j[n+1] - I_j[n]) |
    Ref: M. Kovari, "PF power supplies accounting 2, Issue #972"

    Parameters
    ----------
    idx_time_interval : int
        index of time interval (n -> n+1)
    n_pf_cs_plasma_circuits : int
    c_pf_coil_turn : np.ndarray
        PF circuit current per turn at pulse times [A]
    ind_pf_cs_plasma_mutual : np.ndarray
        mutual inductance matrix between PF circuits [H]
    f_p_pf_psu_loss: float
        Fraction of inductive power flow lost in the PF power supplies/converters

    Returns
    -------
    float
        power supply electrical energy loss over interval [J]
    """
    e_loss_pf_psu_j = 0.0e0

    # Exclude plasma circuit from power supply sum: circuits 0..(n-2)
    for idx_circuit in range(n_pf_cs_plasma_circuits - 1):
        c_pf_sum_a = (
            c_pf_coil_turn[idx_circuit, idx_time_interval + 1]
            + c_pf_coil_turn[idx_circuit, idx_time_interval]
        )

        delta_flux_linkage_wb = 0.0e0
        for idx_coupled_circuit in range(n_pf_cs_plasma_circuits):
            delta_flux_linkage_wb += ind_pf_cs_plasma_mutual[
                idx_circuit, idx_coupled_circuit
            ] * (
                c_pf_coil_turn[idx_coupled_circuit, idx_time_interval + 1]
                - c_pf_coil_turn[idx_coupled_circuit, idx_time_interval]
            )

        e_loss_pf_psu_j += (
            0.5e0 * f_p_pf_psu_loss * abs(c_pf_sum_a * delta_flux_linkage_wb)
        )

    return e_loss_pf_psu_j


def _pf_loss_busbar_j(
    idx_time_interval: int,
    dt_pulse_phase_s: float,
    n_pf_coil_groups: int,
    pf_group_circuit_index: np.ndarray,
    c_pf_coil_turn: np.ndarray,
    res_pf_bus: np.ndarray,
) -> float:
    """
    Busbar resistive loss over interval idx_time_interval -> idx_time_interval+1 [J]
    Loss = Δt * sum_groups (I_mean^2 * R_bus)
    Ref: M. Kovari, "PF power supplies accounting 2, Issue #972"

    Parameters
    ----------
    idx_time_interval : int
        index of time interval (n -> n+1)
    dt_pulse_phase_s : float
        duration of pulse interval [s]
    n_pf_coil_groups : int
        number of PF coil groups/circuits
    pf_group_circuit_index : np.ndarray
        mapping from PF group to representative circuit index
    c_pf_coil_turn : np.ndarray
        PF circuit current per turn at pulse times [A]
    res_pf_bus : np.ndarray
        PF busbar resistance for each circuit/group [ohm]

    Returns
    -------
    float
        busbar electrical energy loss over interval [J]
    """
    e_loss_pf_bus_j = 0.0e0

    for idx_group in range(n_pf_coil_groups):
        idx_group_circuit = pf_group_circuit_index[idx_group]
        c_pf_mean_a = 0.5e0 * (
            c_pf_coil_turn[idx_group_circuit, idx_time_interval + 1]
            + c_pf_coil_turn[idx_group_circuit, idx_time_interval]
        )
        e_loss_pf_bus_j += dt_pulse_phase_s * (c_pf_mean_a**2) * res_pf_bus[idx_group]

    return e_loss_pf_bus_j


def _pf_burn_current(
    c_pf_coil_turn_peak_input: float,
    c_pf_cs_coil_pulse_end_ma: float,
    c_pf_cs_coils_peak_ma: float,
) -> float:
    """Calculate pf burn current."""
    return c_pf_coil_turn_peak_input * c_pf_cs_coil_pulse_end_ma / c_pf_cs_coils_peak_ma


def _pf_coil_resistance(
    rho_pf_coil: float,
    r_pf_coil_middle: float,
    j_pf_coil_wp_peak: float,
    f_a_pf_coil_void: float,
    c_pf_cs_coils_peak_ma: float,
    n_pf_coil_turns: float,
    n_pf_coils_in_group: float,
) -> float:
    """Calculate pf coil resistance."""
    return (
        rho_pf_coil
        * 2.0e0
        * np.pi
        * r_pf_coil_middle
        * abs(
            j_pf_coil_wp_peak
            / ((1.0e0 - f_a_pf_coil_void) * 1.0e6 * c_pf_cs_coils_peak_ma)
        )
        * n_pf_coil_turns**2
        * n_pf_coils_in_group
    )


def _pf_bus_area(c_peak_a: float) -> float:
    """Calculate aluminium bus area [cm2] at 100 A/cm2."""
    return abs(c_peak_a) / 100.0e0


def _pf_bus_resistance(rhopfbus: float, pfbusl: float, area_cm2: float) -> float:
    """Calculate bus resistance [ohm]; resistivity includes the legacy factor."""
    return rhopfbus * pfbusl / (area_cm2 / 10000)


def _pf_circuit_resistance(coil_ohm: float, bus_ohm: float) -> float:
    """Calculate total circuit resistance [ohm]."""
    return coil_ohm + bus_ohm


def _pf_peak_voltage(cptburn: float, circuit_ohm: float) -> float:
    """Calculate peak resistive voltage [V]."""
    return abs(cptburn) * circuit_ohm


def _pf_peak_resistive_mw(voltage: float, cptburn: float) -> float:
    """Calculate peak resistive power [MW]."""
    return 1.0e-6 * voltage * abs(cptburn)


def _pf_bus_power_kw(bus_ohm: float, cptburn: float) -> float:
    """Calculate resistive power in a PF bus [kW]."""
    return 1.0e-3 * bus_ohm * cptburn**2


def _mw_to_kw(power_mw: float) -> float:
    """Convert MW to kW."""
    return 1.0e3 * power_mw


def _pf_interval_power_w(
    poloidalenergy: np.ndarray, times: tuple[float, ...], idx: int
) -> float:
    """Calculate the interval energy rate [W], or the legacy short-interval sentinel."""
    if abs(times[idx + 1] - times[idx]) > 1.0e0:
        return (poloidalenergy[idx + 1] - poloidalenergy[idx]) / (
            times[idx + 1] - times[idx]
        )
    return 9.9e9


def _pf_interval_duration_s(times: tuple[float, ...], interval: int) -> float:
    """Calculate the elapsed time across a PF interval [s]."""
    return times[interval + 1] - times[interval]


def _pf_mean_loss_mw(pfdissipation: np.ndarray, times: tuple[float, ...]) -> float:
    """Calculate mean pulse losses [MW] relative to the flat-top duration."""
    if times[4] - times[3] > 1.0e0:
        pfpower = sum(pfdissipation[:]) / (times[4] - times[3])
    else:
        pfpower = 0.0e0
    return pfpower / 1.0e6


def _pf_max_energy_mj(poloidalenergy: np.ndarray) -> float:
    """Calculate maximum stored energy [MJ]."""
    return 1.0e-6 * max(poloidalenergy)


def _pf_peak_rate_mw(poloidalpower: np.ndarray) -> float:
    """Calculate peak absolute stored energy rate [MW]."""
    return max(abs(poloidalpower)) / 1.0e6


def _pf_peak_mva(powpfr: float, powpfi: float, powpfr2: float) -> float:
    """Calculate maximum total PF demand [MVA]."""
    return max((powpfr + powpfi), powpfr2)


def _pf_supply_mva(vpfi: float, c_peak_a: float) -> float:
    """Calculate per-circuit PF supply rating [MVA]."""
    return 1.0e-6 * abs(vpfi * c_peak_a)


def _pf_mean_peak_current_ka(c_peak_a: float, pfckts: float) -> float:
    """Calculate the circuit's contribution to the mean peak current [kA]."""
    return 1.0e-3 * abs(c_peak_a) / pfckts


def _pf_interval_delta_j(poloidalenergy: np.ndarray, idx: int) -> float:
    """Calculate stored energy change across one interval [J]."""
    return poloidalenergy[idx + 1] - poloidalenergy[idx]


def _pf_sum_losses(storage_j: float, supply_j: float, bus_j: float) -> float:
    """Sum storage, power supply and busbar losses [J]."""
    return storage_j + supply_j + bus_j


def _pf_circuit_induction(
    idx_pf_coil: int,
    n_pf_cs_plasma_circuits: int,
    c_pf_coil_turn: np.ndarray,
    ind_pf_cs_plasma_mutual: np.ndarray,
    timing: tuple[int, float],
) -> tuple[float, float, np.ndarray]:
    """Sum coupled voltages [V], MVA and flux linkage [Wb] for one coil."""
    n_points, delktim = timing
    voltage_mva = np.zeros(2)
    inductxcurrent = np.zeros(n_points)
    for idx_circuit in range(n_pf_cs_plasma_circuits):
        vpfij = (
            ind_pf_cs_plasma_mutual[idx_pf_coil, idx_circuit]
            * (c_pf_coil_turn[idx_circuit, 2] - c_pf_coil_turn[idx_circuit, 1])
            / delktim
        )
        voltage_mva[0] += vpfij
        voltage_mva[1] += vpfij * c_pf_coil_turn[idx_pf_coil, 2] / 1.0e6
        for idx_time in range(n_points):
            inductxcurrent[idx_time] += (
                ind_pf_cs_plasma_mutual[idx_pf_coil, idx_circuit]
                * c_pf_coil_turn[idx_circuit, idx_time]
            )
    return voltage_mva[0], voltage_mva[1], inductxcurrent


def _pf_inductive_demand(
    n_pf_cs_plasma_circuits: int,
    group_sizes: np.ndarray,
    n_pf_coil_turns: np.ndarray,
    c_pf_coil_turn: np.ndarray,
    ind_pf_cs_plasma_mutual: np.ndarray,
    res_pf_circuit_total: np.ndarray,
    timing: tuple[int, float],
) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    """Calculate PF voltages, stored energies [J] and peak supply terms."""
    n_points, _ = timing
    n_pf_coil_groups = len(group_sizes)
    powpfii = np.zeros((NGC2,))
    vpfi = np.zeros((NGC2,))
    poloidalenergy = np.zeros(n_points)
    powpfi = 0.0e0
    powpfr = 0.0e0
    powpfr2 = 0.0e0

    # Initialize circuit slots, including the plasma; keep the bounds check.
    for idx_circuit in range(n_pf_cs_plasma_circuits):
        powpfii[idx_circuit] = 0.0e0
        vpfi[idx_circuit] = 0.0e0

    idx_pf_coil = -1
    poloidalenergy[:] = 0.0e0
    for idx_group in range(n_pf_coil_groups):  # Loop over all groups of PF coils.
        for _ in range(group_sizes[idx_group]):  # Loop over all coils in each group
            idx_pf_coil += 1
            vpfi[idx_pf_coil], powpfii[idx_pf_coil], inductxcurrent = (
                _pf_circuit_induction(
                    idx_pf_coil,
                    n_pf_cs_plasma_circuits,
                    c_pf_coil_turn,
                    ind_pf_cs_plasma_mutual,
                    timing,
                )
            )

            # Stored poloidal field energy at each pulse point [J].
            for idx_time in range(n_points):
                poloidalenergy[idx_time] += (
                    0.5e0
                    * inductxcurrent[idx_time]
                    * c_pf_coil_turn[idx_pf_coil, idx_time]
                )

            powpfr += _pf_resistive_mw(
                n_pf_coil_turns[idx_pf_coil],
                c_pf_coil_turn[idx_pf_coil, 2],
                res_pf_circuit_total[idx_group],
            )
            powpfr2 += _pf_resistive_mw(
                n_pf_coil_turns[idx_pf_coil],
                c_pf_coil_turn[idx_pf_coil, 4],
                res_pf_circuit_total[idx_group],
            )
            powpfi += powpfii[idx_pf_coil]

    return vpfi, poloidalenergy, powpfr, powpfi, powpfr2


def _pf_resistive_mw(turns: float, current_a: float, resistance: float) -> float:
    """Calculate the legacy resistive power term at a pulse point [MW]."""
    return turns * current_a * resistance / 1.0e6


def _fw_blkt_pump_mw(
    p_fw_coolant_pump_mw: float, p_blkt_coolant_pump_mw: float
) -> float:
    """Calculate fw blkt pump mw."""
    return p_fw_coolant_pump_mw + p_blkt_coolant_pump_mw


def _mechanical_pump_total_mw(
    p_fw_blkt_coolant_pump_mw: float,
    p_blkt_breeder_pump_mw: float,
    p_shld_coolant_pump_mw: float,
    p_div_coolant_pump_mw: float,
) -> float:
    """Calculate mechanical pump total mw."""
    return (
        p_fw_blkt_coolant_pump_mw
        + p_blkt_breeder_pump_mw
        + p_shld_coolant_pump_mw
        + p_div_coolant_pump_mw
    )


def _electrical_pump_total_mw(
    p_fw_blkt_coolant_pump_elec_mw: float,
    p_blkt_breeder_pump_elec_mw: float,
    p_shld_coolant_pump_elec_mw: float,
    p_div_coolant_pump_elec_mw: float,
) -> float:
    """Calculate electrical pump total mw."""
    return (
        p_fw_blkt_coolant_pump_elec_mw
        + p_blkt_breeder_pump_elec_mw
        + p_shld_coolant_pump_elec_mw
        + p_div_coolant_pump_elec_mw
    )


def _pump_losses_mw(
    p_coolant_pump_elec_total_mw: float, p_coolant_pump_total_mw: float
) -> float:
    """Calculate pump losses mw."""
    return p_coolant_pump_elec_total_mw - p_coolant_pump_total_mw


def _hcd_losses_mw(
    p_hcd_electric_total_mw: float, p_hcd_injected_total_mw: float
) -> float:
    """Calculate hcd losses mw."""
    return p_hcd_electric_total_mw - p_hcd_injected_total_mw


def _breeder_heat_mw(
    p_blkt_nuclear_heat_total_mw: float,
    f_nuc_pow_bz_liq: float,
    p_blkt_breeder_pump_mw: float,
) -> float:
    """Calculate breeder heat mw."""
    return (p_blkt_nuclear_heat_total_mw * f_nuc_pow_bz_liq) + p_blkt_breeder_pump_mw


def _fw_blkt_nuclear_and_radiated_mw(
    p_fw_nuclear_heat_total_mw: float,
    p_fw_rad_total_mw: float,
    p_blkt_nuclear_heat_total_mw: float,
) -> float:
    """Sum nuclear and radiated heat deposited in the first wall and blanket."""
    return p_fw_nuclear_heat_total_mw + p_fw_rad_total_mw + p_blkt_nuclear_heat_total_mw


def _fw_blkt_with_breeder_heat_mw(
    nuclear_and_radiated_mw: float,
    p_blkt_breeder_pump_mw: float,
    p_fw_blkt_coolant_pump_mw: float,
    p_beam_orbit_loss_mw: float,
    p_fw_alpha_mw: float,
    p_beam_shine_through_mw: float,
) -> float:
    """Calculate heat [MW] deposited in the first wall and dual-coolant blanket."""
    return (
        nuclear_and_radiated_mw
        + p_blkt_breeder_pump_mw
        + p_fw_blkt_coolant_pump_mw
        + p_beam_orbit_loss_mw
        + p_fw_alpha_mw
        + p_beam_shine_through_mw
    )


def _fw_blkt_heat_mw(
    p_fw_nuclear_heat_total_mw: float,
    p_fw_rad_total_mw: float,
    p_blkt_nuclear_heat_total_mw: float,
    p_fw_blkt_coolant_pump_mw: float,
    p_beam_orbit_loss_mw: float,
    p_fw_alpha_mw: float,
    p_beam_shine_through_mw: float,
) -> float:
    """Calculate fw blkt heat mw."""
    return (
        p_fw_nuclear_heat_total_mw
        + p_fw_rad_total_mw
        + p_blkt_nuclear_heat_total_mw
        + p_fw_blkt_coolant_pump_mw
        + p_beam_orbit_loss_mw
        + p_fw_alpha_mw
        + p_beam_shine_through_mw
    )


def _fw_heat_mw(
    p_fw_nuclear_heat_total_mw: float,
    p_fw_rad_total_mw: float,
    p_fw_coolant_pump_mw: float,
    p_beam_orbit_loss_mw: float,
    p_fw_alpha_mw: float,
    p_beam_shine_through_mw: float,
) -> float:
    """Calculate fw heat mw."""
    return (
        p_fw_nuclear_heat_total_mw
        + p_fw_rad_total_mw
        + p_fw_coolant_pump_mw
        + p_beam_orbit_loss_mw
        + p_fw_alpha_mw
        + p_beam_shine_through_mw
    )


def _blanket_heat_mw(
    p_blkt_nuclear_heat_total_mw: float, p_blkt_coolant_pump_mw: float
) -> float:
    """Calculate blanket heat mw."""
    return p_blkt_nuclear_heat_total_mw + p_blkt_coolant_pump_mw


def _shield_heat_mw(
    p_cp_shield_nuclear_heat_mw: float,
    p_shld_nuclear_heat_mw: float,
    p_shld_coolant_pump_mw: float,
) -> float:
    """Calculate shield heat mw."""
    return p_cp_shield_nuclear_heat_mw + p_shld_nuclear_heat_mw + p_shld_coolant_pump_mw


def _divertor_heat_mw(
    p_plasma_separatrix_mw: float,
    p_div_nuclear_heat_total_mw: float,
    p_div_rad_total_mw: float,
    p_div_coolant_pump_mw: float,
) -> float:
    """Calculate divertor heat mw."""
    return (
        p_plasma_separatrix_mw
        + (p_div_nuclear_heat_total_mw + p_div_rad_total_mw)
        + p_div_coolant_pump_mw
    )


def _fw_div_heat_mw(
    p_fw_heat_deposited_mw: float, p_div_heat_deposited_mw: float
) -> float:
    """Calculate fw div heat mw."""
    return p_fw_heat_deposited_mw + p_div_heat_deposited_mw


def _divertor_heat_fraction(
    p_div_heat_deposited_mw: float, p_plant_primary_heat_mw: float
) -> float:
    """Calculate divertor heat fraction."""
    return p_div_heat_deposited_mw / p_plant_primary_heat_mw


def _divertor_efficiency_loss(f_p_div_primary_heat: float) -> float:
    """Calculate divertor efficiency loss."""
    return 0.339 * f_p_div_primary_heat


def _hcd_secondary_heat_mw(
    p_fw_hcd_nuclear_heat_mw: float, p_fw_hcd_rad_total_mw: float
) -> float:
    """Calculate hcd secondary heat mw."""
    return p_fw_hcd_nuclear_heat_mw + p_fw_hcd_rad_total_mw


def _primary_heat_exchanger_count(p_plant_primary_heat_mw: float) -> int:
    """Calculate primary heat exchanger count."""
    return math.ceil(p_plant_primary_heat_mw / 1000.0e0)


def _ccfe_divertor_efficiency(delta_eta: float) -> float:
    """Calculate ccfe divertor efficiency."""
    return 0.411e0 - delta_eta


def _rankine_efficiency(temp_turbine_coolant_in: float, delta_eta: float) -> float:
    """Calculate rankine efficiency."""
    return 0.1802e0 * np.log(temp_turbine_coolant_in) - 0.7823 - delta_eta


def _aluminium_cryo_heat_w(
    p_cp_resistive: float,
    p_tf_leg_resistive: float,
    p_tf_joints_resistive: float,
    pnuc_cp_tf: float,
) -> float:
    """Calculate aluminium cryo heat w."""
    return (
        p_cp_resistive + p_tf_leg_resistive + p_tf_joints_resistive + pnuc_cp_tf * 1.0e6
    )


def _equivalent_cryo_load_kw(
    helpow: float, temp_tf_cryo: float, helpow_cryal: float, temp_cp_coolant_inlet: float
) -> float:
    """Calculate equivalent cryo load kw."""
    return (
        helpow * ((293 / temp_tf_cryo) - 1) / ((293 / 4.5) - 1)
        + helpow_cryal * ((293 / temp_cp_coolant_inlet) - 1) / ((293 / 4.5) - 1)
    ) / 1.0e3


def _conduction_heat_w(coldmass: float) -> float:
    """Calculate conduction heat w."""
    return 4.3e-4 * coldmass


def _tf_shell_heat_w(tfcryoarea: float) -> float:
    """Calculate tf shell heat w."""
    return 2.0e0 * tfcryoarea


def _tf_nuclear_heat_w(p_tf_nuclear_heat_mw: float) -> float:
    """Calculate tf nuclear heat w."""
    return 1.0e6 * p_tf_nuclear_heat_mw


def _pf_ac_heat_w(ensxpfm: float, t_plant_pulse_plasma_present: float) -> float:
    """Calculate pf ac heat w."""
    return 1.0e3 * ensxpfm / t_plant_pulse_plasma_present


def _tf_current_lead_heat_w(n_tf_coils: float, c_tf_turn: float) -> float:
    """Calculate tf current lead heat w."""
    return 13.6e-3 * n_tf_coils * c_tf_turn


def _misc_cryo_heat_w(qss: float, qnuc: float, qac: float, qcl: float) -> float:
    """Calculate misc cryo heat w."""
    return 0.45e0 * (qss + qnuc + qac + qcl)


def _pump_electrical_mw(power_mw: float, eta: float) -> float:
    """Calculate coolant pump electrical demand [MW]."""
    return power_mw / eta


def _primary_heat_mw(fw_blkt_mw: float, shield_primary_mw: float) -> float:
    """Calculate primary heat without divertor heat [MW]."""
    return fw_blkt_mw + shield_primary_mw


def _primary_heat_with_divertor_mw(
    fw_blkt_mw: float, shield_primary_mw: float, divertor_mw: float
) -> float:
    """Calculate primary heat including divertor heat [MW]."""
    return fw_blkt_mw + shield_primary_mw + divertor_mw


def _turbine_inlet_k(outlet_temperature_k: float) -> float:
    """Apply the 20 K approach temperature to the coolant outlet."""
    return outlet_temperature_k - 20.0e0


def _sco2_efficiency(temp_turbine_coolant_in: float) -> float:
    """Calculate the Harrington supercritical CO2 cycle efficiency."""
    return 0.4347e0 * np.log(temp_turbine_coolant_in) - 2.5043e0


def _cryo_electrical_mw(temp_cryo: float, eff_tf_cryo: float, helpow: float) -> float:
    """Calculate Carnot-scaled cryogenic plant power [MW]."""
    return (
        1.0e-6 * (constants.TEMP_ROOM - temp_cryo) / (eff_tf_cryo * temp_cryo) * helpow
    )


def _reported_cryo_load_mw(load_w: float) -> float:
    """Scale an individual cryogenic heat load for reporting [MW]."""
    return load_w / 1.0e6


def _reported_total_cryo_mw(helpow: float, helpow_cryal: float) -> float:
    """Add the cryogenic heat loads and scale the result for reporting [MW]."""
    return (helpow + helpow_cryal) * 1.0e-6


def _total_cryo_heat_w(
    qmisc: float, qss: float, qnuc: float, qac: float, qcl: float
) -> float:
    """Sum cryogenic heat components [W], clamped at zero."""
    return max(0.0e0, qmisc + qss + qnuc + qac + qcl)


def _pf_resistive_power_mw(srcktpm: float) -> float:
    """Calculate pf resistive power mw."""
    return 1.0e-3 * srcktpm


def _pulsed_ac_load_mw(
    coil_loads_mw: tuple[float, float, float],
    crymw: float,
    vachtmw: float,
    p_coolant_pump_elec_total_mw: float,
    p_tritium_plant_electric_mw: float,
    pheatingmw: float,
) -> float:
    """Sum pulsed AC loads [MW]; coil loads are PF, divertor, and TF."""
    ppfmw, bdvmw, ptfmw = coil_loads_mw
    return (
        ppfmw
        + bdvmw
        + ptfmw
        + crymw
        + vachtmw
        + p_coolant_pump_elec_total_mw
        + p_tritium_plant_electric_mw
        + pheatingmw
    )


def _low_voltage_load_mw(
    p_plant_electric_base_total_mw: float,
    p_tritium_plant_electric_mw: float,
    p_coolant_pump_elec_total_mw: float,
    vachtmw: float,
    crymw: float,
    ppfmw: float,
) -> float:
    """Calculate low voltage load mw."""
    return (
        p_plant_electric_base_total_mw
        + p_tritium_plant_electric_mw
        + p_coolant_pump_elec_total_mw
        + vachtmw
        + 0.5e0 * (crymw + ppfmw)
    )


def _base_electric_load_mw(
    p_plant_electric_base: float,
    a_plant_floor_effective: float,
    pflux_plant_floor_electric: float,
) -> float:
    """Calculate base electric load mw."""
    return (
        p_plant_electric_base * 1.0e-6
        + a_plant_floor_effective * (pflux_plant_floor_electric * 1.0e-3) / 1000.0e0
    )


def _core_load_mw(
    p_cryo_plant_electric_mw: float,
    fachtmw: float,
    p_cp_coolant_pump_elec_mw: float,
    p_tf_electric_supplies_mw: float,
    p_tritium_plant_electric_mw: float,
    vachtmw: float,
    p_pf_electric_supplies_mw: float,
) -> float:
    """Calculate core load mw."""
    return (
        p_cryo_plant_electric_mw
        + fachtmw
        + p_cp_coolant_pump_elec_mw
        + p_tf_electric_supplies_mw
        + p_tritium_plant_electric_mw
        + vachtmw
        + p_pf_electric_supplies_mw
    )


def _plant_secondary_heat_mw(
    p_plant_core_systems_elec_mw: float,
    p_plasma_ohmic_mw: float,
    p_hcd_electric_loss_mw: float,
    p_coolant_pump_loss_total_mw: float,
    secondary_heat_mw: tuple[float, float, float],
    p_tf_nuclear_heat_mw: float,
) -> float:
    """Sum secondary heat; the cooling loads are divertor, shield, and HCD [MW]."""
    p_div_secondary_heat_mw, p_shld_secondary_heat_mw, p_hcd_secondary_heat_mw = (
        secondary_heat_mw
    )
    return (
        p_plant_core_systems_elec_mw
        - p_plasma_ohmic_mw
        + p_hcd_electric_loss_mw
        + p_coolant_pump_loss_total_mw
        + p_div_secondary_heat_mw
        + p_shld_secondary_heat_mw
        + p_hcd_secondary_heat_mw
        + p_tf_nuclear_heat_mw
    )


def _gross_electric_with_breeder_mw(
    p_plant_primary_heat_mw: float,
    p_blkt_liquid_breeder_heat_deposited_mw: float,
    eta_turbine: float,
    etath_liq: float,
) -> float:
    """Calculate gross electric with breeder mw."""
    return (
        p_plant_primary_heat_mw - p_blkt_liquid_breeder_heat_deposited_mw
    ) * eta_turbine + p_blkt_liquid_breeder_heat_deposited_mw * etath_liq


def _gross_electric_mw(p_plant_primary_heat_mw: float, eta_turbine: float) -> float:
    """Calculate gross electric mw."""
    return p_plant_primary_heat_mw * eta_turbine


def _turbine_loss_mw(p_plant_primary_heat_mw: float, eta_turbine: float) -> float:
    """Calculate turbine loss mw."""
    return p_plant_primary_heat_mw * (1 - eta_turbine)


def _recirculating_power_mw(
    p_plant_core_systems_elec_mw: float,
    p_hcd_electric_total_mw: float,
    p_coolant_pump_elec_total_mw: float,
) -> float:
    """Calculate recirculating power mw."""
    return (
        p_plant_core_systems_elec_mw
        + p_hcd_electric_total_mw
        + p_coolant_pump_elec_total_mw
    )


def _net_power_mw(
    p_plant_electric_gross_mw: float, p_plant_electric_recirc_mw: float
) -> float:
    """Calculate net power mw."""
    return p_plant_electric_gross_mw - p_plant_electric_recirc_mw


def _recirculating_fraction(
    p_plant_electric_gross_mw: float, p_plant_electric_net_mw: float
) -> float:
    """Calculate recirculating fraction."""
    return (
        p_plant_electric_gross_mw - p_plant_electric_net_mw
    ) / p_plant_electric_gross_mw


def _pulse_power_profiles(
    n_steps: int,
    steady_loads_mw: tuple[float, float, float, float, float],
    p_pf_electric_supplies_mw: float,
    burn_powers_mw: tuple[float, float, float, float],
) -> tuple[np.ndarray, ...]:
    """Build pulse profiles [MW] from steady and phase-dependent loads.

    Steady loads are base, cryogenic, tritium, vacuum, and TF, in order.
    Burn powers are coolant pumps, HCD, fusion, and gross electric power.
    """
    pump_mw, hcd_mw, fusion_mw, gross_mw = burn_powers_mw
    fusion = _burn_phase_profile(n_steps, fusion_mw)
    base, cryo, tritium, vacuum, tf = (
        _constant_load_profile(n_steps, load_mw) for load_mw in steady_loads_mw
    )
    pf = _pf_supply_profile(n_steps, p_pf_electric_supplies_mw)
    pump = _burn_phase_profile(n_steps, -pump_mw)
    hcd = _burn_phase_profile(n_steps, -hcd_mw)
    gross = _burn_phase_profile(n_steps, gross_mw)
    net = _net_electric_profile_mw(
        gross, (base, cryo, tritium, vacuum, tf, pf, pump, hcd)
    )
    return base, gross, net, hcd, pump, tf, pf, vacuum, tritium, cryo, fusion


def _constant_load_profile(n_steps: int, load_mw: float) -> np.ndarray:
    """Represent a steady electrical demand as a negative load [MW]."""
    profile = np.zeros(n_steps)
    profile[:] = -load_mw
    return profile


def _burn_phase_profile(n_steps: int, power_mw: float) -> np.ndarray:
    """Apply signed power from the fusion ramp through the burn [MW]."""
    profile = np.zeros(n_steps)
    profile[2:5] = power_mw
    return profile


def _pf_supply_profile(n_steps: int, supply_mw: float) -> np.ndarray:
    """Apply a negative PF load during ramp-up and burn [MW]."""
    profile = np.zeros(n_steps)
    profile[0] = 0  # Preserve the index error for a zero-length profile.
    profile[1:5] = -supply_mw
    return profile


def _net_electric_profile_mw(
    gross_mw: np.ndarray, load_profiles_mw: tuple[np.ndarray, ...]
) -> np.ndarray:
    """Apply the signed loads in order to the gross profile without mutation."""
    return reduce(add, load_profiles_mw, gross_mw)


def _pulse_net_electric_energy(
    p_plant_electric_net_profile_mw: np.ndarray, times_s: tuple[float, ...]
) -> tuple[float, float]:
    """Integrate the net MW profile over pulse times [s]; return kWh and MJ."""
    # Integrate net electric power over the pulse to get total energy produced (MJ)
    # Assume t_steps in seconds, power in MW, so energy in MJ
    energy_made_mj = sp.integrate.trapezoid(p_plant_electric_net_profile_mw, times_s)
    energy_made_kwh = energy_made_mj / 3.6

    return energy_made_kwh, energy_made_mj


def _power_profiles_adapter(
    steady_loads_mw: tuple[float, float, float, float, float],
    p_pf_electric_supplies_mw: float,
    burn_powers_mw: tuple[float, float, float, float],
    p_plant_electric_net_mw: float,
    pulse_timings: PulseTimings,
) -> tuple[
    float,
    float,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
]:
    """Check the burn mismatch before integrating the newly built profiles."""
    profiles = _pulse_power_profiles(
        pulse_timings.n_pulse_points_total,
        steady_loads_mw,
        p_pf_electric_supplies_mw,
        burn_powers_mw,
    )
    p_plant_electric_net_profile_mw = profiles[2]
    if not np.isclose(p_plant_electric_net_profile_mw[3], p_plant_electric_net_mw):
        logger.error(
            "Calculated net electric power during burn does not match input value."
            f"Calculated: {p_plant_electric_net_profile_mw[3]}, "
            f"Input: {p_plant_electric_net_mw}"
        )

    energy_made_kwh, energy_made_mj = _pulse_net_electric_energy(
        p_plant_electric_net_profile_mw, pulse_timings.total_pulse_cumulative
    )
    return energy_made_kwh, energy_made_mj, *profiles


class Power(Model):
    """Power model for the fusion reactor."""

    def __init__(self):
        self.outfile = constants.NOUT
        self.mfile = constants.MFILE

    def output(self):
        """Write the results to the main output file (OUT.DAT)."""
        # Toroidal field coil power model
        self.tfpwr(output=True)

        # Poloidal field coil power model !
        self.pfpwr(
            output=True,
            pulse_timings=PulseTimings(
                t_plant_pulse_coil_precharge=self.data.times.t_plant_pulse_coil_precharge,
                t_plant_pulse_plasma_current_ramp_up=self.data.times.t_plant_pulse_plasma_current_ramp_up,
                t_plant_pulse_fusion_ramp=self.data.times.t_plant_pulse_fusion_ramp,
                t_plant_pulse_burn=self.data.times.t_plant_pulse_burn,
                t_plant_pulse_plasma_current_ramp_down=self.data.times.t_plant_pulse_plasma_current_ramp_down,
                t_plant_pulse_dwell=self.data.times.t_plant_pulse_dwell,
            ),
        )

        # Plant AC power requirements
        self.acpow(output=True)

        # Plant heat transport pt 2 & 3
        self.output_cryogenics()
        self.output_plant_thermal_powers()
        self.output_plant_electric_powers()
        self.output_power_profiles_over_time()

    def run(self):
        """Caller for the power model"""
        # Toroidal field coil power model
        self.tfpwr(output=False)

        # Poloidal field coil power model
        self.pfpwr(
            output=False,
            pulse_timings=PulseTimings(
                t_plant_pulse_coil_precharge=self.data.times.t_plant_pulse_coil_precharge,
                t_plant_pulse_plasma_current_ramp_up=self.data.times.t_plant_pulse_plasma_current_ramp_up,
                t_plant_pulse_fusion_ramp=self.data.times.t_plant_pulse_fusion_ramp,
                t_plant_pulse_burn=self.data.times.t_plant_pulse_burn,
                t_plant_pulse_plasma_current_ramp_down=self.data.times.t_plant_pulse_plasma_current_ramp_down,
                t_plant_pulse_dwell=self.data.times.t_plant_pulse_dwell,
            ),
        )

        # Plant heat transport part 1
        self.component_thermal_powers()

        # Cryoplant loads
        self.calculate_cryo_loads()

    @staticmethod
    def _pf_loss_storage_j(
        e_pf_delta_j: float, f_p_pf_energy_store_loss: float
    ) -> float:
        """
        Energy storage loss over an interval [J]

        Loss = f_p_pf_energy_store_loss * |ΔE_PF|
        Ref: M. Kovari, "PF power supplies accounting 2, Issue #972"

        Parameters
        ----------
        e_pf_delta_j : float
            change in stored poloidal magnetic energy over interval [J]
        f_p_pf_energy_store_loss : float

        Returns
        -------
        float
            energy storage electrical loss over interval [J]
        """
        return _pf_loss_storage_j(e_pf_delta_j, f_p_pf_energy_store_loss)

    @staticmethod
    def _pf_loss_power_supply_j(
        idx_time_interval: int,
        n_pf_cs_plasma_circuits: int,
        c_pf_coil_turn: np.ndarray,
        ind_pf_cs_plasma_mutual: np.ndarray,
        f_p_pf_psu_loss: float,
    ) -> float:
        """
        Power supply conversion loss over interval idx_time_interval
        -> idx_time_interval+1 [J]
        Implements: sum_i (k_ps/2) * | (I_i[n+1] + I_i[n])
        * sum_j M_ij (I_j[n+1] - I_j[n]) |
        Ref: M. Kovari, "PF power supplies accounting 2, Issue #972"

        Parameters
        ----------
        idx_time_interval : int
            index of time interval (n -> n+1)
        n_pf_cs_plasma_circuits : int
        c_pf_coil_turn : np.ndarray
            PF circuit current per turn at pulse times [A]
        ind_pf_cs_plasma_mutual : np.ndarray
            mutual inductance matrix between PF circuits [H]
        f_p_pf_psu_loss: float
            Fraction of inductive power flow lost in the PF power supplies/converters

        Returns
        -------
        float
            power supply electrical energy loss over interval [J]
        """
        return _pf_loss_power_supply_j(
            idx_time_interval,
            n_pf_cs_plasma_circuits,
            c_pf_coil_turn,
            ind_pf_cs_plasma_mutual,
            f_p_pf_psu_loss,
        )

    @staticmethod
    def _pf_loss_busbar_j(
        idx_time_interval: int,
        dt_pulse_phase_s: float,
        n_pf_coil_groups: int,
        pf_group_circuit_index: np.ndarray,
        c_pf_coil_turn: np.ndarray,
        res_pf_bus: np.ndarray,
    ) -> float:
        """
        Busbar resistive loss over interval idx_time_interval -> idx_time_interval+1 [J]
        Loss = Δt * sum_groups (I_mean^2 * R_bus)
        Ref: M. Kovari, "PF power supplies accounting 2, Issue #972"

        Parameters
        ----------
        idx_time_interval : int
            index of time interval (n -> n+1)
        dt_pulse_phase_s : float
            duration of pulse interval [s]
        n_pf_coil_groups : int
            number of PF coil groups/circuits
        pf_group_circuit_index : np.ndarray
            mapping from PF group to representative circuit index
        c_pf_coil_turn : np.ndarray
            PF circuit current per turn at pulse times [A]
        res_pf_bus : np.ndarray
            PF busbar resistance for each circuit/group [ohm]

        Returns
        -------
        float
            busbar electrical energy loss over interval [J]
        """
        return _pf_loss_busbar_j(
            idx_time_interval,
            dt_pulse_phase_s,
            n_pf_coil_groups,
            pf_group_circuit_index,
            c_pf_coil_turn,
            res_pf_bus,
        )

    def _pf_loss_interval_total_j(
        self,
        idx_time_interval: int,
        f_p_pf_energy_store_loss: float,
        dt_pulse_phase_s: float,
        poloidalenergy: np.ndarray,
        n_pf_coil_groups: int,
        pf_group_circuit_index: np.ndarray,
        n_pf_cs_plasma_circuits: int,
        c_pf_coil_turn: np.ndarray,
        ind_pf_cs_plasma_mutual: np.ndarray,
        res_pf_bus: np.ndarray,
    ) -> float:
        """
        Total PF electrical energy dissipated over interval idx_time_interval ->
        idx_time_interval+1 [J]
        = storage + power supply + busbar
        Ref: M. Kovari, "PF power supplies accounting 2, Issue #972".

        Parameters
        ----------
        idx_time_interval : int
            index of time interval (n -> n+1)
        f_p_pf_energy_store_loss : float
        dt_pulse_phase_s : float
            duration of pulse interval [s]
        poloidalenergy : np.ndarray
            stored poloidal magnetic energy at pulse times [J]
        n_pf_coil_groups : int
            number of PF coil groups/circuits
        pf_group_circuit_index : np.ndarray
            mapping from PF group to representative circuit index
        n_pf_cs_plasma_circuits : int
        c_pf_coil_turn : np.ndarray
            PF circuit current per turn at pulse times [A]
        ind_pf_cs_plasma_mutual : np.ndarray
            mutual inductance matrix between PF circuits [H]
        res_pf_bus : np.ndarray
            PF busbar resistance for each circuit/group [ohm]

        Returns
        -------
        float
            total PF electrical energy dissipated over interval [J]
        """
        if dt_pulse_phase_s <= 0.0e0:
            return 0.0e0

        e_pf_delta_j = _pf_interval_delta_j(poloidalenergy, idx_time_interval)
        e_loss_pf_store_j = self._pf_loss_storage_j(
            e_pf_delta_j=e_pf_delta_j, f_p_pf_energy_store_loss=f_p_pf_energy_store_loss
        )

        e_loss_pf_psu_j = self._pf_loss_power_supply_j(
            idx_time_interval=idx_time_interval,
            n_pf_cs_plasma_circuits=n_pf_cs_plasma_circuits,
            c_pf_coil_turn=c_pf_coil_turn,
            ind_pf_cs_plasma_mutual=ind_pf_cs_plasma_mutual,
            f_p_pf_psu_loss=self.data.pf_power.f_p_pf_psu_loss,
        )

        e_loss_pf_bus_j = self._pf_loss_busbar_j(
            idx_time_interval=idx_time_interval,
            dt_pulse_phase_s=dt_pulse_phase_s,
            n_pf_coil_groups=n_pf_coil_groups,
            pf_group_circuit_index=pf_group_circuit_index,
            c_pf_coil_turn=c_pf_coil_turn,
            res_pf_bus=res_pf_bus,
        )

        return _pf_sum_losses(e_loss_pf_store_j, e_loss_pf_psu_j, e_loss_pf_bus_j)

    def pfpwr(self, output: bool, pulse_timings: PulseTimings):
        """PF coil power supply requirements

        This routine calculates the MVA, power and energy requirements
        for the PF coil systems.  Units are MW and MVA for power terms.
        The routine checks at the beginning of the flattop for the
        peak MVA, and at the end of flattop for the peak stored energy.
        The reactive (inductive) components use waves to calculate the
        dI/dt at the time periods.

        Parameters
        ----------
        output : bool
            If True, write results to output files.
        pulse_timings : PulseTimings
            Pulse timing dataclass
        """
        # Local aliases for readability (no functional change)
        c_pf_coil_turn = self.data.pf_coil.c_pf_coil_turn  # [A]
        ind_pf_cs_plasma_mutual = self.data.pf_coil.ind_pf_cs_plasma_mutual  # [H]
        f_p_pf_energy_store_loss = (
            self.data.pf_power.f_p_pf_energy_store_loss
        )  # [unitless]
        n_pf_cs_plasma_circuits = self.data.pf_coil.n_pf_cs_plasma_circuits  # [unitless]

        res_pf_coil = np.zeros((NGC2,))
        res_pf_circuit_total = np.zeros((NGC2,))
        albusa = np.zeros((NGC2,))
        res_pf_bus = np.zeros((NGC2,))
        v_pf_circuit_peak = np.zeros((NGC2,))
        p_pf_circuit_resistive_peak = np.zeros((NGC2,))
        psmva = np.zeros((NGC2,))
        pfdissipation = np.zeros(pulse_timings.n_pf_active_points_intervals)

        #  Bus length
        pfbusl = _pf_bus_length(self.data.physics.rmajor)

        #  PF coil resistive power requirements
        #  Bussing losses assume aluminium bussing with 100 A/cm**2
        ic = -1
        n_pf_coil_groups = self.data.pf_coil.n_pf_coil_groups
        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            n_pf_coil_groups += 1

        # Map PF group to representative circuit index (used for busbar I^2R per circuit)
        pf_group_circuit_index = np.zeros((n_pf_coil_groups,), dtype=int)

        self.data.pf_power.srcktpm = 0.0e0
        pfbuspwr = 0.0e0

        for a_pf_bus_cm in range(n_pf_coil_groups):
            ic += self.data.pf_coil.n_pf_coils_in_group[a_pf_bus_cm]
            pf_group_circuit_index[a_pf_bus_cm] = ic

            #  Section area of aluminium bussing for circuit (cm**2)
            #  self.data.pf_coil.c_pf_coil_turn_peak_input : max current per turn of
            # coil (A)
            albusa[a_pf_bus_cm] = _pf_bus_area(
                self.data.pf_coil.c_pf_coil_turn_peak_input[ic]
            )

            #  Resistance of bussing for circuit (ohm)
            #  pfbusl : bus length for each PF circuit (m)
            #  res_pf_bus[a_pf_bus_cm] = 1.5e0 * 2.62e-4 * pfbusl / albusa[a_pf_bus_cm]
            #  I have removed the fudge factor of 1.5 but included it in the value
            # of rhopfbus
            res_pf_bus[a_pf_bus_cm] = _pf_bus_resistance(
                self.data.pf_coil.rhopfbus, pfbusl, albusa[a_pf_bus_cm]
            )

            #  Total PF coil resistance (during burn)
            #  self.data.pf_coil.c_pf_cs_coils_peak_ma : maximum current in coil (A)
            res_pf_coil[a_pf_bus_cm] = _pf_coil_resistance(
                self.data.pf_coil.rho_pf_coil,
                self.data.pf_coil.r_pf_coil_middle[ic],
                self.data.pf_coil.j_pf_coil_wp_peak[ic],
                self.data.pf_coil.f_a_pf_coil_void[ic],
                self.data.pf_coil.c_pf_cs_coils_peak_ma[ic],
                self.data.pf_coil.n_pf_coil_turns[ic],
                self.data.pf_coil.n_pf_coils_in_group[a_pf_bus_cm],
            )

            res_pf_circuit_total[a_pf_bus_cm] = _pf_circuit_resistance(
                res_pf_coil[a_pf_bus_cm], res_pf_bus[a_pf_bus_cm]
            )  # total resistance of circuit (ohms)
            cptburn = _pf_burn_current(
                self.data.pf_coil.c_pf_coil_turn_peak_input[ic],
                self.data.pf_coil.c_pf_cs_coil_pulse_end_ma[ic],
                self.data.pf_coil.c_pf_cs_coils_peak_ma[ic],
            )
            v_pf_circuit_peak[a_pf_bus_cm] = _pf_peak_voltage(
                cptburn, res_pf_circuit_total[a_pf_bus_cm]
            )  # peak resistive voltage (V)
            p_pf_circuit_resistive_peak[a_pf_bus_cm] = _pf_peak_resistive_mw(
                v_pf_circuit_peak[a_pf_bus_cm], cptburn
            )  # peak resistive power (MW)

            #  Compute the sum of resistive power in the PF circuits, kW
            pfbuspwr += _pf_bus_power_kw(res_pf_bus[a_pf_bus_cm], cptburn)
            self.data.pf_power.srcktpm += _mw_to_kw(
                p_pf_circuit_resistive_peak[a_pf_bus_cm]
            )

        #  Inductive MVA requirements, and stored energy
        #  Use the timing object passed into pfpwr as the source of truth.
        delktim = pulse_timings.t_plant_pulse_plasma_current_ramp_up

        #  PF system (including Central Solenoid solenoid) inductive MVA requirements
        #  self.data.pf_coil.c_pf_coil_turn(i,j) : current per turn of coil i at (end)
        # time period j (A)
        vpfi, poloidalenergy, powpfr, powpfi, powpfr2 = _pf_inductive_demand(
            n_pf_cs_plasma_circuits,
            self.data.pf_coil.n_pf_coils_in_group[:n_pf_coil_groups],
            self.data.pf_coil.n_pf_coil_turns,
            c_pf_coil_turn,
            ind_pf_cs_plasma_mutual,
            res_pf_circuit_total,
            (pulse_timings.n_pf_active_points_total, delktim),
        )

        for idx_time_interval in range(pulse_timings.n_pf_active_points_intervals):
            # Stored magnetic energy of the poloidal field at each time
            # idx_time_interval is the time index. 'pulse_timings.pf_active_cumulative'
            # is the time.
            # Mean rate of change of stored energy between time and time+1
            self.data.pf_power.poloidalpower[idx_time_interval] = _pf_interval_power_w(
                poloidalenergy, pulse_timings.pf_active_cumulative, idx_time_interval
            )

            dt_pulse_phase_s = _pf_interval_duration_s(
                pulse_timings.pf_active_cumulative, idx_time_interval
            )

            # Electrical energy dissipated in PFC power supplies as they increase or
            # decrease the poloidal field energy
            pfdissipation[idx_time_interval] = self._pf_loss_interval_total_j(
                idx_time_interval=idx_time_interval,
                f_p_pf_energy_store_loss=f_p_pf_energy_store_loss,
                dt_pulse_phase_s=dt_pulse_phase_s,
                poloidalenergy=poloidalenergy,
                n_pf_coil_groups=n_pf_coil_groups,
                pf_group_circuit_index=pf_group_circuit_index,
                n_pf_cs_plasma_circuits=n_pf_cs_plasma_circuits,
                c_pf_coil_turn=c_pf_coil_turn,
                ind_pf_cs_plasma_mutual=ind_pf_cs_plasma_mutual,
                res_pf_bus=res_pf_bus,
            )
        # Mean power dissipated
        # The flat top duration (time 4 to 5) is the denominator, as this is the time
        # when electricity is generated.
        pfpowermw = _pf_mean_loss_mw(pfdissipation, pulse_timings.pf_active_cumulative)

        #  Compute the maximum stored energy and the maximum dissipative
        #  energy in all the PF circuits over the entire cycle time, MJ
        # ensxpfm = 1.0e-6 * ensxpf
        self.data.pf_power.ensxpfm = _pf_max_energy_mj(poloidalenergy)
        # Peak absolute rate of change of stored energy in poloidal field (MW)
        self.data.pf_power.peakpoloidalpower = _pf_peak_rate_mw(
            self.data.pf_power.poloidalpower
        )

        #  Maximum total MVA requirements
        self.data.heat_transport.peakmva = _pf_peak_mva(powpfr, powpfi, powpfr2)

        self.data.pf_power.vpfskv = 20.0e0
        self.data.pf_power.pfckts = _pf_circuit_count(
            self.data.pf_coil.n_pf_cs_plasma_circuits
        )
        self.data.pf_power.spfbusl = _pf_total_bus_length(
            pfbusl, self.data.pf_power.pfckts
        )
        self.data.pf_power.acptmax = 0.0e0
        self.data.pf_power.spsmva = 0.0e0

        for idx_circuit in range(self.data.pf_coil.n_pf_cs_plasma_circuits - 1):
            #  Power supply MVA for each PF circuit
            psmva[idx_circuit] = _pf_supply_mva(
                vpfi[idx_circuit],
                self.data.pf_coil.c_pf_coil_turn_peak_input[idx_circuit],
            )

            #  Sum of the power supply MVA of the PF circuits
            self.data.pf_power.spsmva += psmva[idx_circuit]

            #  Average of the maximum currents in the PF circuits, kA
            self.data.pf_power.acptmax += _pf_mean_peak_current_ka(
                self.data.pf_coil.c_pf_coil_turn_peak_input[idx_circuit],
                self.data.pf_power.pfckts,
            )
        # Total mean PF/CS electrical demand, including inductive ohmic
        # heating power, power-supply losses, and busbar losses.
        self.data.pf_coil.p_pf_electric_supplies_mw = _pf_electric_supply_mw(
            self.data.physics.p_plasma_ohmic_mw, self.data.pf_coil.etapsu, pfpowermw
        )

        #  Output Section
        if output == 0:
            return

        po.oheadr(self.outfile, "PF Coils and Central Solenoid: Power and Energy")
        po.ovarre(
            self.outfile,
            "Number of PF coil circuits",
            "(pfckts)",
            self.data.pf_power.pfckts,
        )
        po.ovarre(
            self.outfile,
            "Sum of PF power supply ratings (MVA)",
            "(spsmva)",
            self.data.pf_power.spsmva,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total PF coil circuit bus length (m)",
            "(spfbusl)",
            self.data.pf_power.spfbusl,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total PF coil bus resistive power (kW)",
            "(pfbuspwr)",
            pfbuspwr,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total PF coil resistive power (kW)",
            "(srcktpm)",
            self.data.pf_power.srcktpm,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Maximum PF coil voltage (kV)",
            "(vpfskv)",
            self.data.pf_power.vpfskv,
        )
        po.ovarre(
            self.outfile,
            "Efficiency of transfer of PF stored energy into or out of storage",
            "(etapsu)",
            self.data.pf_coil.etapsu,
        )
        po.ocmmnt(
            self.outfile,
            "(Energy is dissipated in PFC power supplies only when total PF energy "
            "increases or decreases.)",
        )

        po.ovarre(
            self.outfile,
            "Maximum stored energy in poloidal field (MJ)",
            "(ensxpfm)",
            self.data.pf_power.ensxpfm,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Peak absolute rate of change of stored energy in poloidal field (MW)",
            "(peakpoloidalpower)",
            self.data.pf_power.peakpoloidalpower,
            "OP ",
        )

        if (self.data.numerics.i_process_run_mode > 0) and (
            self.data.numerics.active_constraints[65]
        ):
            po.ovarre(
                self.outfile,
                "Max permitted abs rate of change of stored energy in poloidal "
                "field (MW)",
                "maxpoloidalpower",
                self.data.pf_power.maxpoloidalpower,
            )

        if any(poloidalenergy < 0.0e0):
            po.oheadr(self.outfile, "ERROR Negative stored energy in poloidal field")
            logger.error(f"{'ERROR Negative stored energy in poloidal field'}")

        po.ocmmnt(self.outfile, "Energy stored in poloidal magnetic field :")
        po.oblnkl(self.outfile)

    def acpow(self, output: bool):
        """AC power requirements


        outfile : input integer : output file unit
        The routine was drastically shortened on 23/01/90 (ORNL) from the
        original TETRA routine to provide only the total power needs for
        the plant. Included in STORAC in January 1992 by P.C. Shipe.
        None

        Parameters
        ----------
        output: bool

        """
        ptfmw = self.data.heat_transport.p_tf_electric_supplies_mw
        ppfmw = _pf_resistive_power_mw(self.data.pf_power.srcktpm)
        if self.data.pf_power.i_pf_energy_storage_source == 2:
            ppfmw += self.data.heat_transport.peakmva

        #  Power to plasma heating supplies, MW
        pheatingmw = (
            self.data.heat_transport.p_hcd_electric_total_mw
        )  # Should be zero if i_plasma_ignited==1

        #  Power to cryogenic comp. motors, MW
        crymw = self.data.heat_transport.p_cryo_plant_electric_mw

        #  Power to divertor coil supplies, MW
        bdvmw = 0.0e0

        #  Total pulsed power system load, MW
        self.data.heat_transport.pacpmw = _pulsed_ac_load_mw(
            (ppfmw, bdvmw, ptfmw),
            crymw,
            self.data.heat_transport.vachtmw,
            self.data.heat_transport.p_coolant_pump_elec_total_mw,
            self.data.heat_transport.p_tritium_plant_electric_mw,
            pheatingmw,
        )

        #  Add contribution from motor-generator flywheels if these are part of
        #  the PF coil energy storage system
        if self.data.pf_power.i_pf_energy_storage_source != 2:
            self.data.heat_transport.pacpmw += self.data.heat_transport.fmgdmw

        # Estimate of the total low voltage power, MW
        # MDK No idea what this is - especially the last term
        # It is used in the old cost routine, so I will leave it in place.
        self.data.heat_transport.tlvpmw = _low_voltage_load_mw(
            self.data.heat_transport.p_plant_electric_base_total_mw,
            self.data.heat_transport.p_tritium_plant_electric_mw,
            self.data.heat_transport.p_coolant_pump_elec_total_mw,
            self.data.heat_transport.vachtmw,
            crymw,
            ppfmw,
        )

        if output == 0:
            return

        #  Output section
        # po.oheadr(self.outfile,'AC Power')
        po.oheadr(self.outfile, "Electric Power Requirements")
        po.ovarre(self.outfile, "Divertor coil power supplies (MW)", "(bdvmw)", bdvmw)
        po.ovarre(self.outfile, "Cryoplant electric power (MW)", "(crymw)", crymw, "OP ")

        po.ovarre(
            self.outfile,
            "Primary coolant pumps (MW)",
            "(p_coolant_pump_elec_total_mw..)",
            self.data.heat_transport.p_coolant_pump_elec_total_mw,
            "OP ",
        )

        po.ovarre(self.outfile, "PF coil power supplies (MW)", "(ppfmw)", ppfmw, "OP ")
        # po.ovarre(self.outfile,'Power/floor area (kW/m2)','(pkwpm2)',pkwpm2)
        po.ovarre(self.outfile, "TF coil power supplies (MW)", "(ptfmw)", ptfmw, "OP ")
        po.ovarre(
            self.outfile,
            "Plasma heating supplies (MW)",
            "(pheatingmw)",
            pheatingmw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Tritium processing (MW)",
            "(p_tritium_plant_electric_mw..)",
            self.data.heat_transport.p_tritium_plant_electric_mw,
        )
        po.ovarre(
            self.outfile,
            "Vacuum pumps  (MW)",
            "(vachtmw..)",
            self.data.heat_transport.vachtmw,
        )

        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Total pulsed power (MW)",
            "(pacpmw)",
            self.data.heat_transport.pacpmw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total base power required at all times (MW)",
            "(p_plant_electric_base_total_mw)",
            self.data.heat_transport.p_plant_electric_base_total_mw,
            "OP ",
        )
        # MDK Remove this output: no idea what this is
        # po.ovarre(self.outfile,'Total low voltage power (MW)','(tlvpmw)',tlvpmw)

    def component_thermal_powers(self):
        """Calculates the first part of the heat transport
        and plant power balance constituents
        This routine calculates the first part of the heat transport
        and plant power balance constituents.
        None
        """
        i_p_coolant_pumping = PumpingPowerModelTypes(self.data.fwbs.i_p_coolant_pumping)
        if i_p_coolant_pumping not in {
            PumpingPowerModelTypes.CALCULATE_PRESSURE_DROP,
            PumpingPowerModelTypes.INPUT_PRESSURE_DROP,
        }:
            self.data.primary_pumping.p_fw_blkt_coolant_pump_mw = _fw_blkt_pump_mw(
                self.data.heat_transport.p_fw_coolant_pump_mw,
                self.data.heat_transport.p_blkt_coolant_pump_mw,
            )

        #  Account for pump electrical inefficiencies. The coolant pumps are not
        # assumed to be 100% efficient so the electric power to run them is greater
        # than the power deposited in the coolant.
        # The difference should be lost as secondary heat.

        self.data.power.p_fw_blkt_coolant_pump_elec_mw = _pump_electrical_mw(
            self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
            self.data.fwbs.eta_coolant_pump_electric,
        )
        self.data.power.p_shld_coolant_pump_elec_mw = _pump_electrical_mw(
            self.data.heat_transport.p_shld_coolant_pump_mw,
            self.data.fwbs.eta_coolant_pump_electric,
        )
        self.data.power.p_div_coolant_pump_elec_mw = _pump_electrical_mw(
            self.data.heat_transport.p_div_coolant_pump_mw,
            self.data.fwbs.eta_coolant_pump_electric,
        )

        # Secondary breeder coolant loop. Should return zero if not used.
        self.data.power.p_blkt_breeder_pump_elec_mw = _pump_electrical_mw(
            self.data.heat_transport.p_blkt_breeder_pump_mw,
            self.data.fwbs.eta_coolant_pump_electric,
        )

        # Total mechanical pump power needed (deposited in coolant)
        self.data.power.p_coolant_pump_total_mw = _mechanical_pump_total_mw(
            self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
            self.data.heat_transport.p_blkt_breeder_pump_mw,
            self.data.heat_transport.p_shld_coolant_pump_mw,
            self.data.heat_transport.p_div_coolant_pump_mw,
        )

        # Minimum total electrical power for primary coolant pumps (MW)
        self.data.heat_transport.p_coolant_pump_elec_total_mw = (
            _electrical_pump_total_mw(
                self.data.power.p_fw_blkt_coolant_pump_elec_mw,
                self.data.power.p_blkt_breeder_pump_elec_mw,
                self.data.power.p_shld_coolant_pump_elec_mw,
                self.data.power.p_div_coolant_pump_elec_mw,
            )
        )

        #  Heat lost through pump power inefficiencies (MW)
        self.data.heat_transport.p_coolant_pump_loss_total_mw = _pump_losses_mw(
            self.data.heat_transport.p_coolant_pump_elec_total_mw,
            self.data.power.p_coolant_pump_total_mw,
        )

        # Heat lost in power supplies for heating and current drive
        self.data.heat_transport.p_hcd_electric_loss_mw = _hcd_losses_mw(
            self.data.heat_transport.p_hcd_electric_total_mw,
            self.data.current_drive.p_hcd_injected_total_mw,
        )

        # Liquid metal breeder/coolant
        # Calculate fraction of blanket nuclear power deposited in
        # liquid breeder / coolant
        if self.data.fwbs.i_blkt_dual_coolant == 2:
            self.data.power.p_blkt_liquid_breeder_heat_deposited_mw = _breeder_heat_mw(
                self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                self.data.fwbs.f_nuc_pow_bz_liq,
                self.data.heat_transport.p_blkt_breeder_pump_mw,
            )

        # Liquid breeder is circulated but does no cooling
        elif self.data.fwbs.i_blkt_dual_coolant == 1:
            self.data.power.p_blkt_liquid_breeder_heat_deposited_mw = (
                self.data.heat_transport.p_blkt_breeder_pump_mw
            )

        # Liquid breeder also acts a coolant
        if int(self.data.fwbs.i_blkt_dual_coolant) in {1, 2}:
            self.data.power.p_fw_blkt_heat_deposited_mw = _fw_blkt_with_breeder_heat_mw(
                _fw_blkt_nuclear_and_radiated_mw(
                    self.data.fwbs.p_fw_nuclear_heat_total_mw,
                    self.data.fwbs.p_fw_rad_total_mw,
                    self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                ),
                self.data.heat_transport.p_blkt_breeder_pump_mw,
                self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
                self.data.current_drive.p_beam_orbit_loss_mw,
                self.data.physics.p_fw_alpha_mw,
                self.data.current_drive.p_beam_shine_through_mw,
            )
        else:
            # No secondary liquid metal breeder/coolant
            self.data.power.p_fw_blkt_heat_deposited_mw = _fw_blkt_heat_mw(
                self.data.fwbs.p_fw_nuclear_heat_total_mw,
                self.data.fwbs.p_fw_rad_total_mw,
                self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
                self.data.current_drive.p_beam_orbit_loss_mw,
                self.data.physics.p_fw_alpha_mw,
                self.data.current_drive.p_beam_shine_through_mw,
            )

        #  Total power deposited in first wall coolant (MW)
        self.data.power.p_fw_heat_deposited_mw = _fw_heat_mw(
            self.data.fwbs.p_fw_nuclear_heat_total_mw,
            self.data.fwbs.p_fw_rad_total_mw,
            self.data.heat_transport.p_fw_coolant_pump_mw,
            self.data.current_drive.p_beam_orbit_loss_mw,
            self.data.physics.p_fw_alpha_mw,
            self.data.current_drive.p_beam_shine_through_mw,
        )

        #  Total power deposited in blanket coolant (MW)
        self.data.power.p_blkt_heat_deposited_mw = _blanket_heat_mw(
            self.data.fwbs.p_blkt_nuclear_heat_total_mw,
            self.data.heat_transport.p_blkt_coolant_pump_mw,
        )

        #  Total power deposited in shield coolant (MW)
        self.data.power.p_shld_heat_deposited_mw = _shield_heat_mw(
            self.data.fwbs.p_cp_shield_nuclear_heat_mw,
            self.data.fwbs.p_shld_nuclear_heat_mw,
            self.data.heat_transport.p_shld_coolant_pump_mw,
        )

        #  Total thermal power deposited in divertor (MW)
        self.data.power.p_div_heat_deposited_mw = _divertor_heat_mw(
            self.data.physics.p_plasma_separatrix_mw,
            self.data.fwbs.p_div_nuclear_heat_total_mw,
            self.data.fwbs.p_div_rad_total_mw,
            self.data.heat_transport.p_div_coolant_pump_mw,
        )

        #  Heat removal from first wall and divertor (MW) (only used in costs.f90)
        i_p_coolant_pumping = PumpingPowerModelTypes(self.data.fwbs.i_p_coolant_pumping)
        if i_p_coolant_pumping != PumpingPowerModelTypes.INPUT_PRESSURE_DROP:
            self.data.heat_transport.p_fw_div_heat_deposited_mw = _fw_div_heat_mw(
                self.data.power.p_fw_heat_deposited_mw,
                self.data.power.p_div_heat_deposited_mw,
            )

        #  Thermal to electric efficiency
        self.data.heat_transport.eta_turbine = self.plant_thermal_efficiency(
            self.data.heat_transport.eta_turbine
        )
        self.data.heat_transport.etath_liq = self.plant_thermal_efficiency_2(
            self.data.heat_transport.etath_liq
        )

        #  Primary (high-grade) thermal power, available for electricity generation.
        # Switch self.data.heat_transport.i_shld_primary_heat is 1 or 0, is user choice
        # on whether the shield thermal power goes to primary or secondary heat
        i_thermal_electric_conversion = ElectricConversionModelTypes(
            self.data.fwbs.i_thermal_electric_conversion
        )
        if i_thermal_electric_conversion == ElectricConversionModelTypes.CCFE_HCPB_VALUE:
            #  Primary thermal power (MW)
            self.data.heat_transport.p_plant_primary_heat_mw = _primary_heat_mw(
                self.data.power.p_fw_blkt_heat_deposited_mw,
                self.data.heat_transport.i_shld_primary_heat
                * self.data.power.p_shld_heat_deposited_mw,
            )
            #  Secondary thermal power deposited in divertor (MW)
            self.data.heat_transport.p_div_secondary_heat_mw = (
                self.data.power.p_div_heat_deposited_mw
            )
            # Divertor primary/secondary power switch: does NOT contribute to
            # energy generation cycle
            self.data.power.i_div_primary_heat = 0
        else:
            #  Primary thermal power used to generate electricity (MW)
            self.data.heat_transport.p_plant_primary_heat_mw = (
                _primary_heat_with_divertor_mw(
                    self.data.power.p_fw_blkt_heat_deposited_mw,
                    self.data.heat_transport.i_shld_primary_heat
                    * self.data.power.p_shld_heat_deposited_mw,
                    self.data.power.p_div_heat_deposited_mw,
                )
            )
            #  Secondary thermal power deposited in divertor (MW)
            self.data.heat_transport.p_div_secondary_heat_mw = 0.0e0
            # Divertor primary/secondary power switch: contributes to energy
            # generation cycle
            self.data.power.i_div_primary_heat = 1

        if abs(self.data.heat_transport.p_plant_primary_heat_mw) < 1.0e-4:
            logger.error(f"{'ERROR Primary thermal power is zero or negative'}")

        # #284 Fraction of total high-grade thermal power to divertor
        self.data.power.f_p_div_primary_heat = _divertor_heat_fraction(
            self.data.power.p_div_heat_deposited_mw,
            self.data.heat_transport.p_plant_primary_heat_mw,
        )
        # Loss in efficiency as this primary power is collecetd at very low temperature
        self.data.power.delta_eta = _divertor_efficiency_loss(
            self.data.power.f_p_div_primary_heat
        )

        # ===============================================
        #  Secondary thermal powers
        # ================================================

        #  Secondary thermal power deposited in shield
        self.data.heat_transport.p_shld_secondary_heat_mw = (
            self.data.power.p_shld_heat_deposited_mw
            * (1 - self.data.heat_transport.i_shld_primary_heat)
        )

        #  Secondary thermal power lost to HCD apparatus and diagnostics
        self.data.heat_transport.p_hcd_secondary_heat_mw = _hcd_secondary_heat_mw(
            self.data.fwbs.p_fw_hcd_nuclear_heat_mw, self.data.fwbs.p_fw_hcd_rad_total_mw
        )

        #  Number of primary heat exchangers
        self.data.heat_transport.n_primary_heat_exchangers = (
            _primary_heat_exchanger_count(
                self.data.heat_transport.p_plant_primary_heat_mw
            )
        )

    def calculate_cryo_loads(self):
        """Calculates and updates the cryogenic heat loads for the system.

        This method computes the various cryogenic heat loads, including
        conduction/radiation, nuclear heating, AC losses, and resistive losses in
        current leads. It also updates the miscellaneous allowance and total heat
        removal at cryogenic temperatures.
        The results are stored in the corresponding instance variables.
        """
        #  Cryogenic power
        # ---
        # Initialisation (unchanged if all coil resistive)
        self.data.heat_transport.helpow = 0.0e0
        self.data.heat_transport.p_cryo_plant_electric_mw = 0.0e0
        p_tf_cryoal_cryo = 0.0e0
        self.data.tfcoil.cryo_cool_req = 0.0e0

        # Superconductors TF/PF cryogenic cooling
        if (
            self.data.tfcoil.i_tf_sup == 1
            or self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING
        ):
            # self.data.heat_transport.helpow calculation
            self.data.heat_transport.helpow = self.cryo(
                self.data.tfcoil.i_tf_sup,
                self.data.tfcoil.tfcryoarea,
                self.data.structure.coldmass,
                self.data.fwbs.p_tf_nuclear_heat_mw,
                self.data.pf_power.ensxpfm,
                self.data.times.t_plant_pulse_plasma_present,
                self.data.tfcoil.c_tf_turn,
                self.data.tfcoil.n_tf_coils,
            )

            # Use 13% of ideal Carnot efficiency to fit J. Miller estimate
            # Rem SK : This ITER efficiency is very low compare to the Strowbridge curve
            #          any reasons why?
            # Calculate electric power requirement for cryogenic plant at
            # self.data.tfcoil.temp_tf_cryo (MW)
            self.data.heat_transport.p_cryo_plant_electric_mw = _cryo_electrical_mw(
                self.data.tfcoil.temp_tf_cryo,
                self.data.tfcoil.eff_tf_cryo,
                self.data.heat_transport.helpow,
            )

        # Cryogenic alumimium
        # Rem : The carnot efficiency is assumed at 40% as this is a conservative
        # assumption since a 50% has been deduced from detailed studies
        # Rem : Nuclear heating on the outer legs assumed to be negligible
        # Rem : To be updated with 2 cooling loops for TART designs
        if self.data.tfcoil.i_tf_sup == 2:
            # Heat removal power at cryogenic temperature
            # self.data.tfcoil.temp_cp_coolant_inlet (W)
            self.data.heat_transport.helpow_cryal = _aluminium_cryo_heat_w(
                self.data.tfcoil.p_cp_resistive,
                self.data.tfcoil.p_tf_leg_resistive,
                self.data.tfcoil.p_tf_joints_resistive,
                self.data.fwbs.pnuc_cp_tf,
            )

            # Calculate electric power requirement for cryogenic plant at
            # self.data.tfcoil.temp_cp_coolant_inlet (MW)
            p_tf_cryoal_cryo = _cryo_electrical_mw(
                self.data.tfcoil.temp_cp_coolant_inlet,
                self.data.tfcoil.eff_tf_cryo,
                self.data.heat_transport.helpow_cryal,
            )

            # Add to electric power requirement for cryogenic plant (MW)
            self.data.heat_transport.p_cryo_plant_electric_mw += p_tf_cryoal_cryo

        # Calculate cryo cooling requirement at 4.5K (kW)
        self.data.tfcoil.cryo_cool_req = _equivalent_cryo_load_kw(
            self.data.heat_transport.helpow,
            self.data.tfcoil.temp_tf_cryo,
            self.data.heat_transport.helpow_cryal,
            self.data.tfcoil.temp_cp_coolant_inlet,
        )

    def output_plant_thermal_powers(self):
        """Outputs the plant electricity production and requirements."""
        po.oheadr(self.outfile, "Plant Heat Transport Balance")

        po.ocmmnt(self.outfile, "First Wall : ")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Neutronic nuclear heat deposited in FW [MW]",
            "(p_fw_nuclear_heat_total_mw)",
            self.data.fwbs.p_fw_nuclear_heat_total_mw,
        )
        po.ovarre(
            self.outfile,
            "Radiation heat deposited in FW [MW]",
            "(p_fw_rad_total_mw)",
            self.data.fwbs.p_fw_rad_total_mw,
        )
        po.ovarre(
            self.outfile,
            "Lost alpha-particle heat deposited in FW [MW]",
            "(p_fw_alpha_mw)",
            self.data.physics.p_fw_alpha_mw,
        )
        po.ovarre(
            self.outfile,
            "Neutral beam shine-through heat deposited in FW [MW]",
            "(p_beam_shine_through_mw)",
            self.data.current_drive.p_beam_shine_through_mw,
        )
        po.ovarre(
            self.outfile,
            "Neutral beam orbit loss heat deposited in FW [MW]",
            "(p_beam_orbit_loss_mw)",
            self.data.current_drive.p_beam_orbit_loss_mw,
        )

        po.ovarre(
            self.outfile,
            "Mechancial pumping power deposited in FW coolant [MW]",
            "(p_fw_coolant_pump_mw)",
            self.data.heat_transport.p_fw_coolant_pump_mw,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total heat deposited in FW and coolant [MW]",
            "(p_fw_heat_deposited_mw)",
            self.data.power.p_fw_heat_deposited_mw,
        )
        po.oblnkl(self.outfile)

        po.ocmmnt(self.outfile, "Blanket : ")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total neutronic nuclear heat deposited and created in Blanket(s) [MW]",
            "(p_blkt_nuclear_heat_total_mw)",
            self.data.fwbs.p_blkt_nuclear_heat_total_mw,
        )
        po.ovarre(
            self.outfile,
            "Total multiplication neutronic nuclear heat created in Blanket(s) [MW]",
            "(p_blkt_multiplication_mw)",
            self.data.fwbs.p_blkt_multiplication_mw,
        )
        po.ovarre(
            self.outfile,
            "Neutron nuclear heat multiplication factor in Blanket(s)",
            "(f_p_blkt_multiplication)",
            self.data.fwbs.f_p_blkt_multiplication,
        )

        po.ovarre(
            self.outfile,
            "Mechancial pumping power deposited in Blanket(s) coolant [MW]",
            "(p_blkt_coolant_pump_mw)",
            self.data.heat_transport.p_blkt_coolant_pump_mw,
        )

        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total heat deposited in Blanket(s) and coolant [MW]",
            "(p_blkt_heat_deposited_mw)",
            self.data.power.p_blkt_heat_deposited_mw,
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "FW and Blanket : ")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Mechancial pumping power deposited in Blanket(s) and FW coolant [MW]",
            "(p_fw_blkt_coolant_pump_mw)",
            self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
        )
        po.ovarre(
            self.outfile,
            "Total heat deposited in Blanket(s) and FW coolant [MW]",
            "(p_fw_blkt_heat_deposited_mw)",
            self.data.power.p_fw_blkt_heat_deposited_mw,
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "VV and Shield : ")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Neutronic nuclear heat deposited in VV shield [MW]",
            "(p_shld_nuclear_heat_mw)",
            self.data.fwbs.p_shld_nuclear_heat_mw,
        )
        po.ovarre(
            self.outfile,
            "Neutronic nuclear heat deposited in ST centrepost shield [MW]",
            "(p_cp_shield_nuclear_heat_mw)",
            self.data.fwbs.p_cp_shield_nuclear_heat_mw,
        )

        po.ovarre(
            self.outfile,
            "Mechancial pumping power deposited in shield coolant(s) [MW]",
            "(p_shld_coolant_pump_mw)",
            self.data.heat_transport.p_shld_coolant_pump_mw,
        )

        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total heat deposited in VV and shield coolant(s) [MW]",
            "(p_shld_heat_deposited_mw)",
            self.data.power.p_shld_heat_deposited_mw,
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "Divertor : ")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Plasma separatrix power deposited in divertor [MW]",
            "(p_plasma_separatrix_mw)",
            self.data.physics.p_plasma_separatrix_mw,
        )
        po.ovarre(
            self.outfile,
            "Neutronic nuclear heat deposited in divertor [MW]",
            "(p_div_nuclear_heat_total_mw)",
            self.data.fwbs.p_div_nuclear_heat_total_mw,
        )
        po.ovarre(
            self.outfile,
            "Radiation heat deposited in divertor [MW]",
            "(p_div_rad_total_mw)",
            self.data.fwbs.p_div_rad_total_mw,
        )

        po.ovarre(
            self.outfile,
            "Mechancial pumping power deposited in divertor coolant [MW]",
            "(p_div_coolant_pump_mw)",
            self.data.heat_transport.p_div_coolant_pump_mw,
        )

        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total heat deposited in divertor and coolants [MW]",
            "(p_div_heat_deposited_mw)",
            self.data.power.p_div_heat_deposited_mw,
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Mechanical pumping power of all coolant pumps [MW]",
            "(p_coolant_pump_total_mw)",
            self.data.power.p_coolant_pump_total_mw,
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "Secondary heat : ")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Electric power for core plant systems [MW]",
            "(p_plant_core_systems_elec_mw)",
            self.data.power.p_plant_core_systems_elec_mw,
        )
        po.ovarre(
            self.outfile,
            "Wall plug losses in H&CD systems [MW]",
            "(p_hcd_electric_loss_mw)",
            self.data.heat_transport.p_hcd_electric_loss_mw,
        )
        po.ovarre(
            self.outfile,
            "Total wall plug losses in coolant pump systems [MW]",
            "(p_coolant_pump_loss_total_mw)",
            self.data.heat_transport.p_coolant_pump_loss_total_mw,
        )
        po.ovarre(
            self.outfile,
            "Divertor thermal power not used for electricity production [MW]",
            "(p_div_secondary_heat_mw)",
            self.data.heat_transport.p_div_secondary_heat_mw,
        )
        po.ovarre(
            self.outfile,
            "Shield thermal power not used for electricity production [MW]",
            "(p_shld_secondary_heat_mw)",
            self.data.heat_transport.p_shld_secondary_heat_mw,
        )
        po.ovarre(
            self.outfile,
            "Neutronic nuclear heating in TF coils [MW]",
            "(p_tf_nuclear_heat_mw)",
            self.data.fwbs.p_tf_nuclear_heat_mw,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Neutronic nuclear heating in H&CD systems and diagnostics [MW]",
            "(p_fw_hcd_nuclear_heat_mw)",
            self.data.fwbs.p_fw_hcd_nuclear_heat_mw,
        )
        po.ovarre(
            self.outfile,
            "Radiation heat deposited in H&CD systems and diagnostics [MW]",
            "(p_fw_hcd_rad_total_mw)",
            self.data.fwbs.p_fw_hcd_rad_total_mw,
        )
        po.ovarre(
            self.outfile,
            "Total heat deposited in in H&CD systems and diagnostics [MW]",
            "(p_hcd_secondary_heat_mw)",
            self.data.heat_transport.p_hcd_secondary_heat_mw,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total secondary heat not used for electricity production [MW]",
            "(p_plant_secondary_heat_mw)",
            self.data.heat_transport.p_plant_secondary_heat_mw,
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "Primary heat : ")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Total heat deposited in FW and coolant [MW]",
            "(p_fw_heat_deposited_mw)",
            self.data.power.p_fw_heat_deposited_mw,
        )
        po.ovarre(
            self.outfile,
            "Total heat deposited in Blanket(s) and coolant [MW]",
            "(p_blkt_heat_deposited_mw)",
            self.data.power.p_blkt_heat_deposited_mw,
        )
        po.ovarre(
            self.outfile,
            "Total heat deposited in Blanket(s) and FW coolant [MW]",
            "(p_fw_blkt_heat_deposited_mw)",
            self.data.power.p_fw_blkt_heat_deposited_mw,
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Total heat deposited in VV and shield coolant(s) [MW]",
            "(p_shld_heat_deposited_mw)",
            self.data.power.p_shld_heat_deposited_mw,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total heat deposited in divertor and coolants [MW]",
            "(p_div_heat_deposited_mw)",
            self.data.power.p_div_heat_deposited_mw,
        )
        po.ovarre(
            self.outfile,
            "Fraction of total primary heat originating from divertor",
            "(f_p_div_primary_heat)",
            self.data.power.f_p_div_primary_heat,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total primary thermal power used for electricity production [MW]",
            "(p_plant_primary_heat_mw)",
            self.data.heat_transport.p_plant_primary_heat_mw,
        )

    def output_plant_electric_powers(self):
        """Outputs the plant electricity production and requirements."""
        po.oheadr(self.outfile, "Plant Electricity Production")

        po.ocmmnt(self.outfile, "Turbine conversion : ")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Total high grade thermal power used for electricity production [MWth]",
            "(p_plant_primary_heat_mw)",
            self.data.heat_transport.p_plant_primary_heat_mw,
        )

        po.ovarre(
            self.outfile,
            "Thermal to electric conversion efficiency of the turbine",
            "(eta_turbine)",
            self.data.heat_transport.eta_turbine,
        )
        po.ovarre(
            self.outfile,
            "Total thermal power lost in power conversion [MWth]",
            "(p_turbine_loss_mw)",
            self.data.power.p_turbine_loss_mw,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total electric power produced [MWe]",
            "(p_plant_electric_gross_mw)",
            self.data.heat_transport.p_plant_electric_gross_mw,
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        po.ocmmnt(self.outfile, "Electric requirements of core plant systems : ")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Base plant electric load [We]",
            "(p_plant_electric_base)",
            self.data.heat_transport.p_plant_electric_base,
        )
        po.ovarre(
            self.outfile,
            "Electric power per unit area of plant floor space [We/m^2]",
            "(pflux_plant_floor_electric)",
            self.data.heat_transport.pflux_plant_floor_electric,
        )
        po.ovarre(
            self.outfile,
            "Effective area of plant buildings floor [m^2]",
            "(a_plant_floor_effective)",
            self.data.buildings.a_plant_floor_effective,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total base plant electric load [MWe]",
            "(p_plant_electric_base_total_mw)",
            self.data.heat_transport.p_plant_electric_base_total_mw,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Electric power demand for cryo plant [MWe]",
            "(p_cryo_plant_electric_mw)",
            self.data.heat_transport.p_cryo_plant_electric_mw,
        )
        po.ovarre(
            self.outfile,
            "Electric power demand for tritium plant [MWe]",
            "(p_tritium_plant_electric_mw)",
            self.data.heat_transport.p_tritium_plant_electric_mw,
        )
        po.ovarre(
            self.outfile,
            "Electric power demand for vacuum pumps [MWe]",
            "(vachtmw)",
            self.data.heat_transport.vachtmw,
        )
        po.ovarre(
            self.outfile,
            "Electric power demand for TF coil system [MWe]",
            "(p_tf_electric_supplies_mw)",
            self.data.heat_transport.p_tf_electric_supplies_mw,
        )
        po.ovarre(
            self.outfile,
            "Electric power demand for PF coil system [MWe]",
            "(p_pf_electric_supplies_mw)",
            self.data.pf_coil.p_pf_electric_supplies_mw,
        )
        po.ovarre(
            self.outfile,
            "Electric power demand for CP coolant pumps [MWe]",
            "(p_cp_coolant_pump_elec_mw)",
            self.data.power.p_cp_coolant_pump_elec_mw,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Electric power demand of core plant systems needed at all times [MWe]",
            "(p_plant_core_systems_elec_mw)",
            self.data.power.p_plant_core_systems_elec_mw,
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        po.ocmmnt(self.outfile, "Electric requirements during plasma flat-top : ")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Electric power demand of FW and Blanket coolant pumps [MWe]",
            "(p_fw_blkt_coolant_pump_elec_mw)",
            self.data.power.p_fw_blkt_coolant_pump_elec_mw,
        )
        po.ovarre(
            self.outfile,
            "Electric power demand of Blanket secondary breeder coolant pumps [MWe]",
            "(p_blkt_breeder_pump_elec_mw)",
            self.data.power.p_blkt_breeder_pump_elec_mw,
        )
        po.ovarre(
            self.outfile,
            "Electric power demand of VV and Shield coolant pumps [MWe]",
            "(p_shld_coolant_pump_elec_mw)",
            self.data.power.p_shld_coolant_pump_elec_mw,
        )
        po.ovarre(
            self.outfile,
            "Electric power demand of Divertor colant pumps [MWe]",
            "(p_div_coolant_pump_elec_mw)",
            self.data.power.p_div_coolant_pump_elec_mw,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Electric wall plug efficiency of coolant pumps",
            "(eta_coolant_pump_electric)",
            self.data.fwbs.eta_coolant_pump_electric,
        )
        po.ovarre(
            self.outfile,
            "Total electric demand of all coolant pumps [MWe]",
            "(p_coolant_pump_elec_total_mw)",
            self.data.heat_transport.p_coolant_pump_elec_total_mw,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total electric demand of all H&CD systems [MWe]",
            "(p_hcd_electric_total_mw)",
            self.data.heat_transport.p_hcd_electric_total_mw,
        )

        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Total re-circulated electric power of the plant [MWe]",
            "(p_plant_electric_recirc_mw)",
            self.data.heat_transport.p_plant_electric_recirc_mw,
        )
        po.ovarre(
            self.outfile,
            "Fraction of gross electricity re-circulated",
            "(f_p_plant_electric_recirc)",
            self.data.heat_transport.f_p_plant_electric_recirc,
        )

        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Total net-electric power of the plant [MWe]",
            "(p_plant_electric_net_mw)",
            self.data.heat_transport.p_plant_electric_net_mw,
        )

        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Total electric energy output per pulse (MJ)",
            "(e_plant_net_electric_pulse_mj)",
            self.data.power.e_plant_net_electric_pulse_mj,
        )
        po.ovarre(
            self.outfile,
            "Total electric energy output per pulse (kWh)",
            "(e_plant_net_electric_pulse_kwh)",
            self.data.power.e_plant_net_electric_pulse_kwh,
        )

    def plant_electric_production(self):
        """Completes the calculation of the plant's electrical and
        thermal power flows, including secondary heat, recirculating power, net and
        gross electric power, and various efficiency measures.

        If `output` is True, the method writes a comprehensive summary of the plant's
        power and heat transport balance, assumptions, and efficiency metrics to the
        specified output file.
        """
        if self.data.physics.itart == 1 and self.data.tfcoil.i_tf_sup == 0:
            self.data.power.p_cp_coolant_pump_elec_mw = _watts_to_mw(
                self.data.tfcoil.p_cp_coolant_pump_elec
            )
        else:
            self.data.power.p_cp_coolant_pump_elec_mw = 0.0e0

        #  Total baseline power to facility loads, MW
        self.data.heat_transport.p_plant_electric_base_total_mw = _base_electric_load_mw(
            self.data.heat_transport.p_plant_electric_base,
            self.data.buildings.a_plant_floor_effective,
            self.data.heat_transport.pflux_plant_floor_electric,
        )

        #  Facility heat removal
        # (self.data.heat_transport.p_plant_electric_base_total_mw calculated in ACPOW)
        self.data.heat_transport.fachtmw = (
            self.data.heat_transport.p_plant_electric_base_total_mw
        )

        #  Electrical power consumed by fusion power core systems
        #  (excluding heat transport pumps and auxiliary injection power system)

        self.data.power.p_plant_core_systems_elec_mw = _core_load_mw(
            self.data.heat_transport.p_cryo_plant_electric_mw,
            self.data.heat_transport.fachtmw,
            self.data.power.p_cp_coolant_pump_elec_mw,
            self.data.heat_transport.p_tf_electric_supplies_mw,
            self.data.heat_transport.p_tritium_plant_electric_mw,
            self.data.heat_transport.vachtmw,
            self.data.pf_coil.p_pf_electric_supplies_mw,
        )

        # Total secondary heat not used for electricity production, but which
        # contributes to the plant heat load and must be removed
        # by the cooling system (MW)
        self.data.heat_transport.p_plant_secondary_heat_mw = _plant_secondary_heat_mw(
            self.data.power.p_plant_core_systems_elec_mw,
            self.data.physics.p_plasma_ohmic_mw,
            self.data.heat_transport.p_hcd_electric_loss_mw,
            self.data.heat_transport.p_coolant_pump_loss_total_mw,
            (
                self.data.heat_transport.p_div_secondary_heat_mw,
                self.data.heat_transport.p_shld_secondary_heat_mw,
                self.data.heat_transport.p_hcd_secondary_heat_mw,
            ),
            self.data.fwbs.p_tf_nuclear_heat_mw,
        )

        #  Calculate powers relevant to a power-producing plant
        if self.data.costs.ireactor == 1:
            #  Gross electric power
            i_p_coolant_pumping = PumpingPowerModelTypes(
                self.data.fwbs.i_p_coolant_pumping
            )
            if (
                self.data.fwbs.i_blkt_dual_coolant > 0
                and i_p_coolant_pumping == PumpingPowerModelTypes.CALCULATE_PRESSURE_DROP
            ):
                self.data.heat_transport.p_plant_electric_gross_mw = (
                    _gross_electric_with_breeder_mw(
                        self.data.heat_transport.p_plant_primary_heat_mw,
                        self.data.power.p_blkt_liquid_breeder_heat_deposited_mw,
                        self.data.heat_transport.eta_turbine,
                        self.data.heat_transport.etath_liq,
                    )
                )
            else:
                self.data.heat_transport.p_plant_electric_gross_mw = _gross_electric_mw(
                    self.data.heat_transport.p_plant_primary_heat_mw,
                    self.data.heat_transport.eta_turbine,
                )

            # Total lost thermal power in the turbine
            self.data.power.p_turbine_loss_mw = _turbine_loss_mw(
                self.data.heat_transport.p_plant_primary_heat_mw,
                self.data.heat_transport.eta_turbine,
            )

            #  Total recirculating power
            self.data.heat_transport.p_plant_electric_recirc_mw = (
                _recirculating_power_mw(
                    self.data.power.p_plant_core_systems_elec_mw,
                    self.data.heat_transport.p_hcd_electric_total_mw,
                    self.data.heat_transport.p_coolant_pump_elec_total_mw,
                )
            )

            #  Net electric power
            self.data.heat_transport.p_plant_electric_net_mw = _net_power_mw(
                self.data.heat_transport.p_plant_electric_gross_mw,
                self.data.heat_transport.p_plant_electric_recirc_mw,
            )

            #  Recirculating power fraction
            self.data.heat_transport.f_p_plant_electric_recirc = _recirculating_fraction(
                self.data.heat_transport.p_plant_electric_gross_mw,
                self.data.heat_transport.p_plant_electric_net_mw,
            )

        (
            self.data.power.e_plant_net_electric_pulse_kwh,
            self.data.power.e_plant_net_electric_pulse_mj,
            self.data.power.p_plant_electric_base_total_profile_mw,
            self.data.power.p_plant_electric_gross_profile_mw,
            self.data.power.p_plant_electric_net_profile_mw,
            self.data.power.p_hcd_electric_total_profile_mw,
            self.data.power.p_coolant_pump_elec_total_profile_mw,
            self.data.power.p_tf_electric_supplies_profile_mw,
            self.data.power.p_pf_electric_supplies_profile_mw,
            self.data.power.vachtmw_profile_mw,
            self.data.power.p_tritium_plant_electric_profile_mw,
            self.data.power.p_cryo_plant_electric_profile_mw,
            self.data.power.p_fusion_total_profile_mw,
        ) = self.power_profiles_over_time(
            p_plant_electric_base_total_mw=self.data.heat_transport.p_plant_electric_base_total_mw,
            p_cryo_plant_electric_mw=self.data.heat_transport.p_cryo_plant_electric_mw,
            p_tritium_plant_electric_mw=self.data.heat_transport.p_tritium_plant_electric_mw,
            vachtmw=self.data.heat_transport.vachtmw,
            p_tf_electric_supplies_mw=self.data.heat_transport.p_tf_electric_supplies_mw,
            p_pf_electric_supplies_mw=self.data.pf_coil.p_pf_electric_supplies_mw,
            p_coolant_pump_elec_total_mw=self.data.heat_transport.p_coolant_pump_elec_total_mw,
            p_hcd_electric_total_mw=self.data.heat_transport.p_hcd_electric_total_mw,
            p_fusion_total_mw=self.data.physics.p_fusion_total_mw,
            p_plant_electric_gross_mw=self.data.heat_transport.p_plant_electric_gross_mw,
            p_plant_electric_net_mw=self.data.heat_transport.p_plant_electric_net_mw,
            pulse_timings=PulseTimings(
                t_plant_pulse_coil_precharge=self.data.times.t_plant_pulse_coil_precharge,
                t_plant_pulse_plasma_current_ramp_up=self.data.times.t_plant_pulse_plasma_current_ramp_up,
                t_plant_pulse_fusion_ramp=self.data.times.t_plant_pulse_fusion_ramp,
                t_plant_pulse_burn=self.data.times.t_plant_pulse_burn,
                t_plant_pulse_plasma_current_ramp_down=self.data.times.t_plant_pulse_plasma_current_ramp_down,
                t_plant_pulse_dwell=self.data.times.t_plant_pulse_dwell,
            ),
        )

    def cryo(
        self,
        i_tf_sup: int,
        tfcryoarea: float,
        coldmass: float,
        p_tf_nuclear_heat_mw: float,
        ensxpfm: float,
        t_plant_pulse_plasma_present: float,
        c_tf_turn: float,
        n_tf_coils: int,
    ) -> float:
        """Calculates cryogenic loads

        itfsup : input integer : Switch denoting whether TF coils are
        superconducting
        tfcryoarea : input real : Surface area of toroidal shells covering TF coils (m2)
        coldmass : input real : Mass of cold (cryogenic) components (kg),
        including TF coils, PF coils, cryostat, and
        intercoil structure
        p_tf_nuclear_heat_mw : input real : Nuclear heating in TF coils (MW)
        ensxpfm : input real : Maximum PF coil stored energy (MJ)
        t_plant_pulse_plasma_present : input real : Pulse length of cycle (s)
        c_tf_turn : input real : Current per turn in TF coils (A)
        tfno : input real : Number of TF coils
        helpow : output real : Helium heat removal at cryo temperatures (W)
        This routine calculates the cryogenic heat load.
        D. Slack memo SCMDG 88-5-1-059, LLNL ITER-88-054, Aug. 1988

        Parameters
        ----------
        i_tf_sup :

        tfcryoarea :

        coldmass :

        p_tf_nuclear_heat_mw :

        ensxpfm :

        t_plant_pulse_plasma_present :

        c_tf_turn :

        n_tf_coils :

        """
        self.data.power.qss = _conduction_heat_w(coldmass)
        if i_tf_sup == 1:
            self.data.power.qss += _tf_shell_heat_w(tfcryoarea)

        #  Nuclear heating of TF coils (W) (zero if resistive)
        if self.data.fwbs.inuclear == 0 and i_tf_sup == 1:
            self.data.fwbs.qnuc = _tf_nuclear_heat_w(p_tf_nuclear_heat_mw)
        # Issue #511: if self.data.fwbs.inuclear = 1 : self.data.fwbs.qnuc is input.

        #  AC losses
        self.data.power.qac = _pf_ac_heat_w(ensxpfm, t_plant_pulse_plasma_present)

        #  Current leads
        if i_tf_sup == 1:
            self.data.power.qcl = _tf_current_lead_heat_w(n_tf_coils, c_tf_turn)
        else:
            self.data.power.qcl = 0.0e0

        #  45% extra miscellaneous, piping and reserves
        self.data.power.qmisc = _misc_cryo_heat_w(
            self.data.power.qss,
            self.data.fwbs.qnuc,
            self.data.power.qac,
            self.data.power.qcl,
        )
        return _total_cryo_heat_w(
            self.data.power.qmisc,
            self.data.power.qss,
            self.data.fwbs.qnuc,
            self.data.power.qac,
            self.data.power.qcl,
        )

    def output_cryogenics(self):
        """Outputs cryogenic system heat loads and related parameters to the
        output file.

        This method prints the breakdown of cryogenic heat loads, including
        conduction/radiation, nuclear heating, AC losses, resistive losses in current
        leads, miscellaneous allowances, and total heat removal at cryogenic
        temperatures. It also outputs the temperatures and efficiencies of the
        cryogenic systems, as well as the electric power required for the cryogenic
        plant.
        """
        po.oheadr(self.outfile, "Cryogenics")
        po.ovarre(
            self.outfile,
            "Conduction and radiation heat loads on cryogenic components (MW)",
            "(qss/1.0d6)",
            _reported_cryo_load_mw(self.data.power.qss),
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Nuclear heating of cryogenic components (MW)",
            "(qnuc/1.0d6)",
            _reported_cryo_load_mw(self.data.fwbs.qnuc),
            "OP ",
        )
        if self.data.fwbs.inuclear == 1:
            po.ocmmnt(
                self.outfile, "Nuclear heating of cryogenic components is a user input."
            )
        po.ovarre(
            self.outfile,
            "AC losses in cryogenic components (MW)",
            "(qac/1.0d6)",
            _reported_cryo_load_mw(self.data.power.qac),
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Resistive losses in current leads (MW)",
            "(qcl/1.0d6)",
            _reported_cryo_load_mw(self.data.power.qcl),
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "45% allowance for heat loads in transfer lines, storage tanks etc (MW)",
            "(qmisc/1.0d6)",
            _reported_cryo_load_mw(self.data.power.qmisc),
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Sum = Total heat removal at cryogenic temperatures "
            "(temp_tf_cryo & temp_cp_coolant_inlet) (MW)",
            "(helpow + helpow_cryal/1.0d6)",
            _reported_total_cryo_mw(
                self.data.heat_transport.helpow, self.data.heat_transport.helpow_cryal
            ),
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Temperature of cryogenic superconducting components (K)",
            "(temp_tf_cryo)",
            self.data.tfcoil.temp_tf_cryo,
        )
        po.ovarre(
            self.outfile,
            "Temperature of cryogenic aluminium components (K)",
            "(temp_cp_coolant_inlet)",
            self.data.tfcoil.temp_cp_coolant_inlet,
        )
        po.ovarre(
            self.outfile,
            "Electric power for cryogenic plant (MW)",
            "(p_cryo_plant_electric_mw)",
            self.data.heat_transport.p_cryo_plant_electric_mw,
            "OP ",
        )

    def plant_thermal_efficiency(self, eta_turbine: float) -> float:
        """Calculates the thermal efficiency of the power conversion cycle


        eta_turbine : input/output real : thermal to electric conversion efficiency
        This routine calculates the thermal efficiency of the power conversion cycle.
        This gives the gross power of the plant, i.e. the primary coolant pumping
        power is not subtracted at this point; however, the pumping of the
        secondary coolant is accounted for.
        <P>If i_thermal_electric_conversion = 0, 1,
        a set efficiency for the chosen blanket design is used,
        taken from cycle modelling studies.
        <P>If i_thermal_electric_conversion > 1, the outlet temperature from
        the first wall and breeder zone is used to calculate an efficiency,
        using a simple relationship between eta_turbine and temp_blkt_coolant_out again
        obtained from previous studies. C. Harrington,
        K:Power Plant Physics and Technology  PROCESS  blanket_model
        New Power Module Harrington  Cycle correlations  Cycle correlations.xls

        Parameters
        ----------
        eta_turbine :

        """
        i_blanket_type = BlktModelTypes(self.data.fwbs.i_blanket_type)
        match ElectricConversionModelTypes(self.data.fwbs.i_thermal_electric_conversion):
            case ElectricConversionModelTypes.CCFE_HCPB_VALUE:
                #  CCFE HCPB Model
                if i_blanket_type == BlktModelTypes.CCFE_HCPB:
                    #  HCPB, efficiency taken from M. Kovari 2016
                    # "PROCESS": A systems code for fusion power plants -
                    # Part 2: Engineering
                    # https://www.sciencedirect.com/science/article/pii/S0920379616300072
                    # Feedheat & reheat cycle assumed
                    eta_turbine = 0.411e0
                else:
                    logger.log(f"{'i_blanket_type is not equal to 1'}")

            #  Etath from reference. Div power to primary
            case ElectricConversionModelTypes.CCFE_HCPB_VALUE_WITH_DIVERTOR:
                #  CCFE HCPB Model
                if self.data.fwbs.i_blanket_type == BlktModelTypes.CCFE_HCPB:
                    #  HCPB, efficiency taken from M. Kovari 2016
                    # "PROCESS": A systems code for fusion power plants -
                    # Part 2: Engineering
                    # https://www.sciencedirect.com/science/article/pii/S0920379616300072
                    # Feedheat & reheat cycle assumed
                    eta_turbine = _ccfe_divertor_efficiency(self.data.power.delta_eta)
                else:
                    logger.log(f"{'i_blanket_type is not equal to 1.'}")

            #  User input used, eta_turbine not changed
            case ElectricConversionModelTypes.USER_INPUT:
                return eta_turbine
                # Do nothing

            #  Steam Rankine cycle to be used
            case ElectricConversionModelTypes.STEAM_RANKINE_CYCLE:
                #  CCFE HCPB Model
                if self.data.fwbs.i_blanket_type == BlktModelTypes.CCFE_HCPB:
                    #  If coolant is helium, the steam cycle is assumed to be superheated
                    #  and a different correlation is used. The turbine inlet temperature
                    #  is assumed to be 20 degrees below the primary coolant outlet
                    #  temperature, as was stated for steam rankine cycle for Helium in
                    #  M. Kovari 2016, "PROCESS": A systems code for fusion power plants
                    #  - Part 2: Engineering
                    #  https://www.sciencedirect.com/science/article/pii/S0920379616300072

                    #  Superheated steam Rankine cycle correlation (C. Harrington)
                    #  Range of validity: 657 K
                    # < self.data.heat_transport.temp_turbine_coolant_in < 915 K
                    self.data.heat_transport.temp_turbine_coolant_in = _turbine_inlet_k(
                        self.data.fwbs.temp_blkt_coolant_out
                    )
                    if (self.data.heat_transport.temp_turbine_coolant_in < 657.0e0) or (
                        self.data.heat_transport.temp_turbine_coolant_in > 915.0e0
                    ):
                        logger.warning(
                            "Turbine temperature temp_turbine_coolant_in out of range "
                            f"of validity: "
                            f"{self.data.heat_transport.temp_turbine_coolant_in=}"
                        )

                    eta_turbine = _rankine_efficiency(
                        self.data.heat_transport.temp_turbine_coolant_in,
                        self.data.power.delta_eta,
                    )

                else:
                    logger.log(f"{'i_blanket_type is not equal to 1.'}")

            #  Supercritical CO2 cycle to be used
            case ElectricConversionModelTypes.SUPERCRITICAL_CO2_CYCLE:
                #  The same temperature/efficiency correlation is used regardless of
                #  primary coolant choice.  The turbine inlet temperature is assumed to
                #  be 20 degrees below the primary coolant outlet temperature.
                #  s-CO2 can in theory be used for both helium and water primary coolants
                #  so no differentiation is made, but for water the efficiency will be
                #  very low and the correlation will reflect this.

                #  Supercritical CO2 cycle correlation (C. Harrington)
                #  Range of validity: 408 K
                # < self.data.heat_transport.temp_turbine_coolant_in < 1023 K
                self.data.heat_transport.temp_turbine_coolant_in = _turbine_inlet_k(
                    self.data.fwbs.temp_blkt_coolant_out
                )
                if (self.data.heat_transport.temp_turbine_coolant_in < 408.0e0) or (
                    self.data.heat_transport.temp_turbine_coolant_in > 1023.0e0
                ):
                    logger.warning(
                        "Turbine temperature temp_turbine_coolant_in out of range "
                        "of validity: "
                        f"{self.data.heat_transport.temp_turbine_coolant_in=}"
                    )

                eta_turbine = _sco2_efficiency(
                    self.data.heat_transport.temp_turbine_coolant_in
                )

            case _:
                logger.warning(
                    "i_thermal_electric_conversion does not appear to have a value"
                    "within its range (0-4)"
                )
        return eta_turbine

    def plant_thermal_efficiency_2(self, etath_liq: float) -> float:
        """Calculates the thermal efficiency of the power conversion cycle
        for the liquid metal breeder

        Parameters
        ----------
        etath_liq : float

        Raises
        ------
        ProcessValueError
             If self.data.fwbs.secondary_cycle_liq is not 2 or 4.

        """
        if self.data.fwbs.secondary_cycle_liq == 2:
            #  User input used, eta_turbine not changed
            return etath_liq

        if self.data.fwbs.secondary_cycle_liq == 4:
            #  Supercritical CO2 cycle to be used
            #  Supercritical CO2 cycle correlation (C. Harrington)
            #  Range of validity: 408 K
            # < self.data.heat_transport.temp_turbine_coolant_in < 1023 K
            self.data.heat_transport.temp_turbine_coolant_in = _turbine_inlet_k(
                self.data.fwbs.outlet_temp_liq
            )
            if (self.data.heat_transport.temp_turbine_coolant_in < 408.0e0) or (
                self.data.heat_transport.temp_turbine_coolant_in > 1023.0e0
            ):
                logger.warning(
                    "Turbine temperature temp_turbine_coolant_in out of range of "
                    f"validity: {self.data.heat_transport.temp_turbine_coolant_in=}"
                )

            return _sco2_efficiency(self.data.heat_transport.temp_turbine_coolant_in)

        raise ProcessValueError(
            f"secondary_cycle_liq ={self.data.fwbs.secondary_cycle_liq} "
            f"is an invalid option."
        )

    def tfpwr(self, output: bool):
        """TF coil power supply requirements for resistive coils

        outfile : input integer : output file unit
        This routine calculates the power conversion requirements for
        resistive TF coils, or calls <CODE>tfpwcall</CODE> if the TF
        coils are superconducting.
        None

        Parameters
        ----------
        output: bool

        """
        if self.data.tfcoil.i_tf_sup != 1:
            # Cross-sectional area of bus
            # self.data.tfcoil.c_tf_turn  - current per TFC turn (A)
            # self.data.tfcoil.j_tf_bus   - bus current density (A/m2)
            a_tf_bus = _tf_bus_area(
                self.data.tfcoil.c_tf_turn, self.data.tfcoil.j_tf_bus
            )

            # Bus resistance [ohm]
            # Bus resistivity (self.data.tfcoil.rho_tf_bus)
            # Issue #1253: there was a fudge here to set the bus bar resistivity equal
            # to the TF conductor resistivity. I have removed this.
            tfbusres = _tf_resistive_bus_resistance(
                self.data.tfcoil.rho_tf_bus, self.data.tfcoil.len_tf_bus, a_tf_bus
            )

            #  Bus mass (kg)
            self.data.tfcoil.m_tf_bus = _tf_bus_mass(
                self.data.tfcoil.len_tf_bus, a_tf_bus
            )

            #  Total maximum impedance MDK actually just fixed resistance
            res_tf_system_total = _tf_resistive_system_resistance(
                self.data.tfcoil.n_tf_coils,
                self.data.tfcoil.res_tf_leg,
                self.data.tfcoil.p_cp_resistive,
                self.data.tfcoil.c_tf_total,
                tfbusres,
            )

            #  No reactive portion of the voltage is included here - assume long
            #  ramp times
            #  MDK This is steady state voltage, not "peak" voltage
            self.data.tfcoil.vtfkv = _tf_steady_voltage_kv(
                res_tf_system_total,
                self.data.tfcoil.c_tf_turn,
                self.data.tfcoil.n_tf_coils,
            )

            # Resistive powers (MW):
            self.data.tfcoil.p_cp_resistive_mw = _watts_to_mw(
                self.data.tfcoil.p_cp_resistive
            )  # inboard legs (called centrepost, CP for tart design)
            self.data.tfcoil.p_tf_leg_resistive_mw = _watts_to_mw(
                self.data.tfcoil.p_tf_leg_resistive
            )  # outboard legs
            self.data.tfcoil.p_tf_joints_resistive_mw = _watts_to_mw(
                self.data.tfcoil.p_tf_joints_resistive
            )  # Joints
            tfbusmw = _tf_bus_power_mw(
                self.data.tfcoil.c_tf_turn, tfbusres
            )  # TF coil bus => Dodgy #

            # TF coil reactive power
            # Set reactive power to 0, since ramp up can be long
            # The TF coil can be ramped up as slowly as you like
            # (although this will affect the time to recover from a magnet quench).
            # tfreacmw = 1.0e-6 * 1.0e9 * estotf/(t_plant_pulse_plasma_current_ramp_up
            # + t_plant_pulse_coil_precharge)
            # estotf(=e_tf_magnetic_stored_total_gj/self.data.tfcoil.n_tf_coils)
            # has been removed (#199 #847)
            tfreacmw = 0.0e0

            # Total power consumption (MW)
            self.data.tfcoil.tfcmw = _tf_resistive_power_mw(
                self.data.tfcoil.p_cp_resistive_mw,
                self.data.tfcoil.p_tf_leg_resistive_mw,
                tfbusmw,
                tfreacmw,
                self.data.tfcoil.p_tf_joints_resistive_mw,
            )

            # Total steady state AC power demand (MW)
            self.data.heat_transport.p_tf_electric_supplies_mw = _tf_wall_plug_mw(
                self.data.tfcoil.tfcmw, self.data.heat_transport.etatf
            )

        else:  # Superconducting TF coil option
            self.tfpwcall(output)
            return

        # Output section
        if output == 0:
            return
        # Clarify that these outputs are for resistive coils only
        po.oheadr(self.outfile, "Resistive TF Coil Power Conversion")
        po.ovarre(self.outfile, "Bus resistance (ohm)", "(tfbusres)", tfbusres, "OP ")
        po.ovarre(
            self.outfile,
            "Bus current density (A/m2)",
            "(j_tf_bus)",
            self.data.tfcoil.j_tf_bus,
        )
        po.ovarre(
            self.outfile,
            "Bus length - all coils (m)",
            "(len_tf_bus)",
            self.data.tfcoil.len_tf_bus,
        )
        po.ovarre(
            self.outfile, "Bus mass (kg)", "(m_tf_bus)", self.data.tfcoil.m_tf_bus, "OP "
        )
        # po.ovarre(outfile,'Maximum impedance (ohm)','(ztot)',ztot)
        po.ovarre(
            self.outfile,
            "Total resistance for TF coil set (ohm)",
            "(res_tf_system_total)",
            res_tf_system_total,
            "OP ",
        )
        # po.ovarre(outfile,'Peak voltage per coil (kV)','(vtfkv)',vtfkv)
        po.ovarre(
            self.outfile,
            "Steady-state voltage per coil (kV)",
            "(vtfkv)",
            self.data.tfcoil.vtfkv,
            "OP ",
        )
        # po.ovarre(outfile,'Peak power (MW)','(tfcmw..)',tfcmw)
        po.ovarre(
            self.outfile,
            "Total power dissipation in TF coil set (MW)",
            "(tfcmw..)",
            self.data.tfcoil.tfcmw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Power dissipation in TF coil set: inboard legs (MW)",
            "(p_cp_resistive_mw)",
            self.data.tfcoil.p_cp_resistive_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Power dissipation in TF coil set: outboard legs (MW)",
            "(p_tf_leg_resistive_mw)",
            self.data.tfcoil.p_tf_leg_resistive_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Power dissipation in TF coil set: buses",
            "(tfbusmw)",
            tfbusmw,
            "OP ",
        )
        if self.data.tfcoil.i_cp_joints != 0:
            po.ovarre(
                self.outfile,
                "Power dissipation in TF coil set: joints",
                "(p_tf_joints_resistive_mw)",
                self.data.tfcoil.p_tf_joints_resistive_mw,
                "OP ",
            )

        # Reactive poower has been set to zero.
        # po.ovarre(outfile,'TF coil reactive power (MW)','(tfreacmw)', tfreacmw)

    def tfpwcall(self, output: bool):
        """Calls the TF coil power conversion routine for
        superconducting coils


        outfile : input integer : output file unit
        This routine calls routine <CODE>tfcpwr</CODE> to calculate
        the power conversion requirements for superconducting TF coils.
        None

        Parameters
        ----------
        output: bool

        """
        ettfmj = _tf_stored_energy_per_coil_mj(
            self.data.tfcoil.e_tf_magnetic_stored_total_gj, self.data.tfcoil.n_tf_coils
        )

        #  TF coil current (kA)

        itfka = _tf_current_ka(self.data.tfcoil.c_tf_turn)

        (
            self.data.tfcoil.tfckw,
            self.data.tfcoil.len_tf_bus,
            self.data.tfcoil.drarea,
            self.data.buildings.tfcbv,
            self.data.heat_transport.p_tf_electric_supplies_mw,
        ) = self.tfcpwr(
            output,
            itfka,
            self.data.physics.rmajor,
            self.data.tfcoil.n_tf_coils,
            self.data.tfcoil.v_tf_coil_dump_quench_kv,
            ettfmj,
            self.data.tfcoil.res_tf_leg,
        )

    def tfcpwr(
        self, output: bool, itfka, rmajor, ntfc, v_tf_coil_dump_quench_kv, ettfmj, rptfc
    ):
        """Calculates the TF coil power conversion system parameters
        for superconducting coils

        This routine calculates the TF power conversion systemp arameters:
        floor space, power supplies, bussing,
        coil protection equipment, and the associated controls
        and instrumentation.

        Parameters
        ----------
        itfka :

        rmajor :

        ntfc :

        v_tf_coil_dump_quench_kv :

        ettfmj :

        rptfc :

        """
        if rptfc == 0.0e0:  # noqa: RUF069
            tchghr = 4.0e0  # charge time of the coils, hours
            module_factor = 2.0e0
            load_centre_kv = 2.4
            dump_quantities = _tf_sc_dump
        else:
            tchghr = 0.16667e0  # charge time of the coils, hours
            module_factor = 1.0e0
            load_centre_kv = 13.8
            dump_quantities = _tf_resistive_dump

        (
            ettfc,
            ltfth,
            ntfbkr,
            lptfcs,
            albusa,
            len_tf_bus,
            albuswt,
            rtfbus,
            vtfbus,
            rcoils,
            djmka,
        ) = _tf_charge_system(
            itfka, rmajor, ntfc, ettfmj, rptfc, self.data.tfcoil.rho_tf_bus
        )
        tfcv, ntfpm, tfpsv, tfpska, tfpmkw, tfckw, tfackw = _tf_charge_supply(
            itfka, rtfbus, rcoils, ltfth, tchghr, module_factor
        )
        r1dump, ttfsec, ndumpr, r1ppmw, r1emj = dump_quantities(
            itfka, v_tf_coil_dump_quench_kv, lptfcs, rptfc, ntfbkr, ettfc
        )
        rpower, xpower = _tf_peak_power(ntfc, rptfc, rtfbus, itfka, ltfth, tchghr)
        tfcfsp, drarea, tfcbv = _tf_conversion_space(
            ntfpm,
            tfpmkw,
            ntfbkr,
            _tf_dump_voltage_current(v_tf_coil_dump_quench_kv, itfka),
            tfackw,
            load_centre_kv,
            (ndumpr, r1emj),
        )
        xpwrmw = _tf_ac_inductive_mw(xpower)
        p_tf_electric_supplies_mw = _tf_sc_supply_mw(
            rpower, self.data.heat_transport.etatf
        )

        #  Output section
        if output:
            po.oheadr(self.outfile, "Superconducting TF Coil Power Conversion")
            po.ovarre(self.outfile, "TF coil current (kA)", "(itfka)", itfka, "OP ")
            po.ovarre(self.outfile, "Number of TF coils", "(ntfc)", ntfc)
            po.ovarre(
                self.outfile,
                "Voltage across a TF coil during quench (kV)",
                "(v_tf_coil_dump_quench_kv)",
                v_tf_coil_dump_quench_kv,
                "OP ",
            )
            po.ovarre(self.outfile, "TF coil charge time (hours)", "(tchghr)", tchghr)
            po.ovarre(
                self.outfile, "Total inductance of TF coils (H)", "(ltfth)", ltfth, "OP "
            )
            po.ovarre(
                self.outfile,
                "Total resistance of TF coils (ohm)",
                "(rcoils)",
                rcoils,
                "OP ",
            )
            po.ovarre(self.outfile, "TF coil charging voltage (V)", "(tfcv)", tfcv)
            po.ovarre(self.outfile, "Number of DC circuit breakers", "(ntfbkr)", ntfbkr)
            po.ovarre(self.outfile, "Number of dump resistors", "(ndumpr)", ndumpr)
            po.ovarre(
                self.outfile,
                "Resistance per dump resistor (ohm)",
                "(r1dump)",
                r1dump,
                "OP ",
            )
            po.ovarre(
                self.outfile, "Dump resistor peak power (MW)", "(r1ppmw)", r1ppmw, "OP "
            )
            po.ovarre(
                self.outfile,
                "Energy supplied per dump resistor (MJ)",
                "(r1emj)",
                r1emj,
                "OP ",
            )
            po.ovarre(
                self.outfile, "TF coil L/R time constant (s)", "(ttfsec)", ttfsec, "OP "
            )

            po.ovarre(self.outfile, "Power supply voltage (V)", "(tfpsv)", tfpsv, "OP ")
            po.ovarre(
                self.outfile, "Power supply current (kA)", "(tfpska)", tfpska, "OP "
            )
            po.ovarre(
                self.outfile, "DC power supply rating (kW)", "(tfckw)", tfckw, "OP "
            )
            po.ovarre(
                self.outfile, "AC power for charging (kW)", "(tfackw)", tfackw, "OP "
            )
            po.ovarre(
                self.outfile, "TF coil resistive power (MW)", "(rpower)", rpower, "OP "
            )

            po.ovarre(
                self.outfile, "TF coil inductive power (MVA)", "(xpower)", xpower, "OP "
            )
            po.ovarre(
                self.outfile, "Aluminium bus current density (kA/cm2)", "(djmka)", djmka
            )
            po.ovarre(
                self.outfile,
                "Aluminium bus cross-sectional area (cm2)",
                "(albusa)",
                albusa,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total length of TF coil bussing (m)",
                "(len_tf_bus)",
                len_tf_bus,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Aluminium bus weight (tonnes)",
                "(albuswt)",
                albuswt,
                "OP ",
            )

            po.ovarre(
                self.outfile,
                "Total TF coil bus resistance (ohm)",
                "(rtfbus)",
                rtfbus,
                "OP ",
            )
            po.ovarre(
                self.outfile, "TF coil bus voltage drop (V)", "(vtfbus)", vtfbus, "OP "
            )
            po.ovarre(
                self.outfile, "Dump resistor floor area (m2)", "(drarea)", drarea, "OP "
            )
            po.ovarre(
                self.outfile,
                "TF coil power conversion floor space (m2)",
                "(tfcfsp)",
                tfcfsp,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "TF coil power conv. building volume (m3)",
                "(tfcbv)",
                tfcbv,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "TF coil AC inductive power demand (MW)",
                "(xpwrmw)",
                xpwrmw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total steady state AC power demand (MW)",
                "(p_tf_electric_supplies_mw)",
                p_tf_electric_supplies_mw,
                "OP ",
            )

        return (tfckw, len_tf_bus, drarea, tfcbv, p_tf_electric_supplies_mw)

    @staticmethod
    def power_profiles_over_time(
        p_plant_electric_base_total_mw: float,
        p_cryo_plant_electric_mw: float,
        p_tritium_plant_electric_mw: float,
        vachtmw: float,
        p_tf_electric_supplies_mw: float,
        p_pf_electric_supplies_mw: float,
        p_coolant_pump_elec_total_mw: float,
        p_hcd_electric_total_mw: float,
        p_fusion_total_mw: float,
        p_plant_electric_gross_mw: float,
        p_plant_electric_net_mw: float,
        pulse_timings: PulseTimings,
    ) -> tuple[
        float,
        float,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
    ]:
        """Calculate time-dependent power profiles for different electric systems

        Parameters
        ----------
        p_plant_electric_base_total_mw : float
            Plant base electric load [MW].
        p_cryo_plant_electric_mw : float
            Cryogenic plant electric load [MW].
        p_tritium_plant_electric_mw : float
            Tritium plant electric load [MW].
        vachtmw : float
            Vacuum pumps electric load [MW].
        p_tf_electric_supplies_mw : float
            TF coil electric supplies [MW].
        p_pf_electric_supplies_mw : float
            PF coil electric supplies [MW].
        p_coolant_pump_elec_total_mw : float
            Total coolant pump electric load [MW].
        p_hcd_electric_total_mw : float
            HCD electric total [MW].
        p_fusion_total_mw : float
            Fusion power [MW].
        p_plant_electric_gross_mw : float
            Gross electric power produced [MW].
        p_plant_electric_net_mw : float
            Net electric power produced [MW].
        pulse_timings : PulseTimings
            Object containing pulse timing information.

        Returns
        -------
        float
            Total net electric energy produced over the pulse [kWh].
        float
            Total net electric energy produced over the pulse [MJ].
        np.ndarray
            Plant base electric load profile [MW].
        np.ndarray
            Plant gross electric power profile [MW].
        np.ndarray
            Plant net electric power profile [MW].
        np.ndarray
            HCD electric total profile [MW].
        np.ndarray
            Total coolant pump electric load profile [MW].
        np.ndarray
            TF coil electric supplies profile [MW].
        np.ndarray
            PF coil electric supplies profile [MW].
        np.ndarray
            Vacuum pumps electric load profile [MW].
        np.ndarray
            Tritium plant electric load profile [MW].
        np.ndarray
            Cryogenic plant electric load profile [MW].
        np.ndarray
            Fusion power profile [MW].

        Notes
        -----
        - Assumes step-function changes in power at each phase transition.
        - Negative values indicate power consumption (loads).
        """
        return _power_profiles_adapter(
            (
                p_plant_electric_base_total_mw,
                p_cryo_plant_electric_mw,
                p_tritium_plant_electric_mw,
                vachtmw,
                p_tf_electric_supplies_mw,
            ),
            p_pf_electric_supplies_mw,
            (
                p_coolant_pump_elec_total_mw,
                p_hcd_electric_total_mw,
                p_fusion_total_mw,
                p_plant_electric_gross_mw,
            ),
            p_plant_electric_net_mw,
            pulse_timings,
        )

    def output_power_profiles_over_time(self):
        """Outputs the time-dependent power profiles to the output file"""
        for i, val in enumerate(self.data.power.p_plant_electric_base_total_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric base load at time point {i}",
                f"(p_plant_electric_base_total_profile_mw{i})",
                val,
            )
        for i, val in enumerate(self.data.power.p_plant_electric_gross_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric gross at time point {i}",
                f"(p_plant_electric_gross_profile_mw{i})",
                val,
            )
        for i, val in enumerate(self.data.power.p_plant_electric_net_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric net at time point {i}",
                f"(p_plant_electric_net_profile_mw{i})",
                val,
            )
        for i, val in enumerate(self.data.power.p_hcd_electric_total_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric HCD at time point {i}",
                f"(p_hcd_electric_total_profile_mw{i})",
                val,
            )
        for i, val in enumerate(self.data.power.p_coolant_pump_elec_total_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric coolant pump at time point {i}",
                f"(p_coolant_pump_elec_total_profile_mw{i})",
                val,
            )
        for i, val in enumerate(self.data.power.p_tf_electric_supplies_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric TF supplies at time point {i}",
                f"(p_tf_electric_supplies_profile_mw{i})",
                val,
            )
        for i, val in enumerate(self.data.power.p_pf_electric_supplies_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric PF supplies at time point {i}",
                f"(p_pf_electric_supplies_profile_mw{i})",
                val,
            )
        for i, val in enumerate(self.data.power.vachtmw_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric vacuum pump power at time point {i}",
                f"(vachtmw_profile_mw{i})",
                val,
            )
        for i, val in enumerate(self.data.power.p_tritium_plant_electric_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric tritium plant power at time point {i}",
                f"(p_tritium_plant_electric_profile_mw{i})",
                val,
            )
        for i, val in enumerate(self.data.power.p_cryo_plant_electric_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric cryo plant power at time point {i}",
                f"(p_cryo_plant_electric_profile_mw{i})",
                val,
            )
        for i, val in enumerate(self.data.power.p_fusion_total_profile_mw):
            po.ovarre(
                self.mfile,
                f"Plant total electric fusion plant power at time point {i}",
                f"(p_fusion_total_profile_mw{i})",
                val,
            )
