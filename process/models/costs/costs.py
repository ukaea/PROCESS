"""Module containing cost routines"""

import logging

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.pfcoil_variables import CSUseModel, PFConductorModel
from process.models.superconductors import SuperconductorModel
from process.models.tfcoil.base import TFConductorModel
from process.models.vacuum import VacuumPumpType

logger = logging.getLogger(__name__)


def _calendar_lifetime(life_fpy: float, plant_life: float, availability: float) -> float:
    """Multiply component lifetime by availability if it is below plant lifetime.

    Otherwise return the input lifetime unchanged.
    """
    if life_fpy < plant_life:
        return life_fpy * availability
    return life_fpy


def _site_cost(csi: float, safety_factor: float, cland: float) -> float:
    """Add land cost to the safety-adjusted site improvement cost."""
    return csi * safety_factor + cland


def _building_cost_before_safety_adjustment(ucrb: float, rbvol: float) -> float:
    """Multiply building volume by unit cost and convert to millions of dollars."""
    return 1.0e-6 * ucrb * rbvol**1.0


def _scale_cost(cost: float, factor: float) -> float:
    """Multiply a cost by a dimensionless factor."""
    return cost * factor


def _add_costs(left: float, right: float) -> float:
    """Add two costs expressed in the same units."""
    return left + right


def _sum_costs(first: float, *remaining: float) -> float:
    """Accumulate ordered account costs without introducing an initial zero."""
    total = first
    for cost in remaining:
        total = _add_costs(total, cost)
    return total


def _magnetic_first_wall_cost(
    safety_factor: float, ucfwa: float, ucfws: float, a_fw_total: float, ucfwps: float
) -> float:
    """Return magnetic first wall cost."""
    return 1.0e-6 * safety_factor * ((ucfwa + ucfws) * a_fw_total + ucfwps)


def _ife_layer_cost(
    safety_factor: float,
    ucblss: float,
    fwmatm: np.ndarray,
    uccarb: float,
    ucblli2o: float,
    ucconc: float,
) -> float:
    """Cost the IFE first-wall or shield layer in millions of dollars.

    ``fwmatm`` contains masses in kg for three sections (rows). The fixed
    columns 0, 1, 3 and 4 are steel, carbon, Li2O and concrete.
    """
    material_columns = np.asarray((0, 1, 3, 4))
    steel, carbon, lithium_oxide, concrete = (
        fwmatm[0, material_columns]
        + fwmatm[1, material_columns]
        + fwmatm[2, material_columns]
    )
    return (
        1.0e-6
        * safety_factor
        * (
            ucblss * steel
            + uccarb * carbon
            + ucblli2o * lithium_oxide
            + ucconc * concrete
        )
    )


def _equipment_cost(first: float, second: float) -> float:
    """Return equipment cost."""
    return 1.0e-6 * first * second


def _ife_blanket_carbon_cost(uccarb: float, blmatm: np.ndarray) -> float:
    """Return ife blanket carbon cost."""
    return 1.0e-6 * uccarb * (blmatm[0, 1] + blmatm[1, 1] + blmatm[2, 1])


def _ife_blanket_concrete_cost(ucconc: float, blmatm: np.ndarray) -> float:
    """Return ife blanket concrete cost."""
    return 1.0e-6 * ucconc * (blmatm[0, 4] + blmatm[1, 4] + blmatm[2, 4])


def _tf_conductor_mass_cost_per_m(
    ucsc_selected: float,
    m_tf_coil_superconductor: float,
    coil_length: float,
    n_tf_coil_turns: float,
) -> float:
    """Return tf conductor mass cost per m."""
    return ucsc_selected * m_tf_coil_superconductor / (coil_length * n_tf_coil_turns)


def _conductor_current_density_cost_per_m(
    sc_mat_cost_0_selected: float, j_crit_str_0_selected: float, j_crit_str_tf: float
) -> float:
    """Return conductor current density cost per m."""
    return sc_mat_cost_0_selected * j_crit_str_0_selected / j_crit_str_tf


def _tf_conductor_length_cost(
    ctfconpm: float, n_tf_coils: float, coil_length: float, n_tf_coil_turns: float
) -> float:
    """Return tf conductor length cost."""
    return 1.0e-6 * ctfconpm * n_tf_coils * coil_length * n_tf_coil_turns


def _tf_case_cost(m_tf_coil_case: float, uccase: float, n_tf_coils: float) -> float:
    """Return tf case cost."""
    return 1.0e-6 * (m_tf_coil_case * uccase) * n_tf_coils


def _pf_winding_length(n_coils: int, radii: np.ndarray, turns: np.ndarray) -> float:
    """Return total PF winding length in metres from coil radii and turn counts."""
    if n_coils <= 0:
        return 0.0
    first_missing_coil = min(len(radii), len(turns))
    if n_coils > first_missing_coil:
        # Preserve the indexing error instead of silently truncating the slices.
        _ = radii[first_missing_coil], turns[first_missing_coil]
    # Resolve the active shape on the host before entering the array kernel.
    return _active_pf_winding_length(radii[:n_coils], turns[:n_coils])


def _active_pf_winding_length(radii: np.ndarray, turns: np.ndarray) -> float:
    """Return winding length in metres for matching nonempty active-coil arrays."""
    coil_lengths = 2.0 * np.pi * radii * turns
    # Accumulate in coil order rather than using a pairwise sum.
    return np.cumsum(coil_lengths)[-1]


def _pf_count_excluding_cs(n_cs_pf_coils: int) -> int:
    """Return pf count excluding cs."""
    return n_cs_pf_coils - 1


def _pf_superconductor_cost_before_density(
    ucsc_selected: float,
    fcupfsu: float,
    f_a_pf_coil_void: float,
    c_pf_cs_coils_peak_ma: float,
    n_pf_coil_turn: float,
    j_pf_coil_wp_peak: float,
) -> float:
    """Return pf superconductor cost before density."""
    return (
        ucsc_selected
        * (1.0 - fcupfsu)
        * (1.0 - f_a_pf_coil_void)
        * abs(c_pf_cs_coils_peak_ma / n_pf_coil_turn)
        * 1.0e6
        / j_pf_coil_wp_peak
    )


def _pf_copper_cost(
    uccu: float,
    fcupfsu: float,
    f_a_pf_coil_void: float,
    c_pf_cs_coils_peak_ma: float,
    n_pf_coil_turn: float,
    j_pf_coil_wp_peak: float,
) -> float:
    """Return pf copper cost."""
    return (
        uccu
        * fcupfsu
        * (1.0 - f_a_pf_coil_void)
        * abs(c_pf_cs_coils_peak_ma / n_pf_coil_turn)
        * 1.0e6
        / j_pf_coil_wp_peak
        * constants.DEN_COPPER
    )


def _resistive_pf_copper_cost(
    uccu: float,
    f_a_pf_coil_void: float,
    c_pf_cs_coils_peak_ma: float,
    n_pf_coil_turn: float,
    j_pf_coil_wp_peak: float,
) -> float:
    """Return resistive pf copper cost."""
    return (
        uccu
        * (1.0 - f_a_pf_coil_void)
        * abs(c_pf_cs_coils_peak_ma / n_pf_coil_turn)
        * 1.0e6
        / j_pf_coil_wp_peak
        * constants.DEN_COPPER
    )


def _pf_segment_conductor_cost(
    r_pf_coil_middle: float, n_pf_coil_turn: float, cpfconpm: float
) -> float:
    """Return pf segment conductor cost."""
    return 1.0e-6 * 2.0 * np.pi * r_pf_coil_middle * n_pf_coil_turn * cpfconpm


def _cs_superconductor_cost_before_density(
    ucsc_selected: float,
    a_cs_cable_space: float,
    f_a_cs_void: float,
    fcuohsu: float,
    n_pf_coil_turn: float,
) -> float:
    """Return cs superconductor cost before density."""
    return (
        ucsc_selected
        * a_cs_cable_space
        * (1 - f_a_cs_void)
        * (1 - fcuohsu)
        / n_pf_coil_turn
    )


def _cs_copper_cost(
    uccu: float,
    a_cs_cable_space: float,
    f_a_cs_void: float,
    fcuohsu: float,
    n_pf_coil_turn: float,
) -> float:
    """Return cs copper cost."""
    return (
        uccu
        * a_cs_cable_space
        * (1 - f_a_cs_void)
        * fcuohsu
        / n_pf_coil_turn
        * constants.DEN_COPPER
    )


def _resistive_cs_copper_cost(
    uccu: float, a_cs_cable_space: float, f_a_cs_void: float, n_pf_coil_turn: float
) -> float:
    """Return resistive cs copper cost."""
    return (
        uccu
        * a_cs_cable_space
        * (1 - f_a_cs_void)
        / n_pf_coil_turn
        * constants.DEN_COPPER
    )


def _two_slope_driver_cost(
    floor1: float,
    slope1: float,
    floor2: float,
    slope2: float,
    energy: float,
    multiplier: float,
) -> float:
    """Return two slope driver cost."""
    crossover = 0.0 if slope1 <= slope2 else (floor2 - floor1) / (slope1 - slope2)
    if energy <= crossover:
        return _linear_driver_cost(multiplier, floor1, slope1, energy)
    return _linear_driver_cost(multiplier, floor2, slope2, energy)


def _injection_cost(ucech: float, p_hcd_ecrh_injected_total_mw: float) -> float:
    """Return injection cost."""
    return 1.0e-6 * ucech * (1.0e6 * p_hcd_ecrh_injected_total_mw) ** 1.0


def _capital_injection_cost(fcdfuel: float, c2231: float) -> float:
    """Return capital injection cost."""
    return (1.0 - fcdfuel) * c2231


def _driver_efficiency_cost(
    mcdriv: float, cdriv3: float, edrive: float, etadrv: float
) -> float:
    """Return driver efficiency cost."""
    return mcdriv * 1.0e-6 * cdriv3 * (edrive / etadrv)


def _linear_driver_cost(
    mcdriv: float, cdriv0: float, dcdrv0: float, edrive: float
) -> float:
    """Return linear driver cost."""
    return mcdriv * (cdriv0 + dcdrv0 * 1.0e-6 * edrive)


def _linear_cost_product(first: float, second: float, third: float) -> float:
    """Multiply a unit cost and two quantities, converting to millions of dollars."""
    return 1.0e-6 * first * second * third


def _vacuum_valve_cost(
    n_vv_vacuum_ducts: float, dia_vv_vacuum_ducts: float, ucvalv: float
) -> float:
    """Return vacuum valve cost."""
    return 1.0e-6 * 2.0 * n_vv_vacuum_ducts * (dia_vv_vacuum_ducts * 1.2) ** 1.4 * ucvalv


def _million_dollars(dollars: float) -> float:
    """Return million dollars."""
    return 1.0e-6 * dollars


def _tf_supply_cost(uctfps: float, tfckw: float, tfcmw: float) -> float:
    """Return tf supply cost."""
    return 1.0e-6 * uctfps * (tfckw * 1000.0 + tfcmw * 1.0e6) ** 0.7


def _tf_breaker_cost(
    uctfbr: float,
    n_tf_coils: float,
    c_tf_turn: float,
    v_tf_coil_dump_quench_kv: float,
    uctfsw: float,
) -> float:
    """Return tf breaker cost."""
    return 1.0e-6 * (
        uctfbr * n_tf_coils * (c_tf_turn * v_tf_coil_dump_quench_kv * 1000.0) ** 0.7
        + uctfsw * c_tf_turn
    )


def _tf_dump_resistor_cost(
    uctfdr: float, e_tf_magnetic_stored_total_gj: float, uctfgr: float, n_tf_coils: float
) -> float:
    """Return tf dump resistor cost."""
    return 1.0e-6 * (
        1.0e9 * uctfdr * e_tf_magnetic_stored_total_gj + uctfgr * 0.5 * n_tf_coils
    )


def _tf_instrumentation_cost(uctfic: float, n_tf_coils: float) -> float:
    """Return tf instrumentation cost."""
    return 1.0e-6 * uctfic * (30.0 * n_tf_coils)


def _pf_burn_supply_cost(ucpfbs: float, pfckts: float, srcktpm: float) -> float:
    """Return pf burn supply cost."""
    if pfckts != 0.0:  # noqa: RUF069
        return 1.0e-6 * ucpfbs * pfckts * (srcktpm / pfckts) ** 0.7e0
    return 0.0


def _pf_instrumentation_cost(ucpfic: float, pfckts: float) -> float:
    """Return pf instrumentation cost."""
    return 1.0e-6 * ucpfic * pfckts * 30.0


def _pf_breaker_cost(
    ucpfbk: float, pfckts: float, acptmax: float, vpfskv: float
) -> float:
    """Return pf breaker cost."""
    return 1.0e-6 * ucpfbk * pfckts * (acptmax * vpfskv) ** 0.7


def _reactor_pump_and_piping_cost(
    uchts_selected: float,
    p_fw_div_heat_deposited_mw: float,
    p_blkt_nuclear_heat_total_mw: float,
    p_shld_nuclear_heat_mw: float,
) -> float:
    """Return reactor pump and piping cost."""
    return (
        1.0e-6
        * uchts_selected
        * (
            (1.0e6 * p_fw_div_heat_deposited_mw) ** 0.7
            + (1.0e6 * p_blkt_nuclear_heat_total_mw) ** 0.7
            + (1.0e6 * p_shld_nuclear_heat_mw) ** 0.7
        )
    )


def _primary_heat_exchanger_cost(
    ucphx: float, n_primary_heat_exchangers: float, p_plant_primary_heat_mw: float
) -> float:
    """Return primary heat exchanger cost."""
    return (
        1.0e-6
        * ucphx
        * n_primary_heat_exchangers
        * (1.0e6 * p_plant_primary_heat_mw / n_primary_heat_exchangers) ** 0.7
    )


def _auxiliary_pump_and_piping_cost(
    ucahts: float,
    p_hcd_electric_loss_mw: float,
    p_cryo_plant_electric_mw: float,
    vachtmw: float,
    p_tritium_plant_electric_mw: float,
    fachtmw: float,
) -> float:
    """Return auxiliary pump and piping cost."""
    return (
        1.0e-6
        * ucahts
        * (
            (1.0e6 * p_hcd_electric_loss_mw) ** 0.7
            + (1.0e6 * p_cryo_plant_electric_mw) ** 0.7
            + (1.0e6 * vachtmw) ** 0.7
            + (1.0e6 * p_tritium_plant_electric_mw) ** 0.7
            + (1.0e6 * fachtmw) ** 0.7
        )
    )


def _ife_auxiliary_cooling_cost(ucahts: float, tdspmw: float, tfacmw: float) -> float:
    """Return ife auxiliary cooling cost."""
    return 1.0e-6 * ucahts * ((1.0e6 * tdspmw) ** 0.7 + (1.0e6 * tfacmw) ** 0.7)


def _cryogenic_system_cost(uccry: float, temp_tf_cryo: float, helpow: float) -> float:
    """Return cryogenic system cost."""
    return 1.0e-6 * uccry * 4.5 / temp_tf_cryo * helpow**0.67


def _magnetic_fuel_burn_per_day(rndfuel: float, m_fuel_amu: float) -> float:
    """Return magnetic fuel burn per day."""
    return 2.0 * rndfuel * m_fuel_amu * constants.UMASS * 1000.0 * 86400.0


def _target_fuel_mass_grams(gain: float, edrive: float, fburn: float) -> float:
    """Return target fuel mass grams."""
    return (
        gain
        * edrive
        * 3.0
        * 1.67e-27
        * 1000.0
        / (constants.ELECTRON_VOLT * 17.6e6 * fburn)
    )


def _ife_fuel_burn_per_day(targtm: float, reprat: float) -> float:
    """Return ife fuel burn per day."""
    return targtm * reprat * 86400.0


def _fuel_processing_cost(ucfpr: float, wtgpd: float) -> float:
    """Return fuel processing cost."""
    return 1.0e-6 * ucfpr * (0.5 + 0.5 * (wtgpd / 60.0) ** 0.67)


def _atmospheric_recovery_cost(
    f_tritium: float, ucdtc: float, volrci: float, wsvol: float
) -> float:
    """Return atmospheric recovery cost."""
    if f_tritium > 1.0e-3:
        return 1.0e-6 * ucdtc * ((1.0e5 / 1.0e4) ** 0.6e0 * (volrci + wsvol))
    return 0.0


def _building_ventilation_cost(ucnbv: float, volrci: float, wsvol: float) -> float:
    """Return building ventilation cost."""
    return 1.0e-6 * ucnbv * (volrci + wsvol) ** 0.8


def _steel_energy_storage_cost(
    ucblss: float,
    p_plant_primary_heat_mw: float,
    t_plant_pulse_no_burn: float,
    shcss: float,
    dtstor: float,
) -> float:
    """Return steel energy storage cost."""
    return (
        ucblss
        * (p_plant_primary_heat_mw * 1.0e6)
        * t_plant_pulse_no_burn
        / (shcss * dtstor)
    )


def _scale_storage_cost_for_power(c2253: float, p_plant_electric_net_mw: float) -> float:
    """Return scale storage cost for power."""
    return c2253 * p_plant_electric_net_mw / 1200.0


def _turbine_cost(ucturb_selected: float, p_plant_electric_gross_mw: float) -> float:
    """Return turbine cost."""
    return 1.0e-6 * ucturb_selected * (p_plant_electric_gross_mw / 1200.0) ** 0.83


def _transformer_cost(
    ucpp: float, pacpmw: float, ucap: float, p_plant_electric_base_total_mw: float
) -> float:
    """Return transformer cost."""
    return 1.0e-6 * (
        ucpp * (pacpmw * 1000.0) ** 0.9
        + ucap * (p_plant_electric_base_total_mw * 1000.0)
    )


def _low_voltage_equipment_cost(uclv: float, tlvpmw: float) -> float:
    """Return low voltage equipment cost."""
    return 1.0e-6 * uclv * tlvpmw * 1000.0 / 0.8


def _diesel_generator_cost(ucdgen: float) -> float:
    """Return diesel generator cost."""
    return 1.0e-6 * ucdgen * 4.0


def _reactor_rejected_heat(
    p_plant_primary_heat_mw: float, p_plant_electric_gross_mw: float
) -> float:
    """Return reactor rejected heat."""
    return p_plant_primary_heat_mw - p_plant_electric_gross_mw


def _heat_rejection_cost(uchrs: float, pwrrej: float) -> float:
    """Return heat rejection cost."""
    return 1.0e-6 * uchrs * pwrrej / 2300.0


def _indirect_plant_cost(cfind_selected: float, cdirt: float, cowner: float) -> float:
    """Return indirect plant cost."""
    return cfind_selected * cdirt * (1.0 + cowner)


def _contingency_cost(fcontng: float, cdirt: float, cindrt: float) -> float:
    """Return contingency cost."""
    return fcontng * (cdirt + cindrt)


def _annual_generation(
    p_plant_electric_net_mw: float, f_t_plant_available: float
) -> float:
    """Convert net electric power in MW to annual generation in kWh."""
    return (
        1000.0
        * p_plant_electric_net_mw
        * (24.0 * constants.N_DAY_YEAR)
        * f_t_plant_available
    )


def _annual_pulsed_generation(
    p_plant_electric_net_mw: float,
    f_t_plant_available: float,
    t_plant_pulse_burn: float,
    t_plant_pulse_total: float,
) -> float:
    """Convert net electric power in MW to annual kWh using the pulse duty cycle."""
    return (
        1000.0
        * p_plant_electric_net_mw
        * (24.0 * constants.N_DAY_YEAR)
        * f_t_plant_available
        * t_plant_pulse_burn
        / t_plant_pulse_total
    )


def _construction_interest(concost: float, fcap0: float) -> float:
    """Return construction interest."""
    return concost * (fcap0 - 1.0)


def _minimum_generation(kwhpy: float) -> float:
    """Floor annual generation at 1e-10 kWh."""
    return max(kwhpy, 1e-10)


def _electricity_unit_cost(anncap: float, kwhpy: float) -> float:
    """Convert an annual cost in M$/year to m$/kWh at the given annual kWh."""
    return 1.0e9 * anncap / kwhpy


def _compound_interest_factor(discount_rate: float, life_blkt: float) -> float:
    """Return compound interest factor."""
    return (1.0 + discount_rate) ** life_blkt


def _capital_recovery_factor(feffwbl: float, discount_rate: float) -> float:
    """Return capital recovery factor."""
    return feffwbl * discount_rate / (feffwbl - 1.0)


def _replacement_indirect_multiplier(cfind_selected: float) -> float:
    """Return replacement indirect multiplier."""
    return 1.0 + cfind_selected


def _replacement_lifetime_fraction(life_blkt_fpy: float, life_plant: float) -> float:
    """Return one minus the ratio of blanket lifetime to plant lifetime."""
    return 1.0 - life_blkt_fpy / life_plant


def _drive_replacement_base_cost(cdcost: float, fcdfuel: float) -> float:
    """Return drive replacement base cost."""
    return cdcost * fcdfuel / (1.0 - fcdfuel)


def _net_power_cost_scale(p_plant_electric_net_mw: float) -> tuple[float, bool]:
    """Return the maintenance cost scale and whether negative power was clamped."""
    if p_plant_electric_net_mw < 0:
        return 0.0, True
    return np.sqrt(p_plant_electric_net_mw / 1200.0), False


def _annual_magnetic_fuel_cost(
    ucfuel: float,
    p_plant_electric_net_mw: float,
    f_plasma_fuel_helium3: float,
    wtgpd: float,
    uche3: float,
    f_t_plant_available: float,
) -> float:
    """Return annual magnetic fuel cost."""
    return (
        ucfuel * p_plant_electric_net_mw / 1200.0
        + 1.0e-6
        * f_plasma_fuel_helium3
        * wtgpd
        * 0.001
        * uche3
        * constants.N_DAY_YEAR
        * f_t_plant_available
    )


def _annual_ife_fuel_cost(
    uctarg: float, reprat: float, f_t_plant_available: float
) -> float:
    """Return annual ife fuel cost."""
    return 1.0e-6 * uctarg * reprat * 3.1536e7 * f_t_plant_available


def _annual_decommissioning_cost(
    decomf: float,
    concost: float,
    fcr0: float,
    discount_rate: float,
    dintrt: float,
    life_plant: float,
    dtlife: float,
) -> float:
    """Return annual decommissioning cost."""
    return (
        decomf * concost * fcr0 / (1.0 + discount_rate - dintrt) ** (life_plant - dtlife)
    )


class Costs(Model):
    """Cost accounting calculations"""

    def __init__(self):
        self.outfile = constants.NOUT

    def run(self):
        """Cost accounting for a fusion power plant


        This routine performs the cost accounting for a fusion power plant.
        The direct costs are calculated based on parameters input
        from other sections of the code.
        <P>Costs are in 1990 $, and assume first-of-a-kind components
        unless otherwise stated. Account 22 costs include a multiplier
        to account for Nth-of-a-kind cost reductions.
        <P>The code is arranged in the order of the standard accounts.
        """
        # Convert FPY component lifetimes to calendar years
        # for replacement components
        self.convert_fpy_to_calendar()

        self.acc21()
        self._direct_cost_accounts()

        #  Total plant direct cost
        # cdirt = c21 + c22 + self.data.costs.c23 + self.data.costs.c24 +
        # self.data.costs.c25 + self.data.costs.c26
        self.data.costs.cdirt = _sum_costs(
            self.data.costs.c21,
            self.data.costs.c22,
            self.data.costs.c23,
            self.data.costs.c24,
            self.data.costs.c25,
            self.data.costs.c26,
        )

        #  Account 9 : Indirect cost and project contingency
        self.acc9()

        #  Constructed cost
        self.data.costs.concost = _sum_costs(
            self.data.costs.cdirt, self.data.costs.cindrt, self.data.costs.ccont
        )

        #  Cost of electricity
        if (self.data.costs.ireactor == 1) and (self.data.costs.ipnet == 0):
            self.coelc()

    def _direct_cost_accounts(self):

        #  Account 22 : Fusion power island
        self.acc22()

        #  Account 23 : Turbine plant equipment
        self.acc23()

        #  Account 24 : Electric plant equipment
        self.acc241()  # Account 241 : Switchyard
        self.acc242()  # Account 242 : Transformers
        self.acc243()  # Account 243 : Low voltage
        self.acc244()  # Account 244 : Diesel generators
        self.acc245()  # Account 245 : Auxiliary facility power equipment
        self.acc24()  # Account 24  : Total

        #  Account 25 : Miscellaneous plant equipment
        self.acc25()

        #  Account 26 : Heat rejection system
        self.acc26()

    def output(self):
        """Output costs information"""
        self.run()
        if self.data.costs.output_costs == 0:
            return

        self._output_summary()
        po.osubhd(self.outfile, "Power Generation Costs :")
        self._output_replacements()

        self._output_costing_header()
        self._output_site()

        self._output_reactor()

        self._output_magnets()

        self._output_injection()

        self._output_vacuum()

        if self.data.ife.ife != 1:
            self._output_tf_power()
            self._output_pf_power()
            self._output_storage()

        self._output_heat_transport()

        self._output_fuel_handling()

        self._output_island_total()

        self._output_electric_equipment()

        self._output_plant_totals()

    def _output_replacements(self):
        if self.data.costs.ifueltyp == 1:
            po.oshead(self.outfile, "Replaceable Components Direct Capital Cost")
            po.ovarre(
                self.outfile,
                "First wall direct capital cost (M$)",
                "(fwallcst)",
                self.data.costs.fwallcst,
            )
            po.ovarre(
                self.outfile,
                "Blanket direct capital cost (M$)",
                "(blkcst)",
                self.data.costs.blkcst,
            )
            if self.data.ife.ife != 1:
                po.ovarre(
                    self.outfile,
                    "Divertor direct capital cost (M$)",
                    "(divcst)",
                    self.data.costs.divcst,
                )
                if self.data.physics.itart == 1:
                    po.ovarre(
                        self.outfile,
                        "Centrepost direct capital cost (M$)",
                        "(cpstcst)",
                        self.data.costs.cpstcst,
                    )

                po.ovarre(
                    self.outfile,
                    "Plasma heating/CD system cap cost (M$)",
                    "",
                    _drive_replacement_base_cost(
                        self.data.costs.cdcost, self.data.costs.fcdfuel
                    ),
                )
                po.ovarre(
                    self.outfile,
                    "Fraction of CD cost --> fuel cost",
                    "(fcdfuel)",
                    self.data.costs.fcdfuel,
                )
            else:
                po.ovarre(
                    self.outfile,
                    "IFE driver system direct cap cost (M$)",
                    "",
                    _drive_replacement_base_cost(
                        self.data.costs.cdcost, self.data.costs.fcdfuel
                    ),
                )
                po.ovarre(
                    self.outfile,
                    "Fraction of driver cost --> fuel cost",
                    "(fcdfuel)",
                    self.data.costs.fcdfuel,
                )

    def _output_costing_header(self):
        po.oheadr(self.outfile, "Detailed Costings (1990 US$)")
        po.ovarre(
            self.outfile,
            "Acc.22 multiplier for Nth of a kind",
            "(fkind)",
            self.data.costs.fkind,
        )
        po.ovarre(
            self.outfile, "Level of Safety Assurance", "(lsa)", self.data.costs.lsa
        )
        po.oblnkl(self.outfile)

    def _output_site(self):
        po.oshead(self.outfile, "Structures and Site Facilities")
        po.ovarre(
            self.outfile,
            "Site improvements, facilities, land (M$)",
            "(c211)",
            self.data.costs.c211,
        )
        po.ovarre(
            self.outfile, "Reactor building cost (M$)", "(c212)", self.data.costs.c212
        )
        po.ovarre(
            self.outfile, "Turbine building cost (M$)", "(c213)", self.data.costs.c213
        )
        po.ovarre(
            self.outfile,
            "Reactor maintenance building cost (M$)",
            "(c2141)",
            self.data.costs.c2141,
        )
        po.ovarre(self.outfile, "Warm shop cost (M$)", "(c2142)", self.data.costs.c2142)
        po.ovarre(
            self.outfile, "Tritium building cost (M$)", "(c215)", self.data.costs.c215
        )
        po.ovarre(
            self.outfile,
            "Electrical equipment building cost (M$)",
            "(c216)",
            self.data.costs.c216,
        )
        po.ovarre(
            self.outfile,
            "Additional buildings cost (M$)",
            "(c2171)",
            self.data.costs.c2171,
        )
        po.ovarre(
            self.outfile,
            "Control room buildings cost (M$)",
            "(c2172)",
            self.data.costs.c2172,
        )
        po.ovarre(
            self.outfile,
            "Shop and warehouses cost (M$)",
            "(c2173)",
            self.data.costs.c2173,
        )
        po.ovarre(
            self.outfile,
            "Cryogenic building cost (M$)",
            "(c2174)",
            self.data.costs.c2174,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile, "Total account 21 cost (M$)", "(c21)", self.data.costs.c21
        )

    def _output_blanket_magnetic(self):
        po.ovarre(
            self.outfile,
            "Blanket beryllium cost (M$)",
            "(c22121)",
            self.data.costs.c22121,
        )
        po.ovarre(
            self.outfile,
            "Blanket breeder material cost (M$)",
            "(c22122)",
            self.data.costs.c22122,
        )

        po.ovarre(
            self.outfile,
            "Blanket stainless steel cost (M$)",
            "(c22123)",
            self.data.costs.c22123,
        )
        po.ovarre(
            self.outfile,
            "Blanket vanadium cost (M$)",
            "(c22124)",
            self.data.costs.c22124,
        )

    def _output_blanket_ife(self):
        po.ovarre(
            self.outfile,
            "Blanket beryllium cost (M$)",
            "(c22121)",
            self.data.costs.c22121,
        )
        po.ovarre(
            self.outfile,
            "Blanket lithium oxide cost (M$)",
            "(c22122)",
            self.data.costs.c22122,
        )
        po.ovarre(
            self.outfile,
            "Blanket stainless steel cost (M$)",
            "(c22123)",
            self.data.costs.c22123,
        )
        po.ovarre(
            self.outfile,
            "Blanket vanadium cost (M$)",
            "(c22124)",
            self.data.costs.c22124,
        )
        po.ovarre(
            self.outfile,
            "Blanket carbon cloth cost (M$)",
            "(c22125)",
            self.data.costs.c22125,
        )
        po.ovarre(
            self.outfile,
            "Blanket concrete cost (M$)",
            "(c22126)",
            self.data.costs.c22126,
        )
        po.ovarre(
            self.outfile, "Blanket FLiBe cost (M$)", "(c22127)", self.data.costs.c22127
        )
        po.ovarre(
            self.outfile, "Blanket lithium cost (M$)", "(c22128)", self.data.costs.c22128
        )

    def _output_tf_copper(self):
        if self.data.physics.itart == 1:
            po.ovarre(
                self.outfile, "Centrepost costs (M$)", "(c22211)", self.data.costs.c22211
            )
        else:
            po.ovarre(
                self.outfile, "Inboard leg cost (M$)", "(c22211)", self.data.costs.c22211
            )

        po.ovarre(
            self.outfile, "Outboard leg cost (M$)", "(c22212)", self.data.costs.c22212
        )
        po.ovarre(
            self.outfile,
            "TF magnet assemblies cost (M$)",
            "(c2221)",
            self.data.costs.c2221,
        )

    def _output_tf_superconducting(self):
        po.ovarre(
            self.outfile,
            "TF coil conductor cost (M$)",
            "(c22211)",
            self.data.costs.c22211,
        )
        po.ovarre(
            self.outfile, "TF coil winding cost (M$)", "(c22212)", self.data.costs.c22212
        )
        po.ovarre(
            self.outfile, "TF coil case cost (M$)", "(c22213)", self.data.costs.c22213
        )
        po.ovarre(
            self.outfile,
            "TF intercoil structure cost (M$)",
            "(c22214)",
            self.data.costs.c22214,
        )
        po.ovarre(
            self.outfile,
            "TF coil gravity support structure (M$)",
            "(c22215)",
            self.data.costs.c22215,
        )
        po.ovarre(
            self.outfile,
            "TF magnet assemblies cost (M$)",
            "(c2221)",
            self.data.costs.c2221,
        )

    def _output_pf_magnets(self):
        po.ovarre(
            self.outfile,
            "PF coil conductor cost (M$)",
            "(c22221)",
            self.data.costs.c22221,
        )
        po.ovarre(
            self.outfile, "PF coil winding cost (M$)", "(c22222)", self.data.costs.c22222
        )
        po.ovarre(
            self.outfile, "PF coil case cost (M$)", "(c22223)", self.data.costs.c22223
        )
        po.ovarre(
            self.outfile,
            "PF coil support structure cost (M$)",
            "(c22224)",
            self.data.costs.c22224,
        )
        po.ovarre(
            self.outfile,
            "PF magnet assemblies cost (M$)",
            "(c2222)",
            self.data.costs.c2222,
        )
        po.ovarre(
            self.outfile,
            "Vacuum vessel assembly cost (M$)",
            "(c2223)",
            self.data.costs.c2223,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile, "Total account 222 cost (M$)", "(c222)", self.data.costs.c222
        )

    def _output_injection(self):
        po.oshead(self.outfile, "Power Injection")

        if self.data.ife.ife == 1:
            po.ovarre(
                self.outfile,
                "IFE driver system cost (M$)",
                "(c2231)",
                self.data.costs.c2231,
            )
        else:
            po.ovarre(
                self.outfile, "ECH system cost (M$)", "(c2231)", self.data.costs.c2231
            )
            po.ovarre(
                self.outfile,
                "Lower hybrid system cost (M$)",
                "(c2232)",
                self.data.costs.c2232,
            )
            po.ovarre(
                self.outfile,
                "Neutral beam system cost (M$)",
                "(c2233)",
                self.data.costs.c2233,
            )

        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile, "Total account 223 cost (M$)", "(c223)", self.data.costs.c223
        )

    def _output_vacuum(self):
        po.oshead(self.outfile, "Vacuum Systems")
        po.ovarre(
            self.outfile, "High vacuum pumps cost (M$)", "(c2241)", self.data.costs.c2241
        )
        po.ovarre(
            self.outfile, "Backing pumps cost (M$)", "(c2242)", self.data.costs.c2242
        )
        po.ovarre(
            self.outfile, "Vacuum duct cost (M$)", "(c2243)", self.data.costs.c2243
        )
        po.ovarre(self.outfile, "Valves cost (M$)", "(c2244)", self.data.costs.c2244)
        po.ovarre(
            self.outfile, "Duct shielding cost (M$)", "(c2245)", self.data.costs.c2245
        )
        po.ovarre(
            self.outfile, "Instrumentation cost (M$)", "(c2246)", self.data.costs.c2246
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile, "Total account 224 cost (M$)", "(c224)", self.data.costs.c224
        )

    def _output_tf_power(self):
        po.oshead(self.outfile, "Power Conditioning")
        po.ovarre(
            self.outfile,
            "TF coil power supplies cost (M$)",
            "(c22511)",
            self.data.costs.c22511,
        )
        po.ovarre(
            self.outfile,
            "TF coil breakers cost (M$)",
            "(c22512)",
            self.data.costs.c22512,
        )
        po.ovarre(
            self.outfile,
            "TF coil dump resistors cost (M$)",
            "(c22513)",
            self.data.costs.c22513,
        )
        po.ovarre(
            self.outfile,
            "TF coil instrumentation and control (M$)",
            "(c22514)",
            self.data.costs.c22514,
        )
        po.ovarre(
            self.outfile, "TF coil bussing cost (M$)", "(c22515)", self.data.costs.c22515
        )
        po.ovarre(
            self.outfile,
            "Total, TF coil power costs (M$)",
            "(c2251)",
            self.data.costs.c2251,
        )

    def _output_pf_power(self):
        po.ovarre(
            self.outfile,
            "PF coil power supplies cost (M$)",
            "(c22521)",
            self.data.costs.c22521,
        )
        po.ovarre(
            self.outfile,
            "PF coil instrumentation and control (M$)",
            "(c22522)",
            self.data.costs.c22522,
        )
        po.ovarre(
            self.outfile, "PF coil bussing cost (M$)", "(c22523)", self.data.costs.c22523
        )
        po.ovarre(
            self.outfile,
            "PF coil burn power supplies cost (M$)",
            "(c22524)",
            self.data.costs.c22524,
        )
        po.ovarre(
            self.outfile,
            "PF coil breakers cost (M$)",
            "(c22525)",
            self.data.costs.c22525,
        )
        po.ovarre(
            self.outfile,
            "PF coil dump resistors cost (M$)",
            "(c22526)",
            self.data.costs.c22526,
        )
        po.ovarre(
            self.outfile,
            "PF coil ac breakers cost (M$)",
            "(c22527)",
            self.data.costs.c22527,
        )
        po.ovarre(
            self.outfile,
            "Total, PF coil power costs (M$)",
            "(c2252)",
            self.data.costs.c2252,
        )

    def _output_storage(self):
        po.ovarre(
            self.outfile,
            "Total, energy storage cost (M$)",
            "(c2253)",
            self.data.costs.c2253,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile, "Total account 225 cost (M$)", "(c225)", self.data.costs.c225
        )

    def _output_heat_transport(self):
        po.oshead(self.outfile, "Heat Transport System")
        po.ovarre(
            self.outfile,
            "Pumps and piping system cost (M$)",
            "(cpp)",
            self.data.costs.cpp,
        )
        po.ovarre(
            self.outfile,
            "Primary heat exchanger cost (M$)",
            "(chx)",
            self.data.costs.chx,
        )
        po.ovarre(
            self.outfile,
            "Total, reactor cooling system cost (M$)",
            "(c2261)",
            self.data.costs.c2261,
        )
        po.ovarre(
            self.outfile, "Pumps, piping cost (M$)", "(cppa)", self.data.costs.cppa
        )
        po.ovarre(
            self.outfile,
            "Total, auxiliary cooling system cost (M$)",
            "(c2262)",
            self.data.costs.c2262,
        )
        po.ovarre(
            self.outfile,
            "Total, cryogenic system cost (M$)",
            "(c2263)",
            self.data.costs.c2263,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile, "Total account 226 cost (M$)", "(c226)", self.data.costs.c226
        )

    def _output_fuel_handling(self):
        po.oshead(self.outfile, "Fuel Handling System")
        po.ovarre(
            self.outfile, "Fuelling system cost (M$)", "(c2271)", self.data.costs.c2271
        )
        po.ovarre(
            self.outfile,
            "Fuel processing and purification cost (M$)",
            "(c2272)",
            self.data.costs.c2272,
        )
        po.ovarre(
            self.outfile,
            "Atmospheric recovery systems cost (M$)",
            "(c2273)",
            self.data.costs.c2273,
        )
        po.ovarre(
            self.outfile,
            "Nuclear building ventilation cost (M$)",
            "(c2274)",
            self.data.costs.c2274,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile, "Total account 227 cost (M$)", "(c227)", self.data.costs.c227
        )

    def _output_island_total(self):
        po.oshead(self.outfile, "Instrumentation and Control")
        po.ovarre(
            self.outfile,
            "Instrumentation and control cost (M$)",
            "(c228)",
            self.data.costs.c228,
        )

        po.oshead(self.outfile, "Maintenance Equipment")
        po.ovarre(
            self.outfile,
            "Maintenance equipment cost (M$)",
            "(c229)",
            self.data.costs.c229,
        )

        po.oshead(self.outfile, "Total Account 22 Cost")
        po.ovarre(
            self.outfile, "Total account 22 cost (M$)", "(c22)", self.data.costs.c22
        )

    def _output_electric_equipment(self):
        po.oshead(self.outfile, "Turbine Plant Equipment")
        po.ovarre(
            self.outfile,
            "Turbine plant equipment cost (M$)",
            "(c23)",
            self.data.costs.c23,
        )

        po.oshead(self.outfile, "Electric Plant Equipment")
        po.ovarre(
            self.outfile,
            "Switchyard equipment cost (M$)",
            "(c241)",
            self.data.costs.c241,
        )
        po.ovarre(self.outfile, "Transformers cost (M$)", "(c242)", self.data.costs.c242)
        po.ovarre(
            self.outfile,
            "Low voltage equipment cost (M$)",
            "(c243)",
            self.data.costs.c243,
        )
        po.ovarre(
            self.outfile,
            "Diesel backup equipment cost (M$)",
            "(c244)",
            self.data.costs.c244,
        )
        po.ovarre(
            self.outfile,
            "Auxiliary facilities cost (M$)",
            "(c245)",
            self.data.costs.c245,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile, "Total account 24 cost (M$)", "(c24)", self.data.costs.c24
        )

    def _output_plant_totals(self):
        po.oshead(self.outfile, "Miscellaneous Plant Equipment")
        po.ovarre(
            self.outfile,
            "Miscellaneous plant equipment cost (M$)",
            "(c25)",
            self.data.costs.c25,
        )

        po.oshead(self.outfile, "Heat Rejection System")
        po.ovarre(
            self.outfile, "Heat rejection system cost (M$)", "(c26)", self.data.costs.c26
        )

        po.oshead(self.outfile, "Plant Direct Cost")
        po.ovarre(
            self.outfile, "Plant direct cost (M$)", "(cdirt)", self.data.costs.cdirt
        )

        po.oshead(self.outfile, "Reactor Core Cost")
        po.ovarre(
            self.outfile,
            "Reactor core cost (M$)",
            "(crctcore)",
            self.data.costs.crctcore,
        )

        po.oshead(self.outfile, "Indirect Cost")
        po.ovarre(self.outfile, "Indirect cost (M$)", "(c9)", self.data.costs.cindrt)

        po.oshead(self.outfile, "Total Contingency")
        po.ovarre(
            self.outfile, "Total contingency (M$)", "(ccont)", self.data.costs.ccont
        )

        po.oshead(self.outfile, "Constructed Cost")
        po.ovarre(
            self.outfile, "Constructed cost (M$)", "(concost)", self.data.costs.concost
        )

        if self.data.costs.ireactor == 1:
            po.oshead(self.outfile, "Interest during Construction")
            po.ovarre(
                self.outfile,
                "Interest during construction (M$)",
                "(moneyint)",
                self.data.costs.moneyint,
            )

            po.oshead(self.outfile, "Total Capital Investment")
            po.ovarre(
                self.outfile,
                "Total capital investment (M$)",
                "(capcost)",
                self.data.costs.capcost,
            )

    def _output_summary(self):
        po.oheadr(self.outfile, "Power Reactor Costs (1990 US$)")

        po.ovarre(
            self.outfile,
            "First wall / blanket life (years)",
            "(life_blkt)",
            self.data.fwbs.life_blkt,
        )

        if self.data.ife.ife != 1:
            po.ovarre(
                self.outfile,
                "Divertor life (years)",
                "(life_div)",
                self.data.costs.life_div,
            )
            if self.data.physics.itart == 1:
                po.ovarre(
                    self.outfile,
                    "Centrepost life (years)",
                    "(cplife_cal)",
                    self.data.costs.cplife_cal,
                )

        po.ovarre(
            self.outfile, "Cost of electricity (m$/kWh)", "(coe)", self.data.costs.coe
        )

    def _output_reactor(self):
        po.oshead(self.outfile, "Reactor Systems")
        po.ovarre(self.outfile, "First wall cost (M$)", "(c2211)", self.data.costs.c2211)
        if self.data.ife.ife != 1:
            self._output_blanket_magnetic()
        else:  # IFE
            self._output_blanket_ife()

        po.ovarre(
            self.outfile, "Blanket total cost (M$)", "(c2212)", self.data.costs.c2212
        )
        po.ovarre(
            self.outfile, "Bulk shield cost (M$)", "(c22131)", self.data.costs.c22131
        )
        po.ovarre(
            self.outfile,
            "Penetration shielding cost (M$)",
            "(c22132)",
            self.data.costs.c22132,
        )
        po.ovarre(
            self.outfile, "Total shield cost (M$)", "(c2213)", self.data.costs.c2213
        )
        po.ovarre(
            self.outfile,
            "Total support structure cost (M$)",
            "(c2214)",
            self.data.costs.c2214,
        )
        po.ovarre(self.outfile, "Divertor cost (M$)", "(c2215)", self.data.costs.c2215)
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile, "Total account 221 cost (M$)", "(c221)", self.data.costs.c221
        )

    def _output_magnets(self):
        if self.data.ife.ife != 1:
            po.oshead(self.outfile, "Magnets")

            if (
                self.data.tfcoil.i_tf_sup != TFConductorModel.SUPERCONDUCTING
            ):  # Resistive TF coils
                self._output_tf_copper()
            else:  # Superconducting TF coils
                self._output_tf_superconducting()

            self._output_pf_magnets()

    def acc22(self):
        """Account 22 : Fusion power island

        This routine evaluates the Account 22 (fusion power island
        - the tokamak itself plus auxiliary power systems, etc.) costs.
        """
        self.acc221()

        #  Account 222 : Magnets
        self.acc222()

        #  Account 223 : Power injection
        self.acc223()

        #  Account 224 : Vacuum system
        self.acc224()

        #  Account 225 : Power conditioning
        self.acc225()

        #  Account 226 : Heat transport system
        self.acc2261()  # Account 2261 : Reactor cooling system
        self.acc2262()  # Account 2262 : Auxiliary component coolin
        self.acc2263()  # Account 2263 : Cryogenic system
        self.acc226()  # ccount 226  : Total

        #  Account 227 : Fuel handling
        self.acc2271()  # Account 2271 : Fuelling system
        self.acc2272()  # Account 2272 : Fuel processing and purification
        self.acc2273()  # Account 2273 : Atmospheric recovery systems
        self.acc2274()  # Account 2274 : Nuclear building ventilation
        self.acc227()  # Account 227  : Total

        #  Account 228 : Instrumentation and control
        self.acc228()

        #  Account 229 : Maintenance equipment
        self.acc229()

        #  Reactor core costs
        self.data.costs.crctcore = _sum_costs(
            self.data.costs.c221, self.data.costs.c222, self.data.costs.c223
        )

        #  Total account 22
        self.data.costs.c22 = _sum_costs(
            self.data.costs.c221,
            self.data.costs.c222,
            self.data.costs.c223,
            self.data.costs.c224,
            self.data.costs.c225,
            self.data.costs.c226,
            self.data.costs.c227,
            self.data.costs.c228,
            self.data.costs.c229,
        )

    def acc221(self):
        """Account 221 : Reactor
        This routine evaluates the Account 221 (reactor) costs.
        These include the first wall, blanket, shield, support structure
        and divertor plates.
        <P>If ifueltyp = 1, the first wall, blanket and divertor costs are
        treated as fuel costs, rather than as capital costs.
        <P>If ifueltyp = 2, the initial first wall, blanket and divertor costs are
        treated as capital costs, and replacemnts are included as fuel costs.
        """
        self.acc2211()

        #  Account 221.2 : Blanket

        self.acc2212()

        #  Account 221.3 : Shield

        self.acc2213()

        #  Account 221.4 : Reactor structure

        self.acc2214()

        #  Account 221.5 : Divertor

        self.acc2215()

        #  Total account 221

        self.data.costs.c221 = _sum_costs(
            self.data.costs.c2211,
            self.data.costs.c2212,
            self.data.costs.c2213,
            self.data.costs.c2214,
            self.data.costs.c2215,
        )

    def acc222(self):
        """Account 222 : Magnets, including cryostat
        This routine evaluates the Account 222 (magnet) costs,
        including the costs of associated cryostats.
        """
        if self.data.ife.ife == 1:
            self.data.costs.c222 = 0.0e0
            return

        #  Account 222.1 : TF magnet assemblies

        self.acc2221()

        #  Account 222.2 : PF magnet assemblies
        self.acc2222()

        #  Account 222.3 : Cryostat

        self.acc2223()

        #  Total account 222

        self.data.costs.c222 = _sum_costs(
            self.data.costs.c2221, self.data.costs.c2222, self.data.costs.c2223
        )

    def acc225(self):
        """Account 225 : Power conditioning
        This routine evaluates the Account 225 (power conditioning) costs.
        """
        if self.data.ife.ife == 1:
            self.data.costs.c225 = 0.0e0
        else:
            #  Account 225.1 : TF coil power conditioning

            self.acc2251()

            #  Account 225.2 : PF coil power conditioning

            self.acc2252()

            #  Account 225.3 : Energy storage

            self.acc2253()

            #  Total account 225

            self.data.costs.c225 = _sum_costs(
                self.data.costs.c2251, self.data.costs.c2252, self.data.costs.c2253
            )

    def acc21(self):
        """Account 21 : Structures and site facilities
        This routine evaluates the Account 21 (structures and site
        facilities) costs.
        Building costs are scaled with volume according to algorithms
        developed from TFCX, TFTR, and commercial power plant buildings.
        Costs include equipment, materials and installation labour, but
        no engineering or construction management.
        <P>The general form of the cost algorithm is cost=ucxx*volume**expxx.
        Allowances are used for site improvements and for miscellaneous
        buildings and land costs.
        """
        cmlsa = [0.6800e0, 0.8400e0, 0.9200e0, 1.0000e0]
        self._cost_primary_buildings(cmlsa)

        self._cost_other_buildings(cmlsa)

        #  Total for Account 21

        self.data.costs.c21 = _sum_costs(
            self.data.costs.c211,
            self.data.costs.c212,
            self.data.costs.c213,
            self.data.costs.c214,
            self.data.costs.c215,
            self.data.costs.c216,
            self.data.costs.c217,
        )

    def _cost_primary_buildings(self, cmlsa):
        #  Account 211 : Site improvements, facilities and land
        #  N.B. Land unaffected by LSA

        self.data.costs.c211 = _site_cost(
            self.data.costs.csi, cmlsa[self.data.costs.lsa - 1], self.data.costs.cland
        )

        #  Account 212 : Reactor building

        self.data.costs.c212 = _scale_cost(
            _building_cost_before_safety_adjustment(
                self.data.costs.ucrb, self.data.buildings.rbvol
            ),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Account 213 : Turbine building

        if self.data.costs.ireactor == 1:
            self.data.costs.c213 = _scale_cost(
                self.data.costs.cturbb, cmlsa[self.data.costs.lsa - 1]
            )
        else:
            self.data.costs.c213 = 0.0e0

        #  Account 214 : Reactor maintenance and warm shops buildings

        self.data.costs.c2141 = _scale_cost(
            _building_cost_before_safety_adjustment(
                self.data.costs.UCMB, self.data.buildings.rmbvol
            ),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c2142 = _scale_cost(
            _building_cost_before_safety_adjustment(
                self.data.costs.UCWS, self.data.buildings.wsvol
            ),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c214 = _add_costs(self.data.costs.c2141, self.data.costs.c2142)

        #  Account 215 : Tritium building

        self.data.costs.c215 = _scale_cost(
            _building_cost_before_safety_adjustment(
                self.data.costs.UCTR, self.data.buildings.triv
            ),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Account 216 : Electrical equipment building

        self.data.costs.c216 = _scale_cost(
            _building_cost_before_safety_adjustment(
                self.data.costs.UCEL, self.data.buildings.elevol
            ),
            cmlsa[self.data.costs.lsa - 1],
        )

    def _cost_other_buildings(self, cmlsa):
        #  Account 217 : Other buildings
        #  Includes administration, control, shops, cryogenic
        #  plant and an allowance for miscellaneous structures

        self.data.costs.c2171 = _scale_cost(
            _building_cost_before_safety_adjustment(
                self.data.costs.UCAD, self.data.buildings.admvol
            ),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c2172 = _scale_cost(
            _building_cost_before_safety_adjustment(
                self.data.costs.UCCO, self.data.buildings.convol
            ),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c2173 = _scale_cost(
            _building_cost_before_safety_adjustment(
                self.data.costs.UCSH, self.data.buildings.shovol
            ),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c2174 = _scale_cost(
            _building_cost_before_safety_adjustment(
                self.data.costs.UCCR, self.data.buildings.cryvol
            ),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c217 = _sum_costs(
            self.data.costs.c2171,
            self.data.costs.c2172,
            self.data.costs.c2173,
            self.data.costs.c2174,
        )

    def acc2211(self):
        """Account 221.1 : First wall
        This routine evaluates the Account 221.1 (first wall) costs.
        The first wall cost is scaled linearly with surface area from TFCX.
        If ifueltyp = 1, the first wall cost is treated as a fuel cost,
        rather than as a capital cost.
        If ifueltyp = 2, initial first wall is included as a capital cost,
        and the replacement first wall cost is treated as a fuel costs.
        """
        cmlsa = [0.5000e0, 0.7500e0, 0.8750e0, 1.0000e0]

        if self.data.ife.ife != 1:
            self.data.costs.c2211 = _magnetic_first_wall_cost(
                cmlsa[self.data.costs.lsa - 1],
                self.data.costs.UCFWA,
                self.data.costs.UCFWS,
                self.data.first_wall.a_fw_total,
                self.data.costs.UCFWPS,
            )
        else:
            self.data.costs.c2211 = _ife_layer_cost(
                cmlsa[self.data.costs.lsa - 1],
                self.data.costs.ucblss,
                self.data.ife.fwmatm,
                self.data.ife.uccarb,
                self.data.costs.ucblli2o,
                self.data.ife.ucconc,
            )

        self.data.costs.c2211 = _scale_cost(self.data.costs.fkind, self.data.costs.c2211)

        if self.data.costs.ifueltyp == 1:
            self.data.costs.fwallcst = self.data.costs.c2211
            self.data.costs.c2211 = 0.0e0
        elif self.data.costs.ifueltyp == 2:
            self.data.costs.fwallcst = self.data.costs.c2211
        else:
            self.data.costs.fwallcst = 0.0e0

    def acc2212(self):
        """Account 221.2 : Blanket
        This routine evaluates the Account 221.2 (blanket) costs.
        If ifueltyp = 1, the blanket cost is treated as a fuel cost,
        rather than as a capital cost.
        If ifueltyp = 2, the initial blanket is included as a capital cost
        and the replacement blanket costs are treated as a fuel cost.
        """
        cmlsa = [0.5000e0, 0.7500e0, 0.8750e0, 1.0000e0]

        if self.data.ife.ife != 1:
            self._cost_magnetic_blanket_materials()

        else:
            self._cost_ife_blanket_materials()

        self._apply_blanket_cost_factors(cmlsa)

        self.data.costs.c2212 = _sum_costs(
            self.data.costs.c22121,
            self.data.costs.c22122,
            self.data.costs.c22123,
            self.data.costs.c22124,
            self.data.costs.c22125,
            self.data.costs.c22126,
            self.data.costs.c22127,
        )

        if self.data.costs.ifueltyp == 1:
            self.data.costs.blkcst = self.data.costs.c2212
            self.data.costs.c2212 = 0.0e0
        elif self.data.costs.ifueltyp == 2:
            self.data.costs.blkcst = self.data.costs.c2212
        else:
            self.data.costs.blkcst = 0.0e0

    def _cost_magnetic_blanket_materials(self):
        #  Solid blanket (Li2O + Be)
        self.data.costs.c22121 = _equipment_cost(
            self.data.fwbs.m_blkt_beryllium, self.data.costs.ucblbe
        )

        # CCFE model
        self.data.costs.c22122 = _equipment_cost(
            self.data.fwbs.m_blkt_li2o, self.data.costs.ucblli2o
        )

        self.data.costs.c22123 = _equipment_cost(
            self.data.fwbs.m_blkt_steel_total, self.data.costs.ucblss
        )
        self.data.costs.c22124 = _equipment_cost(
            self.data.fwbs.m_blkt_vanadium, self.data.costs.ucblvd
        )
        self.data.costs.c22125 = 0.0e0
        self.data.costs.c22126 = 0.0e0
        self.data.costs.c22127 = 0.0e0

    def _cost_ife_blanket_materials(self):
        #  IFE blanket; materials present are Li2O, steel, carbon, concrete,
        #  FLiBe and lithium

        self.data.costs.c22121 = 0.0e0
        self.data.costs.c22122 = _equipment_cost(
            self.data.fwbs.m_blkt_li2o, self.data.costs.ucblli2o
        )
        self.data.costs.c22123 = _equipment_cost(
            self.data.fwbs.m_blkt_steel_total, self.data.costs.ucblss
        )
        self.data.costs.c22124 = 0.0e0
        self.data.costs.c22125 = _ife_blanket_carbon_cost(
            self.data.ife.uccarb, self.data.ife.blmatm
        )
        self.data.costs.c22126 = _ife_blanket_concrete_cost(
            self.data.ife.ucconc, self.data.ife.blmatm
        )
        self.data.costs.c22127 = _equipment_cost(
            self.data.ife.ucflib, self.data.ife.mflibe
        )
        self.data.costs.c22128 = _equipment_cost(
            self.data.costs.ucblli, self.data.fwbs.m_blkt_lithium
        )

    def _apply_blanket_cost_factors(self, cmlsa):
        self.data.costs.c22121 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22121),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c22122 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22122),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c22123 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22123),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c22124 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22124),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c22125 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22125),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c22126 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22126),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c22127 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22127),
            cmlsa[self.data.costs.lsa - 1],
        )

    def acc2213(self):
        """Account 221.3 : Shield
        This routine evaluates the Account 221.3 (shield) costs.
        """
        cmlsa = [0.5000e0, 0.7500e0, 0.8750e0, 1.0000e0]

        if self.data.ife.ife != 1:
            self.data.costs.c22131 = _scale_cost(
                _equipment_cost(self.data.fwbs.whtshld, self.data.costs.ucshld),
                cmlsa[self.data.costs.lsa - 1],
            )
        else:
            self.data.costs.c22131 = _ife_layer_cost(
                cmlsa[self.data.costs.lsa - 1],
                self.data.costs.ucshld,
                self.data.ife.shmatm,
                self.data.ife.uccarb,
                self.data.costs.ucblli2o,
                self.data.ife.ucconc,
            )

        self.data.costs.c22131 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22131
        )

        #  Penetration shield assumed to be typical steel plate
        if self.data.ife.ife != 1:
            self.data.costs.c22132 = _scale_cost(
                _equipment_cost(self.data.fwbs.wpenshld, self.data.costs.ucpens),
                cmlsa[self.data.costs.lsa - 1],
            )
        else:
            self.data.costs.c22132 = 0.0e0

        self.data.costs.c22132 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22132
        )

        self.data.costs.c2213 = _add_costs(
            self.data.costs.c22131, self.data.costs.c22132
        )

    def acc2214(self):
        """Account 221.4 : Reactor structure
        This routine evaluates the Account 221.4 (reactor structure) costs.
        The structural items are costed as standard steel elements.
        """
        cmlsa = [0.6700e0, 0.8350e0, 0.9175e0, 1.0000e0]

        self.data.costs.c2214 = _scale_cost(
            _equipment_cost(self.data.structure.gsmass, self.data.costs.UCGSS),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c2214 = _scale_cost(self.data.costs.fkind, self.data.costs.c2214)

    def acc2215(self):
        """Account 221.5 : Divertor
        This routine evaluates the Account 221.5 (divertor) costs.
        The cost of the divertor blade is scaled linearly with
        surface area from TFCX. The graphite armour is assumed to
        be brazed to water-cooled machined copper substrate.
        Tenth-of-a-kind engineering and installation is assumed.
        <P>If ifueltyp = 1, the divertor cost is treated as a fuel cost,
        rather than as a capital cost.
        <P>If ifueltyp = 2, the initial divertor is included as a capital cost
        and the replacement divertor costs ae treated as a fuel cost,
        """
        if self.data.ife.ife != 1:
            self.data.costs.c2215 = _equipment_cost(
                self.data.divertor.a_div_surface_total, self.data.costs.ucdiv
            )
            self.data.costs.c2215 = _scale_cost(
                self.data.costs.fkind, self.data.costs.c2215
            )

            if self.data.costs.ifueltyp == 1:
                self.data.costs.divcst = self.data.costs.c2215
                self.data.costs.c2215 = 0.0e0
            elif self.data.costs.ifueltyp == 2:
                self.data.costs.divcst = self.data.costs.c2215
            else:
                self.data.costs.divcst = 0.0e0

        else:
            self.data.costs.c2215 = 0.0e0
            self.data.costs.divcst = 0.0e0

    def acc2221(self):
        """Account 222.1 : TF magnet assemblies
        This routine evaluates the Account 222.1 (TF magnet) costs.
        Copper magnets are costed from the TFCX data base ($/kg).
        Superconductor magnets are costed using a new method devised
        by R. Hancox under contract to Culham Laboratory, Jan/Feb 1994.
        If ifueltyp = 1, the TART centrepost cost is treated as a fuel
        cost, rather than as a capital cost.
        If ifueltyp = 2, the  initial centrepost is included as a capital cost
        and the replacement TART centrepost costs are treated as a fuel
        """
        cmlsa = [0.6900e0, 0.8450e0, 0.9225e0, 1.0000e0]

        if (
            self.data.tfcoil.i_tf_sup != TFConductorModel.SUPERCONDUCTING
        ):  # Resistive TF coils
            self._cost_tf_resistive_assembly(cmlsa)

        else:  # Superconducting TF coils
            coil_length = self._cost_tf_superconducting_conductor(cmlsa)

            self._cost_tf_superconducting_structure(cmlsa, coil_length)

    def _cost_tf_resistive_assembly(self, cmlsa):
        #  Account 222.1.1 : Inboard TF coil legs

        self.data.costs.c22211 = _scale_cost(
            _equipment_cost(self.data.tfcoil.m_cp_total, self.data.costs.uccpcl1),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c22211 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22211
        )

        self.data.costs.cpstcst = 0.0e0  # TART centrepost
        if (self.data.physics.itart == 1) and (self.data.costs.ifueltyp == 1):
            self.data.costs.cpstcst = self.data.costs.c22211
            self.data.costs.c22211 = 0.0e0
        elif (self.data.physics.itart == 1) and (self.data.costs.ifueltyp == 2):
            self.data.costs.cpstcst = self.data.costs.c22211

        #  Account 222.1.2 : Outboard TF coil legs

        self.data.costs.c22212 = _scale_cost(
            _equipment_cost(
                self.data.tfcoil.m_tf_return_legs_total, self.data.costs.uccpclb
            ),
            cmlsa[self.data.costs.lsa - 1],
        )
        self.data.costs.c22212 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22212
        )

        #  Total (copper) TF coil costs

        self.data.costs.c2221 = _add_costs(
            self.data.costs.c22211, self.data.costs.c22212
        )

    def _cost_tf_superconducting_conductor(self, cmlsa):
        #  Account 222.1.1 : Conductor

        coil_length = self.data.tfcoil.len_tf_coil
        if self.data.physics.itart == 1:
            coil_length = _add_costs(coil_length, self.data.tfcoil.cplen)

        #  Superconductor ($/m)

        if self.data.costs.supercond_cost_model == 0:
            costtfsc = _tf_conductor_mass_cost_per_m(
                self.data.costs.ucsc[self.data.tfcoil.i_tf_sc_mat - 1],
                self.data.tfcoil.m_tf_coil_superconductor,
                coil_length,
                self.data.tfcoil.n_tf_coil_turns,
            )
        else:
            costtfsc = _conductor_current_density_cost_per_m(
                self.data.costs.sc_mat_cost_0[self.data.tfcoil.i_tf_sc_mat - 1],
                self.data.tfcoil.j_crit_str_0[self.data.tfcoil.i_tf_sc_mat - 1],
                self.data.tfcoil.j_crit_str_tf,
            )

        #  Copper ($/m)

        costtfcu = _tf_conductor_mass_cost_per_m(
            self.data.costs.uccu,
            self.data.tfcoil.m_tf_coil_copper,
            coil_length,
            self.data.tfcoil.n_tf_coil_turns,
        )

        #  Total cost/metre of superconductor and copper wire

        costwire = _add_costs(costtfsc, costtfcu)

        #  Total cost/metre of conductor (including sheath and fixed costs)

        ctfconpm = _sum_costs(
            costwire, self.data.costs.cconshtf, self.data.costs.cconfix
        )

        #  Total conductor costs

        self.data.costs.c22211 = _tf_conductor_length_cost(
            ctfconpm,
            self.data.tfcoil.n_tf_coils,
            coil_length,
            self.data.tfcoil.n_tf_coil_turns,
        )
        self.data.costs.c22211 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22211),
            cmlsa[self.data.costs.lsa - 1],
        )
        return coil_length

    def _cost_tf_superconducting_structure(self, cmlsa, coil_length):
        #  Account 222.1.2 : Winding

        self.data.costs.c22212 = _tf_conductor_length_cost(
            self.data.costs.ucwindtf,
            self.data.tfcoil.n_tf_coils,
            coil_length,
            self.data.tfcoil.n_tf_coil_turns,
        )
        self.data.costs.c22212 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22212),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Account 222.1.3 : Case

        self.data.costs.c22213 = _tf_case_cost(
            self.data.tfcoil.m_tf_coil_case,
            self.data.costs.uccase,
            self.data.tfcoil.n_tf_coils,
        )
        self.data.costs.c22213 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22213),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Account 222.1.4 : Intercoil structure

        self.data.costs.c22214 = _equipment_cost(
            self.data.structure.aintmass, self.data.costs.UCINT
        )
        self.data.costs.c22214 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22214),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Account 222.1.5 : Gravity support structure

        self.data.costs.c22215 = _equipment_cost(
            self.data.structure.clgsmass, self.data.costs.UCGSS
        )
        self.data.costs.c22215 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22215),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Total (superconducting) TF coil costs

        self.data.costs.c2221 = _sum_costs(
            self.data.costs.c22211,
            self.data.costs.c22212,
            self.data.costs.c22213,
            self.data.costs.c22214,
            self.data.costs.c22215,
        )

    def acc2222(self):
        """Account 222.2 : PF magnet assemblies
        This routine evaluates the Account 222.2 (PF magnet) costs.
        Conductor costs previously used an algorithm devised by R. Hancox,
        January 1994, under contract to Culham, which took into
        account the fact that the superconductor/copper ratio in
        the conductor is proportional to the maximum field that
        each coil will experience. Now, the input copper fractions
        are used instead.
        Maximum values for current, current density and field
        are used.
        """
        cmlsa = [0.6900e0, 0.8450e0, 0.9225e0, 1.0000e0]

        #  Total length of PF coil windings (m)

        pfwndl = _pf_winding_length(
            self.data.pf_coil.n_cs_pf_coils,
            self.data.pf_coil.r_pf_coil_middle,
            self.data.pf_coil.n_pf_coil_turns,
        )

        #  Account 222.2.1 : Conductor

        #  The following lines take care of resistive coils.
        #  costpfsh is the cost per metre of the steel conduit/sheath around
        #  each superconducting cable (so is zero for resistive coils)

        costpfsh = (
            0.0
            if self.data.pf_coil.i_pf_conductor == PFConductorModel.RESISTIVE
            else self.data.costs.cconshpf
        )

        #  Non-Central Solenoid coils

        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            npf = _pf_count_excluding_cs(self.data.pf_coil.n_cs_pf_coils)
        else:
            npf = self.data.pf_coil.n_cs_pf_coils

        self.data.costs.c22221 = 0.0e0

        for i in range(npf):
            self._cost_pf_conductor_segment(i, costpfsh)

        #  Central Solenoid

        if CSUseModel(self.data.build.i_cs_use) == CSUseModel.FULL_PULSE:
            self._cost_cs_conductor_segment(costpfsh)

        self._cost_pf_winding_and_structure(cmlsa, pfwndl)

    def _cost_pf_conductor_segment(self, i, costpfsh):
        costpfsc = self._pf_superconductor_cost_per_m(i)
        if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            costpfcu = _pf_copper_cost(
                self.data.costs.uccu,
                self.data.pf_coil.fcupfsu,
                self.data.pf_coil.f_a_pf_coil_void[i],
                self.data.pf_coil.c_pf_cs_coils_peak_ma[i],
                self.data.pf_coil.n_pf_coil_turns[i],
                self.data.pf_coil.j_pf_coil_wp_peak[i],
            )
        else:
            costpfcu = _resistive_pf_copper_cost(
                self.data.costs.uccu,
                self.data.pf_coil.f_a_pf_coil_void[i],
                self.data.pf_coil.c_pf_cs_coils_peak_ma[i],
                self.data.pf_coil.n_pf_coil_turns[i],
                self.data.pf_coil.j_pf_coil_wp_peak[i],
            )

        #  Total cost/metre of superconductor and copper wire

        costwire = _add_costs(costpfsc, costpfcu)

        #  Total cost/metre of conductor (including sheath and fixed costs)

        cpfconpm = _sum_costs(costwire, costpfsh, self.data.costs.cconfix)

        #  Total account 222.2.1 (PF coils excluding Central Solenoid)

        self.data.costs.c22221 = _add_costs(
            self.data.costs.c22221,
            _pf_segment_conductor_cost(
                self.data.pf_coil.r_pf_coil_middle[i],
                self.data.pf_coil.n_pf_coil_turns[i],
                cpfconpm,
            ),
        )

    def _pf_superconductor_cost_per_m(self, i):
        #  Superconductor ($/m)
        if self.data.costs.supercond_cost_model == 0:
            if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
                costpfsc = _scale_cost(
                    _pf_superconductor_cost_before_density(
                        self.data.costs.ucsc[self.data.pf_coil.i_pf_superconductor - 1],
                        self.data.pf_coil.fcupfsu,
                        self.data.pf_coil.f_a_pf_coil_void[i],
                        self.data.pf_coil.c_pf_cs_coils_peak_ma[i],
                        self.data.pf_coil.n_pf_coil_turns[i],
                        self.data.pf_coil.j_pf_coil_wp_peak[i],
                    ),
                    SuperconductorModel(
                        self.data.pf_coil.i_pf_superconductor
                    ).material.density,
                )
            else:
                costpfsc = 0.0e0
        elif self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            costpfsc = _conductor_current_density_cost_per_m(
                self.data.costs.sc_mat_cost_0[self.data.pf_coil.i_pf_superconductor - 1],
                self.data.tfcoil.j_crit_str_0[self.data.pf_coil.i_pf_superconductor - 1],
                self.data.pf_coil.j_crit_str_pf,
            )
        else:
            costpfsc = 0.0

        #  Copper ($/m)
        return costpfsc

    def _cost_cs_conductor_segment(self, costpfsh):
        costpfsc = self._cs_superconductor_cost_per_m()
        #  Copper ($/m)

        if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            costpfcu = _cs_copper_cost(
                self.data.costs.uccu,
                self.data.pf_coil.a_cs_cable_space,
                self.data.pf_coil.f_a_cs_void,
                self.data.pf_coil.fcuohsu,
                self.data.pf_coil.n_pf_coil_turns[self.data.pf_coil.n_cs_pf_coils - 1],
            )
        else:
            # MDK I don't know if this is ccorrect as we never use the
            # resistive model
            costpfcu = _resistive_cs_copper_cost(
                self.data.costs.uccu,
                self.data.pf_coil.a_cs_cable_space,
                self.data.pf_coil.f_a_cs_void,
                self.data.pf_coil.n_pf_coil_turns[self.data.pf_coil.n_cs_pf_coils - 1],
            )

        #  Total cost/metre of superconductor and copper wire (Central Solenoid)

        costwire = _add_costs(costpfsc, costpfcu)

        #  Total cost/metre of conductor (including sheath and fixed costs)

        cpfconpm = _sum_costs(costwire, costpfsh, self.data.costs.cconfix)

        #  Total account 222.2.1 (PF+Central Solenoid coils)

        self.data.costs.c22221 = _add_costs(
            self.data.costs.c22221,
            _pf_segment_conductor_cost(
                self.data.pf_coil.r_pf_coil_middle[self.data.pf_coil.n_cs_pf_coils - 1],
                self.data.pf_coil.n_pf_coil_turns[self.data.pf_coil.n_cs_pf_coils - 1],
                cpfconpm,
            ),
        )

    def _cs_superconductor_cost_per_m(self):
        #  Superconductor ($/m)
        if self.data.costs.supercond_cost_model == 0:
            #  Issue #328  Use CS conductor cross-sectional area (m2)
            if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
                costpfsc = _scale_cost(
                    _cs_superconductor_cost_before_density(
                        self.data.costs.ucsc[self.data.pf_coil.i_cs_superconductor - 1],
                        self.data.pf_coil.a_cs_cable_space,
                        self.data.pf_coil.f_a_cs_void,
                        self.data.pf_coil.fcuohsu,
                        self.data.pf_coil.n_pf_coil_turns[
                            self.data.pf_coil.n_cs_pf_coils - 1
                        ],
                    ),
                    SuperconductorModel(
                        self.data.pf_coil.i_cs_superconductor
                    ).material.density,
                )
            else:
                costpfsc = 0.0e0
        elif self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            costpfsc = _conductor_current_density_cost_per_m(
                self.data.costs.sc_mat_cost_0[self.data.pf_coil.i_cs_superconductor - 1],
                self.data.tfcoil.j_crit_str_0[self.data.pf_coil.i_cs_superconductor - 1],
                self.data.pf_coil.j_crit_str_cs,
            )
        else:
            costpfsc = 0.0e0

        return costpfsc

    def _cost_pf_winding_and_structure(self, cmlsa, pfwndl):
        self.data.costs.c22221 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22221),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Account 222.2.2 : Winding

        self.data.costs.c22222 = _equipment_cost(self.data.costs.ucwindpf, pfwndl)
        self.data.costs.c22222 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22222),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Account 222.2.3 : Steel case - will be zero for resistive coils

        self.data.costs.c22223 = _equipment_cost(
            self.data.costs.uccase, self.data.pf_coil.m_pf_coil_structure_total
        )
        self.data.costs.c22223 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22223),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Account 222.2.4 : Support structure

        self.data.costs.c22224 = _equipment_cost(
            self.data.costs.ucfnc, self.data.structure.fncmass
        )
        self.data.costs.c22224 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c22224),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Total account 222.2

        self.data.costs.c2222 = _sum_costs(
            self.data.costs.c22221,
            self.data.costs.c22222,
            self.data.costs.c22223,
            self.data.costs.c22224,
        )

    def acc2223(self):
        """Account 222.3 : Vacuum vessel
        This routine evaluates the Account 222.3 (vacuum vessel) costs.
        """
        cmlsa = [0.6900e0, 0.8450e0, 0.9225e0, 1.0000e0]

        self.data.costs.c2223 = _equipment_cost(
            self.data.fwbs.m_vv, self.data.costs.uccryo
        )
        self.data.costs.c2223 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c2223),
            cmlsa[self.data.costs.lsa - 1],
        )

    def acc223(self):
        """Account 223 : Power injection
        This routine evaluates the Account 223 (power injection) costs.
        The costs are from TETRA, updated to 1990$.
        Nominal TIBER values are used pending system designs. Costs are
        scaled linearly with power injected into the plasma and include
        the power supplies.
        <P>If ifueltyp=1, the fraction (1-fcdfuel) of the cost of the
        current drive system is considered as capital cost, and the
        fraction (fcdfuel) is considered a recurring fuel cost due
        to the system's short life.
        """
        if self.data.ife.ife != 1:
            self._cost_magnetic_injection()

        else:
            self._cost_ife_injection()

        #  Total account 223

        self.data.costs.c223 = _sum_costs(
            self.data.costs.c2231,
            self.data.costs.c2232,
            self.data.costs.c2233,
            self.data.costs.c2234,
        )
        self.data.costs.cdcost = self.data.costs.c223

    def _cost_magnetic_injection(self):
        #  Account 223.1 : ECH

        self.data.costs.c2231 = _injection_cost(
            self.data.costs.ucech, self.data.current_drive.p_hcd_ecrh_injected_total_mw
        )

        if self.data.costs.ifueltyp == 1:
            self.data.costs.c2231 = _capital_injection_cost(
                self.data.costs.fcdfuel, self.data.costs.c2231
            )
            self.data.costs.c2231 = _scale_cost(
                self.data.costs.fkind, self.data.costs.c2231
            )

        #  Account 223.2 : Lower Hybrid or ICH

        if self.data.current_drive.i_hcd_primary != 2:
            self.data.costs.c2232 = _injection_cost(
                self.data.costs.uclh,
                self.data.current_drive.p_hcd_lowhyb_injected_total_mw,
            )
        else:
            self.data.costs.c2232 = _injection_cost(
                self.data.costs.ucich,
                self.data.current_drive.p_hcd_lowhyb_injected_total_mw,
            )

        if self.data.costs.ifueltyp == 1:
            self.data.costs.c2232 = _capital_injection_cost(
                self.data.costs.fcdfuel, self.data.costs.c2232
            )
            self.data.costs.c2232 = _scale_cost(
                self.data.costs.fkind, self.data.costs.c2232
            )

            #  Account 223.3 : Neutral Beam

            # self.data.costs.c2233 =
            # 1.0e-6 * self.data.costs.ucnbi
            # * (1.0e6*p_hcd_beam_injected_total_mw)**exprf
            # #327

            self.data.costs.c2233 = _injection_cost(
                self.data.costs.ucnbi, self.data.current_drive.p_beam_injected_mw
            )

        if self.data.costs.ifueltyp == 1:
            self.data.costs.c2233 = _capital_injection_cost(
                self.data.costs.fcdfuel, self.data.costs.c2233
            )
            self.data.costs.c2233 = _scale_cost(
                self.data.costs.fkind, self.data.costs.c2233
            )

    def _cost_ife_injection(self):
        #  IFE driver costs (depends on driver type)
        #  Assume offset linear form for generic and SOMBRERO types,
        #  or one of two offset linear forms for OSIRIS type

        if self.data.ife.ifedrv == 2:
            self.data.costs.c2231 = _two_slope_driver_cost(
                self.data.ife.cdriv1,
                self.data.ife.dcdrv1,
                self.data.ife.cdriv2,
                self.data.ife.dcdrv2,
                self.data.ife.edrive,
                self.data.ife.mcdriv,
            )

        elif self.data.ife.ifedrv == 3:
            self.data.costs.c2231 = _driver_efficiency_cost(
                self.data.ife.mcdriv,
                self.data.ife.cdriv3,
                self.data.ife.edrive,
                self.data.ife.etadrv,
            )
        else:
            self.data.costs.c2231 = _linear_driver_cost(
                self.data.ife.mcdriv,
                self.data.ife.cdriv0,
                self.data.ife.dcdrv0,
                self.data.ife.edrive,
            )

        if self.data.costs.ifueltyp == 1:
            self.data.costs.c2231 = _capital_injection_cost(
                self.data.costs.fcdfuel, self.data.costs.c2231
            )
            self.data.costs.c2231 = _scale_cost(
                self.data.costs.fkind, self.data.costs.c2231
            )
            self.data.costs.c2232 = 0.0e0
            self.data.costs.c2233 = 0.0e0
            self.data.costs.c2234 = 0.0e0

    def acc224(self):
        """Account 224 : Vacuum system
        This routine evaluates the Account 224 (vacuum system) costs.
        The costs are scaled from TETRA reactor code runs.
        """
        if (
            VacuumPumpType(self.data.vacuum.i_vacuum_pump_type)
            == VacuumPumpType.COMPOUND_CRYOPUMP
        ):
            self.data.costs.c2241 = _equipment_cost(
                self.data.vacuum.n_vac_pumps_high, self.data.costs.UCCPMP
            )
        else:
            self.data.costs.c2241 = _equipment_cost(
                self.data.vacuum.n_vac_pumps_high, self.data.costs.UCTPMP
            )

        self.data.costs.c2241 = _scale_cost(self.data.costs.fkind, self.data.costs.c2241)

        #  Account 224.2 : Backing pumps

        self.data.costs.c2242 = _equipment_cost(
            self.data.vacuum.n_vv_vacuum_ducts, self.data.costs.UCBPMP
        )
        self.data.costs.c2242 = _scale_cost(self.data.costs.fkind, self.data.costs.c2242)

        self._cost_vacuum_ducts_and_valves()

        #  Account 224.6 : Instrumentation

        self.data.costs.c2246 = _million_dollars(self.data.costs.UCVIAC)
        self.data.costs.c2246 = _scale_cost(self.data.costs.fkind, self.data.costs.c2246)

        #  Total account 224

        self.data.costs.c224 = _sum_costs(
            self.data.costs.c2241,
            self.data.costs.c2242,
            self.data.costs.c2243,
            self.data.costs.c2244,
            self.data.costs.c2245,
            self.data.costs.c2246,
        )

    def _cost_vacuum_ducts_and_valves(self):
        #  Account 224.3 : Vacuum duct

        self.data.costs.c2243 = _linear_cost_product(
            self.data.vacuum.n_vv_vacuum_ducts,
            self.data.vacuum.dlscal,
            self.data.costs.UCDUCT,
        )
        self.data.costs.c2243 = _scale_cost(self.data.costs.fkind, self.data.costs.c2243)

        #  Account 224.4 : Valves

        self.data.costs.c2244 = _vacuum_valve_cost(
            self.data.vacuum.n_vv_vacuum_ducts,
            self.data.vacuum.dia_vv_vacuum_ducts,
            self.data.costs.UCVALV,
        )
        self.data.costs.c2244 = _scale_cost(self.data.costs.fkind, self.data.costs.c2244)

        #  Account 224.5 : Duct shielding

        self.data.costs.c2245 = _linear_cost_product(
            self.data.vacuum.n_vv_vacuum_ducts,
            self.data.vacuum.m_vv_vacuum_duct_shield,
            self.data.costs.UCVDSH,
        )
        self.data.costs.c2245 = _scale_cost(self.data.costs.fkind, self.data.costs.c2245)

    def acc2251(self):
        """Account 225.1 : TF coil power conditioning
        This routine evaluates the Account 225.1 (TF coil power
        conditioning) costs.
        Costs are developed based on the major equipment specification
        of the tfcpwr module.  A multiplier is used to account for bulk
        materials and installation.
        """
        self.data.costs.c22511 = _tf_supply_cost(
            self.data.costs.uctfps, self.data.tfcoil.tfckw, self.data.tfcoil.tfcmw
        )
        self.data.costs.c22511 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22511
        )

        #  Account 225.1.2 : TF coil breakers (zero cost for copper coils)

        if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
            self.data.costs.c22512 = _tf_breaker_cost(
                self.data.costs.uctfbr,
                self.data.tfcoil.n_tf_coils,
                self.data.tfcoil.c_tf_turn,
                self.data.tfcoil.v_tf_coil_dump_quench_kv,
                self.data.costs.uctfsw,
            )
        else:
            self.data.costs.c22512 = 0.0e0

        self.data.costs.c22512 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22512
        )

        self._cost_tf_dump_resistors_and_bussing()

        #  Total account 225.1

        self.data.costs.c2251 = _sum_costs(
            self.data.costs.c22511,
            self.data.costs.c22512,
            self.data.costs.c22513,
            self.data.costs.c22514,
            self.data.costs.c22515,
        )

    def _cost_tf_dump_resistors_and_bussing(self):
        #  Account 225.1.3 : TF coil dump resistors

        self.data.costs.c22513 = _tf_dump_resistor_cost(
            self.data.costs.UCTFDR,
            self.data.tfcoil.e_tf_magnetic_stored_total_gj,
            self.data.costs.UCTFGR,
            self.data.tfcoil.n_tf_coils,
        )
        self.data.costs.c22513 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22513
        )

        #  Account 225.1.4 : TF coil instrumentation and control

        self.data.costs.c22514 = _tf_instrumentation_cost(
            self.data.costs.UCTFIC, self.data.tfcoil.n_tf_coils
        )
        self.data.costs.c22514 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22514
        )

        #  Account 225.1.5 : TF coil bussing

        if self.data.tfcoil.i_tf_sup != TFConductorModel.SUPERCONDUCTING:
            self.data.costs.c22515 = _equipment_cost(
                self.data.costs.uctfbus, self.data.tfcoil.m_tf_bus
            )
        else:
            self.data.costs.c22515 = _linear_cost_product(
                self.data.costs.ucbus,
                self.data.tfcoil.c_tf_turn,
                self.data.tfcoil.len_tf_bus,
            )

        self.data.costs.c22515 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22515
        )

    def acc2252(self):
        """Account 225.2 : PF coil power conditioning
        This routine evaluates the Account 225.2 (PF coil power
        conditioning) costs.
        Costs are taken from the equipment specification of the
        <A HREF="pfpwr.html">pfpwr</A> routine from the plant power module.
        """
        self.data.costs.c22521 = _equipment_cost(
            self.data.costs.ucpfps, self.data.heat_transport.peakmva
        )
        self.data.costs.c22521 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22521
        )

        #  Account 225.2.2 : PF coil instrumentation and control

        self.data.costs.c22522 = _pf_instrumentation_cost(
            self.data.costs.ucpfic, self.data.pf_power.pfckts
        )
        self.data.costs.c22522 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22522
        )

        #  Account 225.2.3 : PF coil bussing

        self.data.costs.c22523 = _linear_cost_product(
            self.data.costs.ucpfb, self.data.pf_power.spfbusl, self.data.pf_power.acptmax
        )
        self.data.costs.c22523 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22523
        )

        self._cost_pf_burn_and_breakers()

        #  Account 225.2.7 : PF coil AC breakers

        self.data.costs.c22527 = _equipment_cost(
            self.data.costs.ucpfcb, self.data.pf_power.pfckts
        )
        self.data.costs.c22527 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22527
        )

        #  Total account 225.2

        self.data.costs.c2252 = _sum_costs(
            self.data.costs.c22521,
            self.data.costs.c22522,
            self.data.costs.c22523,
            self.data.costs.c22524,
            self.data.costs.c22525,
            self.data.costs.c22526,
            self.data.costs.c22527,
        )

    def _cost_pf_burn_and_breakers(self):
        #  Account 225.2.4 : PF coil burn power supplies

        self.data.costs.c22524 = _pf_burn_supply_cost(
            self.data.costs.ucpfbs, self.data.pf_power.pfckts, self.data.pf_power.srcktpm
        )

        self.data.costs.c22524 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22524
        )

        #  Account 225.2.5 : PF coil breakers

        self.data.costs.c22525 = _pf_breaker_cost(
            self.data.costs.ucpfbk,
            self.data.pf_power.pfckts,
            self.data.pf_power.acptmax,
            self.data.pf_power.vpfskv,
        )
        self.data.costs.c22525 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22525
        )

        #  Account 225.2.6 : PF coil dump resistors

        self.data.costs.c22526 = _equipment_cost(
            self.data.costs.ucpfdr1, self.data.pf_power.ensxpfm
        )
        self.data.costs.c22526 = _scale_cost(
            self.data.costs.fkind, self.data.costs.c22526
        )

    def acc226(self):
        """Account 226 : Heat transport system
        This routine evaluates the Account 226 (heat transport system) costs.
        Costs are estimated from major equipment and heat transport
        system loops developed in the heatpwr module of the code.
        """
        self.data.costs.c226 = _sum_costs(
            self.data.costs.c2261, self.data.costs.c2262, self.data.costs.c2263
        )

    def acc2261(self):
        """Account 2261 : Reactor cooling system
        This routine evaluates the Account 2261 -
        """
        cmlsa = [0.4000e0, 0.7000e0, 0.8500e0, 1.0000e0]

        #  Pumps and piping system
        #  N.B. with blktmodel > 0, the blanket is assumed to be helium-cooled,
        #  but the shield etc. is water-cooled (i_blkt_coolant_type=2).
        # Therefore, a slight inconsistency exists here...
        self.data.costs.cpp = _reactor_pump_and_piping_cost(
            self.data.costs.uchts[self.data.fwbs.i_blkt_coolant_type - 1],
            self.data.heat_transport.p_fw_div_heat_deposited_mw,
            self.data.fwbs.p_blkt_nuclear_heat_total_mw,
            self.data.fwbs.p_shld_nuclear_heat_mw,
        )

        self.data.costs.cpp = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.cpp),
            cmlsa[self.data.costs.lsa - 1],
        )

        #  Primary heat exchangers
        self.data.costs.chx = _primary_heat_exchanger_cost(
            self.data.costs.UCPHX,
            self.data.heat_transport.n_primary_heat_exchangers,
            self.data.heat_transport.p_plant_primary_heat_mw,
        )
        self.data.costs.chx = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.chx),
            cmlsa[self.data.costs.lsa - 1],
        )

        self.data.costs.c2261 = _add_costs(self.data.costs.chx, self.data.costs.cpp)

    def acc2262(self):
        """Account 2262 : Auxiliary component cooling
        This routine evaluates the Account 2262 - Auxiliary component cooling
        """
        cmlsa = 0.4000e0, 0.7000e0, 0.8500e0, 1.0000e0

        #  Pumps and piping system
        self.data.costs.cppa = _auxiliary_pump_and_piping_cost(
            self.data.costs.UCAHTS,
            self.data.heat_transport.p_hcd_electric_loss_mw,
            self.data.heat_transport.p_cryo_plant_electric_mw,
            self.data.heat_transport.vachtmw,
            self.data.heat_transport.p_tritium_plant_electric_mw,
            self.data.heat_transport.fachtmw,
        )

        if self.data.ife.ife == 1:
            self.data.costs.cppa = _add_costs(
                self.data.costs.cppa,
                _ife_auxiliary_cooling_cost(
                    self.data.costs.UCAHTS, self.data.ife.tdspmw, self.data.ife.tfacmw
                ),
            )

        #  Apply Nth kind and safety assurance factors
        self.data.costs.cppa = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.cppa),
            cmlsa[self.data.costs.lsa - 1],
        )

        self.data.costs.c2262 = self.data.costs.cppa

    def acc2263(self):
        """Account 2263 : Cryogenic system
        This routine evaluates the Account 2263 - Cryogenic system
        """
        cmlsa = 0.4000e0, 0.7000e0, 0.8500e0, 1.0000e0

        self.data.costs.c2263 = _cryogenic_system_cost(
            self.data.costs.uccry,
            self.data.tfcoil.temp_tf_cryo,
            self.data.heat_transport.helpow,
        )

        #  Apply Nth kind and safety factors
        self.data.costs.c2263 = _scale_cost(
            _scale_cost(self.data.costs.fkind, self.data.costs.c2263),
            cmlsa[self.data.costs.lsa - 1],
        )

    def acc227(self):
        """Account 227 : Fuel handling
        This routine evaluates the Account 227 (fuel handling) costs.
        Costs are scaled from TETRA reactor code runs.
        """
        self.data.costs.c227 = _sum_costs(
            self.data.costs.c2271,
            self.data.costs.c2272,
            self.data.costs.c2273,
            self.data.costs.c2274,
        )

    def acc2271(self):
        """Account 2271 : Fuelling system
        This routine evaluates the Account 2271 - Fuelling system
        """
        self.data.costs.c2271 = _million_dollars(self.data.costs.ucf1)

        #  Apply Nth kind factor
        self.data.costs.c2271 = _scale_cost(self.data.costs.fkind, self.data.costs.c2271)

    def acc2272(self):
        """Account 2272 : Fuel processing and purification
        This routine evaluates the Account 2272 - Fuel processing
        """
        if self.data.ife.ife != 1:
            #  Previous calculation, using molflow_plasma_fuelling in Amps:
            #  1.3 should have been
            # self.data.physics.m_fuel_amu*umass/electron_charge*1000*s/day = 2.2
            # wtgpd = burnup * molflow_plasma_fuelling * 1.3e0

            #  New calculation: 2 nuclei * reactions/sec * kg/nucleus * g/kg * sec/day
            self.data.physics.wtgpd = _magnetic_fuel_burn_per_day(
                self.data.physics.rndfuel, self.data.physics.m_fuel_amu
            )
        else:
            self.data.physics.wtgpd = _ife_fuel_burn_per_day(
                _target_fuel_mass_grams(
                    self.data.ife.gain, self.data.ife.edrive, self.data.ife.fburn
                ),
                self.data.ife.reprat,
            )

        #  Assumes that He3 costs same as tritium to process...
        self.data.costs.c2272 = _fuel_processing_cost(
            self.data.costs.UCFPR, self.data.physics.wtgpd
        )

        self.data.costs.c2272 = _scale_cost(self.data.costs.fkind, self.data.costs.c2272)

    def acc2273(self):
        """Account 2273 : Atmospheric recovery systems
        This routine evaluates the Account 2273 - Atmospheric recovery systems
        """
        # No detritiation needed if purely D-He3 reaction.
        self.data.costs.c2273 = _atmospheric_recovery_cost(
            self.data.physics.f_plasma_fuel_tritium,
            self.data.costs.UCDTC,
            self.data.buildings.volrci,
            self.data.buildings.wsvol,
        )

        self.data.costs.c2273 = _scale_cost(self.data.costs.fkind, self.data.costs.c2273)

    def acc2274(self):
        """Account 2274 : Nuclear building ventilation
        This routine evaluates the Account 2274 - Nuclear building ventilation
        """
        self.data.costs.c2274 = _building_ventilation_cost(
            self.data.costs.UCNBV, self.data.buildings.volrci, self.data.buildings.wsvol
        )

        #  Apply Nth kind factor
        self.data.costs.c2274 = _scale_cost(self.data.costs.fkind, self.data.costs.c2274)

    def acc228(self):
        """Account 228 : Instrumentation and control

        This routine evaluates the Account 228 (instrumentation and
        control) costs.
        Costs are based on TFCX and INTOR.
        """
        self.data.costs.c228 = _million_dollars(self.data.costs.uciac)
        self.data.costs.c228 = _scale_cost(self.data.costs.fkind, self.data.costs.c228)

    def acc229(self):
        """Account 229 : Maintenance equipment

        This routine evaluates the Account 229 (maintenance equipment) costs.
        """
        self.data.costs.c229 = _million_dollars(self.data.costs.ucme)
        self.data.costs.c229 = _scale_cost(self.data.costs.fkind, self.data.costs.c229)

    def acc23(self):
        """Account 23 : Turbine plant equipment

        This routine evaluates the Account 23 (turbine plant equipment) costs.
        """
        if self.data.costs.ireactor == 1:
            self.data.costs.c23 = _turbine_cost(
                self.data.costs.ucturb[self.data.fwbs.i_blkt_coolant_type - 1],
                self.data.heat_transport.p_plant_electric_gross_mw,
            )

    def acc24(self):
        """Account 24 : Electric plant equipment

        This routine evaluates the Account 24 (electric plant equipment) costs.
        """
        self.data.costs.c24 = _sum_costs(
            self.data.costs.c241,
            self.data.costs.c242,
            self.data.costs.c243,
            self.data.costs.c244,
            self.data.costs.c245,
        )

    def acc241(self):
        """Account 241 : Electric plant equipment - switchyard
        This routine evaluates the Account 241 - switchyard
        """
        cmlsa = 0.5700e0, 0.7850e0, 0.8925e0, 1.0000e0

        #  Account 241 : Switchyard
        self.data.costs.c241 = _scale_cost(
            _million_dollars(self.data.costs.UCSWYD), cmlsa[self.data.costs.lsa - 1]
        )

    def acc242(self):
        """Account 242 : Electric plant equipment - Transformers
        This routine evaluates the Account 242 - Transformers
        """
        cmlsa = 0.5700e0, 0.7850e0, 0.8925e0, 1.0000e0

        #  Account 242 : Transformers
        self.data.costs.c242 = _transformer_cost(
            self.data.costs.UCPP,
            self.data.heat_transport.pacpmw,
            self.data.costs.UCAP,
            self.data.heat_transport.p_plant_electric_base_total_mw,
        )

        #  Apply safety assurance factor
        self.data.costs.c242 = _scale_cost(
            self.data.costs.c242, cmlsa[self.data.costs.lsa - 1]
        )

    def acc243(self):
        """Account 243 : Electric plant equipment - Low voltage
        This routine evaluates the Account 243 - Low voltage
        """
        cmlsa = 0.5700e0, 0.7850e0, 0.8925e0, 1.0000e0

        #  Account 243 : Low voltage
        #  (include 0.8 factor for transformer efficiency)
        self.data.costs.c243 = _scale_cost(
            _low_voltage_equipment_cost(
                self.data.costs.UCLV, self.data.heat_transport.tlvpmw
            ),
            cmlsa[self.data.costs.lsa - 1],
        )

    def acc244(self):
        """Account 244 : Electric plant equipment - Diesel generators
        This routine evaluates the Account 244 - Diesel generators
        """
        cmlsa = [0.5700e0, 0.7850e0, 0.8925e0, 1.0000e0]

        #  Account 244 : Diesel generator (8 MW per generator,  assume 4 )
        self.data.costs.c244 = _scale_cost(
            _diesel_generator_cost(self.data.costs.UCDGEN),
            cmlsa[self.data.costs.lsa - 1],
        )

    def acc245(self):
        """Account 245 : Electric plant equipment - Aux facility power
        This routine evaluates the Account 245 - Aux facility power
        """
        cmlsa = 0.5700e0, 0.7850e0, 0.8925e0, 1.0000e0

        #  Account 245 : Auxiliary facility power needs
        self.data.costs.c245 = _scale_cost(
            _million_dollars(self.data.costs.UCAF), cmlsa[self.data.costs.lsa - 1]
        )

    def acc25(self):
        """Account 25 : Miscellaneous plant equipment

        This routine evaluates the Account 25 (miscellaneous plant
        equipment) costs, such as waste treatment.
        """
        cmlsa = 0.7700e0, 0.8850e0, 0.9425e0, 1.0000e0

        self.data.costs.c25 = _scale_cost(
            _million_dollars(self.data.costs.ucmisc), cmlsa[self.data.costs.lsa - 1]
        )

    def acc26(self):
        """Account 26 : Heat rejection system

        This routine evaluates the Account 26 (heat rejection system) costs.
        Costs are scaled with the total plant heat rejection based on
        commercial systems.
        J. Delene, private communication, ORNL, June 1990
        """
        cmlsa = [0.8000e0, 0.9000e0, 0.9500e0, 1.0000e0]

        # Calculate rejected heat for non-reactor (==0) and reactor (==1)
        if self.data.costs.ireactor == 0:
            pwrrej = _sum_costs(
                self.data.physics.p_fusion_total_mw,
                self.data.heat_transport.p_hcd_electric_total_mw,
                self.data.tfcoil.tfcmw,
            )
        else:
            pwrrej = _reactor_rejected_heat(
                self.data.heat_transport.p_plant_primary_heat_mw,
                self.data.heat_transport.p_plant_electric_gross_mw,
            )

        # self.data.costs.uchrs - reference cost of heat rejection system [$]
        self.data.costs.c26 = _scale_cost(
            _heat_rejection_cost(self.data.costs.uchrs, pwrrej),
            cmlsa[self.data.costs.lsa - 1],
        )

    def acc9(self):
        """Account 9 : Indirect cost and contingency allowances

        This routine evaluates the Account 9 (indirect cost and
        contingency allowances) costs.
        The cost modelling is based on the commercial plant model of a
        single contractor performing all plant engineering and construction
        management, using commercially purchased equipment and materials.
        <P>The project contingency is an allowance for incomplete design
        specification and unforeseen events during the plant construction.
        <P>The factors used are estimated from commercial plant experience.
        J. Delene, private communication, ORNL, June 1990
        """
        self.data.costs.cindrt = _indirect_plant_cost(
            self.data.costs.cfind[self.data.costs.lsa - 1],
            self.data.costs.cdirt,
            self.data.costs.cowner,
        )

        #  Contingency costs

        self.data.costs.ccont = _contingency_cost(
            self.data.costs.fcontng, self.data.costs.cdirt, self.data.costs.cindrt
        )

    def acc2253(self):
        """Account 225.3 : Energy storage
        This routine evaluates the Account 225.3 (energy storage) costs.

        Raises
        ------
        ProcessValueError
            If illegal value used for istore",
        """
        self.data.costs.c2253 = 0.0e0

        #  Thermal storage options for a pulsed reactor
        #  See F/MPE/MOD/CAG/PROCESS/PULSE/0008 and 0014

        if self.data.pulse.i_pulsed_plant == 1:
            if self.data.pulse.istore == 1:
                self._cost_feedwater_storage_1()

            elif self.data.pulse.istore == 2:
                self._cost_feedwater_storage_2()

            elif self.data.pulse.istore == 3:
                #  Simplistic approach that assumes that a large stainless steel
                #  block acts as the thermal storage medium. No account is taken
                #  of the cost of the piping within the block, etc.
                #
                #  shcss is the specific heat capacity of stainless steel (J/kg/K)
                #  self.data.pulse.dtstor is the maximum allowable temperature change in
                # the stainless steel block (input)

                shcss = 520.0e0
                self.data.costs.c2253 = _steel_energy_storage_cost(
                    self.data.costs.ucblss,
                    self.data.heat_transport.p_plant_primary_heat_mw,
                    self.data.times.t_plant_pulse_no_burn,
                    shcss,
                    self.data.pulse.dtstor,
                )

            else:
                raise ProcessValueError(
                    "Illegal value for istore", istore=self.data.pulse.istore
                )

        if self.data.pulse.istore < 3:
            #  Scale self.data.costs.c2253 with net electric power

            self.data.costs.c2253 = _scale_storage_cost_for_power(
                self.data.costs.c2253, self.data.heat_transport.p_plant_electric_net_mw
            )

            #  It is necessary to convert from 1992 pounds to 1990 dollars
            #  Reasonable guess for the exchange rate + inflation factor
            #  inflation = 5% per annum; exchange rate = 1.5 dollars per pound

            self.data.costs.c2253 = _scale_cost(self.data.costs.c2253, 1.36)

        self.data.costs.c2253 = _scale_cost(self.data.costs.fkind, self.data.costs.c2253)

    def _cost_feedwater_storage_1(self):
        #  Option 1 from ELECTROWATT report
        #  Pulsed Fusion Reactor Study : AEA FUS 205

        #  Increased condensate tank capacity
        self.data.costs.c2253 = 0.1e0

        #  Additional electrically-driven feedpump (50 per cent duty)
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 0.8)

        #  Increased turbine-generator duty (5 per cent duty)
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 4.0)

        #  Additional auxiliary transformer capacity and ancillaries
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 0.5)

        #  Increased drum capacity
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 2.8)

        #  Externally fired superheater
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 29.0)

    def _cost_feedwater_storage_2(self):
        #  Option 2 from ELECTROWATT report
        #  Pulsed Fusion Reactor Study : AEA FUS 205

        #  Increased condensate tank capacity
        self.data.costs.c2253 = 0.1e0

        #  Additional electrically-driven feedpump (50 per cent duty)
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 0.8)

        #  Increased drum capacity
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 2.8)

        #  Increased turbine-generator duty (5 per cent duty)
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 4.0)

        #  Additional fired boiler (1 x 100 per cent duty)
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 330.0)

        #  HP/LP steam bypass system for auxiliary boiler
        #  (30 per cent boiler capacity)
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 1.0)

        #  Dump condenser
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 2.0)

        #  Increased cooling water system capacity
        self.data.costs.c2253 = _add_costs(self.data.costs.c2253, 18.0)

    def coelc(self):
        """Routine to calculate the cost of electricity for a fusion power plant

        outfile : input integer : output file unit

        This routine performs the calculation of the cost of electricity
        for a fusion power plant.
        <P>Annual costs are in megadollars/year, electricity costs are in
        millidollars/kWh, while other costs are in megadollars.
        All values are based on 1990 dollars.
        """
        kwhpy = self._coe_capital()

        coefwbl = self._coe_wall_blanket(kwhpy)

        coediv = self._coe_divertor(kwhpy)

        coecp = self._coe_centrepost(kwhpy)

        coecdr = self._coe_drive(kwhpy)

        sqrt_p_plant_electric_net_mw_1200 = self._coe_operations(kwhpy)

        coefuel = self._coe_fuel(kwhpy)
        coewst = self._coe_waste(kwhpy, sqrt_p_plant_electric_net_mw_1200)
        coedecom = self._coe_decommissioning(kwhpy)

        #  Total costs
        #  ===========

        #  Annual costs due to 'fuel-like' components

        # annfuelt = annfwbl + anndiv + anncdr + anncp + annfuel + annwst

        #  Total cost of electricity due to 'fuel-like' components

        self.data.costs.coefuelt = _sum_costs(
            coefwbl, coediv, coecdr, coecp, coefuel, coewst
        )

        #  Total annual costs

        # anntot = anncap + annfuelt + annoam + anndecom

        #  Total cost of electricity

        self.data.costs.coe = _sum_costs(
            self.data.costs.coecap,
            self.data.costs.coefuelt,
            self.data.costs.coeoam,
            coedecom,
        )

    def _coe_capital(self):
        if self.data.ife.ife == 1:
            kwhpy = _annual_generation(
                self.data.heat_transport.p_plant_electric_net_mw,
                self.data.costs.f_t_plant_available,
            )
        else:
            kwhpy = _annual_pulsed_generation(
                self.data.heat_transport.p_plant_electric_net_mw,
                self.data.costs.f_t_plant_available,
                self.data.times.t_plant_pulse_burn,
                self.data.times.t_plant_pulse_total,
            )

        #  Costs due to reactor plant
        #  ==========================

        #  Interest on construction costs

        self.data.costs.moneyint = _construction_interest(
            self.data.costs.concost, self.data.costs.fcap0
        )

        #  Capital costs

        self.data.costs.capcost = _add_costs(
            self.data.costs.concost, self.data.costs.moneyint
        )

        #  Annual cost of plant capital cost

        anncap = _scale_cost(self.data.costs.capcost, self.data.costs.fcr0)

        # SJP Issue #836
        # Check for the condition when kwhpy=0

        kwhpy = _minimum_generation(kwhpy)

        #  Cost of electricity due to plant capital cost

        self.data.costs.coecap = _electricity_unit_cost(anncap, kwhpy)
        return kwhpy

    def _coe_wall_blanket(self, kwhpy):
        #  Costs due to first wall and blanket renewal
        #  ===========================================

        #  Compound interest factor

        feffwbl = _compound_interest_factor(
            self.data.costs.discount_rate, self.data.fwbs.life_blkt
        )

        #  Capital recovery factor

        crffwbl = _capital_recovery_factor(feffwbl, self.data.costs.discount_rate)

        #  Annual cost of replacements

        annfwbl = _scale_cost(
            _scale_cost(
                _scale_cost(
                    _add_costs(self.data.costs.fwallcst, self.data.costs.blkcst),
                    _replacement_indirect_multiplier(
                        self.data.costs.cfind[self.data.costs.lsa - 1]
                    ),
                ),
                self.data.costs.fcap0cp,
            ),
            crffwbl,
        )

        if self.data.costs.ifueltyp == 2:
            annfwbl = _scale_cost(
                annfwbl,
                _replacement_lifetime_fraction(
                    self.data.fwbs.life_blkt_fpy, self.data.costs.life_plant
                ),
            )

        #  Cost of electricity due to first wall/blanket replacements

        return _electricity_unit_cost(annfwbl, kwhpy)

    def _coe_divertor(self, kwhpy):
        #  Costs due to divertor renewal
        #  =============================

        if self.data.ife.ife == 1:
            anndiv = 0.0e0
            coediv = 0.0e0
        else:
            #  Compound interest factor

            fefdiv = _compound_interest_factor(
                self.data.costs.discount_rate, self.data.costs.life_div
            )

            #  Capital recovery factor

            crfdiv = _capital_recovery_factor(fefdiv, self.data.costs.discount_rate)

            #  Annual cost of replacements

            anndiv = _scale_cost(
                _scale_cost(
                    _scale_cost(
                        self.data.costs.divcst,
                        _replacement_indirect_multiplier(
                            self.data.costs.cfind[self.data.costs.lsa - 1]
                        ),
                    ),
                    self.data.costs.fcap0cp,
                ),
                crfdiv,
            )

            #  Cost of electricity due to divertor replacements

            if self.data.costs.ifueltyp == 2:
                anndiv = _scale_cost(
                    anndiv,
                    _replacement_lifetime_fraction(
                        self.data.costs.life_div_fpy, self.data.costs.life_plant
                    ),
                )

            coediv = _electricity_unit_cost(anndiv, kwhpy)
        return coediv

    def _coe_centrepost(self, kwhpy):
        #  Costs due to centrepost renewal
        #  ===============================

        if (self.data.physics.itart == 1) and (self.data.ife.ife != 1):
            #  Compound interest factor

            fefcp = _compound_interest_factor(
                self.data.costs.discount_rate, self.data.costs.cplife_cal
            )

            #  Capital recovery factor

            crfcp = _capital_recovery_factor(fefcp, self.data.costs.discount_rate)

            #  Annual cost of replacements

            anncp = _scale_cost(
                _scale_cost(
                    _scale_cost(
                        self.data.costs.cpstcst,
                        _replacement_indirect_multiplier(
                            self.data.costs.cfind[self.data.costs.lsa - 1]
                        ),
                    ),
                    self.data.costs.fcap0cp,
                ),
                crfcp,
            )

            #  Cost of electricity due to centrepost replacements
            if self.data.costs.ifueltyp == 2:
                anncp = _scale_cost(
                    anncp,
                    _replacement_lifetime_fraction(
                        self.data.costs.cplife, self.data.costs.life_plant
                    ),
                )

            coecp = _electricity_unit_cost(anncp, kwhpy)

        else:
            anncp = 0.0e0
            coecp = 0.0e0
        return coecp

    def _coe_drive(self, kwhpy):
        #  Costs due to partial current drive system renewal
        #  =================================================

        #  Compound interest factor

        fefcdr = _compound_interest_factor(
            self.data.costs.discount_rate, self.data.costs.cdrlife_cal
        )

        #  Capital recovery factor

        crfcdr = _capital_recovery_factor(fefcdr, self.data.costs.discount_rate)

        #  Annual cost of replacements

        if self.data.costs.ifueltyp == 0:
            anncdr = 0.0e0
        else:
            anncdr = _scale_cost(
                _scale_cost(
                    _scale_cost(
                        _drive_replacement_base_cost(
                            self.data.costs.cdcost, self.data.costs.fcdfuel
                        ),
                        _replacement_indirect_multiplier(
                            self.data.costs.cfind[self.data.costs.lsa - 1]
                        ),
                    ),
                    self.data.costs.fcap0cp,
                ),
                crfcdr,
            )

        #  Cost of electricity due to current drive system replacements

        return _electricity_unit_cost(anncdr, kwhpy)

    def _coe_operations(self, kwhpy):
        #  Costs due to operation and maintenance
        #  ======================================

        #  Annual cost of operation and maintenance

        sqrt_p_plant_electric_net_mw_1200, clamped = _net_power_cost_scale(
            self.data.heat_transport.p_plant_electric_net_mw
        )
        if clamped:
            logger.warning(
                "p_plant_electric_net_mw has gone negative! "
                "Clamping it to 0 for the calculation of annoam and annwst "
                "(cost of maintenance and cost of waste)."
            )
        annoam = _scale_cost(
            self.data.costs.ucoam[self.data.costs.lsa - 1],
            sqrt_p_plant_electric_net_mw_1200,
        )

        #  Cost of electricity due to operation and maintenance

        self.data.costs.coeoam = _electricity_unit_cost(annoam, kwhpy)
        return sqrt_p_plant_electric_net_mw_1200

    def _coe_fuel(self, kwhpy):
        #  Costs due to reactor fuel
        #  =========================

        #  Annual cost of fuel

        if self.data.ife.ife != 1:
            #  Sum D-T fuel cost and He3 fuel cost
            annfuel = _annual_magnetic_fuel_cost(
                self.data.costs.ucfuel,
                self.data.heat_transport.p_plant_electric_net_mw,
                self.data.physics.f_plasma_fuel_helium3,
                self.data.physics.wtgpd,
                self.data.costs.uche3,
                self.data.costs.f_t_plant_available,
            )
        else:
            annfuel = _annual_ife_fuel_cost(
                self.data.ife.uctarg,
                self.data.ife.reprat,
                self.data.costs.f_t_plant_available,
            )

        #  Cost of electricity due to reactor fuel

        return _electricity_unit_cost(annfuel, kwhpy)

    def _coe_waste(self, kwhpy, sqrt_p_plant_electric_net_mw_1200):

        #  Costs due to waste disposal
        #  ===========================

        #  Annual cost of waste disposal

        annwst = _scale_cost(
            self.data.costs.ucwst[self.data.costs.lsa - 1],
            sqrt_p_plant_electric_net_mw_1200,
        )

        #  Cost of electricity due to waste disposal

        return _electricity_unit_cost(annwst, kwhpy)

    def _coe_decommissioning(self, kwhpy):
        #  Costs due to decommissioning fund
        #  =================================

        #  Annual contributions to fund for decommissioning
        #  A fraction self.data.costs.decomf of the construction cost is set aside for
        #  this purpose at the start of the plant life.
        #  Final factor takes into account inflation over the plant lifetime
        #  (suggested by Tim Hender 07/03/96)
        #  Difference (self.data.costs.dintrt) between borrowing and
        #  saving interest rates is included,
        #  along with the possibility of completing the fund self.data.costs.dtlife
        #  years before the end of the plant's lifetime

        anndecom = _annual_decommissioning_cost(
            self.data.costs.decomf,
            self.data.costs.concost,
            self.data.costs.fcr0,
            self.data.costs.discount_rate,
            self.data.costs.dintrt,
            self.data.costs.life_plant,
            self.data.costs.dtlife,
        )

        #  Cost of electricity due to decommissioning fund

        return _electricity_unit_cost(anndecom, kwhpy)

    def convert_fpy_to_calendar(self):
        """Routine to convert component lifetimes in FPY to calendar years.
        Required for replacement component costs.
        """
        # FW/Blanket and HCD
        self.data.fwbs.life_blkt = _calendar_lifetime(
            self.data.fwbs.life_blkt_fpy,
            self.data.costs.life_plant,
            self.data.costs.f_t_plant_available,
        )

        # Current drive system lifetime
        # (assumed equal to first wall and blanket lifetime)
        self.data.costs.cdrlife_cal = self.data.fwbs.life_blkt
        # Divertor
        self.data.costs.life_div = _calendar_lifetime(
            self.data.costs.life_div_fpy,
            self.data.costs.life_plant,
            self.data.costs.f_t_plant_available,
        )

        # Centrepost
        if self.data.physics.itart == 1:
            self.data.costs.cplife_cal = _calendar_lifetime(
                self.data.costs.cplife,
                self.data.costs.life_plant,
                self.data.costs.f_t_plant_available,
            )
