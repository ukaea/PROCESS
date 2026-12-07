"""Module containing plant availability routines"""

import logging
import math
from enum import IntEnum, unique
from types import DynamicClassAttribute

from scipy.special import comb as combinations

from process.core import constants
from process.core import process_output as po
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.models.tfcoil.base import TFConductorModel

logger = logging.getLogger(__name__)


@unique
class AvailabilityModel(IntEnum):
    """Enum for availability models"""

    USER_INPUT = (0, "Input value for `f_t_plant_available`")
    WARD_TAYLOR = (1, "Ward and Taylor model (1999)")
    MORRIS = (2, "Morris model (2015)")
    ST = (3, "ST model (2023)")

    def __new__(cls, value: int, full_name: str):
        """Create a new AvailabilityModel enum instance.

        Parameters
        ----------
        value :
            The integer value of the enum member.
        full_name :
            The full name/description of the availability model.

        Returns
        -------
        :
            A new enum instance with the specified value and full_name.
        """
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._full_name_ = full_name
        return obj

    @DynamicClassAttribute
    def full_name(self):
        """The full name of the availability model."""
        return self._full_name_


def _dpa_fpy(p_fusion_total_mw: float) -> float:
    """Calculate DPA per FPY - based on neutronics-derived fusion power relation
    to DEMO blanket lifetime provided by Matti Coleman

    Detailed and cited in T. Franke 2020,
    "The EU DEMO equatorial outboard limiter,
     Design and port integration concept"
    https://www.sciencedirect.com/science/article/pii/S0920379620301952#bib0075

    Scaling w.r.t. fusion power drops out a large number of factors relating
     to neutronics, such as:
    - the actual neutron flux
    - the geometry and material composition leading to the neutron flux at the
      EUROfer FW OMP
    - the neutron energy spectrum
    - all of the above and more leading to the dpa/fpy in EUROfer at the FW OMP

    About a relatively "constant" reference point, we can reasonably assume
    they all equal to 1.0.

    Parameters
    ----------
    p_fusion_total_mw :
        Total fusion power [MW].

    Returns
    -------
    :
        dpa per full power year.
    """
    ref_fusion_power = 2.0e3  # (MW) fusion power for EU-DEMO
    f_scale = p_fusion_total_mw / ref_fusion_power
    ref_dpa_fpy = 10.0e0  # dpa per fpy from T. Franke 2020 states up to 10 dpa/FPY
    return f_scale * ref_dpa_fpy


def _blanket_lifetime_fluence(
    life_fw_fpy: float, pflux_fw_neutron_mw: float, abktflnc: float, life_plant: float
) -> float:
    """Return first wall / blanket lifetime (years) using the neutron fluence model.

    For some reason life_fw_fpy is not always calculated,
    so ignore it if it is still zero.

    Parameters
    ----------
    life_fw_fpy :
        First wall / blanket lifetime [years], if already calculated.
    pflux_fw_neutron_mw :
        Average neutron wall load [MW/m2].
    abktflnc :
        Allowable blanket neutron fluence [MW-yr/m2].
    life_plant :
        Total plant lifetime [years].

    Returns
    -------
    :
        First wall / blanket lifetime [years].
    """
    if life_fw_fpy < 0.0001e0:
        return (
            life_plant
            if pflux_fw_neutron_mw == 0.0  # noqa: RUF069
            else min(abktflnc / pflux_fw_neutron_mw, life_plant)
        )
    return min(life_fw_fpy, abktflnc / pflux_fw_neutron_mw, life_plant)


def _blanket_lifetime_dpa(
    life_fw_fpy: float, life_dpa: float, dpa_fpy: float, life_plant: float
) -> float:
    """Return first wall / blanket lifetime (years) using the DEMO dpa/FPY model.

    For some reason life_fw_fpy is not always calculated,
    so ignore it if it is still zero.

    Parameters
    ----------
    life_fw_fpy :
        First wall / blanket lifetime [years], if already calculated.
    life_dpa :
        Allowable DPA from DEMO fw/blanket lifetime calculation [dpa].
    dpa_fpy :
        dpa per full power year.
    life_plant :
        Total plant lifetime [years].

    Returns
    -------
    :
        First wall / blanket lifetime [years].
    """
    if life_fw_fpy < 0.0001e0:
        return min(life_dpa / dpa_fpy, life_plant)
    return min(life_fw_fpy, life_dpa / dpa_fpy, life_plant)  # DEMO


def _blanket_lifetime_from_fluence(
    pflux_fw_neutron_mw: float, abktflnc: float, life_plant: float
) -> float:
    """Return blanket lifetime (years) using the neutron fluence model.

    Parameters
    ----------
    pflux_fw_neutron_mw :
        Average neutron wall load [MW/m2].
    abktflnc :
        Allowable blanket neutron fluence [MW-yr/m2].
    life_plant :
        Total plant lifetime [years].

    Returns
    -------
    :
        Blanket lifetime [years].
    """
    return min(abktflnc / pflux_fw_neutron_mw, life_plant)


def _blanket_lifetime_from_dpa(
    life_dpa: float, dpa_fpy: float, life_plant: float
) -> float:
    """Return blanket lifetime (years) using the DEMO dpa/FPY model.

    Parameters
    ----------
    life_dpa :
        Allowable DPA from DEMO fw/blanket lifetime calculation [dpa].
    dpa_fpy :
        dpa per full power year.
    life_plant :
        Total plant lifetime [years].

    Returns
    -------
    :
        Blanket lifetime [years].
    """
    return min(life_dpa / dpa_fpy, life_plant)  # DEMO


def _cp_lifetime_superconducting(
    life_plant: float, flu_tf_neutron_fast_max: float, neut_flux_cp: float
) -> float:
    """Return the superconducting magnets centrepost lifetime (years).

    Rem : only the TF maximum fluence is considered for now

    Parameters
    ----------
    life_plant :
        Total plant lifetime [years].
    flu_tf_neutron_fast_max :
        Max allowed fast neutron fluence on TF coil [n/m2].
    neut_flux_cp :
        Centrepost TF fast neutron flux [m-2 s-1].

    Returns
    -------
    :
        Centrepost lifetime [years].
    """
    if neut_flux_cp <= 0.0:
        return life_plant
    return min(
        flu_tf_neutron_fast_max / (neut_flux_cp * constants.YEAR_SECONDS), life_plant
    )


def _cp_lifetime_resistive(
    cpstflnc: float, pflux_fw_neutron_mw: float, life_plant: float
) -> float:
    """Return the aluminium/copper magnets centrepost lifetime (years).

    For now, we keep the original def, developed for GLIDCOP magnets ...

    Parameters
    ----------
    cpstflnc :
        Allowable ST centrepost neutron fluence [MW-yr/m2].
    pflux_fw_neutron_mw :
        Average neutron wall load [MW/m2].
    life_plant :
        Total plant lifetime [years].

    Returns
    -------
    :
        Centrepost lifetime [years].
    """
    return min(cpstflnc / pflux_fw_neutron_mw, life_plant)


def _divertor_lifetime(
    adivflnc: float, pflux_div_heat_load_mw: float, life_plant: float
) -> float:
    """Return the divertor lifetime (years).

    Either 0.0, calculated from allowable divertor fluence and heat load,
    or lifetime of the plant

    Parameters
    ----------
    adivflnc :
        Allowable divertor heat fluence [MW-yr/m2].
    pflux_div_heat_load_mw :
        Divertor heat load [MW/m2].
    life_plant :
        Total plant lifetime [years].

    Returns
    -------
    :
        Divertor lifetime [years].
    """
    return max(0.0, min(adivflnc / pflux_div_heat_load_mw, life_plant))


def _blanket_cycles(life_blkt_fpy: float, t_plant_pulse_total: float) -> float:
    """Return the number of fusion cycles for a given blanket lifetime.

    Parameters
    ----------
    life_blkt_fpy :
        First wall / blanket lifetime [years].
    t_plant_pulse_total :
        Total pulse time [s].

    Returns
    -------
    :
        Number of fusion cycles.
    """
    # Calculate the number of fusion cycles for a given blanket lifetime
    pulse_fpy = t_plant_pulse_total / constants.YEAR_SECONDS
    return (life_blkt_fpy / pulse_fpy) + 1


def _ward_taylor_planned_unavailability(
    life_div_fpy: float,
    life_blkt_fpy: float,
    t_div_replace_yrs: float,
    t_blkt_replace_yrs: float,
    tcomrepl: float,
) -> float:
    """Return the planned unavailability fraction for the Ward and Taylor (1999) model.

    F/PL/PJK/PROCESS/CODE/043

    Parameters
    ----------
    life_div_fpy :
        Divertor lifetime [years].
    life_blkt_fpy :
        First wall / blanket lifetime [years].
    t_div_replace_yrs :
        Time needed to replace divertor [years].
    t_blkt_replace_yrs :
        Time needed to replace blanket [years].
    tcomrepl :
        Time needed to replace blkt + div [years].

    Returns
    -------
    :
        Planned unavailability fraction.
    """
    # Which component has the shorter life?
    if life_div_fpy < life_blkt_fpy:
        ld = life_div_fpy
        lb = life_blkt_fpy
        td = t_div_replace_yrs
    else:
        ld = life_blkt_fpy
        lb = life_div_fpy
        td = t_blkt_replace_yrs

    # Number of outages between each combined outage
    n = math.ceil(lb / ld) - 1

    # Planned unavailability
    return (n * td + tcomrepl) / ((n + 1) * ld + (n * td + tcomrepl))


def _ward_taylor_unplanned_unavailability(
    uubop: float,
    uucd: float,
    uudiv: float,
    uufuel: float,
    uufw: float,
    uumag: float,
    uuves: float,
) -> float:
    """Return the total unplanned unavailability fraction (Ward and Taylor 1999).

    Parameters
    ----------
    uubop :
        Unplanned unavailability of balance of plant.
    uucd :
        Unplanned unavailability of current drive.
    uudiv :
        Unplanned unavailability of divertor.
    uufuel :
        Unplanned unavailability of fuel system.
    uufw :
        Unplanned unavailability of first wall + blanket.
    uumag :
        Unplanned unavailability of magnets.
    uuves :
        Unplanned unavailability of vacuum vessel.

    Returns
    -------
    :
        Total unplanned unavailability fraction.
    """
    # Rather than simply summing the individual terms, the following protects
    # against the total availability becoming zero or negative
    uutot = uubop  # balance of plant
    uutot += (1.0e0 - uutot) * uucd  # current drive
    uutot += (1.0e0 - uutot) * uudiv  # divertor
    uutot += (1.0e0 - uutot) * uufuel  # fuel system
    uutot += (1.0e0 - uutot) * uufw  # first wall + blanket
    uutot += (1.0e0 - uutot) * uumag  # magnets
    uutot += (1.0e0 - uutot) * uuves  # vacuum vessel
    return uutot


def _ward_taylor_total_availability(uplanned: float, uutot: float) -> float:
    """Return the total plant availability fraction (Ward and Taylor 1999).

    Parameters
    ----------
    uplanned :
        Planned unavailability fraction.
    uutot :
        Total unplanned unavailability fraction.

    Returns
    -------
    :
        Total plant availability fraction.
    """
    # Total availability
    return 1.0e0 - (uplanned + uutot - (uplanned * uutot))


def _capacity_factor(
    f_t_plant_available: float, t_plant_pulse_burn: float, t_plant_pulse_total: float
) -> float:
    """Return the capacity factor using the amount of time burning for a pulse cycle.

    Parameters
    ----------
    f_t_plant_available :
        Total plant availability fraction.
    t_plant_pulse_burn :
        Burn time per pulse [s].
    t_plant_pulse_total :
        Total pulse time [s].

    Returns
    -------
    :
        Capacity factor.
    """
    return f_t_plant_available * (t_plant_pulse_burn / t_plant_pulse_total)


def _availability_adjusted_lifetime(
    lifetime: float, f_t_plant_available: float, life_plant: float
) -> float:
    """Return a lifetime extended by the plant availability, capped at the plant life.

    Parameters
    ----------
    lifetime :
        Component lifetime [years].
    f_t_plant_available :
        Total plant availability fraction.
    life_plant :
        Total plant lifetime [years].

    Returns
    -------
    :
        Availability-adjusted lifetime [years].

    Raises
    ------
    ZeroDivisionError
        If f_t_plant_available is zero (baseline behaviour).
    """
    return min(lifetime / f_t_plant_available, life_plant)


def _operational_time(life_plant: float, u_planned: float) -> float:
    """Return the total DT operational time (years) for a planned unavailability.

    Parameters
    ----------
    life_plant :
        Total plant lifetime [years].
    u_planned :
        Planned unavailability of plant.

    Returns
    -------
    :
        Total DT operational time [years].
    """
    return life_plant * (1.0e0 - u_planned)


def _mttr_blanket(num_rh_systems: float) -> float:
    """Return the mean time to repair the blanket (years).

    Mean time to repair blanket is same as replacing both blanket and divertor.
    The +2.0 at the end is for the 1 month cooldown and pump down at either end
    of the maintenance period. Calculated using scaling from the 2014 EUROfusion
    RAMI report.

    Parameters
    ----------
    num_rh_systems :
        Number of remote handling systems.

    Returns
    -------
    :
        Mean time to repair blanket [years].
    """
    return (21.0e0 * num_rh_systems ** (-0.9e0) + 2.0e0) / 12.0e0


def _mttr_divertor(mttr_blanket: float) -> float:
    """Return the mean time to repair the divertor (years).

    Mean time to repair divertor is 70% of time taken to replace blanket.
    This is taken from Oliver Crofts 2014 paper.

    Parameters
    ----------
    mttr_blanket :
        Mean time to repair blanket [years].

    Returns
    -------
    :
        Mean time to repair divertor [years].
    """
    return 0.7e0 * mttr_blanket


def _planned_unavailability(
    life_div_fpy: float, life_blkt_fpy: float, mttr_divertor: float, mttr_blanket: float
) -> float:
    """Return the planned unavailability of the plant.

    2014 EUROfusion RAMI report, &quot;Availability in PROCESS&quot;

    Parameters
    ----------
    life_div_fpy :
        Divertor lifetime [years].
    life_blkt_fpy :
        First wall / blanket lifetime [years].
    mttr_divertor :
        Mean time to repair divertor [years].
    mttr_blanket :
        Mean time to repair blanket [years].

    Returns
    -------
    :
        Planned unavailability of plant.
    """
    # Which component has the shorter life?
    if life_div_fpy < life_blkt_fpy:
        lifetime_shortest = life_div_fpy
        lifetime_longest = life_blkt_fpy
        mttr_shortest = mttr_divertor
    else:
        lifetime_shortest = life_blkt_fpy
        lifetime_longest = life_div_fpy
        mttr_shortest = mttr_blanket

    # Number of outages between each combined outage
    n = math.ceil(lifetime_longest / lifetime_shortest) - 1

    # Planned unavailability
    return (n * mttr_shortest + mttr_blanket) / (
        (n + 1) * lifetime_shortest + (n * mttr_shortest + mttr_blanket)
    )


def _unplanned_unavailability_magnets(
    t_plant_operational_total_yrs: float,
    temp_tf_superconductor_margin: float,
    temp_tf_superconductor_margin_min: float,
    temp_cs_superconductor_margin_min: float,
    conf_mag: float,
) -> tuple[float, float]:
    """Return the unplanned unavailability of the magnets.

    2014 EUROfusion RAMI report, "Availability in PROCESS";

    Parameters
    ----------
    t_plant_operational_total_yrs :
        Total DT operational time [years].
    temp_tf_superconductor_margin :
        TF superconductor temperature margin [K].
    temp_tf_superconductor_margin_min :
        Minimum allowed TF superconductor temperature margin [K].
    temp_cs_superconductor_margin_min :
        Minimum allowed CS superconductor temperature margin [K].
    conf_mag :
        c parameter, determining the temp margin where lifetime declines.

    Returns
    -------
    u_unplanned_magnets :
        Magnets unplanned unavailability.
    tmargmin :
        Minimum temperature margin [K].
    """
    # Magnet temperature margin limit (K)
    # Use the lower of the two values.  Issue #527
    tmargmin = min(temp_tf_superconductor_margin_min, temp_cs_superconductor_margin_min)

    # Magnet maintenance time (years)
    mag_main_time = 0.5e0

    # Minimum unplanned unavailability
    mag_min_u_unplanned = mag_main_time / (t_plant_operational_total_yrs + mag_main_time)

    # Point at which risk of unplanned unavailability increases
    # conf_mag is the c factor, which determines the temperature margin at which
    # lifetime starts to decline.
    start_of_risk = tmargmin / conf_mag

    # Determine if temperature margin is in region with risk of
    # unplanned unavailability
    if temp_tf_superconductor_margin >= start_of_risk:
        u_unplanned_magnets = mag_min_u_unplanned
    else:
        # Linear decrease in expected lifetime when approaching the limit
        t_life = max(
            0.0e0,
            (t_plant_operational_total_yrs / (start_of_risk - tmargmin))
            * (temp_tf_superconductor_margin - tmargmin),
        )
        u_unplanned_magnets = mag_main_time / (t_life + mag_main_time)

    return u_unplanned_magnets, tmargmin


def _unplanned_unavailability_divertor(
    life_div_fpy: float,
    t_plant_pulse_total: float,
    div_prob_fail: float,
    div_umain_time: float,
    div_nref: float,
    div_nu: float,
) -> tuple[float, float]:
    """Return the unplanned unavailability of the divertor.

    Parameters
    ----------
    life_div_fpy :
        Divertor lifetime [years].
    t_plant_pulse_total :
        Total pulse time [s].
    div_prob_fail :
        Probability of failure per operational day.
    div_umain_time :
        Repair time [years].
    div_nref :
        Reference value for cycle life.
    div_nu :
        The cycle when failure is 100% certain.

    Returns
    -------
    u_unplanned_div :
        Divertor unplanned unavailability and number of cycles between.
    n :
        Planned replacements.
    """
    # Calculate cycle limit in terms of days
    # Number of cycles between planned blanket replacements, N
    n = life_div_fpy * constants.YEAR_SECONDS / t_plant_pulse_total

    # The probability of failure in one pulse cycle (before the reference cycle life)
    pf = (div_prob_fail / constants.DAY_SECONDS) * t_plant_pulse_total
    a0 = 1.0e0 - pf * div_umain_time * constants.YEAR_SECONDS / t_plant_pulse_total

    # Integrating the instantaneous availability gives the mean
    # availability over the planned cycle life N

    # Check number of cycles

    # Less than reference (availability is min availability)
    if n <= div_nref:
        div_avail = a0

    # Greater than cycle number with 100% failure rate
    elif n >= div_nu:
        div_avail = 0.0e0

    # Else number of cycles is inbetween and is given by formula below
    else:
        div_avail = (a0 / (div_nu - div_nref)) * (
            div_nu - 0.5e0 * div_nref**2.0e0 / n - 0.5e0 * n
        )

    # Unplanned unavailability for divertor
    u_unplanned_div = 1.0e0 - div_avail

    return u_unplanned_div, n


def _unplanned_unavailability_fwbs(
    life_blkt_fpy: float,
    t_plant_pulse_total: float,
    fwbs_prob_fail: float,
    fwbs_umain_time: float,
    fwbs_nref: float,
    fwbs_nu: float,
) -> tuple[float, float]:
    """Return the unplanned unavailability of the first wall and blanket.

    2014 EUROfusion RAMI report, &quot;Availability in PROCESS&quot;

    Parameters
    ----------
    life_blkt_fpy :
        First wall / blanket lifetime [years].
    t_plant_pulse_total :
        Total pulse time [s].
    fwbs_prob_fail :
        Probability of failure per operational day.
    fwbs_umain_time :
        Repair time [years].
    fwbs_nref :
        Reference value for cycle life.
    fwbs_nu :
        The cycle when failure is 100% certain.

    Returns
    -------
    u_unplanned_fwbs :
        First wall / blanket unplanned unavailability.
    n :
        Number of cycles
        between planned replacements.
    """
    # Calculate cycle limit in terms of days

    # Number of cycles between planned blanket replacements, N
    n = life_blkt_fpy * constants.YEAR_SECONDS / t_plant_pulse_total

    # The probability of failure in one pulse cycle
    # (before the reference cycle life)
    pf = (fwbs_prob_fail / constants.DAY_SECONDS) * t_plant_pulse_total
    a0 = 1.0e0 - pf * fwbs_umain_time * constants.YEAR_SECONDS / t_plant_pulse_total

    # Integrating the instantaneous availability gives the mean
    # availability over the planned cycle life N
    if n <= fwbs_nref:
        fwbs_avail = a0
    elif n >= fwbs_nu:
        fwbs_avail = 0.0e0
    else:
        fwbs_avail = (a0 / (fwbs_nu - fwbs_nref)) * (
            fwbs_nu - 0.5e0 * fwbs_nref**2.0e0 / n - 0.5e0 * n
        )

    # First wall / blanket unplanned unavailability
    u_unplanned_fwbs = 1.0e0 - fwbs_avail

    return u_unplanned_fwbs, n


def _unplanned_unavailability_bop(
    t_plant_operational_total_yrs: float,
) -> tuple[float, int, float, float]:
    """Return the unplanned unavailability of the balance of plant.

    This routine calculates the unplanned unavailability of the balance of plant,
    using the methodology outlined in the 2014 EUROfusion
    RAMI report.
    2014 EUROfusion RAMI report, &quot;Availability in PROCESS&quot;

    Parameters
    ----------
    t_plant_operational_total_yrs :
        Total DT operational time [years].

    Returns
    -------
    (bop_fail_rate, bop_num_failures, bop_mttr, u_unplanned_bop)
        Balance of plant failure rate (1/h), number of failures in lifetime,
        mean time to repair [years] and unplanned unavailability.
    """
    # Balance of plant failure rate (failures per hour)
    # ENEA study WP13-DTM02-T01
    bop_fail_rate = 9.39e-5

    # Number of balance of plant failures in plant operational lifetime
    bop_num_failures = math.ceil(
        bop_fail_rate * constants.DAYS_IN_YEAR * 24.0e0 * t_plant_operational_total_yrs
    )

    # Balance of plant mean time to repair (years)
    # ENEA study WP13-DTM02-T01
    bop_mttr = 96.0e0 / (24.0e0 * constants.DAYS_IN_YEAR)

    # Unplanned downtime balance of plant
    u_unplanned_bop = (bop_mttr * bop_num_failures) / (t_plant_operational_total_yrs)

    return bop_fail_rate, bop_num_failures, bop_mttr, u_unplanned_bop


def _unplanned_unavailability_hcd() -> float:
    """Return the unplanned unavailability of the heating
    and current drive system

    This routine calculates the unplanned unavailability of the heating
    and current drive system, using the methodology outlined in the
    2014 EUROfusion RAMI report.
    2014 EUROfusion RAMI report, &quot;Availability in PROCESS&quot;

    Returns
    -------
    unplanned unavailability of hcd
    """
    # Currently just a fixed value until more information available or Q.
    # Tran's response provides useful data.

    return 0.02e0


def _unplanned_unavailability_vacuum(
    life_plant: float,
    t_plant_operational_total_yrs: float,
    num_rh_systems: float,
    n_vac_pumps_high: int,
    redun_vac: int,
) -> tuple[float, float]:
    """Return the unplanned unavailability of the vacuum system.

    This routine calculates the unplanned unavailability of the vacuum system,
    using the methodology outlined in the 2014 EUROfusion
    RAMI report.
    2014 EUROfusion RAMI report, "Availability in
    PROCESS"

    Parameters
    ----------
    life_plant :
        Total plant lifetime [years].
    t_plant_operational_total_yrs :
        Total DT operational time [years].
    num_rh_systems :
        Number of remote handling systems.
    n_vac_pumps_high :
        Number of pumps (excluding redundant pumps).
    redun_vac :
        Number of redundant pumps.

    Returns
    -------
    (u_unplanned_vacuum, t_down)
        Vacuum unplanned unavailability and total unplanned down-time due to
        pumps, excl fixed 0.5% [years].
    """
    # Number of shutdowns
    n_shutdown: int = round(
        (life_plant - t_plant_operational_total_yrs)
        / ((21.0e0 * num_rh_systems ** (-0.9e0) + 2.0e0) / 12.0e0)
    )

    # Operational time between shutdowns
    t_op_bt = t_plant_operational_total_yrs / (n_shutdown + 1.0e0)

    # Cryopump maintenance time (y) = 2 months
    cryo_main_time = 1.0e0 / 6.0e0

    # Total pumps = pumps + redundant pumps
    total_pumps = n_vac_pumps_high + redun_vac

    # Cryopump failure rate per machine operational period
    # From "Selected component failure rate values from fusion
    # safety assessment tasks", Cadwallader (1994)

    # probability of pump failure per operational period
    cryo_failure_rate = 2.0e-6 * constants.DAYS_IN_YEAR * 24.0e0 * t_op_bt

    # probability of no pump failure per operational period
    cryo_nfailure_rate = 1.0e0 - cryo_failure_rate

    sum_prob = 0.0e0

    for n in range(redun_vac + 1, total_pumps + 1):
        # Probability for n failures in the operational period, n > number
        # of redundant pumps

        # calculate sum in formula for downtime
        sum_prob += (
            combinations(total_pumps, n)
            * (cryo_nfailure_rate ** (total_pumps - n))
            * (cryo_failure_rate**n)
            * (n - redun_vac)
        )

    # Total down-time in reactor life
    t_down = (n_shutdown + 1.0e0) * cryo_main_time * sum_prob

    # Total vacuum unplanned unavailability
    u_unplanned_vacuum = max(0.005, t_down / (t_plant_operational_total_yrs + t_down))

    return u_unplanned_vacuum, t_down


def _unplanned_unavailability_total(*unavailabilities: float) -> float:
    """Return the total unplanned unavailability, capped at 1.0.

    The terms are summed in the given order, without an initial zero term,
    matching the baseline.

    Parameters
    ----------
    unavailabilities :
        Unplanned unavailability terms, in baseline summation order.

    Returns
    -------
    Total unplanned unavailability
    """
    total = unavailabilities[0]
    for value in unavailabilities[1:]:
        total += value
    return min(1.0e0, total)


def _plant_availability(u_planned: float, u_unplanned: float) -> float:
    """Return the total plant availability fraction from unavailabilities.

    Parameters
    ----------
    u_planned :
        Planned unavailability of plant.
    u_unplanned :
        Total unplanned unavailability.

    Returns
    -------
    Total plant availability fraction
    """
    return max(1.0e0 - (u_planned + u_unplanned + u_planned * u_unplanned), 0.0e0)


def _redundant_pump_count(n_vac_pumps_high: int, redun_vacp: float) -> int:
    """Return the number of redundant vacuum pumps.

    Parameters
    ----------
    n_vac_pumps_high :
        Number of pumps (excluding redundant pumps).
    redun_vacp :
        Percentage of pumps that are redundant.

    Returns
    -------
    Number of redundant pumps
    """
    return math.floor(n_vac_pumps_high * redun_vacp / 100.0 + 0.5e0)


def _st_maintenance_cycling(
    life_blkt_fpy: float,
    life_div_fpy: float,
    cplife: float,
    life_hcd_fpy: float,
    life_plant: float,
    tmain: float,
) -> tuple[float, float, int, float, float]:
    """Return the ST maintenance-cycle quantities.

    Parameters
    ----------
    life_blkt_fpy :
        First wall / blanket lifetime [years].
    life_div_fpy :
        Divertor lifetime [years].
    cplife :
        Centrepost lifetime [years].
    life_hcd_fpy :
        Heating/CD system lifetime [years].
    life_plant :
        Total plant lifetime [years].
    tmain :
        Maintenance time for replacing CP [years].

    Returns
    -------
    (maint_cycle, n_cycles_main, n_centre_cols, u_planned,
    t_plant_operational_total_yrs)
        Length of maintenance cycle [years], number of maintenance cycles
        over lifetime, number of centre columns over lifetime, planned
        unavailability, and total DT operational time [years].
    """
    # Time for a maintenance cycle (years)
    # Shortest component lifetime + time to replace
    shortest_lifetime = min(
        life_blkt_fpy, life_div_fpy, cplife, life_hcd_fpy, life_plant
    )
    maint_cycle = shortest_lifetime + tmain

    # Number of maintenance cycles over plant lifetime
    n_cycles_main = life_plant / maint_cycle

    # Number of centre columns over plant lifetime
    n_centre_cols = math.ceil(n_cycles_main)

    # Planned unavailability
    u_planned = tmain / maint_cycle

    # Operational time (years)
    t_plant_operational_total_yrs = life_plant * (1.0e0 - u_planned)

    return (
        maint_cycle,
        n_cycles_main,
        n_centre_cols,
        u_planned,
        t_plant_operational_total_yrs,
    )


class Availability(Model):
    """Module containing plant availability routines


    This module contains routines for calculating the
    plant availability and component lifetimes for a fusion power plant.
    """

    def __init__(self):
        self.outfile = constants.NOUT  # output file unit

    def output(self):
        """Output availability information"""
        self.run(output=True)

    def run(self, output: bool = False):
        """Run appropriate availability model

        Availability switch values
        No.  |  model
        ---- | ------
        0    |  Input value for f_t_plant_available
        1    |  Ward and Taylor model (1999)
        2    |  Morris model (2015)
        3    |  ST model (2023)

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.

        Raises
        ------
        ProcessValueError
            If i_plant_availability == 3, as this is for a spherical tokamak and
            so need to use itart=1 for that model
        """
        if (
            AvailabilityModel(self.data.costs.i_plant_availability)
            == AvailabilityModel.ST
        ):
            if self.data.physics.itart != 1:
                raise ProcessValueError(
                    f"{self.data.costs.i_plant_availability=}"
                    " is for a Spherical Tokamak."
                    " Please set itart=1 to use this model."
                )
            self.avail_st(output)  # ST model (2023)
        elif (
            AvailabilityModel(self.data.costs.i_plant_availability)
            == AvailabilityModel.MORRIS
        ):
            self.avail_2(output)  # Morris model (2015)
        else:
            self.avail(output)  # Taylor and Ward model (1999)

    def calc_dpa_fpy(self):
        """
        Calculate DPA per FPY - based on neutronics-derived fusion power relation
        to DEMO blanket lifetime provided by Matti Coleman

        Detailed and cited in T. Franke 2020,
        "The EU DEMO equatorial outboard limiter,
         Design and port integration concept"
        https://www.sciencedirect.com/science/article/pii/S0920379620301952#bib0075

        Scaling w.r.t. fusion power drops out a large number of factors relating
         to neutronics, such as:
        - the actual neutron flux
        - the geometry and material composition leading to the neutron flux at the
          EUROfer FW OMP
        - the neutron energy spectrum
        - all of the above and more leading to the dpa/fpy in EUROfer at the FW OMP

        About a relatively "constant" reference point, we can reasonably assume
        they all equal to 1.0.
        """
        dpa_fpy = _dpa_fpy(self.data.physics.p_fusion_total_mw)

        # First wall / blanket lifetime (years)
        # TODO MDK Do this calculation whatever the value of blktmodel
        # (whatever that is)
        # Calculate blanket lifetime using neutron fluence model (ibkt_life=0)
        # or DEMO fusion power model (ibkt_life=1)
        if self.data.costs.ibkt_life == 0:
            self.data.fwbs.life_blkt_fpy = _blanket_lifetime_fluence(
                self.data.fwbs.life_fw_fpy,
                self.data.physics.pflux_fw_neutron_mw,
                self.data.costs.abktflnc,
                self.data.costs.life_plant,
            )
        else:
            self.data.fwbs.life_blkt_fpy = _blanket_lifetime_dpa(
                self.data.fwbs.life_fw_fpy,
                self.data.costs.life_dpa,
                dpa_fpy,
                self.data.costs.life_plant,
            )

        # TODO Issue #834
        # Add a test for pflux_div_heat_load_mw=0
        self.data.divertor.pflux_div_heat_load_mw = max(
            self.data.divertor.pflux_div_heat_load_mw, 1.0e-10
        )

        # Divertor lifetime (years)
        self.data.costs.life_div_fpy = self.divertor_lifetime()

        # Centrepost lifetime (years) (ST machines only)
        if self.data.physics.itart == 1:
            self.data.costs.cplife = self.cp_lifetime()

    def avail(self, output: bool):
        """Routine to calculate component lifetimes and the overall plant availability


        This routine calculates the component lifetimes and the overall
        plant availability.
        F/PL/PJK/PROCESS/CODE/043

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.
        """
        # Full power lifetime (in years)
        if self.data.ife.ife != 1:
            self.calc_dpa_fpy()
        # Plant Availability (i_plant_availability=0,1)

        # Calculate the number of fusion cycles for a given blanket lifetime
        self.data.costs.bktcycles = _blanket_cycles(
            self.data.fwbs.life_blkt_fpy, self.data.times.t_plant_pulse_total
        )

        # if i_plant_availability = 0 use input value for f_t_plant_available

        # Taylor and Ward 1999 model (i_plant_availability=1)
        if (
            AvailabilityModel(self.data.costs.i_plant_availability)
            == AvailabilityModel.WARD_TAYLOR
        ):
            uplanned = _ward_taylor_planned_unavailability(
                self.data.costs.life_div_fpy,
                self.data.fwbs.life_blkt_fpy,
                self.data.costs.t_div_replace_yrs,
                self.data.costs.t_blkt_replace_yrs,
                self.data.costs.tcomrepl,
            )
            uutot = _ward_taylor_unplanned_unavailability(
                self.data.costs.uubop,
                self.data.costs.uucd,
                self.data.costs.uudiv,
                self.data.costs.uufuel,
                self.data.costs.uufw,
                self.data.costs.uumag,
                self.data.costs.uuves,
            )
            self.data.costs.f_t_plant_available = _ward_taylor_total_availability(
                uplanned, uutot
            )
        else:
            uplanned = uutot = 0

        # Capacity factor
        # Using the amount of time burning for a given pulse cycle
        self.data.costs.cpfact = _capacity_factor(
            self.data.costs.f_t_plant_available,
            self.data.times.t_plant_pulse_burn,
            self.data.times.t_plant_pulse_total,
        )

        # Modify lifetimes to take account of the availability
        if self.data.ife.ife != 1:
            # First wall / blanket
            if self.data.fwbs.life_blkt_fpy < self.data.costs.life_plant:
                self.data.fwbs.life_blkt_fpy = _availability_adjusted_lifetime(
                    self.data.fwbs.life_blkt_fpy,
                    self.data.costs.f_t_plant_available,
                    self.data.costs.life_plant,
                )

            # Divertor
            if self.data.costs.life_div_fpy < self.data.costs.life_plant:
                self.data.costs.life_div_fpy = _availability_adjusted_lifetime(
                    self.data.costs.life_div_fpy,
                    self.data.costs.f_t_plant_available,
                    self.data.costs.life_plant,
                )

            # Centrepost
            if (
                self.data.physics.itart == 1
                and self.data.costs.cplife < self.data.costs.life_plant
            ):
                self.data.costs.cplife = _availability_adjusted_lifetime(
                    self.data.costs.cplife,
                    self.data.costs.f_t_plant_available,
                    self.data.costs.life_plant,
                )

        # Current drive system lifetime
        # (assumed equal to first wall and blanket lifetime)
        self.data.costs.life_hcd_fpy = self.data.fwbs.life_blkt_fpy

        # Output section
        if output:
            self.avail_output(uplanned, uutot)

    def avail_output(self, uplanned, uutot):
        """Output for Ward and Taylor availability model"""
        po.oheadr(self.outfile, "Plant Availability")
        if self.data.fwbs.blktmodel == 0:
            po.ovarre(
                self.outfile,
                "Allowable blanket neutron fluence (MW-yr/m2)",
                "(abktflnc)",
                self.data.costs.abktflnc,
            )

        po.ovarre(
            self.outfile,
            "Allowable divertor heat fluence (MW-yr/m2)",
            "(adivflnc)",
            self.data.costs.adivflnc,
        )
        po.ovarre(
            self.outfile,
            "First wall / blanket lifetime (years)",
            "(life_blkt_fpy)",
            self.data.fwbs.life_blkt_fpy,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Divertor lifetime (years)",
            "(life_div_fpy)",
            self.data.costs.life_div_fpy,
            "OP ",
        )

        if self.data.physics.itart == 1:
            po.ovarre(
                self.outfile,
                "Centrepost lifetime (years)",
                "(cplife)",
                self.data.costs.cplife,
                "OP ",
            )

        po.ovarre(
            self.outfile,
            "Heating/CD system lifetime (years)",
            "(life_hcd_fpy)",
            self.data.costs.life_hcd_fpy,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total plant lifetime (years)",
            "(life_plant)",
            self.data.costs.life_plant,
        )

        if (
            AvailabilityModel(self.data.costs.i_plant_availability)
            == AvailabilityModel.WARD_TAYLOR
        ):
            if self.data.costs.life_div_fpy < self.data.fwbs.life_blkt_fpy:
                po.ovarre(
                    self.outfile,
                    "Time needed to replace divertor (years)",
                    "(t_div_replace_yrs)",
                    self.data.costs.t_div_replace_yrs,
                )
            else:
                po.ovarre(
                    self.outfile,
                    "Time needed to replace blanket (years)",
                    "(t_blkt_replace_yrs)",
                    self.data.costs.t_blkt_replace_yrs,
                )

            po.ovarre(
                self.outfile,
                "Time needed to replace blkt + div (years)",
                "(tcomrepl)",
                self.data.costs.tcomrepl,
            )
            po.ovarre(
                self.outfile,
                "Planned unavailability fraction",
                "(uplanned)",
                uplanned,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Unplanned unavailability fraction",
                "(uutot)",
                uutot,
                "OP ",
            )

        if (
            AvailabilityModel(self.data.costs.i_plant_availability)
            == AvailabilityModel.USER_INPUT
        ):
            po.ovarre(
                self.outfile,
                "Total plant availability fraction",
                "(f_t_plant_available)",
                self.data.costs.f_t_plant_available,
            )
            po.ovarre(
                self.outfile,
                "Number of fusion cycles to reach allowable fw/blanket DPA",
                "(bktcycles)",
                self.data.costs.bktcycles,
            )
        else:
            po.ovarre(
                self.outfile,
                "Total plant availability fraction",
                "(f_t_plant_available)",
                self.data.costs.f_t_plant_available,
                "OP ",
            )

    def avail_2(self, output: bool):
        """Routine to calculate component lifetimes and the overall plant availability


        This routine calculates the component lifetimes and the overall
        plant availability using an updated model linked to the 2014 EUROfusion
        RAMI task
        2014 EUROfusion RAMI report, &quot;Availability in PROCESS&quot;

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.
        """
        # Plant Availability

        # Planned unavailability

        u_planned = self.calc_u_planned(output)

        # Operational time (years)
        self.data.costs.t_plant_operational_total_yrs = _operational_time(
            self.data.costs.life_plant, u_planned
        )

        # Un-planned unavailability

        # Magnets
        u_unplanned_magnets = self.calc_u_unplanned_magnets(output)

        # Divertor
        u_unplanned_div = self.calc_u_unplanned_divertor(output)

        # First wall and blanket
        u_unplanned_fwbs = self.calc_u_unplanned_fwbs(output)

        # Balance of plant
        u_unplanned_bop = self.calc_u_unplanned_bop(output)

        # Heating and current drive
        u_unplanned_hcd = self.calc_u_unplanned_hcd()

        # Vacuum systems

        # Number of redundant pumps
        self.data.costs.redun_vac = _redundant_pump_count(
            self.data.vacuum.n_vac_pumps_high, self.data.costs.redun_vacp
        )

        u_unplanned_vacuum = self.calc_u_unplanned_vacuum(output)

        # Total unplanned unavailability
        u_unplanned = _unplanned_unavailability_total(
            u_unplanned_magnets,
            u_unplanned_div,
            u_unplanned_fwbs,
            u_unplanned_bop,
            u_unplanned_hcd,
            u_unplanned_vacuum,
        )

        # Total availability
        self.data.costs.f_t_plant_available = _plant_availability(u_planned, u_unplanned)

        # Modify lifetimes to take account of the availability
        if self.data.ife.ife != 1:
            # First wall / blanket
            if self.data.fwbs.life_blkt_fpy < self.data.costs.life_plant:
                self.data.fwbs.life_blkt_fpy = _availability_adjusted_lifetime(
                    self.data.fwbs.life_blkt_fpy,
                    self.data.costs.f_t_plant_available,
                    self.data.costs.life_plant,
                )
                # Current drive system lifetime
                # (assumed equal to first wall and blanket lifetime)
                self.data.costs.life_hcd_fpy = self.data.fwbs.life_blkt_fpy

            # Divertor
            if self.data.costs.life_div_fpy < self.data.costs.life_plant:
                self.data.costs.life_div_fpy = _availability_adjusted_lifetime(
                    self.data.costs.life_div_fpy,
                    self.data.costs.f_t_plant_available,
                    self.data.costs.life_plant,
                )

            # Centrepost
            if (
                self.data.physics.itart == 1
                and self.data.costs.cplife < self.data.costs.life_plant
            ):
                self.data.costs.cplife = _availability_adjusted_lifetime(
                    self.data.costs.cplife,
                    self.data.costs.f_t_plant_available,
                    self.data.costs.life_plant,
                )

        # Capacity factor
        self.data.costs.cpfact = _capacity_factor(
            self.data.costs.f_t_plant_available,
            self.data.times.t_plant_pulse_burn,
            self.data.times.t_plant_pulse_total,
        )

        # Output
        if output:
            po.ovarre(
                self.outfile,
                "First wall / blanket lifetime (FPY)",
                "(life_blkt_fpy)",
                self.data.fwbs.life_blkt_fpy,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Divertor lifetime (FPY)",
                "(life_div_fpy)",
                self.data.costs.life_div_fpy,
                "OP ",
            )
            if self.data.physics.itart == 1:
                po.ovarre(
                    self.outfile,
                    "Centrepost lifetime (FPY)",
                    "(cplife)",
                    self.data.costs.cplife,
                    "OP ",
                )
            po.oblnkl(self.outfile)
            po.ocmmnt(self.outfile, "Total unavailability:")
            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Total planned unavailability",
                "(u_planned)",
                u_planned,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total unplanned unavailability",
                "(u_unplanned)",
                u_unplanned,
                "OP ",
            )
            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Total plant availability fraction",
                "(f_t_plant_available)",
                self.data.costs.f_t_plant_available,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total DT operational time (years)",
                "(t_plant_operational_total_yrs)",
                self.data.costs.t_plant_operational_total_yrs,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total plant lifetime (years)",
                "(life_plant)",
                self.data.costs.life_plant,
            )
            po.ovarre(
                self.outfile,
                "Capacity factor: total lifetime elec. energy output / output power",
                "(cpfact)",
                self.data.costs.cpfact,
                "OP ",
            )

    def calc_u_planned(self, output: bool) -> float:
        """Calculates the planned unavailability of the plant


        This routine calculates the planned unavailability of the
        plant, using the methodology outlined in the 2014 EUROfusion
        RAMI report.
        2014 EUROfusion RAMI report, &quot;Availability in PROCESS&quot;

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.

        Returns
        -------
        float
            Planned unavailability of plant.
        """
        # Full power lifetimes (in years) !

        # Caculate DPA per FPY
        # Detailed and cited in T. Franke 2020,
        # "The EU DEMO equatorial outboard limiter — Design and port integration concept"
        # https://www.sciencedirect.com/science/article/pii/S0920379620301952#bib0075
        # Scaling w.r.t. fusion power drops out a large number of factors relating
        # to neutronics, such as:
        # - the actual neutron flux
        # - the geometry and material composition leading to the neutron flux at
        #   the EUROfer FW OMP
        # - the neutron energy spectrum
        # - all of the above and more leading to the dpa/fpy in EUROfer at the FW OMP
        # About a relatively "constant" reference point, we can reasonably assume
        # they all equal to 1.0.
        dpa_fpy = _dpa_fpy(self.data.physics.p_fusion_total_mw)

        # First wall / blanket lifetime (years)
        # Calculate blanket lifetime using neutron fluence model (ibkt_life=0)
        # or DEMO fusion power model (ibkt_life=1)
        if self.data.costs.ibkt_life == 0:
            self.data.fwbs.life_blkt_fpy = _blanket_lifetime_from_fluence(
                self.data.physics.pflux_fw_neutron_mw,
                self.data.costs.abktflnc,
                self.data.costs.life_plant,
            )
        else:
            self.data.fwbs.life_blkt_fpy = _blanket_lifetime_from_dpa(
                self.data.costs.life_dpa, dpa_fpy, self.data.costs.life_plant
            )  # DEMO

        # Divertor lifetime (years)
        self.data.costs.life_div_fpy = self.divertor_lifetime()

        # Centrepost lifetime (years) (ST only)
        if self.data.physics.itart == 1:
            self.data.costs.cplife = self.cp_lifetime()

        # Current drive lifetime (assumed equal to first wall and blanket lifetime)
        self.data.costs.life_hcd_fpy = self.data.fwbs.life_blkt_fpy

        # Calculate the blanket and divertor replacement times !

        # Blanket replacement time
        # ( Calculated using scaling from 2014 EUROfusion RAMI report )
        mttr_blanket = _mttr_blanket(self.data.costs.num_rh_systems)

        # Mean time to repair divertor is 70% of time taken to replace blanket
        # This is taken from Oliver Crofts 2014 paper
        mttr_divertor = _mttr_divertor(mttr_blanket)

        # Planned unavailability
        u_planned = _planned_unavailability(
            self.data.costs.life_div_fpy,
            self.data.fwbs.life_blkt_fpy,
            mttr_divertor,
            mttr_blanket,
        )

        # Output
        if output:
            po.oheadr(self.outfile, "Plant Availability (2014 Model)")

            po.ocmmnt(self.outfile, "Planned unavailability:")
            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Allowable blanket neutron fluence (MW-yr/m2)",
                "(abktflnc)",
                self.data.costs.abktflnc,
            )
            po.ovarre(
                self.outfile,
                "Allowable divertor heat fluence (MW-yr/m2)",
                "(adivflnc)",
                self.data.costs.adivflnc,
            )
            po.ovarre(
                self.outfile,
                "Number of remote handling systems",
                "(num_rh_systems)",
                self.data.costs.num_rh_systems,
            )
            po.ovarre(
                self.outfile,
                "Time needed to replace divertor (yrs)",
                "(mttr_divertor)",
                mttr_divertor,
            )
            po.ovarre(
                self.outfile,
                "Time needed to replace blanket (yrs)",
                "(mttr_blanket)",
                mttr_blanket,
            )
            po.ovarre(
                self.outfile,
                "Time needed to replace blkt + div (yrs)",
                "(mttr_blanket)",
                mttr_blanket,
            )
            po.ovarre(
                self.outfile,
                "Total planned unavailability",
                "(uplanned)",
                u_planned,
                "OP ",
            )
            po.oblnkl(self.outfile)

        return u_planned

    def calc_u_unplanned_magnets(self, output: bool) -> float:
        """Calculates the unplanned unavailability of the magnets


        This routine calculates the unplanned unavailability of the magnets,
        using the methodology outlined in the 2014 EUROfusion
        RAMI report.
        2014 EUROfusion RAMI report, "Availability in PROCESS";

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.

        Returns
        -------
        float
            Unplanned unavailability of magnets.
        """
        u_unplanned_magnets, tmargmin = _unplanned_unavailability_magnets(
            self.data.costs.t_plant_operational_total_yrs,
            self.data.tfcoil.temp_tf_superconductor_margin,
            self.data.tfcoil.temp_tf_superconductor_margin_min,
            self.data.tfcoil.temp_cs_superconductor_margin_min,
            self.data.costs.conf_mag,
        )

        # Output !
        # !!!!!!!!!

        if output:
            po.ocmmnt(self.outfile, "Magnets:")
            po.oblnkl(self.outfile)
            po.ovarre(  # This is of questionable interest...
                self.outfile, "Minimum temperature margin (K)", "(tmargmin)", tmargmin
            )
            po.ovarre(
                self.outfile,
                "c parameter, determining the temp margin where lifetime declines",
                "(conf_mag)",
                self.data.costs.conf_mag,
            )
            po.ovarre(
                self.outfile,
                "Temperature Margin (K)",
                "(temp_tf_superconductor_margin_min)",
                self.data.tfcoil.temp_tf_superconductor_margin,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Magnets unplanned unavailability",
                "(u_unplanned_magnets)",
                u_unplanned_magnets,
                "OP ",
            )
            po.oblnkl(self.outfile)

        return u_unplanned_magnets

    def calc_u_unplanned_divertor(self, output: bool) -> float:
        """Calculates the unplanned unavailability of the divertor


        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.

        Returns
        -------
        float
            Unplanned unavailability of the divertor.
        """
        u_unplanned_div, n = _unplanned_unavailability_divertor(
            self.data.costs.life_div_fpy,
            self.data.times.t_plant_pulse_total,
            self.data.costs.div_prob_fail,
            self.data.costs.div_umain_time,
            self.data.costs.div_nref,
            self.data.costs.div_nu,
        )

        if self.data.costs.div_nu <= self.data.costs.div_nref:
            logger.error(
                "div_nu <= div_nref\n"
                "The cycle when the divertor fails with 100% probability <="
                " & Reference value for cycle life of divertor"
            )
            po.ocmmnt(
                self.outfile,
                "ERROR: The cycle when the divertor fails with 100% probability & <="
                " Reference value for cycle cycle life of divertor",
            )

        # Output
        if output:
            po.ocmmnt(self.outfile, "Divertor:")
            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Probability of failure per operational day",
                "(div_prob_fail)",
                self.data.costs.div_prob_fail,
            )
            po.ovarre(
                self.outfile,
                "Repair time (years)",
                "(div_umain_time)",
                self.data.costs.div_umain_time,
            )
            po.ovarre(
                self.outfile,
                "Reference value for cycle life",
                "(div_nref)",
                self.data.costs.div_nref,
            )
            po.ovarre(
                self.outfile,
                "The cycle when failure is 100% certain",
                "(div_nu)",
                self.data.costs.div_nu,
            )
            po.ovarre(
                self.outfile, "Number of cycles between planned replacements", "(n)", n
            )
            po.ovarre(
                self.outfile,
                "Unplanned unavailability",
                "(u_unplanned_div)",
                u_unplanned_div,
                "OP ",
            )
            po.oblnkl(self.outfile)

        return u_unplanned_div

    def calc_u_unplanned_fwbs(self, output: bool) -> float:
        """Calculates the unplanned unavailability of the first wall and blanket


        2014 EUROfusion RAMI report, &quot;Availability in PROCESS&quot;

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.

        Returns
        -------
        float
            Unplanned unavailability of first wall and blanket.
        """
        u_unplanned_fwbs, n = _unplanned_unavailability_fwbs(
            self.data.fwbs.life_blkt_fpy,
            self.data.times.t_plant_pulse_total,
            self.data.costs.fwbs_prob_fail,
            self.data.costs.fwbs_umain_time,
            self.data.costs.fwbs_nref,
            self.data.costs.fwbs_nu,
        )

        if self.data.costs.fwbs_nu <= self.data.costs.fwbs_nref:
            logger.error(
                "fwbs_nu <= fwbs_nref\n"
                "The cycle when the blanket fails with 100% probability <="
                " &Reference value for cycle life of blanket"
            )
            po.ocmmnt(
                self.outfile,
                "EROROR: The cycle when the blanket fails with 100% probability& <= "
                "Reference value for cycle life of blanket",
            )

        # Output
        if output:
            po.ocmmnt(self.outfile, "First wall / Blanket:")
            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Probability of failure per operational day",
                "(fwbs_prob_fail)",
                self.data.costs.fwbs_prob_fail,
            )
            po.ovarre(
                self.outfile,
                "Repair time (years)",
                "(fwbs_umain_time)",
                self.data.costs.fwbs_umain_time,
            )
            po.ovarre(
                self.outfile,
                "Reference value for cycle life",
                "(fwbs_nref)",
                self.data.costs.fwbs_nref,
            )
            po.ovarre(
                self.outfile,
                "The cycle when failure is 100% certain",
                "(fwbs_nu)",
                self.data.costs.fwbs_nu,
            )
            po.ovarre(
                self.outfile, "Number of cycles between planned replacements", "(n)", n
            )
            po.ovarre(
                self.outfile,
                "Unplanned unavailability",
                "(u_unplanned_fwbs)",
                u_unplanned_fwbs,
                "OP ",
            )
            po.oblnkl(self.outfile)

        return u_unplanned_fwbs

    def calc_u_unplanned_bop(self, output: bool) -> float:
        """Calculates the unplanned unavailability of the balance of plant


        This routine calculates the unplanned unavailability of the balance of plant,
        using the methodology outlined in the 2014 EUROfusion
        RAMI report.
        2014 EUROfusion RAMI report, &quot;Availability in PROCESS&quot;

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.

        Returns
        -------
        float
            Unplanned unavailability of balance of plant.
        """
        (bop_fail_rate, bop_num_failures, bop_mttr, u_unplanned_bop) = (
            _unplanned_unavailability_bop(self.data.costs.t_plant_operational_total_yrs)
        )

        # Output
        if output:
            po.ocmmnt(self.outfile, "Balance of plant:")
            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile, "Failure rate (1/h)", "(bop_fail_rate)", bop_fail_rate
            )
            po.ovarre(
                self.outfile,
                "Number of failures in lifetime",
                "(bop_num_failures)",
                bop_num_failures,
                "OP ",
            )
            po.ovarre(self.outfile, "Balance of plant MTTR", "(bop_mttr)", bop_mttr)
            po.ovarre(
                self.outfile,
                "Balance of plant unplanned unavailability",
                "(u_unplanned_bop)",
                u_unplanned_bop,
                "OP ",
            )
            po.oblnkl(self.outfile)

        return u_unplanned_bop

    @staticmethod
    def calc_u_unplanned_hcd() -> float:
        """Calculates the unplanned unavailability of the heating
        and current drive system


        This routine calculates the unplanned unavailability of the heating
        and current drive system, using the methodology outlined in the
        2014 EUROfusion RAMI report.
        2014 EUROfusion RAMI report, &quot;Availability in PROCESS&quot;

        Returns
        -------
        float
            Unplanned unavailability of hcd.
        """
        return _unplanned_unavailability_hcd()

    def calc_u_unplanned_vacuum(self, output: bool) -> float:
        """Calculates the unplanned unavailability of the vacuum system


        This routine calculates the unplanned unavailability of the vacuum system,
        using the methodology outlined in the 2014 EUROfusion
        RAMI report.
        2014 EUROfusion RAMI report, "Availability in
        PROCESS"

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.

        Returns
        -------
        float
            Unplanned unavailability of vacuum system.
        """
        u_unplanned_vacuum, t_down = _unplanned_unavailability_vacuum(
            self.data.costs.life_plant,
            self.data.costs.t_plant_operational_total_yrs,
            self.data.costs.num_rh_systems,
            self.data.vacuum.n_vac_pumps_high,
            self.data.costs.redun_vac,
        )

        # Output
        if output:
            po.ocmmnt(self.outfile, "Vacuum:")
            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Number of pumps (excluding redundant pumps)",
                "(n_vac_pumps_high)",
                self.data.vacuum.n_vac_pumps_high,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Number of redundant pumps",
                "(redun_vac)",
                self.data.costs.redun_vac,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total unplanned down-time due to pumps, excl fixed 0.5% (years)",
                "(t_down)",
                t_down,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Vacuum unplanned unavailability",
                "(u_unplanned_vacuum)",
                u_unplanned_vacuum,
                "OP ",
            )
            po.oblnkl(self.outfile)

        return u_unplanned_vacuum

    def avail_st(self, output: bool):
        """Calculate the availability for a plant with a Spherical Tokamak.

        This routine calculates the availability of a plant by considering various
        factors such as the lifetime of different components,
        planned and unplanned unavailability, and maintenance cycles.

        Parameters
        ----------
        output : bool
            Indicates whether the output should be written to the output file or not.

        Notes
        -----
        - The method calculates the Displacements Per Atom (DPA)
            per Full Power Year (FPY) based on the fusion power.
        - It determines the lifetime of the first wall and blanket, divertor,
            and current drive.
        - It calculates the time for a maintenance cycle and the number of maintenance
            cycles over the plant's lifetime.
        - It computes the planned and unplanned unavailability of various components
            such as magnets, divertor, first wall and blanket,
            balance of plant, heating and current drive, and vacuum systems.
        - The total availability of the plant is then calculated considering
            both planned and unplanned unavailability.
        - The method also adjusts the lifetimes of components based on the
            calculated availability.
        - Finally, it calculates the capacity factor and operational time of the plant.

        If `output` is True, the method writes detailed availability information to the
        output file.
        - The method assumes certain constants and reference points for calculations.
        - The method modifies the lifetimes of components to account for the calculated
            availability.

        References
        ----------
        - T. Franke 2020,
        "The EU DEMO equatorial outboard limiter — Design and port integration concept"
          https://www.sciencedirect.com/science/article/pii/S0920379620301952#bib0075
        """
        dpa_fpy = _dpa_fpy(self.data.physics.p_fusion_total_mw)

        # Calculate blanket lifetime using neutron fluence model (ibkt_life=0)
        # or DEMO fusion power model (ibkt_life=1)
        if self.data.costs.ibkt_life == 0:
            self.data.fwbs.life_blkt_fpy = _blanket_lifetime_from_fluence(
                self.data.physics.pflux_fw_neutron_mw,
                self.data.costs.abktflnc,
                self.data.costs.life_plant,
            )
        else:
            self.data.fwbs.life_blkt_fpy = _blanket_lifetime_from_dpa(
                self.data.costs.life_dpa, dpa_fpy, self.data.costs.life_plant
            )  # DEMO

        # Divertor lifetime (years)
        self.data.costs.life_div_fpy = self.divertor_lifetime()

        # CP lifetime (years)
        self.data.costs.cplife = self.cp_lifetime()

        # Current drive lifetime (assumed equal to first wall and blanket lifetime)
        self.data.costs.life_hcd_fpy = self.data.fwbs.life_blkt_fpy

        (
            maint_cycle,
            n_cycles_main,
            n_centre_cols,
            u_planned,
            t_plant_operational_total_yrs,
        ) = _st_maintenance_cycling(
            self.data.fwbs.life_blkt_fpy,
            self.data.costs.life_div_fpy,
            self.data.costs.cplife,
            self.data.costs.life_hcd_fpy,
            self.data.costs.life_plant,
            self.data.costs.tmain,
        )

        # Operational time (years)
        self.data.costs.t_plant_operational_total_yrs = t_plant_operational_total_yrs

        if output:
            po.oheadr(self.outfile, "Plant Availability")

        # Un-planned unavailability

        # Magnets
        u_unplanned_magnets = self.calc_u_unplanned_magnets(output)

        # Divertor
        u_unplanned_div = self.calc_u_unplanned_divertor(output)

        # First wall and blanket
        u_unplanned_fwbs = self.calc_u_unplanned_fwbs(output)

        # Balance of plant
        u_unplanned_bop = self.calc_u_unplanned_bop(output)

        # Heating and current drive
        u_unplanned_hcd = self.calc_u_unplanned_hcd()

        # Vacuum systems

        # Number of redundant pumps
        self.data.costs.redun_vac = _redundant_pump_count(
            self.data.vacuum.n_vac_pumps_high, self.data.costs.redun_vacp
        )

        u_unplanned_vacuum = self.calc_u_unplanned_vacuum(output)

        # Total unplanned unavailability
        u_unplanned = _unplanned_unavailability_total(
            u_unplanned_magnets,
            u_unplanned_div,
            u_unplanned_fwbs,
            u_unplanned_bop,
            u_unplanned_hcd,
            u_unplanned_vacuum,
            self.data.costs.u_unplanned_cp,
        )

        # Total availability
        self.data.costs.f_t_plant_available = _plant_availability(u_planned, u_unplanned)

        # Modify lifetimes to take account of the availability
        if self.data.ife.ife != 1:
            # First wall / blanket
            if self.data.fwbs.life_blkt_fpy < self.data.costs.life_plant:
                self.data.fwbs.life_blkt_fpy = _availability_adjusted_lifetime(
                    self.data.fwbs.life_blkt_fpy,
                    self.data.costs.f_t_plant_available,
                    self.data.costs.life_plant,
                )
                self.data.costs.life_hcd_fpy = self.data.fwbs.life_blkt_fpy

            # Divertor
            if self.data.costs.life_div_fpy < self.data.costs.life_plant:
                self.data.costs.life_div_fpy = _availability_adjusted_lifetime(
                    self.data.costs.life_div_fpy,
                    self.data.costs.f_t_plant_available,
                    self.data.costs.life_plant,
                )

            # Centrepost
            if (
                self.data.physics.itart == 1
                and self.data.costs.cplife < self.data.costs.life_plant
            ):
                self.data.costs.cplife = _availability_adjusted_lifetime(
                    self.data.costs.cplife,
                    self.data.costs.f_t_plant_available,
                    self.data.costs.life_plant,
                )

        # Capacity factor
        self.data.costs.cpfact = _capacity_factor(
            self.data.costs.f_t_plant_available,
            self.data.times.t_plant_pulse_burn,
            self.data.times.t_plant_pulse_total,
        )

        if output:
            self.avail_st_output(
                maint_cycle, n_cycles_main, n_centre_cols, u_planned, u_unplanned
            )

    def avail_st_output(
        self, maint_cycle, n_cycles_main, n_centre_cols, u_planned, u_unplanned
    ):
        """Output for st availability model"""
        po.ocmmnt(self.outfile, "Plant Availability")
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Allowable blanket neutron fluence (MW-yr/m2)",
            "(abktflnc)",
            self.data.costs.abktflnc,
        )
        po.ovarre(
            self.outfile,
            "Allowable divertor heat fluence (MW-yr/m2)",
            "(adivflnc)",
            self.data.costs.adivflnc,
        )
        po.ovarre(
            self.outfile,
            "First wall / blanket lifetime (FPY)",
            "(life_blkt_fpy)",
            self.data.fwbs.life_blkt_fpy,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Divertor lifetime (FPY)",
            "(life_div_fpy)",
            self.data.costs.life_div_fpy,
            "OP ",
        )
        if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
            po.ovarre(
                self.outfile,
                "Max allowed fast neutron fluence on TF coil (n/m²)",
                "(flu_tf_neutron_fast_max)",
                self.data.constraints.flu_tf_neutron_fast_max,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Centrepost TF fast neutron flux (E > 0.1 MeV) (m^(-2).^(-1))",
                "(neut_flux_cp)",
                self.data.fwbs.neut_flux_cp,
                "OP ",
            )
        else:
            po.ovarre(
                self.outfile,
                "Allowable ST centrepost neutron fluence (MW-yr/m2)",
                "(cpstflnc)",
                self.data.costs.cpstflnc,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Average neutron wall load (MW/m2)",
                "(pflux_fw_neutron_mw)",
                self.data.physics.pflux_fw_neutron_mw,
                "OP ",
            )
        po.ovarre(
            self.outfile,
            "Centrepost lifetime (years)",
            "(cplife)",
            self.data.costs.cplife,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Maintenance time for replacing CP (years)",
            "(tmain)",
            self.data.costs.tmain,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Length of maintenance cycle (years)",
            "(maint_cycle)",
            maint_cycle,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Number of maintenance cycles over lifetime",
            "(n_cycles_main)",
            n_cycles_main,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Number of centre columns over lifetime",
            "(n_centre_cols)",
            n_centre_cols,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile, "Total planned unavailability", "(u_planned)", u_planned, "OP "
        )
        po.ovarre(
            self.outfile,
            "Total unplanned unavailability",
            "(u_unplanned)",
            u_unplanned,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total plant availability fraction",
            "(f_t_plant_available)",
            self.data.costs.f_t_plant_available,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Capacity factor: total lifetime elec. energy output / output power",
            "(cpfact)",
            self.data.costs.cpfact,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total DT operational time (years)",
            "(t_plant_operational_total_yrs)",
            self.data.costs.t_plant_operational_total_yrs,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total plant lifetime (years)",
            "(life_plant)",
            self.data.costs.life_plant,
            "OP",
        )

    def cp_lifetime(self):
        """Calculate Centrepost Lifetime

        This routine calculates the lifetime of the centrepost,
        either for superconducting or aluminium/resistive magnets.

        Returns
        -------
        float
            CP lifetime.
        """
        # SC magnets CP lifetime
        if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
            return _cp_lifetime_superconducting(
                self.data.costs.life_plant,
                self.data.constraints.flu_tf_neutron_fast_max,
                self.data.fwbs.neut_flux_cp,
            )

        # Aluminium/Copper magnets CP lifetime
        return _cp_lifetime_resistive(
            self.data.costs.cpstflnc,
            self.data.physics.pflux_fw_neutron_mw,
            self.data.costs.life_plant,
        )

    def divertor_lifetime(self):
        """Calculate Divertor Lifetime

        This routine calculates the lifetime of the divertor based on the
        allowable divertor heat fluence.

        Returns
        -------
        float
            Divertor lifetime.
        """
        # Divertor lifetime
        return _divertor_lifetime(
            self.data.costs.adivflnc,
            self.data.divertor.pflux_div_heat_load_mw,
            self.data.costs.life_plant,
        )
