"""Module to initialise variables relevant to stellarators."""

from __future__ import annotations

from typing import TYPE_CHECKING

from process.data_structure.pfcoil_variables import CSUseModel
from process.models.pulse import _no_burn, _plasma_present

if TYPE_CHECKING:
    from process.core.data_structure.base import DataStructure


def _plasma_present_time(
    t_plant_pulse_plasma_current_ramp_up: float,
    t_plant_pulse_fusion_ramp: float,
    t_plant_pulse_burn: float,
    t_plant_pulse_plasma_current_ramp_down: float,
) -> float:
    """Plant pulse time in which a plasma is present (s).

    Sum of the plasma current ramp-up, fusion ramp, burn, and plasma
    current ramp-down phase times, added in that order.

    Parameters
    ----------
    t_plant_pulse_plasma_current_ramp_up : float
        Plasma current ramp-up time [s].
    t_plant_pulse_fusion_ramp : float
        Time for plasma temperature and density rise to full values [s].
    t_plant_pulse_burn : float
        Flat-top burn time [s].
    t_plant_pulse_plasma_current_ramp_down : float
        Plasma current ramp-down time [s].

    Returns
    -------
    float
        Total plasma-present time [s]. Accepts Python or NumPy float
        scalars; the result type follows the usual promotion of the
        summed operands.
    """
    return _plasma_present(
        t_plant_pulse_plasma_current_ramp_up,
        t_plant_pulse_fusion_ramp,
        t_plant_pulse_burn,
        t_plant_pulse_plasma_current_ramp_down,
    )


def _no_burn_time(
    t_plant_pulse_coil_precharge: float,
    t_plant_pulse_plasma_current_ramp_up: float,
    t_plant_pulse_plasma_current_ramp_down: float,
    t_plant_pulse_dwell: float,
    t_plant_pulse_fusion_ramp: float,
) -> float:
    """Plant pulse time spent outside the burn phase (s).

    Sum of the coil precharge, plasma current ramp-up, plasma current
    ramp-down, dwell, and fusion ramp phase times, added in that order.

    Parameters
    ----------
    t_plant_pulse_coil_precharge : float
        Coil precharge time [s].
    t_plant_pulse_plasma_current_ramp_up : float
        Plasma current ramp-up time [s].
    t_plant_pulse_plasma_current_ramp_down : float
        Plasma current ramp-down time [s].
    t_plant_pulse_dwell : float
        Dwell time before the start of the next pulse [s].
    t_plant_pulse_fusion_ramp : float
        Time for plasma temperature and density rise to full values [s].

    Returns
    -------
    float
        Total no-burn time [s]. Accepts Python or NumPy float scalars;
        the result type follows the usual promotion of the summed
        operands.
    """
    return _no_burn(
        t_plant_pulse_coil_precharge,
        t_plant_pulse_plasma_current_ramp_up,
        t_plant_pulse_plasma_current_ramp_down,
        t_plant_pulse_dwell,
        t_plant_pulse_fusion_ramp,
    )


def _pulse_time_total(
    t_plant_pulse_coil_precharge: float,
    t_plant_pulse_plasma_current_ramp_up: float,
    t_plant_pulse_fusion_ramp: float,
    t_plant_pulse_burn: float,
    t_plant_pulse_plasma_current_ramp_down: float,
    t_plant_pulse_dwell: float,
) -> float:
    """Total plant pulse cycle time (s).

    Sum of the coil precharge, plasma current ramp-up, fusion ramp,
    burn, plasma current ramp-down, and dwell phase times, added in
    that order.

    Parameters
    ----------
    t_plant_pulse_coil_precharge : float
        Coil precharge time [s].
    t_plant_pulse_plasma_current_ramp_up : float
        Plasma current ramp-up time [s].
    t_plant_pulse_fusion_ramp : float
        Time for plasma temperature and density rise to full values [s].
    t_plant_pulse_burn : float
        Flat-top burn time [s].
    t_plant_pulse_plasma_current_ramp_down : float
        Plasma current ramp-down time [s].
    t_plant_pulse_dwell : float
        Dwell time before the start of the next pulse [s].

    Returns
    -------
    float
        Total plant pulse cycle time [s]. Accepts Python or NumPy float
        scalars; the result type follows the usual promotion of the
        summed operands.
    """
    return (
        t_plant_pulse_coil_precharge
        + t_plant_pulse_plasma_current_ramp_up
        + t_plant_pulse_fusion_ramp
        + t_plant_pulse_burn
        + t_plant_pulse_plasma_current_ramp_down
        + t_plant_pulse_dwell
    )


def st_init(data: DataStructure):
    """Routine to initialise the variables relevant to stellarators

    This routine initialises the variables relevant to stellarators.
    Many of these may override the values set in routine

    """
    data.numerics.boundu[0] = 40.0  # allow higher aspect ratio

    # These lines switch off tokamak specifics (solenoid, pf coils, pulses etc.).
    # Are they still up to date? (26/07/22 JL)

    # Build quantities

    data.build.dr_cs = 0.0
    data.build.i_cs_use = CSUseModel.NO_CENTRAL_SOLENOID
    data.pf_coil.f_z_cs_tf_internal = 0.0
    data.build.dr_cs_tf_gap = 0.0
    data.build.f_dr_tf_outboard_inboard = 1.0

    #  Physics quantities

    data.physics.i_plasma_pedestal = 0
    data.physics.beta_norm_max = 0.0
    data.physics.kappa95 = 1.0
    data.physics.triang = 0.0
    data.physics.q95 = 1.03

    #  Turn off current drive

    data.current_drive.i_hcd_calculations = 0

    #  Times for different phases

    data.times.t_plant_pulse_coil_precharge = 0.0
    data.times.t_plant_pulse_plasma_current_ramp_up = 0.0
    data.times.t_plant_pulse_burn = 3.15576e7  # one year
    data.times.t_plant_pulse_plasma_current_ramp_down = 0.0
    data.times.t_plant_pulse_plasma_present = _plasma_present_time(
        data.times.t_plant_pulse_plasma_current_ramp_up,
        data.times.t_plant_pulse_fusion_ramp,
        data.times.t_plant_pulse_burn,
        data.times.t_plant_pulse_plasma_current_ramp_down,
    )
    data.times.t_plant_pulse_no_burn = _no_burn_time(
        data.times.t_plant_pulse_coil_precharge,
        data.times.t_plant_pulse_plasma_current_ramp_up,
        data.times.t_plant_pulse_plasma_current_ramp_down,
        data.times.t_plant_pulse_dwell,
        data.times.t_plant_pulse_fusion_ramp,
    )
    data.times.t_plant_pulse_total = _pulse_time_total(
        data.times.t_plant_pulse_coil_precharge,
        data.times.t_plant_pulse_plasma_current_ramp_up,
        data.times.t_plant_pulse_fusion_ramp,
        data.times.t_plant_pulse_burn,
        data.times.t_plant_pulse_plasma_current_ramp_down,
        data.times.t_plant_pulse_dwell,
    )
