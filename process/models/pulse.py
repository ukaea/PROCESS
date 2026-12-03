"""Module containing the Pulse class for pulsed reactor calculations."""

import logging
from dataclasses import dataclass, fields
from typing import ClassVar

from process.core import constants
from process.core import process_output as po
from process.core.model import Model
from process.data_structure.pfcoil_variables import PFConductorModel

logger = logging.getLogger(__name__)


def _plasma_present(
    ramp_up: float, fusion_ramp: float, burn: float, ramp_down: float
) -> float:
    """Return the time with plasma present (s)."""
    return ramp_up + fusion_ramp + burn + ramp_down


def _no_burn(
    precharge: float, ramp_up: float, ramp_down: float, dwell: float, fusion_ramp: float
) -> float:
    """Return the time outside the burn phase (s)."""
    return precharge + ramp_up + ramp_down + dwell + fusion_ramp


def _total_pulse_time(no_burn: float, burn: float) -> float:
    """Return the time including the burn phase (s)."""
    return no_burn + burn


def _total_pulse_cumulative(
    precharge: float,
    ramp_up: float,
    fusion_ramp: float,
    burn: float,
    ramp_down: float,
    dwell: float,
) -> tuple[float, float, float, float, float, float, float]:
    """Return the seven cumulative phase boundaries (s)."""
    t0 = 0.0
    t1 = t0 + precharge
    t2 = t1 + ramp_up
    t3 = t2 + fusion_ramp
    t4 = t3 + burn
    t5 = t4 + ramp_down
    t6 = t5 + dwell
    return (t0, t1, t2, t3, t4, t5, t6)


def _n_pf_active_points_intervals(n_pf_active_points_total: int) -> int:
    """Return the number of intervals between PF-active timing points."""
    return int(n_pf_active_points_total - 1)


@dataclass(frozen=True, slots=True)
class PulseTimings:
    """Dataclass to hold the timing parameters for a pulsed reactor."""

    t_plant_pulse_coil_precharge: float
    """Time for coil precharge (s)"""
    t_plant_pulse_plasma_current_ramp_up: float
    """Time for plasma current ramp-up (s)"""
    t_plant_pulse_fusion_ramp: float
    """Time for fusion ramp (s)"""
    t_plant_pulse_burn: float
    """Time for burn (s)"""
    t_plant_pulse_plasma_current_ramp_down: float
    """Time for plasma current ramp-down (s)"""
    t_plant_pulse_dwell: float
    """Time for dwell (s)"""

    POINT_ABBREVIATIONS: ClassVar[tuple[str, ...]] = (
        "BOP",
        "EOR",
        "BOF",
        "EOF",
        "EOP",
        "Dwell",
    )

    POINT_LABELS: ClassVar[tuple[str, ...]] = (
        "Coil precharge",
        "$I_{\\text{p}}$ Ramp-Up",
        "Fusion ramp",
        "Burn",
        "$I_{\\text{p}}$ ramp-down",
        "Dwell",
    )

    def __post_init__(self) -> None:
        """Validate class metadata against the timing fields.

        Raises
        ------
        ValueError
            If the number of point labels or abbreviations does not match the number
            of timing fields.
        """
        n_timing_fields = len(fields(self))
        if len(self.POINT_LABELS) != n_timing_fields:
            raise ValueError(
                "PulseTimings.POINT_LABELS must contain exactly "
                f"{n_timing_fields} entries; got {len(self.POINT_LABELS)}."
            )
        if len(self.POINT_ABBREVIATIONS) != n_timing_fields:
            raise ValueError(
                "PulseTimings.POINT_ABBREVIATIONS must contain exactly "
                f"{n_timing_fields} entries; got {len(self.POINT_ABBREVIATIONS)}."
            )

    @property
    def plasma_present(self) -> float:
        """Calculate the total time during which plasma is present in the reactor."""
        return _plasma_present(
            self.t_plant_pulse_plasma_current_ramp_up,
            self.t_plant_pulse_fusion_ramp,
            self.t_plant_pulse_burn,
            self.t_plant_pulse_plasma_current_ramp_down,
        )

    @property
    def no_burn(self) -> float:
        """Calculate the total time excluding the burn phase."""
        return _no_burn(
            self.t_plant_pulse_coil_precharge,
            self.t_plant_pulse_plasma_current_ramp_up,
            self.t_plant_pulse_plasma_current_ramp_down,
            self.t_plant_pulse_dwell,
            self.t_plant_pulse_fusion_ramp,
        )

    @property
    def total(self) -> float:
        """Calculate the total time including the burn phase."""
        return _total_pulse_time(self.no_burn, self.t_plant_pulse_burn)

    @property
    def total_pulse_cumulative(
        self,
    ) -> tuple[float, float, float, float, float, float, float]:
        """Calculate the cumulative timing points for all pulse phases."""
        return _total_pulse_cumulative(
            self.t_plant_pulse_coil_precharge,
            self.t_plant_pulse_plasma_current_ramp_up,
            self.t_plant_pulse_fusion_ramp,
            self.t_plant_pulse_burn,
            self.t_plant_pulse_plasma_current_ramp_down,
            self.t_plant_pulse_dwell,
        )

    @property
    def n_pulse_points_total(self) -> int:
        """Calculate the total number of timing points for all pulse phases."""
        return len(self.total_pulse_cumulative)

    @property
    def pf_active_cumulative(self) -> tuple[float, float, float, float, float, float]:
        """Calculate the cumulative timing points for PF coil active phases."""
        return self.total_pulse_cumulative[:-1]  # Exclude the last point (dwell)

    @property
    def n_pf_active_points_total(self) -> int:
        """Calculate the total number of timing points for PF coil active phases."""
        return len(self.pf_active_cumulative)

    @property
    def n_pf_active_points_intervals(self) -> int:
        """Calculate the total number of timing intervals for PF coil active phases."""
        return _n_pf_active_points_intervals(self.n_pf_active_points_total)


def _cs_resistance(p_cs_resistive_flat_top: float, c_pf_cs_coil_peak_ma: float) -> float:
    """Return the resistive CS winding resistance (ohm) from power and current."""
    return p_cs_resistive_flat_top / (1.0e6 * c_pf_cs_coil_peak_ma) ** 2


def _pf_bus_length(rmajor: float) -> float:
    """Return the bus length (m) using the parameters from routine PFPWR."""
    return 8.0e0 * rmajor + 140.0e0


def _pf_bus_area(c_pf_coil_turn_peak_input: float) -> float:
    """Return the bus cross-sectional area (cm²) from peak turn current."""
    return abs(c_pf_coil_turn_peak_input) / 100.0e0


def _pf_bus_resistance(rhopfbus: float, pfbusl: float, albusa: float) -> float:
    """Return the CS bus resistance (ohm), including the power supply."""
    # The former factor of 1.5 is included in rhopfbus.
    return rhopfbus * pfbusl / (albusa / 10000)


def _cs_source_voltage(vpfskv: float) -> float:
    """Return the CS power source emf in volts rather than kilovolts."""
    return vpfskv * 1.0e3


def _max_plasma_current_rate(plasma_current: float) -> float:
    """Return the maximum rate of change of plasma current (A/s)."""
    # The rate depends on plasma current (formerly a constant 0.5e6 A/s).
    return 0.0455e0 * plasma_current


def _ramp_up_numerator(loh: float, ioht1: float, ioht2: float) -> float:
    """Return the self-inductance times the change in CS turn current."""
    return loh * (ioht2 - ioht1)


def _cs_series_resistance(r: float, n_pf_coil_turns: float, rho: float) -> float:
    """Return the combined CS winding and bus resistance (ohm)."""
    # The bus resistance does not depend on the number of turns.
    return r * n_pf_coil_turns + rho


def _tohswg_kernel(
    ramp_numerator: float,
    ioht2: float,
    series_resistance: float,
    v: float,
    m: float,
    ipdot: float,
) -> float:
    """Return the minimum plasma current ramp-up time (s)."""
    return ramp_numerator / (ioht2 * series_resistance - v + m * ipdot)


def _burn_time(
    vs_cs_pf_total_burn: float,
    v_plasma_loop_burn: float,
    t_plant_pulse_fusion_ramp: float,
) -> float:
    """Return burn time (s) from available volt-seconds, voltage and fusion ramp."""
    return (abs(vs_cs_pf_total_burn) / v_plasma_loop_burn) - t_plant_pulse_fusion_ramp


class Pulse(Model):
    """Class containing pulsed reactor calculations"""

    def __init__(self):
        self.outfile = constants.NOUT

    def output(self):
        """Write the results to the main output file (OUT.DAT)."""
        self.run(output=True)

    def run(self, output: bool = False):
        """Caller for the pulsed reactor model

        This calls the routines relevant to a pulsed reactor scenario.
        Work File Notes F/MPE/MOD/CAG/PROCESS/PULSE

        Parameters
        ----------
        output :
            indicate whether output should be written to the output file, or not
        """
        if self.data.pulse.i_pulsed_plant == 1:
            self.tohswg(output=output)

            #  Burn time calculation

            self.data.times.t_plant_pulse_burn = self.calculate_burn_time(
                vs_cs_pf_total_burn=self.data.pf_coil.vs_cs_pf_total_burn,
                v_plasma_loop_burn=self.data.physics.v_plasma_loop_burn,
                t_plant_pulse_fusion_ramp=self.data.times.t_plant_pulse_fusion_ramp,
            )

    def tohswg(self, output: bool):
        """Calculate the plasma current ramp-up time for a pulsed reactor.

        Work File Notes: F/MPE/MOD/CAG/PROCESS/PULSE/0013 and F/PL/PJK/PROCESS/CODE/050.

        Parameters
        ----------
        output :
            indicate whether output should be written to the output file, or not
        """
        if self.data.pulse.i_pulsed_plant != 1:
            return

        # CS current per turn at the beginning of pulse and start of flat-top (A/turn).
        ioht1 = self.data.pf_coil.c_pf_coil_turn[self.data.pf_coil.n_cs_pf_coils - 1, 1]
        ioht2 = self.data.pf_coil.c_pf_coil_turn[self.data.pf_coil.n_cs_pf_coils - 1, 2]

        if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            r = 0.0e0
        else:
            r = _cs_resistance(
                self.data.pf_coil.p_cs_resistive_flat_top,
                self.data.pf_coil.c_pf_cs_coils_peak_ma[
                    self.data.pf_coil.n_cs_pf_coils - 1
                ],
            )

        pfbusl = _pf_bus_length(self.data.physics.rmajor)
        albusa = _pf_bus_area(
            self.data.pf_coil.c_pf_coil_turn_peak_input[
                self.data.pf_coil.n_cs_pf_coils - 1
            ]
        )
        rho = _pf_bus_resistance(self.data.pf_coil.rhopfbus, pfbusl, albusa)
        v = _cs_source_voltage(self.data.pf_power.vpfskv)

        # Mutual inductance between CS and plasma (H).
        m = self.data.pf_coil.ind_pf_cs_plasma_mutual[
            self.data.pf_coil.n_cs_pf_coils - 1,
            self.data.pf_coil.n_pf_cs_plasma_circuits - 1,
        ]

        # CS self-inductance (H).
        loh = self.data.pf_coil.ind_pf_cs_plasma_mutual[
            self.data.pf_coil.n_cs_pf_coils - 1, self.data.pf_coil.n_cs_pf_coils - 1
        ]

        ipdot = _max_plasma_current_rate(self.data.physics.plasma_current)
        ramp_numerator = _ramp_up_numerator(loh, ioht1, ioht2)
        series_resistance = _cs_series_resistance(
            r,
            self.data.pf_coil.n_pf_coil_turns[self.data.pf_coil.n_cs_pf_coils - 1],
            rho,
        )
        self.data.constraints.t_current_ramp_up_min = _tohswg_kernel(
            ramp_numerator, ioht2, series_resistance, v, m, ipdot
        )

        if output == 1 and self.data.numerics.active_constraints[40]:
            self._output_ramp_up_time()

    def _output_ramp_up_time(self) -> None:
        """Write the central solenoid ramp-up record."""
        po.osubhd(self.outfile, "Central solenoid considerations:")
        po.ovarre(
            self.outfile,
            "Minimum plasma current ramp-up time (s)",
            "(t_current_ramp_up_min)",
            self.data.constraints.t_current_ramp_up_min,
        )

    @staticmethod
    def calculate_burn_time(
        vs_cs_pf_total_burn: float,
        v_plasma_loop_burn: float,
        t_plant_pulse_fusion_ramp: float,
    ) -> float:
        """Calculate the burn time for a pulsed reactor.

        This routine computes the burn time for a pulsed reactor scenario,
        based on the total Vs available in the CS and PF coils and the
        plasma loop voltage during burn. It also checks for negative burn time
        and reports an error if encountered.

        Parameters
        ----------
        vs_cs_pf_total_burn : float
            Total volt-seconds in CS and PF coils available for burn (V·s)
        v_plasma_loop_burn : float
            Plasma loop voltage during burn (V)
        t_plant_pulse_fusion_ramp : float
            Time for fusion ramp (s)

        Returns
        -------
        float
            Calculated burn time (s)
        """
        t_plant_pulse_burn = _burn_time(
            vs_cs_pf_total_burn, v_plasma_loop_burn, t_plant_pulse_fusion_ramp
        )

        if t_plant_pulse_burn < 0.0e0:
            logger.error(
                "Negative burn time available; reduce t_plant_pulse_fusion_ramp or "
                "raise PF coil V-s capability. t_plant_pulse_burn=%s, "
                "vs_cs_pf_total_burn=%s, v_plasma_loop_burn=%s, "
                "t_plant_pulse_fusion_ramp=%s",
                t_plant_pulse_burn,
                vs_cs_pf_total_burn,
                v_plasma_loop_burn,
                t_plant_pulse_fusion_ramp,
            )

        return t_plant_pulse_burn
