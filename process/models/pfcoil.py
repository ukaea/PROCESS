"""Module containing PF coil and CS coil models."""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from enum import IntEnum, unique
from typing import TYPE_CHECKING

import numba
import numpy as np
from scipy import optimize
from scipy.linalg import svd
from scipy.special import ellipe, ellipk
from tabulate import tabulate

from process.core import constants
from process.core import process_output as op
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.pfcoil_variables import (
    N_PF_COILS_IN_GROUP_MAX,
    N_PF_FIELD_CONSTRAINT_POINTS_MAX,
    N_PF_GROUPS_MAX,
    NFIXMX,
    NGC2,
    CSUseModel,
    PFConductorModel,
)
from process.models import superconductors
from process.models.engineering.materials import (
    calculate_tresca_stress,
    calculate_von_mises_stress,
)
from process.models.pulse import PulseTimings
from process.models.superconductors import SuperconductorMaterial, SuperconductorModel
from process.models.superconductors import (
    cable_critical_current_density as j_crit_cable_frac,
)
from process.models.tfcoil.base import TFCoilShapeModel

if TYPE_CHECKING:
    from process.core.data_structure.base import DataStructure

logger = logging.getLogger(__name__)


N_CS_STRESS_PROFILE_POINTS = 20


@unique
class PFLocationTypes(IntEnum):
    """Enum for PF coil location types."""

    ABOVE_CS = 1
    """PF coil is stacked on top of the Central Solenoid"""

    ABOVE_TF = 2
    """PF coil is stacked on top of the TF coil"""

    OUTSIDE_TF = 3
    """PF coil is placed outside of the TF coil"""

    GENERALLY_PLACED = 4
    """PF coil is generally placed"""


def _pf_above_cs_radius(r_cs_middle: float, dr_pf_cs_middle_offset: float) -> float:
    """Return the PF radius (m) at the specified offset from the CS centre."""
    return r_cs_middle + dr_pf_cs_middle_offset


def _pf_above_cs_height(
    z_tf_inside_half: float, dr_tf_inboard: float, z_cs_coil_upper: float, sign: float
) -> float:
    """Return the signed height (m) of a PF coil stacked above the CS."""
    return sign * (
        z_cs_coil_upper
        + 0.1e0
        + 0.5e0 * ((z_tf_inside_half - z_cs_coil_upper) + dr_tf_inboard + 0.1e0)
    )


def _pf_above_tf_radius(
    rmajor: float, rpf2: float, triang: float, rminor: float
) -> float:
    """Return the radius (m) of a PF coil above the TF coil."""
    return rmajor + rpf2 * triang * rminor


def _pf_above_tf_height(z_tf_top: float) -> float:
    """Return the PF height (m) above the upper TF leg."""
    return z_tf_top + 0.86e0


def _pf_below_tf_height(z_tf_top: float, dz_tf_upper_lower_midplane: float) -> float:
    """Return the PF height (m) below the lower TF leg."""
    return -1.0e0 * (z_tf_top - dz_tf_upper_lower_midplane + 0.86e0)


def _pf_st_height(z_tf_inside_half: float, z_reference: float, sign: float) -> float:
    """Return the signed PF height (m) relative to the TF bore."""
    return (z_tf_inside_half - z_reference) * sign


def _pf_reference_height(rminor: float, z_reference: float, sign: float) -> float:
    """Return the signed PF height (m) as a multiple of minor radius."""
    return rminor * z_reference * sign


def _pf_reference_radius(rminor: float, r_reference: float, rmajor: float) -> float:
    """Return the PF radius (m) relative to the plasma centre."""
    return rminor * r_reference + rmajor


def _pf_tf_curve_radius(r_midplane: float, z_coil: float) -> float:
    """Return the radius (m) of a PF coil following the TF curve."""
    return math.sqrt(r_midplane**2 - z_coil**2)


def _required_vertical_field(
    plasma_current: float,
    rmajor: float,
    aspect: float,
    beta_poloidal_vol_avg: float,
    ind_plasma_internal_norm: float,
) -> float:
    """Calculate the equilibrium vertical field required at the plasma (T)."""
    return (
        -1.0e-7
        * plasma_current
        / rmajor
        * (
            math.log(8.0e0 * aspect)
            + beta_poloidal_vol_avg
            + (ind_plasma_internal_norm / 2.0e0)
            - 1.5e0
        )
    )


def _solve_pf_group_currents(
    n_pf_groups_max: int,
    n_pf_coil_groups: int,
    nrws: int,
    gmat: np.ndarray,
    bvec: np.ndarray,
) -> np.ndarray:
    """Solve the field constraints by SVD for the group currents (A)."""
    cur_pf_group_equilibrium = np.zeros(n_pf_groups_max)
    work2 = np.zeros(n_pf_groups_max)

    umat, sigma, vmat = svd(gmat)

    for i in range(n_pf_coil_groups):
        work2[i] = 0.0e0
        for j in range(nrws):
            work2[i] += umat[j, i] * bvec[j]

    # Compute currents
    for i in range(n_pf_coil_groups):
        zvec = 0.0e0
        for j in range(n_pf_coil_groups):
            if sigma[j] > 1.0e-10:
                zvec = work2[j] / sigma[j]

            cur_pf_group_equilibrium[i] += vmat[j, i] * zvec

    return cur_pf_group_equilibrium


class PFCoil(Model):
    """Calculate poloidal field coil system parameters."""

    def __init__(self, cs_fatigue, cs_coil):
        """Initialise Fortran module variables."""
        self.outfile = constants.NOUT  # output file unit
        self.mfile = constants.MFILE  # mfile file unit
        self.cs_fatigue = cs_fatigue
        self.cs_coil = cs_coil

    def run(self):
        """Run the PF coil model."""
        self.pfcoil()

        # Poloidal field coil inductance calculation
        self.induct(False)

        # Volt-second capability of PF coil set
        self.vsec()

    def output(self):
        """Output results to output file."""
        self.cs_coil.output_cs_structure()
        self.outpf()
        self.outvolt()
        self.output_induct()

    def output_induct(self):
        """Output poloidal field coil inductance calculation."""
        self.induct(True)

    def pfcoil(self):
        """Routine to perform calculations for the PF and Central Solenoid coils.

        This subroutine performs the calculations for the PF and
        Central Solenoid coils, to determine their size, location, current waveforms,
        stresses etc.

        Raises
        ------
        ProcessValueError
            If there are errors with PF coils.
            See individual ProcessValueError instances for more details.
        """
        lrow1 = 2 * N_PF_FIELD_CONSTRAINT_POINTS_MAX + N_PF_GROUPS_MAX
        lcol1 = N_PF_GROUPS_MAX

        pcls0 = np.zeros(N_PF_GROUPS_MAX, dtype=int)
        ncls0 = np.zeros(N_PF_GROUPS_MAX + 2, dtype=int)

        rcls0, zcls0 = np.zeros((2, N_PF_GROUPS_MAX, N_PF_COILS_IN_GROUP_MAX), order="F")
        brin, bzin, rpts, zpts = np.zeros((4, N_PF_FIELD_CONSTRAINT_POINTS_MAX))
        bfix, bvec = np.zeros((2, lrow1))
        gmat, _, _ = np.zeros((3, lrow1, lcol1), order="F")
        aturn = np.zeros(NGC2)

        # Toggle switch for i_pf_location()=2 coils above/below midplane
        top_bottom = 1

        # Set up the number of PF coils including the Central Solenoid (n_cs_pf_coils),
        # and the number of PF circuits including the plasma (n_pf_cs_plasma_circuits)
        if self.data.pf_coil.n_pf_coil_groups > N_PF_GROUPS_MAX:
            raise ProcessValueError(
                "n_pf_coil_groups is larger than n_pf_groups_max",
                n_pf_coil_groups=self.data.pf_coil.n_pf_coil_groups,
                n_pf_groups_max=N_PF_GROUPS_MAX,
            )

        # Total the number of PF coils in all groups, and check that none
        # exceeds the limit
        self.data.pf_coil.n_cs_pf_coils = 0
        for i in range(self.data.pf_coil.n_pf_coil_groups):
            if self.data.pf_coil.n_pf_coils_in_group[i] > N_PF_COILS_IN_GROUP_MAX:
                raise ProcessValueError(
                    "PFCOIL: Too many coils in a PF coil group",
                    i=i,
                    n_pf_coils_in_group=self.data.pf_coil.n_pf_coils_in_group[i],
                    n_pf_coils_in_group_max=N_PF_COILS_IN_GROUP_MAX,
                )

            self.data.pf_coil.n_cs_pf_coils += self.data.pf_coil.n_pf_coils_in_group[i]

        # Add one if an Central Solenoid is present, and make an extra group
        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            self.data.pf_coil.n_cs_pf_coils += 1
            self.data.pf_coil.n_pf_coils_in_group[self.data.pf_coil.n_pf_coil_groups] = 1

        # Add one for the plasma
        self.data.pf_coil.n_pf_cs_plasma_circuits = self.data.pf_coil.n_cs_pf_coils + 1

        # Overall current density in the Central Solenoid at beginning of pulse
        self.data.pf_coil.j_cs_pulse_start = (
            self.data.pf_coil.j_cs_flat_top_end
            * self.data.pf_coil.f_j_cs_start_pulse_end_flat_top
        )

        # Set up call to MHD scaling routine for coil currents.
        # First break up Central Solenoid solenoid into 'filaments'

        cs_geometry = _cs_geometry(
            z_tf_inside_half=self.data.build.z_tf_inside_half,
            f_z_cs_tf_internal=self.data.pf_coil.f_z_cs_tf_internal,
            dr_cs=self.data.build.dr_cs,
            dr_cs_bore=self.data.build.dr_cs_bore,
        )

        self.data.pf_coil.z_cs_upper = self.data.pf_coil.z_pf_coil_upper[
            self.data.pf_coil.n_cs_pf_coils - 1
        ] = cs_geometry.z_cs_coil_upper
        self.data.pf_coil.z_cs_lower = self.data.pf_coil.z_pf_coil_lower[
            self.data.pf_coil.n_cs_pf_coils - 1
        ] = cs_geometry.z_cs_coil_lower
        self.data.pf_coil.r_pf_coil_middle[self.data.pf_coil.n_cs_pf_coils - 1] = (
            cs_geometry.r_cs_coil_middle
        )
        self.data.pf_coil.r_cs_middle = cs_geometry.r_cs_middle
        self.data.pf_coil.z_cs_middle = self.data.pf_coil.z_pf_coil_middle[
            self.data.pf_coil.n_cs_pf_coils - 1
        ] = cs_geometry.z_cs_coil_middle
        self.data.pf_coil.r_cs_outer = self.data.pf_coil.r_pf_coil_outer[
            self.data.pf_coil.n_cs_pf_coils - 1
        ] = cs_geometry.r_cs_coil_outer
        self.data.pf_coil.r_cs_inner = self.data.pf_coil.r_pf_coil_inner[
            self.data.pf_coil.n_cs_pf_coils - 1
        ] = cs_geometry.r_cs_coil_inner
        self.data.pf_coil.dz_cs_full = cs_geometry.dz_cs_full
        self.data.pf_coil.dr_cs_full = cs_geometry.dr_cs_full

        # n_cs_current_filaments_total is the total no of filaments into which the
        # Central Solenoid is split,
        # if present
        if CSUseModel(self.data.build.i_cs_use) == CSUseModel.NO_CENTRAL_SOLENOID:
            self.data.pf_coil.n_cs_current_filaments_total = 0
            c_cs_flat_top_end = 0.0e0
        else:
            self.data.pf_coil.n_cs_current_filaments_total = (
                2 * self.data.pf_coil.n_cs_current_filaments
            )

            # total Central Solenoid current at EOF
            c_cs_flat_top_end = -(
                self.data.pf_coil.a_cs_poloidal * self.data.pf_coil.j_cs_flat_top_end
            )

            if self.data.pf_coil.n_cs_current_filaments_total > NFIXMX:
                raise ProcessValueError(
                    "Too many filaments n_cs_current_filaments_total representing the "
                    "OH coil",
                    n_cs_current_filaments_total=self.data.pf_coil.n_cs_current_filaments_total,
                    nfixmx=NFIXMX,
                )

            # Symmetric up/down Central Solenoid :
            # Find (R,Z) and current of each filament at BOP

            (
                self.data.pf_coil.r_pf_cs_current_filaments,
                self.data.pf_coil.z_pf_cs_current_filaments,
                self.data.pf_coil.c_pf_cs_current_filaments,
            ) = _cs_filaments(
                n_cs_current_filaments=self.data.pf_coil.n_cs_current_filaments,
                r_cs_middle=self.data.pf_coil.r_cs_middle,
                z_cs_inside_half=self.data.pf_coil.dz_cs_full / 2,
                c_cs_flat_top_end=c_cs_flat_top_end,
                f_j_cs_start_pulse_end_flat_top=self.data.pf_coil.f_j_cs_start_pulse_end_flat_top,
                n_cs_current_filaments_total=self.data.pf_coil.n_cs_current_filaments_total,
            )

        # Scale PF coil locations
        self.data.pf_coil.r_pf_outside_tf_midplane = (
            self.data.superconducting_tfcoil.r_tf_outboard_out
            + self.data.pf_coil.dr_pf_tf_outboard_out_offset
        )

        # Place the PF coils:

        # N.B. Problems here if coil=n_pf_coils_in_group(group) is greater than 2.
        for group in range(self.data.pf_coil.n_pf_coil_groups):
            match self.data.pf_coil.i_pf_location[group]:
                case PFLocationTypes.ABOVE_CS:
                    # PF coil is stacked on top of the Central Solenoid
                    # Use a helper function to compute r_pf_coil_middle_group_array and
                    # z_pf_coil_middle_group_array arrays for this group

                    r_pf_coil_middle_group_array, z_pf_coil_middle_group_array = (
                        self.place_pf_above_cs(
                            n_pf_coils_in_group=self.data.pf_coil.n_pf_coils_in_group,
                            n_pf_group=group,
                            r_cs_middle=self.data.pf_coil.r_cs_middle,
                            dr_pf_cs_middle_offset=self.data.pf_coil.dr_pf_cs_middle_offset,
                            z_tf_inside_half=self.data.build.z_tf_inside_half,
                            dr_tf_inboard=self.data.build.dr_tf_inboard,
                            z_cs_coil_upper=self.data.pf_coil.dz_cs_full / 2,
                        )
                    )
                    for coil in range(self.data.pf_coil.n_pf_coils_in_group[group]):
                        self.data.pf_coil.r_pf_coil_middle_group_array[group, coil] = (
                            r_pf_coil_middle_group_array[group, coil]
                        )
                        self.data.pf_coil.z_pf_coil_middle_group_array[group, coil] = (
                            z_pf_coil_middle_group_array[group, coil]
                        )

                case PFLocationTypes.ABOVE_TF:
                    # PF coil is on top of the TF coil
                    (
                        r_pf_coil_middle_group_array,
                        z_pf_coil_middle_group_array,
                        top_bottom,
                    ) = self.place_pf_above_tf(
                        n_pf_coils_in_group=self.data.pf_coil.n_pf_coils_in_group,
                        n_pf_group=group,
                        rmajor=self.data.physics.rmajor,
                        triang=self.data.physics.triang,
                        rminor=self.data.physics.rminor,
                        itart=self.data.physics.itart,
                        itartpf=self.data.physics.itartpf,
                        z_tf_inside_half=self.data.build.z_tf_inside_half,
                        dz_tf_upper_lower_midplane=self.data.build.dz_tf_upper_lower_midplane,
                        z_tf_top=self.data.build.z_tf_top,
                        top_bottom=top_bottom,
                        rpf2=self.data.pf_coil.rpf2,
                        zref=self.data.pf_coil.zref,
                    )

                    for coil in range(self.data.pf_coil.n_pf_coils_in_group[group]):
                        self.data.pf_coil.r_pf_coil_middle_group_array[group, coil] = (
                            r_pf_coil_middle_group_array[group, coil]
                        )
                        self.data.pf_coil.z_pf_coil_middle_group_array[group, coil] = (
                            z_pf_coil_middle_group_array[group, coil]
                        )

                case PFLocationTypes.OUTSIDE_TF:
                    # PF coil is radially outside the TF coil
                    (r_pf_coil_middle_group_array, z_pf_coil_middle_group_array) = (
                        self.place_pf_outside_tf(
                            n_pf_coils_in_group=self.data.pf_coil.n_pf_coils_in_group,
                            n_pf_group=group,
                            rminor=self.data.physics.rminor,
                            zref=self.data.pf_coil.zref,
                            i_tf_shape=self.data.tfcoil.i_tf_shape,
                            i_r_pf_outside_tf_placement=self.data.pf_coil.i_r_pf_outside_tf_placement,
                            r_pf_outside_tf_midplane=self.data.pf_coil.r_pf_outside_tf_midplane,
                        )
                    )

                    for coil in range(self.data.pf_coil.n_pf_coils_in_group[group]):
                        self.data.pf_coil.r_pf_coil_middle_group_array[group, coil] = (
                            r_pf_coil_middle_group_array[group, coil]
                        )
                        self.data.pf_coil.z_pf_coil_middle_group_array[group, coil] = (
                            z_pf_coil_middle_group_array[group, coil]
                        )

                case PFLocationTypes.GENERALLY_PLACED:
                    (r_pf_coil_middle_group_array, z_pf_coil_middle_group_array) = (
                        self.place_pf_generally(
                            n_pf_coils_in_group=self.data.pf_coil.n_pf_coils_in_group,
                            n_pf_group=group,
                            rminor=self.data.physics.rminor,
                            rmajor=self.data.physics.rmajor,
                            zref=self.data.pf_coil.zref,
                            rref=self.data.pf_coil.rref,
                        )
                    )

                    for coil in range(self.data.pf_coil.n_pf_coils_in_group[group]):
                        self.data.pf_coil.r_pf_coil_middle_group_array[group, coil] = (
                            r_pf_coil_middle_group_array[group, coil]
                        )
                        self.data.pf_coil.z_pf_coil_middle_group_array[group, coil] = (
                            z_pf_coil_middle_group_array[group, coil]
                        )

                case _:
                    raise ProcessValueError(
                        "Illegal i_pf_location value",
                        group=group,
                        i_pf_location=self.data.pf_coil.i_pf_location[group],
                    )

        # Allocate current to the PF coils:
        # "Flux swing coils" participate in cancellation of the CS
        # field during a flux swing. "Equilibrium coils" are varied
        # to create the equilibrium field, targeting the correct
        # vertical field
        # As implemented, all coils are flux swing coils
        # As implemented, Location 3 and 4 coils are equilibrium
        # coils.

        # Flux swing coils:
        if self.data.pf_coil.j_cs_pulse_start != 0.0e0:  # noqa: RUF069
            # Find currents for plasma initiation to null field across plasma
            npts = 32  # Number of test points across plasma midplane
            if npts > N_PF_FIELD_CONSTRAINT_POINTS_MAX:
                raise ProcessValueError(
                    "Too many test points npts across plasma midplane",
                    npts=npts,
                    N_PF_FIELD_CONSTRAINT_POINTS_MAX=N_PF_FIELD_CONSTRAINT_POINTS_MAX,
                )

            # Position and B-field at each test point
            drpt = 2.0e0 * self.data.physics.rminor / (npts - 1)
            rpt0 = self.data.physics.rmajor - self.data.physics.rminor

            for i in range(npts):
                rpts[i] = rpt0 + (i) * drpt
                zpts[i] = 0.0e0
                brin[i] = 0.0e0
                bzin[i] = 0.0e0

                # Calculate currents in coils to produce the given field
            (
                self.data.pf_coil.ssq0,
                self.data.pf_coil.cur_pf_group_flux_swing_cancellation,
            ) = self.efc(
                npts,
                rpts,
                zpts,
                brin,
                bzin,
                self.data.pf_coil.n_cs_current_filaments_total,
                self.data.pf_coil.r_pf_cs_current_filaments,
                self.data.pf_coil.z_pf_cs_current_filaments,
                self.data.pf_coil.c_pf_cs_current_filaments,
                self.data.pf_coil.n_pf_coil_groups,
                self.data.pf_coil.n_pf_coils_in_group,
                self.data.pf_coil.r_pf_coil_middle_group_array,
                self.data.pf_coil.z_pf_coil_middle_group_array,
                self.data.pf_coil.alfapf,
                bfix,
                gmat,
                bvec,
            )

        # Equilibrium coil currents determined by SVD targeting B
        if self.data.pf_coil.i_pf_current == 1:
            # Simple coil current scaling for STs (good only for A < about 1.8)
            # Bypasses SVD solver
            if self.data.physics.itart == 1 and self.data.physics.itartpf == 0:
                for i in range(self.data.pf_coil.n_pf_coil_groups):
                    match self.data.pf_coil.i_pf_location[i]:
                        case PFLocationTypes.ABOVE_CS:
                            # PF coil is stacked on top of the Central Solenoid
                            self.data.pf_coil.cur_pf_group_equilibrium[i] = 0.0e0
                            raise ProcessValueError(
                                "i_pf_location(i) should not be 1 if itart=1", i=i
                            )

                        case PFLocationTypes.ABOVE_TF:
                            # PF coil is on top of the TF coil
                            self.data.pf_coil.cur_pf_group_equilibrium[i] = (
                                0.3e0
                                * self.data.physics.aspect**1.6e0
                                * self.data.physics.plasma_current
                            )

                        case PFLocationTypes.OUTSIDE_TF:
                            # PF coil is radially outside the TF coil
                            self.data.pf_coil.cur_pf_group_equilibrium[i] = (
                                -0.4e0 * self.data.physics.plasma_current
                            )

                        case PFLocationTypes.GENERALLY_PLACED:
                            # PF coil is generally placed
                            self.data.pf_coil.ccls[i] = 0.0e0
                            raise ProcessValueError(
                                "i_pf_location(i) should not be 4 if itart=1", i=i
                            )

                        case _:
                            raise ProcessValueError(
                                "Illegal value of i_pf_location(i)",
                                i=i,
                                i_pf_location=self.data.pf_coil.i_pf_location[i],
                            )

                # Vertical field (T)
                self.data.physics.b_plasma_vertical_required = _required_vertical_field(
                    self.data.physics.plasma_current,
                    self.data.physics.rmajor,
                    self.data.physics.aspect,
                    self.data.physics.beta_poloidal_vol_avg,
                    self.data.physics.ind_plasma_internal_norm,
                )

            else:
                # Conventional aspect ratio scaling
                nfxf0 = 0
                ngrp0 = 0
                nocoil = 0
                for i in range(self.data.pf_coil.n_pf_coil_groups):
                    match self.data.pf_coil.i_pf_location[i]:
                        case PFLocationTypes.ABOVE_CS:
                            # Do not allow if no central solenoid
                            if (
                                CSUseModel(self.data.build.i_cs_use)
                                == CSUseModel.NO_CENTRAL_SOLENOID
                            ):
                                raise ProcessValueError(
                                    "i_pf_location(i) should not be 1 if i_cs_use=0"
                                )
                            # PF coil is stacked on top of the Central Solenoid
                            # This coil is to balance Central Solenoid flux and should
                            # not be involved in equilibrium calculation -- RK 07/12
                            self.data.pf_coil.cur_pf_group_equilibrium[i] = 0.0e0
                            nfxf0 += self.data.pf_coil.n_pf_coils_in_group[i]
                            for ccount in range(
                                self.data.pf_coil.n_pf_coils_in_group[i]
                            ):
                                self.data.pf_coil.r_pf_cs_current_filaments[nocoil] = (
                                    self.data.pf_coil.r_pf_coil_middle_group_array[
                                        i, ccount
                                    ]
                                )
                                self.data.pf_coil.z_pf_cs_current_filaments[nocoil] = (
                                    self.data.pf_coil.z_pf_coil_middle_group_array[
                                        i, ccount
                                    ]
                                )
                                self.data.pf_coil.c_pf_cs_current_filaments[nocoil] = (
                                    self.data.pf_coil.cur_pf_group_equilibrium[i]
                                )
                                nocoil += 1

                        case PFLocationTypes.ABOVE_TF:
                            # PF coil is on top of the TF coil; divertor coil
                            # This is a fixed current for this calculation -- RK 07/12

                            self.data.pf_coil.cur_pf_group_equilibrium[i] = (
                                self.data.physics.plasma_current
                                * 2.0e0
                                * (
                                    1.0e0
                                    - (
                                        self.data.physics.kappa
                                        * self.data.physics.rminor
                                    )
                                    / abs(
                                        self.data.pf_coil.z_pf_coil_middle_group_array[
                                            i, 0
                                        ]
                                    )
                                )
                            )
                            nfxf0 += self.data.pf_coil.n_pf_coils_in_group[i]
                            for ccount in range(
                                self.data.pf_coil.n_pf_coils_in_group[i]
                            ):
                                self.data.pf_coil.r_pf_cs_current_filaments[nocoil] = (
                                    self.data.pf_coil.r_pf_coil_middle_group_array[
                                        i, ccount
                                    ]
                                )
                                self.data.pf_coil.z_pf_cs_current_filaments[nocoil] = (
                                    self.data.pf_coil.z_pf_coil_middle_group_array[
                                        i, ccount
                                    ]
                                )
                                self.data.pf_coil.c_pf_cs_current_filaments[nocoil] = (
                                    self.data.pf_coil.cur_pf_group_equilibrium[i]
                                )
                                nocoil += 1

                        case PFLocationTypes.OUTSIDE_TF:
                            # PF coil is radially outside the TF coil
                            # This is an equilibrium coil, current must be solved for

                            pcls0[ngrp0] = i + 1
                            ngrp0 += 1

                        case PFLocationTypes.GENERALLY_PLACED:
                            # PF coil is generally placed
                            # See issue 1418
                            # https://git.ccfe.ac.uk/process/process/-/issues/1418
                            # This is an equilibrium coil, current must be solved for

                            pcls0[ngrp0] = i + 1
                            ngrp0 += 1

                        case _:
                            raise ProcessValueError(
                                "Illegal value of i_pf_location(i)",
                                i=i,
                                i_pf_location=self.data.pf_coil.i_pf_location[i],
                            )

                for ccount in range(ngrp0):
                    ncls0[ccount] = 2
                    rcls0[ccount, 0] = self.data.pf_coil.r_pf_coil_middle_group_array[
                        pcls0[ccount] - 1, 0
                    ]
                    rcls0[ccount, 1] = self.data.pf_coil.r_pf_coil_middle_group_array[
                        pcls0[ccount] - 1, 1
                    ]
                    zcls0[ccount, 0] = self.data.pf_coil.z_pf_coil_middle_group_array[
                        pcls0[ccount] - 1, 0
                    ]
                    zcls0[ccount, 1] = self.data.pf_coil.z_pf_coil_middle_group_array[
                        pcls0[ccount] - 1, 1
                    ]

                npts0 = 1
                rpts[0] = self.data.physics.rmajor
                zpts[0] = 0.0e0
                brin[0] = 0.0e0

                # Added physics.ind_plasma_internal_norm term correctly -- RK 07/12

                bzin[0] = _required_vertical_field(
                    self.data.physics.plasma_current,
                    self.data.physics.rmajor,
                    self.data.physics.aspect,
                    self.data.physics.beta_poloidal_vol_avg,
                    self.data.physics.ind_plasma_internal_norm,
                )

                self.data.physics.b_plasma_vertical_required = bzin[0]

                _ssqef, cur_pf_group_equilibrium_solution = self.efc(
                    npts0,
                    rpts,
                    zpts,
                    brin,
                    bzin,
                    nfxf0,
                    self.data.pf_coil.r_pf_cs_current_filaments,
                    self.data.pf_coil.z_pf_cs_current_filaments,
                    self.data.pf_coil.c_pf_cs_current_filaments,
                    ngrp0,
                    ncls0,
                    rcls0,
                    zcls0,
                    self.data.pf_coil.alfapf,
                    bfix,
                    gmat,
                    bvec,
                )

                for ccount in range(ngrp0):
                    self.data.pf_coil.cur_pf_group_equilibrium[pcls0[ccount] - 1] = (
                        cur_pf_group_equilibrium_solution[ccount]
                    )

        # Flux swing from vertical field

        # If this is the first visit to the routine the inductance matrix
        # ind_pf_cs_plasma_mutual and the turns array have not yet been calculated,
        # so we set them to (very) approximate values to avoid strange behaviour...
        if self.data.pf_coil.first_call:
            self.data.pf_coil.ind_pf_cs_plasma_mutual[:, :] = 1.0e0
            self.data.pf_coil.n_pf_coil_turns[:] = 100.0e0
            self.data.pf_coil.first_call = False

        pfflux = 0.0e0
        nocoil = 0
        for ccount in range(self.data.pf_coil.n_pf_coil_groups):
            for _i in range(self.data.pf_coil.n_pf_coils_in_group[ccount]):
                pfflux += (
                    self.data.pf_coil.cur_pf_group_equilibrium[ccount]
                    * self.data.pf_coil.ind_pf_cs_plasma_mutual[
                        nocoil, self.data.pf_coil.n_pf_cs_plasma_circuits - 1
                    ]
                    / self.data.pf_coil.n_pf_coil_turns[nocoil]
                )
                nocoil += 1

        # Flux swing required from CS coil
        csflux = -(self.data.physics.vs_plasma_ramp_required) - pfflux

        if CSUseModel(self.data.build.i_cs_use) == CSUseModel.FULL_PULSE:
            # Required current change in CS coil

            # Proposed new calculation...
            # dics = csflux / ind_pf_cs_plasma_mutual
            # (n_cs_pf_coils,n_pf_cs_plasma_circuits)
            # BUT... ind_pf_cs_plasma_mutual(n_cs_pf_coils,n_pf_cs_plasma_circuits)
            # is around 2000 times ddics below...

            ddics = (
                4.0e-7
                * np.pi
                * np.pi
                * (
                    (self.data.build.dr_cs_bore * self.data.build.dr_cs_bore)
                    + (self.data.build.dr_cs * self.data.build.dr_cs) / 6.0e0
                    + (self.data.build.dr_cs * self.data.build.dr_cs_bore) / 2.0e0
                )
                / (self.data.pf_coil.dz_cs_full)
            )
            dics = csflux / ddics

            self.data.pf_coil.f_j_cs_start_end_flat_top = (
                (-c_cs_flat_top_end * self.data.pf_coil.f_j_cs_start_pulse_end_flat_top)
                + dics
            ) / c_cs_flat_top_end
            if np.abs(self.data.pf_coil.f_j_cs_start_end_flat_top) > 1.0:
                logger.warning(
                    "Ratio of central solenoid overall current density at "
                    "beginning of flat-top / end of flat-top > 1 "
                    "(|f_j_cs_start_end_flat_top| > 1)"
                )
        else:
            dics = 0.0e0
            self.data.pf_coil.f_j_cs_start_end_flat_top = 1.0e0
            logger.error("OH coil not present; check volt-second calculations...")

        # Split groups of coils into one set containing ncl coils
        ncl = 0
        for nng in range(self.data.pf_coil.n_pf_coil_groups):
            for ng2 in range(self.data.pf_coil.n_pf_coils_in_group[nng]):
                self.data.pf_coil.r_pf_coil_middle[ncl] = (
                    self.data.pf_coil.r_pf_coil_middle_group_array[nng, ng2]
                )
                self.data.pf_coil.z_pf_coil_middle[ncl] = (
                    self.data.pf_coil.z_pf_coil_middle_group_array[nng, ng2]
                )

                # Currents at different times:

                # If PF coil currents are computed, not input via
                # cur_pf_group_flux_swing_cancellation_ma, cur_pf_group_equilibrium_ma:
                # Then set cur_pf_group_flux_swing_cancellation_ma,
                # cur_pf_group_equilibrium_ma from the computed
                # pf_coil.cur_pf_group_flux_swing_cancellation,
                # pf_coil.cur_pf_group_equilibrium
                if self.data.pf_coil.i_pf_current != 0:
                    self.data.pf_coil.cur_pf_group_flux_swing_cancellation_ma[nng] = (
                        1.0e-6
                        * self.data.pf_coil.cur_pf_group_flux_swing_cancellation[nng]
                    )
                    self.data.pf_coil.cur_pf_group_equilibrium_ma[nng] = (
                        1.0e-6 * self.data.pf_coil.cur_pf_group_equilibrium[nng]
                    )
                else:
                    # Otherwise set
                    # self.data.pf_coil.cur_pf_group_flux_swing_cancellation,
                    # self.data.pf_coil.cur_pf_group_equilibrium
                    # via the input cur_pf_group_flux_swing_cancellation_ma
                    # and cur_pf_group_equilibrium_ma
                    self.data.pf_coil.cur_pf_group_flux_swing_cancellation[nng] = (
                        1.0e6
                        * self.data.pf_coil.cur_pf_group_flux_swing_cancellation_ma[nng]
                    )
                    self.data.pf_coil.cur_pf_group_equilibrium[nng] = (
                        1.0e6 * self.data.pf_coil.cur_pf_group_equilibrium_ma[nng]
                    )

                # Beginning of pulse: t = self.data.times.t_plant_pulse_coil_precharge
                self.data.pf_coil.c_pf_cs_coil_pulse_start_ma[ncl] = (
                    1.0e-6 * self.data.pf_coil.cur_pf_group_flux_swing_cancellation[nng]
                )

                # Beginning of flat-top:
                # t = times.t_plant_pulse_coil_precharge
                #   + times.t_plant_pulse_plasma_current_ramp_up
                self.data.pf_coil.c_pf_cs_coil_flat_top_ma[ncl] = 1.0e-6 * (
                    self.data.pf_coil.cur_pf_group_equilibrium[nng]
                    - (
                        self.data.pf_coil.cur_pf_group_flux_swing_cancellation[nng]
                        * self.data.pf_coil.f_j_cs_start_end_flat_top
                        / self.data.pf_coil.f_j_cs_start_pulse_end_flat_top
                    )
                )

                # End of flat-top:
                # t = times.t_plant_pulse_coil_precharge
                #    +times.t_plant_pulse_plasma_current_ramp_up
                #    +times.t_plant_pulse_fusion_ramp+times.t_plant_pulse_burn
                self.data.pf_coil.c_pf_cs_coil_pulse_end_ma[ncl] = 1.0e-6 * (
                    self.data.pf_coil.cur_pf_group_equilibrium[nng]
                    - (
                        self.data.pf_coil.cur_pf_group_flux_swing_cancellation[nng]
                        * (1.0e0 / self.data.pf_coil.f_j_cs_start_pulse_end_flat_top)
                    )
                )

                ncl += 1

        # Current in Central Solenoid as a function of time
        # N.B. If the Central Solenoid is not present then c_cs_flat_top_end is zero.
        self.data.pf_coil.c_pf_cs_coil_pulse_start_ma[ncl] = (
            -1.0e-6
            * c_cs_flat_top_end
            * self.data.pf_coil.f_j_cs_start_pulse_end_flat_top
        )
        self.data.pf_coil.c_pf_cs_coil_flat_top_ma[ncl] = (
            1.0e-6 * c_cs_flat_top_end * self.data.pf_coil.f_j_cs_start_end_flat_top
        )
        self.data.pf_coil.c_pf_cs_coil_pulse_end_ma[ncl] = 1.0e-6 * c_cs_flat_top_end

        # Set up coil current waveforms, normalised to the peak current in
        # each coil
        self.waveform()  # sets c_pf_cs_coils_peak_ma(), f_c_pf_cs_peak_time_array()

        # Calculate PF coil geometry, current and number of turns
        # Dimensions are those of the winding pack, and exclude
        # the steel supporting case
        i = 0
        self.data.pf_coil.r_pf_coil_outer_max = 0.0e0

        dz = 0

        for ii in range(self.data.pf_coil.n_pf_coil_groups):
            for _ij in range(self.data.pf_coil.n_pf_coils_in_group[ii]):
                if self.data.pf_coil.i_pf_location[ii] == PFLocationTypes.ABOVE_CS:
                    # PF coil is stacked on top of the Central Solenoid
                    dx = 0.5e0 * self.data.build.dr_cs
                    dz = 0.5e0 * (
                        self.data.build.z_tf_inside_half
                        * (1.0e0 - self.data.pf_coil.f_z_cs_tf_internal)
                        + self.data.build.dr_tf_inboard
                        + 0.1e0
                    )  # ???
                    area = 4.0e0 * dx * dz * self.data.pf_coil.pf_current_safety_factor

                    # Number of turns
                    # c_pf_coil_turn_peak_input[i] is the current per turn (input)
                    self.data.pf_coil.n_pf_coil_turns[i] = abs(
                        (self.data.pf_coil.c_pf_cs_coils_peak_ma[i] * 1.0e6)
                        / self.data.pf_coil.c_pf_coil_turn_peak_input[i]
                    )
                    aturn[i] = area / self.data.pf_coil.n_pf_coil_turns[i]

                    # Actual winding pack current density
                    self.data.pf_coil.j_pf_coil_wp_peak[i] = (
                        1.0e6 * abs(self.data.pf_coil.c_pf_cs_coils_peak_ma[i]) / area
                    )

                    # Location of edges of each coil:
                    # r_pf_coil_inner = inner radius, r_pf_coil_outer = outer radius
                    # z_pf_coil_lower = 'lower' edge z (i.e. edge nearer to midplane)
                    # z_pf_coil_upper = 'upper' edge z (i.e. edge further from midplane)
                    self.data.pf_coil.r_pf_coil_inner[i] = (
                        self.data.pf_coil.r_pf_coil_middle[i] - dx
                    )
                    self.data.pf_coil.r_pf_coil_outer[i] = (
                        self.data.pf_coil.r_pf_coil_middle[i] + dx
                    )

                    self.data.pf_coil.z_pf_coil_lower[i] = (
                        self.data.pf_coil.z_pf_coil_middle[i] - dz
                    )
                    if self.data.pf_coil.z_pf_coil_middle[i] < 0.0e0:
                        self.data.pf_coil.z_pf_coil_lower[i] = (
                            self.data.pf_coil.z_pf_coil_middle[i] + dz
                        )

                    self.data.pf_coil.z_pf_coil_upper[i] = (
                        self.data.pf_coil.z_pf_coil_middle[i] + dz
                    )

                    if self.data.pf_coil.z_pf_coil_middle[i] < 0.0e0:
                        self.data.pf_coil.z_pf_coil_upper[i] = (
                            self.data.pf_coil.z_pf_coil_middle[i] - dz
                        )

                else:
                    # Other coils. N.B. Current density j_pf_coil_wp_peak[i] is defined
                    # in routine INITIAL for these coils.
                    area = (
                        abs(
                            self.data.pf_coil.c_pf_cs_coils_peak_ma[i]
                            * 1.0e6
                            / self.data.pf_coil.j_pf_coil_wp_peak[i]
                        )
                        * self.data.pf_coil.pf_current_safety_factor
                    )

                    self.data.pf_coil.n_pf_coil_turns[i] = abs(
                        (self.data.pf_coil.c_pf_cs_coils_peak_ma[i] * 1.0e6)
                        / self.data.pf_coil.c_pf_coil_turn_peak_input[i]
                    )
                    aturn[i] = area / self.data.pf_coil.n_pf_coil_turns[i]

                    dx = 0.5e0 * math.sqrt(area)  # square cross-section

                    self.data.pf_coil.r_pf_coil_inner[i] = (
                        self.data.pf_coil.r_pf_coil_middle[i] - dx
                    )
                    self.data.pf_coil.r_pf_coil_outer[i] = (
                        self.data.pf_coil.r_pf_coil_middle[i] + dx
                    )

                    self.data.pf_coil.z_pf_coil_lower[i] = (
                        self.data.pf_coil.z_pf_coil_middle[i] - dx
                    )
                    if self.data.pf_coil.z_pf_coil_middle[i] < 0.0e0:
                        self.data.pf_coil.z_pf_coil_lower[i] = (
                            self.data.pf_coil.z_pf_coil_middle[i] + dx
                        )

                    self.data.pf_coil.z_pf_coil_upper[i] = (
                        self.data.pf_coil.z_pf_coil_middle[i] + dx
                    )
                    if self.data.pf_coil.z_pf_coil_middle[i] < 0.0e0:
                        self.data.pf_coil.z_pf_coil_upper[i] = (
                            self.data.pf_coil.z_pf_coil_middle[i] - dx
                        )

                # Outside radius of largest PF coil (m)
                self.data.pf_coil.r_pf_coil_outer_max = max(
                    self.data.pf_coil.r_pf_coil_outer_max,
                    self.data.pf_coil.r_pf_coil_outer[i],
                )

                i += 1

        # Calculate peak field, allowable current density, resistive
        # power losses and volumes and weights for each PF coil, index i
        i = 0
        it = 0
        self.data.pf_coil.p_pf_coil_resistive_total_flat_top = 0.0e0
        self.data.pf_coil.m_pf_coil_max = 0.0e0

        for ii in range(self.data.pf_coil.n_pf_coil_groups):
            iii = ii
            for ij in range(self.data.pf_coil.n_pf_coils_in_group[ii]):
                # Peak field

                if ij == 0:
                    # Index args +1ed
                    _bri, _bro, _bzi, _bzo = peak_b_field_at_pf_coil(
                        n_coil=i + 1,
                        n_coil_group=iii + 1,
                        t_b_field_peak=it,
                        data=self.data,
                    )  # returns b_pf_coil_inner_peak, b_pf_coil_outer_peak

                # Issue 1871.  MDK
                # Allowable current density (for superconducting coils) for each coil,
                # index i
                if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
                    bmax = max(
                        abs(self.data.pf_coil.b_pf_coil_inner_peak[i]),
                        abs(self.data.pf_coil.b_pf_coil_outer_peak[i]),
                    )

                    self.data.pf_coil.j_pf_wp_critical[i], _jstrand, jsc, _tmarg = (
                        superconpf(
                            b_pf_peak=bmax,
                            fhe=self.data.pf_coil.f_a_pf_coil_void[i],
                            fcu=self.data.pf_coil.fcupfsu,
                            j_pf_wp=self.data.pf_coil.j_pf_coil_wp_peak[i],
                            isumat=self.data.pf_coil.i_pf_superconductor,
                            fhts=self.data.tfcoil.fhts,
                            strain=self.data.tfcoil.str_pf_con_res,
                            temp_pf_peak_field=self.data.tfcoil.temp_tf_operating,
                            bcritsc=self.data.tfcoil.bcritsc,
                            tcritsc=self.data.tfcoil.tcritsc,
                            dr_hts_tape=self.data.superconducting_tfcoil.dr_tf_hts_tape,
                            dx_hts_tape_rebco=self.data.superconducting_tfcoil.dx_tf_hts_tape_rebco,
                            dx_hts_tape_total=self.data.superconducting_tfcoil.dx_tf_hts_tape_total,
                        )
                    )

                    # Strand critical current calculation for costing in $/kAm
                    # = superconducting filaments jc * (1 - strand copper fraction)
                    if self.data.pf_coil.i_cs_superconductor in {2, 6, 8}:
                        self.data.pf_coil.j_crit_str_pf = jsc
                    else:
                        self.data.pf_coil.j_crit_str_pf = jsc * (
                            1 - self.data.pf_coil.fcupfsu
                        )

                # Length of conductor

                rll = (
                    2.0e0
                    * np.pi
                    * self.data.pf_coil.r_pf_coil_middle[i]
                    * self.data.pf_coil.n_pf_coil_turns[i]
                )

                # Resistive coils

                if self.data.pf_coil.i_pf_conductor == PFConductorModel.RESISTIVE:
                    # Coil resistance (f_a_pf_coil_void is the void fraction)

                    respf = (
                        self.data.pf_coil.rho_pf_coil
                        * rll
                        / (aturn[i] * (1.0e0 - self.data.pf_coil.f_a_pf_coil_void[i]))
                    )

                    # Sum resistive power losses

                    self.data.pf_coil.p_pf_coil_resistive_total_flat_top += (
                        respf
                        * (
                            1.0e6
                            * self.data.pf_coil.c_pf_cs_coil_pulse_start_ma[i]
                            / self.data.pf_coil.n_pf_coil_turns[i]
                        )
                        ** 2
                    )

                # Winding pack volume

                volpf = aturn[i] * rll

                # Conductor weight (f_a_pf_coil_void is the void fraction)

                if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
                    self.data.pf_coil.m_pf_coil_conductor[i] = (
                        volpf
                        * SuperconductorModel(
                            self.data.pf_coil.i_pf_superconductor
                        ).material.density
                        * (1.0e0 - self.data.pf_coil.f_a_pf_coil_void[i])
                    )
                else:
                    self.data.pf_coil.m_pf_coil_conductor[i] = (
                        volpf
                        * constants.DEN_COPPER
                        * (1.0e0 - self.data.pf_coil.f_a_pf_coil_void[i])
                    )

                # (J x B) force on coil

                forcepf = (
                    0.5e6
                    * (
                        self.data.pf_coil.b_pf_coil_inner_peak[i]
                        + self.data.pf_coil.b_pf_coil_outer_peak[i]
                    )
                    * abs(self.data.pf_coil.c_pf_cs_coils_peak_ma[i])
                    * self.data.pf_coil.r_pf_coil_middle[i]
                )

                # Stress ==> cross-sectional area of supporting steel to use

                if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
                    # Superconducting coil
                    # Updated assumptions: 500 MPa stress limit with all of the force
                    # supported in the conduit (steel) case.
                    # Now, 500 MPa replaced by sigpfcalw, sigpfcf now defaultly set to 1

                    areaspf = (
                        self.data.pf_coil.sigpfcf
                        * forcepf
                        / (self.data.pf_coil.sigpfcalw * 1.0e6)
                    )

                    # Thickness of hypothetical steel casing assumed to encase the PF
                    # winding pack; in reality, the steel is distributed
                    # throughout the conductor. Issue #152
                    # Assume a case of uniform thickness around coil cross-section
                    # Thickness found via a simple quadratic equation

                    drpdz = (
                        self.data.pf_coil.r_pf_coil_outer[i]
                        - self.data.pf_coil.r_pf_coil_inner[i]
                        + abs(
                            self.data.pf_coil.z_pf_coil_upper[i]
                            - self.data.pf_coil.z_pf_coil_lower[i]
                        )
                    )  # dr + dz
                    self.data.pf_coil.pfcaseth[i] = 0.25e0 * (
                        -drpdz + math.sqrt(drpdz * drpdz + 4.0e0 * areaspf)
                    )

                else:
                    areaspf = 0.0e0  # Resistive coil - no steel needed
                    self.data.pf_coil.pfcaseth[i] = 0.0e0

                # Weight of steel case

                self.data.pf_coil.m_pf_coil_structure[i] = (
                    areaspf
                    * 2.0e0
                    * np.pi
                    * self.data.pf_coil.r_pf_coil_middle[i]
                    * self.data.fwbs.den_steel
                )

                # Mass of heaviest PF coil (tonnes)

                self.data.pf_coil.m_pf_coil_max = max(
                    self.data.pf_coil.m_pf_coil_max,
                    (
                        1.0e-3
                        * (
                            self.data.pf_coil.m_pf_coil_conductor[i]
                            + self.data.pf_coil.m_pf_coil_structure[i]
                        )
                    ),
                )
                i += 1

        # Find sum of current x turns x radius for all coils for 2015 costs model
        c = 0
        self.data.pf_coil.itr_sum = 0.0e0
        for m in range(self.data.pf_coil.n_pf_coil_groups):
            for _n in range(self.data.pf_coil.n_pf_coils_in_group[m]):
                self.data.pf_coil.itr_sum += (
                    self.data.pf_coil.r_pf_coil_middle[c]
                    * self.data.pf_coil.n_pf_coil_turns[c]
                    * self.data.pf_coil.c_pf_coil_turn_peak_input[c]
                )
                c += 1

        self.data.pf_coil.itr_sum += (
            (self.data.build.dr_cs_bore + 0.5 * self.data.build.dr_cs)
            * self.data.pf_coil.n_pf_coil_turns[self.data.pf_coil.n_cs_pf_coils - 1]
            * self.data.pf_coil.c_pf_coil_turn_peak_input[
                self.data.pf_coil.n_cs_pf_coils - 1
            ]
        )

        # Find Central Solenoid information
        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            self.cs_coil.ohcalc()

        # Summation of weights and current
        self.data.pf_coil.m_pf_coil_conductor_total = 0.0e0
        self.data.pf_coil.m_pf_coil_structure_total = 0.0e0
        self.data.pf_coil.cur_pf_cs_peak_sum_ma = 0.0e0

        for i in range(self.data.pf_coil.n_cs_pf_coils):
            self.data.pf_coil.m_pf_coil_conductor_total += (
                self.data.pf_coil.m_pf_coil_conductor[i]
            )
            self.data.pf_coil.m_pf_coil_structure_total += (
                self.data.pf_coil.m_pf_coil_structure[i]
            )
            self.data.pf_coil.cur_pf_cs_peak_sum_ma += abs(
                self.data.pf_coil.c_pf_cs_coils_peak_ma[i]
            )

        # Plasma size and shape
        self.data.pf_coil.z_pf_coil_upper[self.data.pf_coil.n_cs_pf_coils] = (
            self.data.physics.rminor * self.data.physics.kappa
        )
        self.data.pf_coil.z_pf_coil_lower[self.data.pf_coil.n_cs_pf_coils] = (
            -self.data.physics.rminor * self.data.physics.kappa
        )
        self.data.pf_coil.r_pf_coil_inner[self.data.pf_coil.n_cs_pf_coils] = (
            self.data.physics.rmajor - self.data.physics.rminor
        )
        self.data.pf_coil.r_pf_coil_outer[self.data.pf_coil.n_cs_pf_coils] = (
            self.data.physics.rmajor + self.data.physics.rminor
        )
        self.data.pf_coil.n_pf_coil_turns[self.data.pf_coil.n_cs_pf_coils] = 1.0e0

        # Generate coil currents as a function of time using
        # user-provided waveforms etc.
        # (c_pf_coil_turn_peak_input, f_j_cs_start_pulse_end_flat_top,
        #  f_j_cs_start_end_flat_top)
        for k in range(6):  # time points
            for i in range(self.data.pf_coil.n_pf_cs_plasma_circuits - 1):
                self.data.pf_coil.c_pf_coil_turn[i, k] = (
                    self.data.pf_coil.f_c_pf_cs_peak_time_array[i, k]
                    * math.copysign(
                        self.data.pf_coil.c_pf_coil_turn_peak_input[i],
                        self.data.pf_coil.c_pf_cs_coils_peak_ma[i],
                    )
                )

        # Plasma wave form
        self.data.pf_coil.c_pf_coil_turn[
            self.data.pf_coil.n_pf_cs_plasma_circuits - 1, 0
        ] = 0.0e0
        self.data.pf_coil.c_pf_coil_turn[
            self.data.pf_coil.n_pf_cs_plasma_circuits - 1, 1
        ] = 0.0e0
        self.data.pf_coil.c_pf_coil_turn[
            self.data.pf_coil.n_pf_cs_plasma_circuits - 1, 2
        ] = self.data.physics.plasma_current
        self.data.pf_coil.c_pf_coil_turn[
            self.data.pf_coil.n_pf_cs_plasma_circuits - 1, 3
        ] = self.data.physics.plasma_current
        self.data.pf_coil.c_pf_coil_turn[
            self.data.pf_coil.n_pf_cs_plasma_circuits - 1, 4
        ] = self.data.physics.plasma_current
        self.data.pf_coil.c_pf_coil_turn[
            self.data.pf_coil.n_pf_cs_plasma_circuits - 1, 5
        ] = 0.0e0

    def place_pf_above_cs(
        self,
        n_pf_coils_in_group: np.ndarray,
        n_pf_group: int,
        r_cs_middle: float,
        dr_pf_cs_middle_offset: float,
        z_tf_inside_half: float,
        dr_tf_inboard: float,
        z_cs_coil_upper: float,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Calculate the placement of PF coils stacked above the Central Solenoid.

        Parameters
        ----------
        n_pf_coils_in_group :
            Array containing the number of coils in each PF group.
        n_pf_group :
            Index of the PF coil group.
        r_cs_middle :
            Radial coordinate of CS coil centre [m].
        dr_pf_cs_middle_offset :
            Radial offset for PF coil placement [m].
        z_tf_inside_half :
            Half-height of the TF bore [m].
        dr_tf_inboard :
            Thickness of the TF inboard leg [m].
        z_cs_coil_upper :
            Upper z coordinate of the CS coil [m].

        Returns
        -------
        :
            Tuple of arrays containing the radial and vertical coordinates of PF coils
            in the group.
        """
        # Initialise as empty arrays; will be resized in the loop
        r_pf_coil_middle_group_array = np.zeros((
            self.data.pf_coil.n_pf_coil_groups,
            N_PF_COILS_IN_GROUP_MAX,
        ))
        z_pf_coil_middle_group_array = np.zeros((
            self.data.pf_coil.n_pf_coil_groups,
            N_PF_COILS_IN_GROUP_MAX,
        ))

        for coil in range(n_pf_coils_in_group[n_pf_group]):
            # Position the coil directly above/below the CS with a radial offset.
            r_pf_coil_middle_group_array[n_pf_group, coil] = _pf_above_cs_radius(
                r_cs_middle, dr_pf_cs_middle_offset
            )
            sign = 1.0 if coil == 0 else -1.0
            z_pf_coil_middle_group_array[n_pf_group, coil] = _pf_above_cs_height(
                z_tf_inside_half, dr_tf_inboard, z_cs_coil_upper, sign
            )
        return r_pf_coil_middle_group_array, z_pf_coil_middle_group_array

    def place_pf_above_tf(
        self,
        n_pf_coils_in_group: np.ndarray,
        n_pf_group: int,
        rmajor: float,
        triang: float,
        rminor: float,
        itart: int,
        itartpf: int,
        z_tf_inside_half: float,
        dz_tf_upper_lower_midplane: float,
        z_tf_top: float,
        top_bottom: int,
        rpf2: float,
        zref: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, int]:
        """Calculates and places poloidal field (PF) coils above the toroidal field (TF)
        coils for a given group.

        Parameters
        ----------
        n_pf_coils_in_group :
            Array containing the number of PF coils in each group.
        n_pf_group :
            Index of the PF coil group to process.
        rmajor :
            Major radius of the device.
        triang :
            Triangularity parameter for coil placement.
        rminor :
            Minor radius of the device.
        itart :
            Flag indicating ST configuration.
        itartpf :
            Flag indicating PF coil configuration for ST.
        z_tf_inside_half :
            Half-height of the TF coil inside region.
        dz_tf_upper_lower_midplane :
            Height difference parameter for PF coil placement.
        z_tf_top :
            Top z-coordinate of the TF coil.
        top_bottom :
            Indicator for coil placement above (+1) or below (-1) the midplane.
        rpf2 :
            Radial offset parameter for PF coil placement.
        zref :
            Array of reference z-coordinates for PF coil placement.

        Returns
        -------
        :
            Tuple containing arrays of radial and vertical positions of PF coil middles
            for the specified group, and the updated top_bottom indicator.
        """
        # Initialise as empty arrays; will be resized in the loop
        r_pf_coil_middle_group_array = np.zeros((
            self.data.pf_coil.n_pf_coil_groups,
            N_PF_COILS_IN_GROUP_MAX,
        ))
        z_pf_coil_middle_group_array = np.zeros((
            self.data.pf_coil.n_pf_coil_groups,
            N_PF_COILS_IN_GROUP_MAX,
        ))

        for coil in range(n_pf_coils_in_group[n_pf_group]):
            # Place PF coils at radius determined by rmajor, triang and rminor
            r_pf_coil_middle_group_array[n_pf_group, coil] = _pf_above_tf_radius(
                rmajor, rpf2, triang, rminor
            )

            if itart == 1 and itartpf == 0:
                sign = 1.0 if coil == 0 else -1.0
                z_pf_coil_middle_group_array[n_pf_group, coil] = _pf_st_height(
                    z_tf_inside_half, zref[n_pf_group], sign
                )
            elif top_bottom == 1:
                z_pf_coil_middle_group_array[n_pf_group, coil] = _pf_above_tf_height(
                    z_tf_top
                )
                top_bottom = -1
            else:
                z_pf_coil_middle_group_array[n_pf_group, coil] = _pf_below_tf_height(
                    z_tf_top, dz_tf_upper_lower_midplane
                )
                top_bottom = 1

        return r_pf_coil_middle_group_array, z_pf_coil_middle_group_array, top_bottom

    def place_pf_outside_tf(
        self,
        n_pf_coils_in_group: np.ndarray,
        n_pf_group: int,
        rminor: float,
        zref: np.ndarray,
        i_tf_shape: int,
        i_r_pf_outside_tf_placement: int,
        r_pf_outside_tf_midplane: float,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Calculates the radial and vertical positions of poloidal field (PF) coils
        placed outside the toroidal field (TF) coil.

        Parameters
        ----------
        n_pf_coils_in_group :
            Array containing the number of PF coils in each group.
        n_pf_group :
            Index of the PF coil group to process.
        rminor :
            Minor radius of the device.
        zref :
            Reference vertical positions for each PF coil group.
        i_tf_shape :
            Integer flag indicating TF coil shape
            (2 for picture frame, others for D-shape).
        i_r_pf_outside_tf_placement :
            Placement switch for PF coil radius
            (1 for constant/stacked, 0 for following TF curve).
        r_pf_outside_tf_midplane :
            Radial position of PF coil at the midplane.

        Returns
        -------
        :
            Tuple containing arrays of radial and vertical positions of PF coil centers
            for the specified group.
        """
        # Initialise as empty arrays; will be resized in the loop
        r_pf_coil_middle_group_array = np.zeros((
            self.data.pf_coil.n_pf_coil_groups,
            N_PF_COILS_IN_GROUP_MAX,
        ))
        z_pf_coil_middle_group_array = np.zeros((
            self.data.pf_coil.n_pf_coil_groups,
            N_PF_COILS_IN_GROUP_MAX,
        ))

        # PF coil is radially outside the TF coil

        for coil in range(n_pf_coils_in_group[n_pf_group]):
            sign = 1.0 if coil == 0 else -1.0

            z_pf_coil_middle_group_array[n_pf_group, coil] = _pf_reference_height(
                rminor, zref[n_pf_group], sign
            )
            # Coil radius is constant / stacked for picture frame TF or
            # if placement switch is set
            if (
                i_tf_shape == TFCoilShapeModel.PICTURE_FRAME
                or i_r_pf_outside_tf_placement == 1
            ):
                r_pf_coil_middle_group_array[n_pf_group, coil] = r_pf_outside_tf_midplane
            else:
                # Coil radius follows TF coil curve for TF (D-shape)
                r_pf_coil_middle_group_array[n_pf_group, coil] = _pf_tf_curve_radius(
                    r_pf_outside_tf_midplane,
                    z_pf_coil_middle_group_array[n_pf_group, coil],
                )
                if np.isinf(r_pf_coil_middle_group_array[n_pf_group, coil]):
                    logger.error(
                        "Element of self.data.pf_coil.r_pf_coil_middle_group_array "
                        "is inf. Kludging to 1e10."
                    )
                    r_pf_coil_middle_group_array[n_pf_group, coil] = 1e10
        return (r_pf_coil_middle_group_array, z_pf_coil_middle_group_array)

    def place_pf_generally(
        self,
        n_pf_coils_in_group: np.ndarray,
        n_pf_group: int,
        rminor: float,
        rmajor: float,
        zref: np.ndarray,
        rref: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Calculates the radial and vertical positions of poloidal field (PF) coils
        placed in a general location.

        Parameters
        ----------
        n_pf_coils_in_group :
            Array containing the number of PF coils in each group.
        n_pf_group :
            Index of the PF coil group to process.
        rminor :
            Minor radius of the device.
        rmajor :
            Major radius of the device.
        zref :
            Reference vertical positions for each PF coil group.
        rref :
            Reference radial positions for each PF coil group.

        Returns
        -------
        :
            Tuple containing arrays of radial and vertical positions of PF coil centers
            for the specified group.
        """
        r_pf_coil_middle_group_array: np.ndarray = np.zeros((
            self.data.pf_coil.n_pf_coil_groups,
            N_PF_COILS_IN_GROUP_MAX,
        ))
        z_pf_coil_middle_group_array: np.ndarray = np.zeros((
            self.data.pf_coil.n_pf_coil_groups,
            N_PF_COILS_IN_GROUP_MAX,
        ))

        for coil in range(n_pf_coils_in_group[n_pf_group]):
            sign: float = 1.0 if coil == 0 else -1.0

            # Place as mutiples of minor radius from the midplane
            z_pf_coil_middle_group_array[n_pf_group, coil] = _pf_reference_height(
                rminor, zref[n_pf_group], sign
            )
            # Place as multiples of minor radius from the plasma centre
            r_pf_coil_middle_group_array[n_pf_group, coil] = _pf_reference_radius(
                rminor, rref[n_pf_group], rmajor
            )
        return (r_pf_coil_middle_group_array, z_pf_coil_middle_group_array)

    @staticmethod
    def efc(
        npts: int,
        rpts: np.ndarray,
        zpts: np.ndarray,
        brin: np.ndarray,
        bzin: np.ndarray,
        nfix: int,
        rfix: np.ndarray,
        zfix: np.ndarray,
        cfix: np.ndarray,
        n_pf_coil_groups: int,
        n_pf_coils_in_group: int,
        r_pf_coil_middle_group_array: np.ndarray,
        z_pf_coil_middle_group_array: np.ndarray,
        alfa: float,
        bfix: np.ndarray,
        gmat: np.ndarray,
        bvec: np.ndarray,
    ):
        """Calculates field coil currents.

        This routine calculates the currents required in a group
        of ring coils to produce a fixed field at prescribed
        locations. Additional ring coils with fixed currents are
        also allowed.

        Parameters
        ----------
        npts :
            Number of data points at which field is to be fixed; should
            be <= N_PF_FIELD_CONSTRAINT_POINTS_MAX.
        rpts :
            Coords of data points [m].
        zpts :
            Coords of data points [m].
        brin :
            Field components at data points [T].
        bzin :
            Field components at data points [T].
        nfix :
            Number of coils with fixed currents, <= nfixmx.
        rfix :
            Coordinates of coils with fixed currents [m].
        zfix :
            Coordinates of coils with fixed currents [m].
        cfix :
            Fixed currents [A].
        n_pf_coil_groups :
            Number of coil groups, where all coils in a group have the
            same current, <= n_pf_groups_max.
        n_pf_coils_in_group :
            Number of coils in each group, each value <= n_pf_coils_in_group_max.
        r_pf_coil_middle_group_array :
            Coords R(i,j), Z(i,j) of coil j in group i [m].
        z_pf_coil_middle_group_array :
            Coords R(i,j), Z(i,j) of coil j in group i [m].
        alfa :
            Smoothing parameter (0 = no smoothing, 1.0D-9 = large
            smoothing).
        bfix :
            Work array.
        gmat :
            Work array.
        bvec :
            Work array.

        Returns
        -------
        tuple[float, np.ndarray]
            Sum of squares of elements of residual vector, solution vector
            of coil currents in each group [A].
        """
        lrow1 = bfix.shape[0]
        lcol1 = gmat.shape[1]
        bfix = fixb(lrow1, npts, rpts, zpts, int(nfix), rfix, zfix, cfix)

        # Set up matrix equation
        nrws, gmat, bvec = mtrx(
            lrow1,
            lcol1,
            npts,
            rpts,
            zpts,
            brin,
            bzin,
            int(n_pf_coil_groups),
            n_pf_coils_in_group,
            r_pf_coil_middle_group_array,
            z_pf_coil_middle_group_array,
            alfa,
            bfix,
            int(N_PF_COILS_IN_GROUP_MAX),
        )

        # Solve matrix equation
        cur_pf_group_equilibrium = _solve_pf_group_currents(
            N_PF_GROUPS_MAX, n_pf_coil_groups, nrws, gmat, bvec
        )

        # Calculate the norm of the residual vectors
        _brssq, _brnrm, _bzssq, _bznrm, ssq = rsid(
            npts,
            brin,
            bzin,
            nfix,
            int(n_pf_coil_groups),
            cur_pf_group_equilibrium,
            bfix,
            gmat,
        )

        return ssq, cur_pf_group_equilibrium

    def tf_pf_collision_detector(self):
        """Determine if TF and PF coil positions are colliding."""
        #  Collision test between TF and PF coils for picture frame TF
        #  See issue 1612
        #  https://git.ccfe.ac.uk/process/process/-/issues/1612

        if self.data.tfcoil.i_tf_shape == 2:
            pf_tf_collision = 0

            for i in range(self.data.pf_coil.n_pf_coil_groups):
                for ii in range(self.data.pf_coil.n_pf_coil_groups):
                    for ij in range(self.data.pf_coil.n_pf_coils_in_group[ii]):
                        if self.data.pf_coil.r_pf_coil_middle_group_array[
                            ii, ij
                        ] <= (  # Outboard TF coil collision
                            self.data.pf_coil.r_pf_outside_tf_midplane
                            - self.data.pf_coil.dr_pf_tf_outboard_out_offset
                            + self.data.pf_coil.r_pf_coil_middle[i]
                        ) and self.data.pf_coil.r_pf_coil_middle_group_array[ii, ij] >= (
                            self.data.build.r_tf_outboard_mid
                            - (0.5 * self.data.build.dr_tf_outboard)
                            - self.data.pf_coil.r_pf_coil_middle[i]
                        ):
                            pf_tf_collision += 1
                        if self.data.pf_coil.r_pf_coil_middle_group_array[
                            ii, ij
                        ] <= (  # Inboard TF coil collision
                            self.data.build.dr_cs_bore
                            + self.data.build.dr_cs
                            + self.data.build.dr_cs_precomp
                            + self.data.build.dr_cs_tf_gap
                            + self.data.build.dr_tf_inboard
                            + self.data.pf_coil.r_pf_coil_middle[i]
                        ) and self.data.pf_coil.r_pf_coil_middle_group_array[ii, ij] >= (
                            self.data.build.dr_cs_bore
                            + self.data.build.dr_cs
                            + self.data.build.dr_cs_precomp
                            + self.data.build.dr_cs_tf_gap
                            - self.data.pf_coil.r_pf_coil_middle[i]
                        ):
                            pf_tf_collision += 1
                        if (  # Vertical TF coil collision
                            abs(self.data.pf_coil.z_pf_coil_middle_group_array[ii, ij])
                            <= self.data.build.z_tf_top
                            + self.data.pf_coil.r_pf_coil_middle[i]
                            and abs(
                                self.data.pf_coil.z_pf_coil_middle_group_array[ii, ij]
                            )
                            >= self.data.build.z_tf_top
                            - (0.5 * self.data.build.dr_tf_outboard)
                            - self.data.pf_coil.r_pf_coil_middle[i]
                        ):
                            pf_tf_collision += 1

            if pf_tf_collision >= 1:
                logger.error(
                    "One or more collision between TF and PF coils. Check PF placement."
                )

    @staticmethod
    def solv(
        n_pf_groups_max: int,
        n_pf_coil_groups: int,
        nrws: int,
        gmat: np.ndarray,
        bvec: np.ndarray,
    ):
        """Solve a matrix using singular value decomposition.

        This routine solves the matrix equation for calculating the
        currents in a group of ring coils.

        Parameters
        ----------
        n_pf_groups_max :
            Maximum number of PF coil groups.
        n_pf_coil_groups :
            Number of coil groups, where all coils in a group have the
            same current, <= n_pf_groups_max.
        nrws :
            Actual number of rows to use.
        gmat :
            Work array.
        bvec :
            Work array.

        Returns
        -------
        :
            Solution vector of coil currents
            in each group [A] (cur_pf_group_equilibrium), rest are work arrays.
        """
        return _solve_pf_group_currents(
            n_pf_groups_max, n_pf_coil_groups, nrws, gmat, bvec
        )

    def vsec(self):
        """Calculation of volt-second capability of PF system.


        This routine calculates the volt-second capability of the PF
        coil system.
        """
        n_pf_coil_circuits = self.data.pf_coil.n_pf_cs_plasma_circuits - 1
        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            n_pf_coil_circuits -= 1

        self.data.pf_coil.vs_pf_coils_total_ramp = 0.0e0

        for i in range(n_pf_coil_circuits):
            self.data.pf_coil.vs_pf_cs_circuit[i, 0] = (
                self.data.pf_coil.ind_pf_cs_plasma_mutual[
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 1, i
                ]
                * self.data.pf_coil.c_pf_coil_turn[i, 1]
            )
            self.data.pf_coil.vs_pf_cs_circuit[i, 1] = (
                self.data.pf_coil.ind_pf_cs_plasma_mutual[
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 1, i
                ]
                * self.data.pf_coil.c_pf_coil_turn[i, 2]
            )
            self.data.pf_coil.vs_pf_coils_total_ramp += (
                self.data.pf_coil.vs_pf_cs_circuit[i, 1]
                - self.data.pf_coil.vs_pf_cs_circuit[i, 0]
            )

        # Central Solenoid startup volt-seconds
        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            self.data.pf_coil.vs_pf_cs_circuit[
                self.data.pf_coil.n_cs_pf_coils - 1, 0
            ] = (
                self.data.pf_coil.ind_pf_cs_plasma_mutual[
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 1,
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 2,
                ]
                * self.data.pf_coil.c_pf_coil_turn[
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 2, 1
                ]
            )
            self.data.pf_coil.vs_pf_cs_circuit[
                self.data.pf_coil.n_cs_pf_coils - 1, 1
            ] = (
                self.data.pf_coil.ind_pf_cs_plasma_mutual[
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 1,
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 2,
                ]
                * self.data.pf_coil.c_pf_coil_turn[
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 2, 2
                ]
            )
            self.data.pf_coil.vs_cs_ramp = (
                self.data.pf_coil.vs_pf_cs_circuit[
                    self.data.pf_coil.n_cs_pf_coils - 1, 1
                ]
                - self.data.pf_coil.vs_pf_cs_circuit[
                    self.data.pf_coil.n_cs_pf_coils - 1, 0
                ]
            )

        # Total available volt-seconds for start-up
        self.data.pf_coil.vs_cs_pf_total_ramp = (
            self.data.pf_coil.vs_cs_ramp + self.data.pf_coil.vs_pf_coils_total_ramp
        )

        # Burn volt-seconds
        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            self.data.pf_coil.vs_pf_cs_circuit[
                self.data.pf_coil.n_cs_pf_coils - 1, 2
            ] = (
                self.data.pf_coil.ind_pf_cs_plasma_mutual[
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 1,
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 2,
                ]
                * self.data.pf_coil.c_pf_coil_turn[
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 2, 4
                ]
            )
            self.data.pf_coil.vs_cs_burn = (
                self.data.pf_coil.vs_pf_cs_circuit[
                    self.data.pf_coil.n_cs_pf_coils - 1, 2
                ]
                - self.data.pf_coil.vs_pf_cs_circuit[
                    self.data.pf_coil.n_cs_pf_coils - 1, 1
                ]
            )

        # PF volt-seconds during burn
        self.data.pf_coil.vs_pf_coils_total_burn = 0.0e0
        for i in range(n_pf_coil_circuits):
            self.data.pf_coil.vs_pf_cs_circuit[i, 2] = (
                self.data.pf_coil.ind_pf_cs_plasma_mutual[
                    self.data.pf_coil.n_pf_cs_plasma_circuits - 1, i
                ]
                * self.data.pf_coil.c_pf_coil_turn[i, 4]
            )
            self.data.pf_coil.vs_pf_coils_total_burn += (
                self.data.pf_coil.vs_pf_cs_circuit[i, 2]
                - self.data.pf_coil.vs_pf_cs_circuit[i, 1]
            )

        self.data.pf_coil.vs_cs_pf_total_burn = (
            self.data.pf_coil.vs_cs_burn + self.data.pf_coil.vs_pf_coils_total_burn
        )

        self.data.pf_coil.vs_cs_pf_total_pulse = (
            self.data.pf_coil.vs_cs_pf_total_ramp + self.data.pf_coil.vs_cs_pf_total_burn
        )
        self.data.pf_coil.vs_pf_coils_total_pulse = (
            self.data.pf_coil.vs_pf_coils_total_ramp
            + self.data.pf_coil.vs_pf_coils_total_burn
        )
        self.data.pf_coil.vs_cs_total_pulse = (
            self.data.pf_coil.vs_cs_burn + self.data.pf_coil.vs_cs_ramp
        )

    def induct(self, output: bool):
        """Calculates PF coil set mutual inductance matrix.


        This routine calculates the mutual inductances between all the
        PF coils.

        Parameters
        ----------
        output :
            Switch for writing to output file.
        """
        nohmax = 200
        nplas = 1

        _br = 0.0
        _bz = 0.0
        _psi = 0.0
        rc = np.zeros(NGC2 + nohmax)
        zc = np.zeros(NGC2 + nohmax)
        xc = np.zeros(NGC2 + nohmax)
        cc = np.zeros(NGC2 + nohmax)
        xcin = np.zeros(NGC2 + nohmax)
        xcout = np.zeros(NGC2 + nohmax)
        rplasma = np.zeros(nplas)
        zplasma = np.zeros(nplas)

        pf_d = self.data.pf_coil

        pf_d.ind_pf_cs_plasma_mutual[:, :] = 0.0

        # Break Central Solenoid into noh segments
        #
        # Choose noh so that the radial thickness of the coil is not thinner
        # than each segment is tall, i.e. the segments are pancake-like,
        # for the benefit of the mutual inductance calculations later

        noh = math.ceil(
            2.0e0
            * pf_d.z_pf_coil_upper[pf_d.n_cs_pf_coils - 1]
            / (
                pf_d.r_pf_coil_outer[pf_d.n_cs_pf_coils - 1]
                - pf_d.r_pf_coil_inner[pf_d.n_cs_pf_coils - 1]
            )
        )

        if noh > nohmax:
            logger.error(
                "Max no. of segments noh for OH coil > nohmax; "
                "increase dr_cs lower bound"
                f"{noh=} {nohmax=} {self.data.build.dr_cs=}"
            )

        noh = min(noh, nohmax)

        # TODO In FNSF case, noh = -7! noh should always be positive. Fortran
        # array allocation with -ve bound previously coerced to 0
        noh = max(noh, 0)

        roh = np.zeros(noh)
        zoh = np.zeros(noh)

        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            roh[:] = pf_d.r_cs_middle

            delzoh = (
                2.0e0 * pf_d.z_pf_coil_upper[pf_d.n_cs_pf_coils - 1] / noh
            )  # z_pf_coil_upper(n_cs_pf_coils) is the half-height of the coil
            for i in range(noh):
                zoh[i] = pf_d.z_pf_coil_upper[pf_d.n_cs_pf_coils - 1] - delzoh * (
                    0.5e0 + i
                )

        rplasma[0] = self.data.physics.rmajor  # assumes nplas==1
        zplasma[0] = 0.0

        # Central Solenoid / plasma mutual inductance
        #
        # Improved calculation: Each Central Solenoid segment is now split into two
        # filaments, of radius reqv+deltar and reqv-deltar, respectively.
        # The mutual inductance
        # of the segment with a plasma circuit is the mean of that calculated
        # using the two equivalent filaments.
        # Formulas and tables for the calculation of mutual and self-inductance
        # [Revised], Rosa and Grover, Scientific papers of the Bureau of Standards,
        # No. 169, 3rd ed., 1916. page 33

        for i in range(nplas):
            rc[i] = rplasma[i]
            zc[i] = zplasma[i]

        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            xohpl = 0.0
            if self.data.build.dr_cs >= delzoh:
                deltar = math.sqrt((self.data.build.dr_cs**2 - delzoh**2) / 12.0e0)
            else:
                # Set deltar to something small and +ve instead; allows solver
                # to continue and hopefully be constrained away from this point
                deltar = 1.0e-6

            for i in range(noh):
                rp = roh[i]
                zp = zoh[i]

                reqv = rp * (1.0e0 + delzoh**2 / (24.0e0 * rp**2))

                xcin, _br, _bz, _psi = calculate_b_field_at_point(
                    r_current_loop=rc,
                    z_current_loop=zc,
                    c_current_loop=cc,
                    r_test_point=reqv - deltar,
                    z_test_point=zp,
                )
                xcout, _br, _bz, _psi = calculate_b_field_at_point(
                    r_current_loop=rc,
                    z_current_loop=zc,
                    c_current_loop=cc,
                    r_test_point=reqv + deltar,
                    z_test_point=zp,
                )

                for ii in range(nplas):
                    xc[ii] = 0.5e0 * (xcin[ii] + xcout[ii])
                    xohpl += xc[ii]

            pf_d.ind_pf_cs_plasma_mutual[
                pf_d.n_pf_cs_plasma_circuits - 1, pf_d.n_cs_pf_coils - 1
            ] = xohpl / (nplas * noh) * pf_d.n_pf_coil_turns[pf_d.n_cs_pf_coils - 1]
            pf_d.ind_pf_cs_plasma_mutual[
                pf_d.n_cs_pf_coils - 1, pf_d.n_pf_cs_plasma_circuits - 1
            ] = pf_d.ind_pf_cs_plasma_mutual[
                pf_d.n_pf_cs_plasma_circuits - 1, pf_d.n_cs_pf_coils - 1
            ]

        # Plasma self inductance
        pf_d.ind_pf_cs_plasma_mutual[
            pf_d.n_pf_cs_plasma_circuits - 1, pf_d.n_pf_cs_plasma_circuits - 1
        ] = self.data.physics.ind_plasma

        # PF coil / plasma mutual inductances
        ncoils = 0

        for i in range(pf_d.n_pf_coil_groups):
            xpfpl = 0.0
            ncoils += pf_d.n_pf_coils_in_group[i]
            rp = pf_d.r_pf_coil_middle[ncoils - 1]
            zp = pf_d.z_pf_coil_middle[ncoils - 1]
            xc, _br, _bz, _psi = calculate_b_field_at_point(
                r_current_loop=rc,
                z_current_loop=zc,
                c_current_loop=cc,
                r_test_point=rp,
                z_test_point=zp,
            )
            for ii in range(nplas):
                xpfpl += xc[ii]

            for j in range(pf_d.n_pf_coils_in_group[i]):
                ncoilj = ncoils + 1 - (j + 1)
                pf_d.ind_pf_cs_plasma_mutual[
                    ncoilj - 1, pf_d.n_pf_cs_plasma_circuits - 1
                ] = xpfpl / nplas * pf_d.n_pf_coil_turns[ncoilj - 1]
                pf_d.ind_pf_cs_plasma_mutual[
                    pf_d.n_pf_cs_plasma_circuits - 1, ncoilj - 1
                ] = pf_d.ind_pf_cs_plasma_mutual[
                    ncoilj - 1, pf_d.n_pf_cs_plasma_circuits - 1
                ]

        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            # Central Solenoid self inductance
            a = pf_d.r_cs_middle  # mean radius of coil
            b = 2.0e0 * pf_d.z_pf_coil_upper[pf_d.n_cs_pf_coils - 1]  # length of coil
            c = (
                pf_d.r_pf_coil_outer[pf_d.n_cs_pf_coils - 1]
                - pf_d.r_pf_coil_inner[pf_d.n_cs_pf_coils - 1]
            )  # radial winding thickness
            pf_d.ind_pf_cs_plasma_mutual[
                pf_d.n_cs_pf_coils - 1, pf_d.n_cs_pf_coils - 1
            ] = _pf_self_inductance(
                a, b, c, pf_d.n_pf_coil_turns[pf_d.n_cs_pf_coils - 1]
            )

            # Central Solenoid / PF coil mutual inductances
            for i in range(noh):
                rc[i] = roh[i]
                zc[i] = zoh[i]

            ncoils = 0
            for i in range(pf_d.n_pf_coil_groups):
                xohpf = 0.0
                ncoils += pf_d.n_pf_coils_in_group[i]
                rp = pf_d.r_pf_coil_middle[ncoils - 1]
                zp = pf_d.z_pf_coil_middle[ncoils - 1]
                xc, _br, _bz, _psi = calculate_b_field_at_point(
                    r_current_loop=rc,
                    z_current_loop=zc,
                    c_current_loop=cc,
                    r_test_point=rp,
                    z_test_point=zp,
                )
                for ii in range(noh):
                    xohpf += xc[ii]

                for j in range(pf_d.n_pf_coils_in_group[i]):
                    ncoilj = ncoils + 1 - (j + 1)
                    pf_d.ind_pf_cs_plasma_mutual[ncoilj - 1, pf_d.n_cs_pf_coils - 1] = (
                        xohpf
                        * pf_d.n_pf_coil_turns[ncoilj - 1]
                        * pf_d.n_pf_coil_turns[pf_d.n_cs_pf_coils - 1]
                        / noh
                    )
                    pf_d.ind_pf_cs_plasma_mutual[pf_d.n_cs_pf_coils - 1, ncoilj - 1] = (
                        pf_d.ind_pf_cs_plasma_mutual[ncoilj - 1, pf_d.n_cs_pf_coils - 1]
                    )

        # PF coil - PF coil inductances
        n_pf_coils_excluding_cs = pf_d.n_cs_pf_coils
        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            n_pf_coils_excluding_cs -= 1

        for i in range(n_pf_coils_excluding_cs):
            for j in range(n_pf_coils_excluding_cs - 1):
                jj = j + 1 + 1 if j >= i else j + 1

                zc[j] = pf_d.z_pf_coil_middle[jj - 1]
                rc[j] = pf_d.r_pf_coil_middle[jj - 1]

            rp = pf_d.r_pf_coil_middle[i]
            zp = pf_d.z_pf_coil_middle[i]
            xc, _br, _bz, _psi = calculate_b_field_at_point(
                r_current_loop=rc,
                z_current_loop=zc,
                c_current_loop=cc,
                r_test_point=rp,
                z_test_point=zp,
            )
            for k in range(n_pf_coils_excluding_cs):
                if k < i:
                    pf_d.ind_pf_cs_plasma_mutual[i, k] = (
                        xc[k] * pf_d.n_pf_coil_turns[k] * pf_d.n_pf_coil_turns[i]
                    )
                elif k == i:
                    rl = abs(
                        pf_d.z_pf_coil_upper[k] - pf_d.z_pf_coil_lower[k]
                    ) / math.sqrt(np.pi)
                    pf_d.ind_pf_cs_plasma_mutual[k, k] = (
                        constants.RMU0
                        * pf_d.n_pf_coil_turns[k] ** 2
                        * pf_d.r_pf_coil_middle[k]
                        * (math.log(8.0e0 * pf_d.r_pf_coil_middle[k] / rl) - 1.75e0)
                    )
                else:
                    pf_d.ind_pf_cs_plasma_mutual[i, k] = (
                        xc[k - 1] * pf_d.n_pf_coil_turns[k] * pf_d.n_pf_coil_turns[i]
                    )

        # Output section
        if not output:
            return

        op.oheadr(self.outfile, "PF Coil Inductances")
        op.ocmmnt(self.outfile, "Inductance matrix [H]:")
        op.oblnkl(self.outfile)
        with np.printoptions(precision=1):
            n_pf_cs = pf_d.n_pf_cs_plasma_circuits
            for ig in range(n_pf_coils_excluding_cs):
                op.write(
                    self.outfile,
                    f"{ig + 1}\t{pf_d.ind_pf_cs_plasma_mutual[:n_pf_cs, ig]}",
                )

            if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
                op.write(
                    self.outfile,
                    f"CS\t{pf_d.ind_pf_cs_plasma_mutual[:n_pf_cs, n_pf_cs - 2]}",
                )

            op.write(
                self.outfile,
                f"Plasma\t{pf_d.ind_pf_cs_plasma_mutual[:n_pf_cs, n_pf_cs - 1]}",
            )
        # Output to MFILE for use in other modules
        for coil in range(pf_d.n_pf_cs_plasma_circuits):
            for circuit in range(pf_d.n_pf_cs_plasma_circuits):
                op.ovarre(
                    self.mfile,
                    f"Mutual inductance between PF/CS/plasma circuits {coil} "
                    f"and {circuit} (H)",
                    f"(ind_pf_cs_plasma_mutual[{coil},_{circuit}])",
                    pf_d.ind_pf_cs_plasma_mutual[coil, circuit],
                )

    def outpf(self):
        """Routine to write output from PF coil module to file.


        This routine writes the PF coil information to the output file.
        """
        pf_d = self.data.pf_coil

        op.oheadr(self.outfile, "Central Solenoid and PF Coils")

        op.ovarre(
            self.mfile,
            "Existence_of_central_solenoid",
            "(i_cs_use)",
            self.data.build.i_cs_use,
        )
        if CSUseModel(self.data.build.i_cs_use) == CSUseModel.NO_CENTRAL_SOLENOID:
            op.ocmmnt(self.outfile, "No central solenoid included")
            op.oblnkl(self.outfile)
        elif pf_d.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            op.ocmmnt(self.outfile, "Superconducting central solenoid")

            op.ovarre(
                self.outfile,
                "Central solenoid superconductor material",
                "(i_cs_superconductor)",
                pf_d.i_cs_superconductor,
            )

            op.ocmmnt(
                self.outfile,
                f"Superconductor used: "
                f"{SuperconductorModel(pf_d.i_cs_superconductor).full_name}",
            )
            op.oblnkl(self.outfile)
            op.ovarre(
                self.outfile,
                "CS superconductor operating temperature (K)",
                "(temp_cs_superconductor_operating)",
                pf_d.temp_cs_superconductor_operating,
            )
            op.ovarre(
                self.outfile,
                "CS temperature margin (K)",
                "(temp_cs_superconductor_margin)",
                pf_d.temp_cs_superconductor_margin,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Minimum permitted temperature margin (K)",
                "(temp_cs_superconductor_margin_min)",
                self.data.tfcoil.temp_cs_superconductor_margin_min,
            )

            op.oblnkl(self.outfile)
            op.ocmmnt(self.outfile, "----------------------------")

            op.osubhd(self.outfile, "Central Solenoid Current Density Limits :")
            op.ovarre(
                self.outfile,
                "Maximum field at Beginning Of Pulse (T)",
                "(b_cs_peak_pulse_start)",
                pf_d.b_cs_peak_pulse_start,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Critical superconductor current density at BOP [A/m²]",
                "(j_cs_conductor_critical_pulse_start)",
                pf_d.j_cs_conductor_critical_pulse_start,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Critical cable current density at BOP [A/m²]",
                "(jcableoh_bop)",
                pf_d.jcableoh_bop,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Allowable overall current density at BOP [A/m²]",
                "(j_cs_critical_pulse_start)",
                pf_d.j_cs_critical_pulse_start,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Actual overall current density at BOP [A/m²]",
                "(j_cs_pulse_start)",
                pf_d.j_cs_pulse_start,
                "OP ",
            )
            op.oblnkl(self.outfile)
            op.ovarre(
                self.outfile,
                "Maximum field at End Of Flattop [T]",
                "(b_cs_peak_flat_top_end)",
                pf_d.b_cs_peak_flat_top_end,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Critical superconductor current density at EOF [A/m²]",
                "(j_cs_conductor_critical_flat_top_end)",
                pf_d.j_cs_conductor_critical_flat_top_end,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Critical cable current density at EOF [A/m²]",
                "(jcableoh_eof)",
                pf_d.jcableoh_eof,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Allowable overall current density at EOF [A/m²]",
                "(j_cs_critical_flat_top_end)",
                pf_d.j_cs_critical_flat_top_end,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Actual overall current density at EOF [A/m²]",
                "(j_cs_flat_top_end)",
                pf_d.j_cs_flat_top_end,
            )
            for i in range(len(pf_d.r_pf_cs_current_filaments)):
                op.ovarre(
                    self.mfile,
                    f"Radial position of CS filament {i}",
                    f"r_pf_cs_current_filaments{i}",
                    pf_d.r_pf_cs_current_filaments[i],
                )
            for i in range(len(pf_d.z_pf_cs_current_filaments)):
                op.ovarre(
                    self.mfile,
                    f"Vertical position of CS filament {i}",
                    f"z_pf_cs_current_filaments{i}",
                    pf_d.z_pf_cs_current_filaments[i],
                )
            op.oblnkl(self.outfile)

            op.ocmmnt(self.outfile, "----------------------------")
            op.osubhd(self.outfile, "CS Stresses:")

            op.ovarre(
                self.outfile,
                "Allowable stress in CS steel (Pa)",
                "(stress_cs_steel_max)",
                pf_d.stress_cs_steel_max,
            )
            op.ovarre(
                self.outfile,
                "Hoop stress in CS steel (Pa)",
                "(stress_hoop_cs_inner)",
                pf_d.stress_hoop_cs_inner,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Axial stress in CS steel (Pa)",
                "(stress_z_cs_self_peak_midplane)",
                pf_d.stress_z_cs_self_peak_midplane,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Radial stress in CS steel at midplane at coil centre (Pa)",
                "(stress_radial_cs_peak)",
                pf_d.stress_radial_cs_peak,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Radial stress in CS steel at inboard edge (Pa)",
                "(stress_radial_cs_inner)",
                pf_d.stress_radial_cs_inner,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Maximum shear stress in CS steel for the Tresca criterion (Pa)",
                "(stress_shear_cs_peak)",
                pf_d.stress_shear_cs_peak,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Maximum von Mises stress in CS steel (Pa)",
                "(stress_mises_cs_peak)",
                pf_d.stress_mises_cs_peak,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Axial force in CS (N)",
                "(forc_z_cs_self_peak_midplane)",
                pf_d.forc_z_cs_self_peak_midplane,
                "OP ",
            )
            op.ovarre(
                self.outfile,
                "Residual manufacturing strain in CS superconductor material",
                "(str_cs_con_res)",
                self.data.tfcoil.str_cs_con_res,
            )

            op.oblnkl(self.outfile)
            # only output CS fatigue model for pulsed reactor design
            if self.data.physics.f_c_plasma_inductive > 0.0e-4:
                op.ovarre(
                    self.outfile,
                    "Residual hoop stress in CS Steel (Pa)",
                    "(residual_sig_hoop)",
                    self.data.cs_fatigue.residual_sig_hoop,
                )
                op.ovarre(
                    self.outfile,
                    "Minimum burn time (s)",
                    "(t_burn_min)",
                    self.data.constraints.t_burn_min,
                )
                op.ovarre(
                    self.outfile,
                    "Initial vertical crack size (m)",
                    "(t_crack_vertical)",
                    self.data.cs_fatigue.t_crack_vertical,
                )
                op.ovarre(
                    self.outfile,
                    "Initial radial crack size (m)",
                    "(t_crack_radial)",
                    self.data.cs_fatigue.t_crack_radial,
                )

                op.ovarre(
                    self.outfile,
                    "Allowable number of cycles till CS fracture",
                    "(n_cycle)",
                    self.data.cs_fatigue.n_cycle,
                    "OP ",
                )
                op.ovarre(
                    self.outfile,
                    "Minimum number of cycles required till CS fracture",
                    "(n_cycle_min)",
                    self.data.cs_fatigue.n_cycle_min,
                    "OP ",
                )
            # Check whether CS coil is hitting any limits
            if (
                abs(pf_d.j_cs_flat_top_end)
                > 0.99e0
                * abs(self.data.constraints.fjohc * pf_d.j_cs_critical_flat_top_end)
            ) or (
                abs(pf_d.j_cs_pulse_start)
                > 0.99e0
                * abs(self.data.constraints.fjohc0 * pf_d.j_cs_critical_pulse_start)
            ):
                pf_d.cslimit = True

            if pf_d.j_cs_flat_top_end / pf_d.j_cs_critical_flat_top_end > 0.7:
                logger.error(
                    "j_cs_flat_top_end / j_cs_critical_flat_top_end "
                    "shouldn't be above 0.7 "
                    "for engineering reliability"
                )

            if pf_d.j_cs_pulse_start / pf_d.j_cs_critical_pulse_start > 0.7:
                logger.error(
                    "j_cs_pulse_start / j_cs_critical_pulse_start "
                    "shouldn't be above 0.7 "
                    "for engineering reliability"
                )

            if (
                pf_d.temp_cs_superconductor_margin
                < 1.01e0 * self.data.tfcoil.temp_cs_superconductor_margin_min
            ):
                pf_d.cslimit = True
            if not pf_d.cslimit:
                logger.warning(
                    "CS not using max current density: "
                    "further optimisation may be possible"
                )

            # REBCO fractures in strains above ~+/- 0.7%
            if (
                SuperconductorModel(pf_d.i_pf_superconductor).material
                == SuperconductorMaterial.REBCO
            ) and abs(self.data.tfcoil.str_cs_con_res) > 0.7e-2:
                logger.error(
                    "Non physical strain used in CS. "
                    "Use superconductor strain < +/- 0.7%"
                )

            if (
                SuperconductorModel(pf_d.i_pf_superconductor).material
                == SuperconductorMaterial.REBCO
                and abs(self.data.tfcoil.str_pf_con_res) > 0.7e-2
            ):
                logger.error(
                    "Non physical strain used in PF. "
                    "Use superconductor strain < +/- 0.7%"
                )

        else:
            op.ocmmnt(self.outfile, "Resistive central solenoid")

        op.oblnkl(self.outfile)
        op.ocmmnt(self.outfile, "----------------------------")
        op.oblnkl(self.outfile)

        if pf_d.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            op.oblnkl(self.outfile)
            op.ocmmnt(self.outfile, "Superconducting PF coils")

            op.ovarre(
                self.outfile,
                "PF coil superconductor material",
                "(i_pf_superconductor)",
                pf_d.i_pf_superconductor,
            )

            op.ocmmnt(
                self.outfile,
                "Superconductor used: "
                f"{SuperconductorModel(pf_d.i_pf_superconductor).full_name}",
            )

            op.ovarre(
                self.outfile, "Copper fraction in conductor", "(fcupfsu)", pf_d.fcupfsu
            )

            op.osubhd(self.outfile, "PF Coil Case Stress :")
            op.ovarre(
                self.outfile,
                "Maximum permissible tensile stress (MPa)",
                "(sigpfcalw)",
                pf_d.sigpfcalw,
            )
            op.ovarre(
                self.outfile,
                "JxB hoop force fraction supported by case",
                "(sigpfcf)",
                pf_d.sigpfcf,
            )

        else:
            op.oblnkl(self.outfile)
            op.ocmmnt(self.outfile, "Resistive PF coils")

            op.osubhd(self.outfile, "Resistive Power :")
            op.ovarre(
                self.outfile,
                "PF coil resistive power (W)",
                "(p_pf_coil_resistive_total_flat_top)",
                pf_d.p_pf_coil_resistive_total_flat_top,
                "OP ",
            )
            if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
                op.ovarre(
                    self.outfile,
                    "Central solenoid resistive power (W)",
                    "(p_cs_resistive_flat_top)",
                    pf_d.p_cs_resistive_flat_top,
                    "OP ",
                )

        n_pf_coils_excluding_cs = pf_d.n_cs_pf_coils
        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            n_pf_coils_excluding_cs -= 1

        op.osubhd(self.outfile, "Geometry of PF coils, central solenoid and plasma:")
        op.oblnkl(self.outfile)
        # PF coils
        pf_coil_geometry_rows = [
            [
                f"PF {k + 1}",
                f"{pf_d.r_pf_coil_middle[k]:.2e}",
                f"{pf_d.z_pf_coil_middle[k]:.2e}",
                f"{pf_d.r_pf_coil_outer[k] - pf_d.r_pf_coil_inner[k]:.2e}",
                f"{abs(pf_d.z_pf_coil_upper[k] - pf_d.z_pf_coil_lower[k]):.2e}",
                f"{pf_d.n_pf_coil_turns[k]:.2e}",
            ]
            for k in range(n_pf_coils_excluding_cs)
        ]

        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            cs_index = pf_d.n_cs_pf_coils - 1
            pf_centre = abs(
                pf_d.z_pf_coil_upper[cs_index] - pf_d.z_pf_coil_lower[cs_index]
            )
            pf_coil_geometry_rows.append([
                "CS",
                f"{pf_d.r_pf_coil_middle[cs_index]:.2e}",
                f"{pf_d.z_pf_coil_middle[cs_index]:.2e}",
                f"{pf_d.r_pf_coil_outer[cs_index] - pf_d.r_pf_coil_inner[cs_index]:.2e}",
                f"{pf_centre:.2e}",
                f"{pf_d.n_pf_coil_turns[cs_index]:.2e}",
            ])

        pf_coil_geometry_rows.append([
            "Plasma",
            f"{self.data.physics.rmajor:.2e}",
            "0.0e0",
            f"{2.0e0 * self.data.physics.rminor:.2e}",
            f"{2.0e0 * self.data.physics.rminor * self.data.physics.kappa:.2e}",
            "1.0e0",
        ])

        op.write(
            self.outfile,
            tabulate(
                pf_coil_geometry_rows,
                headers=["Coil", "R(m)", "Z(m)", "dR(m)", "dZ(m)", "turns"],
                tablefmt="plain",
                disable_numparse=True,
            ),
        )

        for k in range(n_pf_coils_excluding_cs):
            op.ovarre(
                self.mfile,
                f"PF coil {k + 1} radius (m)",
                f"(r_pf_coil_middle[{k + 1}])",
                pf_d.r_pf_coil_middle[k],
            )
            op.ovarre(
                self.mfile,
                f"PF coil {k + 1} vertical position (m)",
                f"(z_pf_coil_middle[{k + 1}])",
                pf_d.z_pf_coil_middle[k],
            )
            op.ovarre(
                self.mfile,
                f"PF coil {k + 1} radial thickness (m)",
                f"(pfdr({k + 1}))",
                pf_d.r_pf_coil_outer[k] - pf_d.r_pf_coil_inner[k],
            )
            op.ovarre(
                self.mfile,
                f"PF coil {k + 1} vertical thickness (m)",
                f"(pfdz({k + 1}))",
                pf_d.z_pf_coil_upper[k] - pf_d.z_pf_coil_lower[k],
            )
            op.ovarre(
                self.mfile,
                f"PF coil {k + 1} turns",
                f"(n_pf_coil_turns[{k + 1}])",
                pf_d.n_pf_coil_turns[k],
            )
            op.ovarre(
                self.mfile,
                f"PF coil {k + 1} current (MA)",
                f"(c_pf_cs_coils_peak_ma[{k + 1}])",
                pf_d.c_pf_cs_coils_peak_ma[k],
            )
            op.ovarre(
                self.mfile,
                f"PF coil {k + 1} field (T)",
                f"(b_pf_coil_inner_peak[{k + 1}])",
                pf_d.b_pf_coil_inner_peak[k],
            )
        for time in range(6):
            op.ovarre(
                self.mfile,
                f"CS coil midplane axial stress at time point {time} (MPa)",
                f"(stress_z_cs_self_midplane_profile[{time}])",
                pf_d.stress_z_cs_self_midplane_profile[time],
            )
        for position, stress in enumerate(pf_d.stress_z_cs_self_profile.tolist()):
            op.ovarre(
                self.mfile,
                f"CS coil axial stress at position {position} (MPa)",
                f"(stress_z_cs_self_profile_{position})",
                stress,
            )
        self.tf_pf_collision_detector()

        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            op.ovarre(
                self.mfile,
                "Central solenoid radius (m)",
                "(r_pf_coil_middle[n_cs_pf_coils-1])",
                pf_d.r_pf_coil_middle[pf_d.n_cs_pf_coils - 1],
            )
            op.ovarre(
                self.mfile,
                "Central solenoid vertical position (m)",
                "(z_pf_coil_middle[n_cs_pf_coils-1])",
                pf_d.z_pf_coil_middle[pf_d.n_cs_pf_coils - 1],
            )
            op.ovarre(
                self.mfile,
                "Central solenoid radial thickness (m)",
                "(ohdr)",
                (
                    pf_d.r_pf_coil_outer[pf_d.n_cs_pf_coils - 1]
                    - pf_d.r_pf_coil_inner[pf_d.n_cs_pf_coils - 1]
                ),
            )
            op.ovarre(
                self.mfile,
                "Central solenoid turns",
                "(n_pf_coil_turns[n_cs_pf_coils-1])",
                pf_d.n_pf_coil_turns[pf_d.n_cs_pf_coils - 1],
            )
            op.ovarre(
                self.mfile,
                "Central solenoid current (MA)",
                "(c_pf_cs_coils_peak_ma[n_cs_pf_coils-1])",
                pf_d.c_pf_cs_coils_peak_ma[pf_d.n_cs_pf_coils - 1],
            )
            op.ovarre(
                self.mfile,
                "Central solenoid field (T)",
                "(b_pf_coil_inner_peak[n_cs_pf_coils-1])",
                pf_d.b_pf_coil_inner_peak[pf_d.n_cs_pf_coils - 1],
            )

        op.oblnkl(self.outfile)
        op.ocmmnt(self.outfile, "----------------------------")
        op.oblnkl(self.outfile)

        op.osubhd(self.outfile, "PF Coil Information at Peak Current:")

        headers = [
            "Coil",
            "Peak Current (MA)",
            "Critical J (A/m²)",
            "Peak J (A/m²)",
            "Critical J Ratio (-)",
            "Cond. Mass (kg)",
            "Steel Mass (kg)",
            "Field (T)",
        ]
        rows = []

        # PF coils
        for k in range(n_pf_coils_excluding_cs):
            if pf_d.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
                rows.append([
                    f"PF {k + 1}",
                    f"{pf_d.c_pf_cs_coils_peak_ma[k]:.3e}",
                    f"{pf_d.j_pf_wp_critical[k]:.3e}",
                    f"{pf_d.j_pf_coil_wp_peak[k]:.3e}",
                    f"{pf_d.j_pf_coil_wp_peak[k] / pf_d.j_pf_wp_critical[k]:.3e}",
                    f"{pf_d.m_pf_coil_conductor[k]:.3e}",
                    f"{pf_d.m_pf_coil_structure[k]:.3e}",
                    f"{pf_d.b_pf_coil_inner_peak[k]:.3e}",
                ])
            else:
                rows.append([
                    f"PF {k + 1}",
                    f"{pf_d.c_pf_cs_coils_peak_ma[k]:.3e}",
                    "-1.0e0",
                    f"{pf_d.j_pf_coil_wp_peak[k]:.3e}",
                    "1.0e0",
                    f"{pf_d.m_pf_coil_conductor[k]:.3e}",
                    f"{pf_d.m_pf_coil_structure[k]:.3e}",
                    f"{pf_d.b_pf_coil_inner_peak[k]:.3e}",
                ])

        # Central Solenoid, if present
        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            cs_index = pf_d.n_cs_pf_coils - 1
            cs_peak_j = max(abs(pf_d.j_cs_pulse_start), abs(pf_d.j_cs_flat_top_end))
            if pf_d.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
                # Issue #328
                rows.append([
                    "CS",
                    f"{pf_d.c_pf_cs_coils_peak_ma[cs_index]:.3e}",
                    f"{pf_d.j_pf_wp_critical[cs_index]:.3e}",
                    f"{cs_peak_j:.3e}",
                    f"{(cs_peak_j / pf_d.j_pf_wp_critical[cs_index]):.3e}",
                    f"{pf_d.m_pf_coil_conductor[cs_index]:.3e}",
                    f"{pf_d.m_pf_coil_structure[cs_index]:.3e}",
                    f"{pf_d.b_pf_coil_inner_peak[cs_index]:.3e}",
                ])
            else:
                rows.append([
                    "CS",
                    f"{pf_d.c_pf_cs_coils_peak_ma[cs_index]:.3e}",
                    "-1.0e0",
                    f"{cs_peak_j:.3e}",
                    "1.0e0",
                    f"{pf_d.m_pf_coil_conductor[cs_index]:.3e}",
                    f"{pf_d.m_pf_coil_structure[cs_index]:.3e}",
                    f"{pf_d.b_pf_coil_inner_peak[cs_index]:.3e}",
                ])

        rows.append([
            "Total",
            f"{pf_d.cur_pf_cs_peak_sum_ma:.3e}",
            "",
            "",
            "",
            f"{pf_d.m_pf_coil_conductor_total:.3e}",
            f"{pf_d.m_pf_coil_structure_total:.3e}",
            "",
        ])

        op.oblnkl(self.outfile)
        op.write(
            self.outfile,
            tabulate(rows, headers=headers, tablefmt="plain", disable_numparse=True),
        )

        op.oblnkl(self.outfile)
        op.ocmmnt(self.outfile, "----------------------------")
        op.oblnkl(self.outfile)

        op.osubhd(self.outfile, "PF coil current scaling information :")
        op.ovarre(
            self.outfile, "Sum of squares of residuals ", "(ssq0)", pf_d.ssq0, "OP "
        )
        op.ovarre(self.outfile, "Smoothing parameter ", "(alfapf)", pf_d.alfapf)

    def outvolt(self):
        """Writes volt-second information to output file.

        This routine writes the PF coil volt-second data to the
        output file.
        """
        op.oheadr(self.outfile, "Volt Second Consumption")

        pf = self.data.pf_coil
        headers = ["", "Start-up (Vs)", "Burn (Vs)", "Total (Vs)"]
        rows = [
            [
                "PF coils",
                f"{pf.vs_pf_coils_total_ramp:.2f}",
                f"{pf.vs_pf_coils_total_burn:.2f}",
                f"{pf.vs_pf_coils_total_pulse:.2f}",
            ],
            [
                "CS coil",
                f"{pf.vs_cs_ramp:.2f}",
                f"{pf.vs_cs_burn:.2f}",
                f"{pf.vs_cs_total_pulse:.2f}",
            ],
            [
                "Total",
                f"{pf.vs_cs_pf_total_ramp:.2f}",
                f"{pf.vs_cs_pf_total_burn:.2f}",
                f"{pf.vs_cs_pf_total_pulse:.2f}",
            ],
        ]

        op.oblnkl(self.outfile)
        op.write(
            self.outfile,
            tabulate(rows, headers=headers, tablefmt="plain", disable_numparse=True),
        )
        op.oblnkl(self.outfile)
        op.ovarre(
            self.outfile,
            "Total volt-second consumption by coils (Wb)",
            "(vs_cs_pf_total_pulse)",
            self.data.pf_coil.vs_cs_pf_total_pulse,
            "OP",
        )
        op.ovarre(
            self.outfile,
            "Total volt-second available for burn phase (Wb)",
            "(vs_cs_pf_total_burn)",
            self.data.pf_coil.vs_cs_pf_total_burn,
            "OP",
        )

        op.osubhd(self.outfile, "Summary of volt-second consumption by circuit (Wb):")
        op.oblnkl(self.outfile)
        headers = ["Circuit", "BOP", "BOF", "EOF"]
        rows = []
        n_pf_coil_circuits = pf.n_pf_cs_plasma_circuits - 1
        if CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID:
            n_pf_coil_circuits -= 1
        for k in range(n_pf_coil_circuits):
            rows.append([
                f"PF {k + 1}",
                f"{pf.vs_pf_cs_circuit[k, 0]:.3f}",
                f"{pf.vs_pf_cs_circuit[k, 1]:.3f}",
                f"{pf.vs_pf_cs_circuit[k, 2]:.3f}",
            ])

        n_cs = pf.n_cs_pf_coils - 1
        rows.append([
            "CS coil",
            f"{pf.vs_pf_cs_circuit[n_cs, 0]:.3f}",
            f"{pf.vs_pf_cs_circuit[n_cs, 1]:.3f}",
            f"{pf.vs_pf_cs_circuit[n_cs, 2]:.3f}",
        ])
        op.oblnkl(self.outfile)
        op.write(
            self.outfile,
            tabulate(rows, headers=headers, tablefmt="plain", disable_numparse=True),
        )
        op.oblnkl(self.outfile)

        op.oshead(self.outfile, "Waveforms")
        op.ocmmnt(self.outfile, "Currents (Amps/coil) as a function of time:")
        op.oblnkl(self.outfile)

        op.write(self.outfile, "Times (s)")

        headers = ["Coil"]
        pulse_timings = PulseTimings(
            t_plant_pulse_coil_precharge=self.data.times.t_plant_pulse_coil_precharge,
            t_plant_pulse_plasma_current_ramp_up=self.data.times.t_plant_pulse_plasma_current_ramp_up,
            t_plant_pulse_fusion_ramp=self.data.times.t_plant_pulse_fusion_ramp,
            t_plant_pulse_burn=self.data.times.t_plant_pulse_burn,
            t_plant_pulse_plasma_current_ramp_down=self.data.times.t_plant_pulse_plasma_current_ramp_down,
            t_plant_pulse_dwell=self.data.times.t_plant_pulse_dwell,
        )
        for k in range(pulse_timings.n_pf_active_points_total):
            label = pulse_timings.POINT_ABBREVIATIONS[k]
            headers.append(label)
        rows = []
        for k in range(pulse_timings.n_pf_active_points_total):
            rows += [f"{pulse_timings.pf_active_cumulative[k]:.2f}"]
        op.write(
            self.outfile,
            tabulate(
                [rows], headers=headers[1:], tablefmt="plain", disable_numparse=True
            ),
        )

        op.oblnkl(self.outfile)
        op.write(self.outfile, "Currents (A)")
        op.ocmmnt(self.outfile, "Circuit:")

        rows = []

        pf_d = self.data.pf_coil
        cpft = self.data.pf_coil.c_pf_coil_turn
        nturn = self.data.pf_coil.n_pf_coil_turns
        se_ft_eft = (
            self.data.pf_coil.f_j_cs_start_end_flat_top
            / pf_d.f_j_cs_start_pulse_end_flat_top
        )
        inv_st_pulse = 1.0e0 / pf_d.f_j_cs_start_pulse_end_flat_top

        for k in range(self.data.pf_coil.n_pf_cs_plasma_circuits - 1):
            if (
                CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID
            ) and (k == self.data.pf_coil.n_pf_cs_plasma_circuits - 2):
                line = ["CS"]
            else:
                line = [f"PF {k + 1}"]
            for jj in range(6):
                line += [f"{cpft[k, jj] * self.data.pf_coil.n_pf_coil_turns[k]:.3e}"]
            rows.append(line)

        line = ["Plasma"]
        for jj in range(6):
            line += [f"{cpft[self.data.pf_coil.n_pf_cs_plasma_circuits - 1, jj]:.3e}"]
        rows.append(line)

        op.oblnkl(self.outfile)
        op.write(
            self.outfile,
            tabulate(rows, headers=headers, tablefmt="plain", disable_numparse=True),
        )

        op.oblnkl(self.outfile)

        op.ocmmnt(self.outfile, "This consists of: CS coil field balancing:")
        rows = []
        for k in range(pf_d.n_pf_cs_plasma_circuits - 1):
            if (
                CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID
            ) and (k == self.data.pf_coil.n_pf_cs_plasma_circuits - 2):
                rows.append([
                    "CS",
                    f"{cpft[k, 0] * pf_d.n_pf_coil_turns[k]:.3e}",
                    f"{cpft[k, 1] * nturn[k]:.3e}",
                    f"{-cpft[k, 1] * nturn[k] * se_ft_eft:.3e}",
                    f"{-cpft[k, 1] * nturn[k] * se_ft_eft:.3e}",
                    f"{-cpft[k, 1] * nturn[k] * inv_st_pulse:.3e}",
                    f"{cpft[k, 5] * nturn[k]:.3e}",
                ])
            else:
                rows.append([
                    f"PF {k + 1}",
                    f"{cpft[k, 0] * pf_d.n_pf_coil_turns[k]:.3e}",
                    f"{cpft[k, 1] * nturn[k]:.3e}",
                    f"{-cpft[k, 1] * nturn[k] * se_ft_eft:.3e}",
                    f"{-cpft[k, 1] * nturn[k] * se_ft_eft:.3e}",
                    f"{-cpft[k, 1] * nturn[k] * inv_st_pulse:.3e}",
                    f"{cpft[k, 5] * nturn[k]:.3e}",
                ])

        op.oblnkl(self.outfile)
        op.write(
            self.outfile,
            tabulate(rows, headers=headers, tablefmt="plain", disable_numparse=True),
        )

        op.oblnkl(self.outfile)
        op.ocmmnt(self.outfile, "And: equilibrium field:")
        rows = []
        for k in range(pf_d.n_pf_cs_plasma_circuits - 1):
            if (
                CSUseModel(self.data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID
            ) and (k == self.data.pf_coil.n_pf_cs_plasma_circuits - 2):
                rows.append([
                    "CS",
                    f"{0.0:.3e}",
                    f"{0.0:.3e}",
                    f"{(cpft[k, 2] + cpft[k, 1] * se_ft_eft) * nturn[k]:.3e}",
                    f"{(cpft[k, 3] + cpft[k, 1] * se_ft_eft) * nturn[k]:.3e}",
                    f"{(cpft[k, 4] + cpft[k, 1] * inv_st_pulse) * nturn[k]:.3e}",
                    "0.0e0",
                ])
            else:
                rows.append([
                    f"PF {k + 1}",
                    f"{0.0:.3e}",
                    f"{0.0:.3e}",
                    f"{(cpft[k, 2] + cpft[k, 1] * se_ft_eft) * nturn[k]:.3e}",
                    f"{(cpft[k, 3] + cpft[k, 1] * se_ft_eft) * nturn[k]:.3e}",
                    f"{(cpft[k, 4] + cpft[k, 1] * inv_st_pulse) * nturn[k]:.3e}",
                    "0.0e0",
                ])

        op.oblnkl(self.outfile)
        op.write(
            self.outfile,
            tabulate(rows, headers=headers, tablefmt="plain", disable_numparse=True),
        )

        op.oblnkl(self.outfile)
        op.ovarre(
            self.outfile,
            "Ratio of central solenoid current at beginning of Pulse / end of flat-top",
            "(f_j_cs_start_pulse_end_flat_top)",
            self.data.pf_coil.f_j_cs_start_pulse_end_flat_top,
        )
        op.ovarre(
            self.outfile,
            "Ratio of central solenoid current at beginning of Flat-top / "
            "end of flat-top",
            "(f_j_cs_start_end_flat_top)",
            self.data.pf_coil.f_j_cs_start_end_flat_top,
            "OP ",
        )

        # Add output for the MFILE to parse
        op.ovarre(
            self.mfile,
            "Number of PF circuits including CS and plasma",
            "(n_pf_cs_plasma_circuits)",
            self.data.pf_coil.n_pf_cs_plasma_circuits,
        )
        for k in range(self.data.pf_coil.n_pf_cs_plasma_circuits):
            for jjj in range(6):
                if k == self.data.pf_coil.n_pf_cs_plasma_circuits - 1:
                    circuit_name = f"Plasma Time point {jjj} (A)"
                    circuit_var_name = f"(plasmat{jjj})"
                elif (
                    CSUseModel(self.data.build.i_cs_use)
                    != CSUseModel.NO_CENTRAL_SOLENOID
                ) and (k == self.data.pf_coil.n_pf_cs_plasma_circuits - 2):
                    circuit_name = f"CS Circuit Time point {jjj} (A)"
                    circuit_var_name = f"(cs t{jjj})"
                else:
                    circuit_name = f"PF Circuit {k + 1} Time point {jjj} (A)"
                    circuit_var_name = f"(pfc{k}t{jjj})"

                op.ovarre(
                    self.mfile,
                    circuit_name,
                    circuit_var_name,
                    self.data.pf_coil.c_pf_coil_turn[k, jjj]
                    * self.data.pf_coil.n_pf_coil_turns[k],
                )

    @staticmethod
    def selfinductance(a: float, b: float, c: float, n: float) -> float:
        """Calculates the selfinductance using Bunet's formula.


        This routine calculates the self inductance in Henries
        Radiotron Designers Handbook (4th Edition) chapter 10

        Parameters
        ----------
        a :
            Mean radius of coil [m].
        b :
            Length of coil [m] (given as l in the reference).
        c :
            Radial winding thickness [m].
        n :
            Number of turns.


        Returns
        -------
        :
            The self inductance in Henries.
        """
        return (
            (1.0e-6 / 0.0254e0)
            * a**2
            * n**2
            / (9.0e0 * a + 10.0e0 * b + 8.4e0 * c + 3.2e0 * c * b / a)
        )

    def waveform(self):
        """Sets up the PF coil waveforms.


        This routine sets up the PF coil current waveforms.
        f_c_pf_cs_peak_time_array[i,j] is the current in coil i, at time j,
        normalized to the peak current in that coil at any time.
        """
        nplas = self.data.pf_coil.n_cs_pf_coils + 1
        for it in range(6):
            self.data.pf_coil.f_c_pf_cs_peak_time_array[nplas - 1, it] = 1.0e0

        for ic in range(self.data.pf_coil.n_cs_pf_coils):
            # Find where the peak current occurs
            # Beginning of pulse, t = t_plant_pulse_coil_precharge
            if (
                abs(self.data.pf_coil.c_pf_cs_coil_pulse_start_ma[ic])
                >= abs(self.data.pf_coil.c_pf_cs_coil_pulse_end_ma[ic])
            ) and (
                abs(self.data.pf_coil.c_pf_cs_coil_pulse_start_ma[ic])
                >= abs(self.data.pf_coil.c_pf_cs_coil_flat_top_ma[ic])
            ):
                self.data.pf_coil.c_pf_cs_coils_peak_ma[ic] = (
                    self.data.pf_coil.c_pf_cs_coil_pulse_start_ma[ic]
                )

            # Beginning of flat-top,
            # t = t_plant_pulse_coil_precharge + t_plant_pulse_plasma_current_ramp_up
            if (
                abs(self.data.pf_coil.c_pf_cs_coil_flat_top_ma[ic])
                >= abs(self.data.pf_coil.c_pf_cs_coil_pulse_start_ma[ic])
            ) and (
                abs(self.data.pf_coil.c_pf_cs_coil_flat_top_ma[ic])
                >= abs(self.data.pf_coil.c_pf_cs_coil_pulse_end_ma[ic])
            ):
                self.data.pf_coil.c_pf_cs_coils_peak_ma[ic] = (
                    self.data.pf_coil.c_pf_cs_coil_flat_top_ma[ic]
                )

            # End of flat-top,
            # t = t_plant_pulse_coil_precharge + t_plant_pulse_plasma_current_ramp_up
            #       + t_plant_pulse_fusion_ramp + t_plant_pulse_burn
            if (
                abs(self.data.pf_coil.c_pf_cs_coil_pulse_end_ma[ic])
                >= abs(self.data.pf_coil.c_pf_cs_coil_pulse_end_ma[ic])
            ) and (
                abs(self.data.pf_coil.c_pf_cs_coil_pulse_end_ma[ic])
                >= abs(self.data.pf_coil.c_pf_cs_coil_flat_top_ma[ic])
            ):
                self.data.pf_coil.c_pf_cs_coils_peak_ma[ic] = (
                    self.data.pf_coil.c_pf_cs_coil_pulse_end_ma[ic]
                )

            # Set normalized current waveforms
            self.data.pf_coil.f_c_pf_cs_peak_time_array[ic, 0] = 0.0e0
            self.data.pf_coil.f_c_pf_cs_peak_time_array[ic, 1] = (
                self.data.pf_coil.c_pf_cs_coil_pulse_start_ma[ic]
                / self.data.pf_coil.c_pf_cs_coils_peak_ma[ic]
            )
            self.data.pf_coil.f_c_pf_cs_peak_time_array[ic, 2] = (
                self.data.pf_coil.c_pf_cs_coil_flat_top_ma[ic]
                / self.data.pf_coil.c_pf_cs_coils_peak_ma[ic]
            )
            self.data.pf_coil.f_c_pf_cs_peak_time_array[ic, 3] = (
                self.data.pf_coil.c_pf_cs_coil_flat_top_ma[ic]
                / self.data.pf_coil.c_pf_cs_coils_peak_ma[ic]
            )
            self.data.pf_coil.f_c_pf_cs_peak_time_array[ic, 4] = (
                self.data.pf_coil.c_pf_cs_coil_pulse_end_ma[ic]
                / self.data.pf_coil.c_pf_cs_coils_peak_ma[ic]
            )
            self.data.pf_coil.f_c_pf_cs_peak_time_array[ic, 5] = 0.0e0


@dataclass
class CSGeometry:
    """Data class to hold the geometry parameters of the Central Solenoid (CS) coil."""

    z_cs_coil_upper: float
    """Upper Z coordinate of CS coil (m)"""
    z_cs_coil_lower: float
    """Lower Z coordinate of CS coil (m)"""
    r_cs_coil_middle: float
    """Radial coordinate of CS coil centre (m)"""
    r_cs_middle: float
    """Mean radius of CS coil (m)"""
    z_cs_coil_middle: float
    """Z coordinate of CS coil centre (m)"""
    r_cs_coil_outer: float
    """Outer radius of CS coil (m)"""
    r_cs_coil_inner: float
    """Inner radius of CS coil (m)"""
    dz_cs_full: float
    """Full height of CS coil (m)"""
    dr_cs_full: float
    """Full radial thickness of CS coil (m)"""
    f_r_cs_outer_inner: float
    """Ratio of outer to inner radius of the CS coil (α)"""  # noqa: RUF001
    f_len_cs_upper_inner: float
    """Ratio of the solenoid half height to its inner radius (β)"""


@dataclass
class CSEUDEMOTurnGeometry:
    """Data class to hold the geometry parameters of a CS turn using the
    EU DEMO stadium-shaped model.
    """

    dz_cs_turn: float
    """Vertical thickness of CS turn (m)"""
    dr_cs_turn: float
    """Length/ radial width of CS turn (m)"""
    radius_cs_turn_cable_space: float
    """Radius of CS turn cable space corners (m)"""
    dr_cs_turn_conduit: float
    """Radial thickness of CS turn conduit (m)"""
    dz_cs_turn_conduit: float
    """Vertical thickness of CS turn conduit (m)"""


def _cs_geometry(
    z_tf_inside_half: float, f_z_cs_tf_internal: float, dr_cs: float, dr_cs_bore: float
) -> CSGeometry:
    """Calculate CS winding dimensions (m) and aspect ratios from the TF bore."""
    # Central Solenoid mean radius
    r_cs_middle = dr_cs_bore + (0.5e0 * dr_cs)

    # Scale the CS height relative to TF bore height
    dz_cs_half = z_tf_inside_half * f_z_cs_tf_internal

    dz_cs_full = 2.0e0 * dz_cs_half  # Full height of CS coil

    # Z coordinates of CS coil edges
    z_cs_coil_upper = dz_cs_half
    z_cs_coil_lower = -z_cs_coil_upper

    # (R,Z) coordinates of coil centre
    r_cs_coil_middle = r_cs_middle
    z_cs_coil_middle = 0.0e0

    # Radius of outer edge
    r_cs_coil_outer = r_cs_middle + 0.5e0 * dr_cs

    # Radius of inner edge
    r_cs_coil_inner = r_cs_coil_outer - dr_cs

    # Ratio of outer to inner radius of the CS coil, also known as (alpha)
    f_r_cs_outer_inner = r_cs_coil_outer / r_cs_coil_inner

    # Ratio of the solenoid half height to its inner radius, also known as β (beta)
    f_len_cs_upper_inner = dz_cs_half / r_cs_coil_inner

    # Full radial thickness of CS coil
    dr_cs_full = 2 * r_cs_coil_outer

    return CSGeometry(
        z_cs_coil_upper=z_cs_coil_upper,
        z_cs_coil_lower=z_cs_coil_lower,
        r_cs_coil_middle=r_cs_coil_middle,
        r_cs_middle=r_cs_middle,
        z_cs_coil_middle=z_cs_coil_middle,
        r_cs_coil_outer=r_cs_coil_outer,
        r_cs_coil_inner=r_cs_coil_inner,
        dz_cs_full=dz_cs_full,
        dr_cs_full=dr_cs_full,
        f_r_cs_outer_inner=f_r_cs_outer_inner,
        f_len_cs_upper_inner=f_len_cs_upper_inner,
    )


def _cs_turn_dimensions(
    a_cs_turn: float,
    f_dr_dz_cs_turn: float,
    radius_cs_turn_corners: float,
    f_a_cs_turn_steel: float,
) -> tuple[float, float, float, float, float, bool]:
    """Return EU DEMO turn dimensions (m) and whether the radial wall was clamped.

    The geometry follows R. Wesche et al., Fusion Engineering and Design 124
    (2017), doi:10.1016/j.fusengdes.2017.04.052.
    """
    # Vertical height and radial width of CS turn conduit/turn
    dz_cs_turn = (a_cs_turn / f_dr_dz_cs_turn) ** 0.5
    dr_cs_turn = f_dr_dz_cs_turn * dz_cs_turn

    # Calculate radius of cable space in CS turn
    radius_cs_turn_cable_space = -((dr_cs_turn - dz_cs_turn) / np.pi) + math.sqrt(
        (((dr_cs_turn - dz_cs_turn) / np.pi) ** 2)
        + (
            (
                (dr_cs_turn * dz_cs_turn)
                - (4 - np.pi) * (radius_cs_turn_corners**2)
                - (a_cs_turn * f_a_cs_turn_steel)
            )
            / np.pi
        )
    )

    # The vertical and radial walls have equal thickness before the radial clamp.
    dz_cs_turn_conduit = (dz_cs_turn / 2) - radius_cs_turn_cable_space
    if dz_cs_turn_conduit < 1.0e-3:
        dr_cs_turn_conduit = 1.0e-3
        clamped = True
    else:
        dr_cs_turn_conduit = dz_cs_turn_conduit
        clamped = False

    return (
        dz_cs_turn,
        dr_cs_turn,
        radius_cs_turn_cable_space,
        dr_cs_turn_conduit,
        dz_cs_turn_conduit,
        clamped,
    )


def _cs_filaments(
    n_cs_current_filaments: int,
    r_cs_middle: float,
    z_cs_inside_half: float,
    c_cs_flat_top_end: float,
    f_j_cs_start_pulse_end_flat_top: float,
    n_cs_current_filaments_total: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return symmetric CS filament radii, heights (m) and currents (A)."""
    r_pf_cs_current_filaments = np.zeros(NFIXMX)
    z_pf_cs_current_filaments = np.zeros(NFIXMX)
    c_pf_cs_current_filaments = np.zeros(NFIXMX)

    for filament in range(n_cs_current_filaments):
        # Set the R coordinate of the filaments
        r_pf_cs_current_filaments[filament] = r_cs_middle
        r_pf_cs_current_filaments[filament + n_cs_current_filaments] = (
            r_pf_cs_current_filaments[filament]
        )

        # Set the Z coordinate of the filaments
        z_pf_cs_current_filaments[filament] = (
            z_cs_inside_half / n_cs_current_filaments * ((filament + 1) - 0.5e0)
        )
        z_pf_cs_current_filaments[
            filament + n_cs_current_filaments
        ] = -z_pf_cs_current_filaments[filament]

        # Assign currents to the filaments
        c_pf_cs_current_filaments[filament] = (
            -c_cs_flat_top_end
            / n_cs_current_filaments_total
            * f_j_cs_start_pulse_end_flat_top
        )
        c_pf_cs_current_filaments[filament + n_cs_current_filaments] = (
            c_pf_cs_current_filaments[filament]
        )

    return (
        r_pf_cs_current_filaments,
        z_pf_cs_current_filaments,
        c_pf_cs_current_filaments,
    )


def _cs_field_ratios(
    r_cs_inner: float, r_cs_outer: float, dz_cs_half: float
) -> tuple[float, float]:
    """Return solenoid aspect ratios in beta, alpha evaluation order."""
    return dz_cs_half / r_cs_inner, r_cs_outer / r_cs_inner


def _cs_bore_field(
    j_cs: float, r_cs_inner: float, r_cs_outer: float, dz_cs_half: float
) -> float:
    """Calculates the magnetic field at the centre of the bore of a solenoid of
    circular winding and rectangular cross-section.

    Parameters
    ----------
    j_cs :
        Overall current density [A/m²].
    r_cs_inner :
        Solenoid inner radius [m].
    r_cs_outer :
        Solenoid outer radius [m].
    dz_cs_half :
           Solenoid half height [m].

    Returns
    -------
    :
           Magnetic field at the centre of the bore of the solenoid [T].

    References
    ----------
    [1] "Superconducting Magnets", Clarendon Press, Oxford, N.Y., 1983,
    ISBN 13: 9780198548102
    """
    beta, alpha = _cs_field_ratios(r_cs_inner, r_cs_outer, dz_cs_half)
    return (
        j_cs
        * constants.RMU0
        * dz_cs_half
        * math.log(
            (alpha + math.sqrt(alpha**2 + beta**2)) / (1.0 + math.sqrt(1.0 + beta**2))
        )
    )


def _cs_field_fit_outside_range(alpha: float, beta: float) -> bool:
    """Check the empirical peak-to-bore field fit's validity bounds."""
    return not 1.003 <= alpha <= 2.0 or not 1.002 <= beta <= 5.0


@numba.njit(cache=True, fastmath=True, inline="always")
def _cs_peak_to_bore_ratio(alpha: float, beta: float) -> float:
    """
    Calculate the ratio of the peak magnetic field in the central solenoid to the
    magnetic field at the bore of the solenoid.

    Parameters
    ----------
    alpha :
        Ratio of the outer radius to the inner radius of the solenoid.
    beta :
        Ratio of the coil half-height to the inner radius of the solenoid.

    Returns
    -------
    :
        Peak field amplification factor [dimensionless].

    Notes
    -----
    This is for a single turn solenoid with uniform current density and no iron.
    The peak field occurs at the inner radius of the solenoid, at the mid-plane of
    the coil, where this ratio was calculated.

    Fit calculated from unit-current data generated in BLUEMIRA for the ranges:
    - 1.003 <= alpha <= 2.0
    - 1.002 <= beta <= 5.0

    Mean abs error  : 1.477160e-05
    RMSE            : 3.339339e-05
    Max abs error   : 5.057283e-04
    Mean rel error  : 0.00137%
    95% rel error   : 0.00551%
    Max rel error   : 0.04351%

    The inner radius of the solenoid has no effect.

    Returned values >= 1.0
    """
    x = np.log(alpha)
    y = np.log(beta)

    x2 = x * x
    xy = x * y
    y2 = y * y

    numerator = (
        -1.8215253355640215
        + 0.8172065397313144 * x
        - 1.8719840795517062 * y
        - 0.5424659742753115 * x2
        + 1.307057139143707 * xy
        - 0.2306157233611135 * y2
    )

    denominator = (
        1.0
        - 0.2785300863750654 * x
        - 0.20588086220909704 * y
        + 0.056237528552774516 * x2
        - 0.02478308475047297 * xy
        + 0.04818225222124836 * y2
    )

    fraction = numerator / denominator

    return 1.0 + np.exp(fraction)


def _cs_peak_field(peak_ratio: float, b_cs_bore_centre: float) -> float:
    """Apply the peak-to-bore amplification to the centre field (T)."""
    return peak_ratio * b_cs_bore_centre


def _cs_peak_current_ma(
    j_pulse_start: float, j_flat_top_end: float, area: float
) -> float:
    """Return the peak CS current in MA-turns using the signed density comparison."""
    if j_pulse_start > j_flat_top_end:
        return 1.0e0 * 1.0e-6 * j_pulse_start * area
    return -1.0e0 * 1.0e-6 * j_flat_top_end * area


def _cs_winding_turn_count(peak_current_ma: float, turn_current: float) -> float:
    """Calculate the CS turn count from the peak current and specified turn current."""
    return 1.0e6 * abs(peak_current_ma) / turn_current


def _winding_turn_area(winding_area: float, turns: float) -> float:
    """Return the poloidal area (m²) per winding turn."""
    return winding_area / turns


def _cs_peak_flat_top_field(external_vertical: float, self_field: float) -> float:
    """Return the net inner CS field magnitude at flat-top end (T)."""
    return abs(external_vertical - self_field)


def _cs_peak_pulse_start_field(self_field: float, external_vertical: float) -> float:
    """Return the net inner CS field magnitude at pulse start (T)."""
    return abs(self_field + external_vertical)


def _cs_stress_profile_positions(half_height: float) -> np.ndarray:
    """Return the vertical sample positions (m) for CS fatigue calculations."""
    return np.linspace(
        -half_height, half_height, num=N_CS_STRESS_PROFILE_POINTS, endpoint=True
    )


def _cs_profile_stress_value(stress: float) -> float:
    """Replace the endpoint NaN stresses by zero for the CS fatigue profile."""
    return 0.0 if np.isnan(stress) else stress


def _cs_steel_cross_section(steel_fraction: float, poloidal_area: float) -> float:
    """Return the CS steel cross section (m²)."""
    return steel_fraction * poloidal_area


def _cs_equivalent_casing_thickness(steel_area: float, half_height: float) -> float:
    """Return the thickness (m) if the CS reinforcement were in two cylinders."""
    return 0.25e0 * steel_area / half_height


def _pf_steel_mass(area: float, radius: float, density: float) -> float:
    """Return winding reinforcement mass (kg)."""
    return area * 2.0e0 * np.pi * radius * density


def _cs_cable_space(coil_area: float, steel_area: float) -> float:
    """Return the CS area (m²) not occupied by steel."""
    return coil_area - steel_area


def _cs_cable_space_correction(cable_space: float) -> float | None:
    """Return the issue #97 smooth positive-area correction (m²), if needed."""
    da = 0.0001e0  # 1 cm²
    if cable_space < da:
        return da * da / (2.0e0 * da - cable_space)
    return None


def _cs_conductor_area(cable_space: float, void_fraction: float) -> float:
    """Return the CS conductor area excluding voids (m²)."""
    return cable_space * (1.0e0 - void_fraction)


def _cs_void_area(cable_space: float, void_fraction: float) -> float:
    """Return the CS cable void area (m²)."""
    return cable_space * void_fraction


def _cs_conductor_volume(
    cable_space: float, void_fraction: float, radius: float
) -> float:
    """Return the non-void CS conductor volume (m³)."""
    return _cs_conductor_area(cable_space, void_fraction) * 2.0e0 * np.pi * radius


def _cs_conductor_mass(volume: float, density: float) -> float:
    """Return CS conductor mass (kg)."""
    return volume * density


def _cs_winding_peak_density(peak_current_ma: float, cable_space: float) -> float:
    """Return the peak CS winding current density (A/m²)."""
    return (abs(peak_current_ma) / cable_space) * 1.0e6


def _strand_critical_density(j_critical: float, copper_fraction: float) -> float:
    """Return the strand critical current density (A/m²) used in costing."""
    return j_critical * (1 - copper_fraction)


def _cs_coil_critical_density(
    j_critical: float, cable_space: float, coil_area: float
) -> float:
    """Return the CS critical density (A/m²) referred to the full winding area."""
    return j_critical * cable_space / coil_area


def _cs_resistive_power(
    radius: float,
    resistivity: float,
    area: float,
    void_fraction: float,
    peak_current_ma: float,
) -> float:
    """Return the resistive CS winding power at flat top (W)."""
    return (
        2.0e0
        * np.pi
        * radius
        * resistivity
        / (area * (1.0e0 - void_fraction))
        * (1.0e6 * peak_current_ma) ** 2
    )


class CSCoil(Model):
    """Calculate central solenoid coil system parameters."""

    def __init__(self, cs_fatigue):
        """Initialise Fortran module variables."""
        self.outfile = constants.NOUT  # output file unit``
        self.mfile = constants.MFILE  # mfile file unit
        self.cs_fatigue = cs_fatigue

    def output(self):
        """CSCoil model doesn't have any output"""

    def run(self):
        """CSCoil model doesn't need to be run"""

    @staticmethod
    def calculate_cs_geometry(
        z_tf_inside_half: float,
        f_z_cs_tf_internal: float,
        dr_cs: float,
        dr_cs_bore: float,
    ) -> CSGeometry:
        """Calculate the geometry of the Central Solenoid (CS) coil.

        Parameters
        ----------
        z_tf_inside_half :
            Half-height of the TF bore [m].
        f_z_cs_tf_internal :
            Fractional height of CS relative to TF bore.
        dr_cs :
            Thickness of the CS coil [m].
        dr_cs_bore :
            Radius of the CS bore [m].

        Returns
        -------
        :
            Data class containing the geometry parameters of the CS coil.
        """
        # Central Solenoid mean radius
        r_cs_middle = dr_cs_bore + (0.5e0 * dr_cs)

        # Scale the CS height relative to TF bore height
        dz_cs_half = z_tf_inside_half * f_z_cs_tf_internal

        dz_cs_full = 2.0e0 * dz_cs_half  # Full height of CS coil

        # Z coordinates of CS coil edges
        z_cs_coil_upper = dz_cs_half
        z_cs_coil_lower = -z_cs_coil_upper

        # (R,Z) coordinates of coil centre
        r_cs_coil_middle = r_cs_middle
        z_cs_coil_middle = 0.0e0

        # Radius of outer edge
        r_cs_coil_outer = r_cs_middle + 0.5e0 * dr_cs

        # Radius of inner edge
        r_cs_coil_inner = r_cs_coil_outer - dr_cs

        # Ratio of outer to inner radius of the CS coil, also known as (alpha)
        f_r_cs_outer_inner = r_cs_coil_outer / r_cs_coil_inner

        # Ratio of the solenoid half height to its inner radius, also known as β (beta)
        f_len_cs_upper_inner = dz_cs_half / r_cs_coil_inner

        # Full radial thickness of CS coil
        dr_cs_full = 2 * r_cs_coil_outer

        return CSGeometry(
            z_cs_coil_upper=z_cs_coil_upper,
            z_cs_coil_lower=z_cs_coil_lower,
            r_cs_coil_middle=r_cs_coil_middle,
            r_cs_middle=r_cs_middle,
            z_cs_coil_middle=z_cs_coil_middle,
            r_cs_coil_outer=r_cs_coil_outer,
            r_cs_coil_inner=r_cs_coil_inner,
            dz_cs_full=dz_cs_full,
            dr_cs_full=dr_cs_full,
            f_r_cs_outer_inner=f_r_cs_outer_inner,
            f_len_cs_upper_inner=f_len_cs_upper_inner,
        )

    @staticmethod
    def calculate_cs_turn_geometry_eu_demo(
        a_cs_turn: float,
        f_dr_dz_cs_turn: float,
        radius_cs_turn_corners: float,
        f_a_cs_turn_steel: float,
    ) -> CSEUDEMOTurnGeometry:
        """Calculate the geometry of a CS (Central Solenoid) turn using the
        EU DEMO stadium-shaped model.

        Parameters
        ----------
         a_cs_turn:
             Poloidal area of a CS turn [m²]
         f_dr_dz_cs_turn:
             Length-to-height ratio of the CS turn
         radius_cs_turn_corners:
             Radius of curved outer corner [m]
         f_a_cs_turn_steel:
             Fraction of steel area in the CS turn

        Returns
        -------
        :
            Data class to hold the geometry parameters of a CS turn using
            the EU DEMO stadium-shaped model.


        Notes
        -----
        - The calculation assumes a stadium-shaped cross-section for the CS turn.
        - If the calculated conduit thickness is negative or too small, it is set
            to a minimum value of 1 mm.

        References
        ----------
        [1] R. Wesche et al., “Central solenoid winding pack design for DEMO,”
        Fusion Engineering and Design, vol. 124, pp. 82-85, Apr. 2017,
        doi: https://doi.org/10.1016/j.fusengdes.2017.04.052.
        """
        # Vertical height of CS turn conduit/turn
        dz_cs_turn = (a_cs_turn / f_dr_dz_cs_turn) ** 0.5

        # Radial width of CS turn conduit/turn
        dr_cs_turn = f_dr_dz_cs_turn * dz_cs_turn

        # Calculate radius of cable space in CS turn
        radius_cs_turn_cable_space = -((dr_cs_turn - dz_cs_turn) / np.pi) + math.sqrt(
            (((dr_cs_turn - dz_cs_turn) / np.pi) ** 2)
            + (
                (
                    (dr_cs_turn * dz_cs_turn)
                    - (4 - np.pi) * (radius_cs_turn_corners**2)
                    - (a_cs_turn * f_a_cs_turn_steel)
                )
                / np.pi
            )
        )

        # Vertical thickness of steel conduit in CS turn
        dz_cs_turn_conduit = (dz_cs_turn / 2) - radius_cs_turn_cable_space

        # In this model the vertical and radial have the same thickness
        dr_cs_turn_conduit = dz_cs_turn_conduit
        # add a check for negative conduit thickness
        if dr_cs_turn_conduit < 1.0e-3:
            dr_cs_turn_conduit = 1.0e-3
            logger.error("CS turn conduit radial thickness < 1 mm, kludged to 1 mm")

        return CSEUDEMOTurnGeometry(
            dz_cs_turn=dz_cs_turn,
            dr_cs_turn=dr_cs_turn,
            radius_cs_turn_cable_space=radius_cs_turn_cable_space,
            dr_cs_turn_conduit=dr_cs_turn_conduit,
            dz_cs_turn_conduit=dz_cs_turn_conduit,
        )

    def ohcalc(self):
        """Routine to perform calculations for the Central Solenoid."""
        cs_geometry = _cs_geometry(
            z_tf_inside_half=self.data.build.z_tf_inside_half,
            f_z_cs_tf_internal=self.data.pf_coil.f_z_cs_tf_internal,
            dr_cs=self.data.build.dr_cs,
            dr_cs_bore=self.data.build.dr_cs_bore,
        )

        self.data.pf_coil.z_cs_upper = self.data.pf_coil.z_pf_coil_upper[
            self.data.pf_coil.n_cs_pf_coils - 1
        ] = cs_geometry.z_cs_coil_upper
        self.data.pf_coil.z_cs_lower = self.data.pf_coil.z_pf_coil_lower[
            self.data.pf_coil.n_cs_pf_coils - 1
        ] = cs_geometry.z_cs_coil_lower
        self.data.pf_coil.r_pf_coil_middle[self.data.pf_coil.n_cs_pf_coils - 1] = (
            cs_geometry.r_cs_coil_middle
        )
        self.data.pf_coil.r_cs_middle = cs_geometry.r_cs_middle
        self.data.pf_coil.z_cs_middle = self.data.pf_coil.z_pf_coil_middle[
            self.data.pf_coil.n_cs_pf_coils - 1
        ] = cs_geometry.z_cs_coil_middle
        self.data.pf_coil.r_cs_outer = self.data.pf_coil.r_pf_coil_outer[
            self.data.pf_coil.n_cs_pf_coils - 1
        ] = cs_geometry.r_cs_coil_outer
        self.data.pf_coil.r_cs_inner = self.data.pf_coil.r_pf_coil_inner[
            self.data.pf_coil.n_cs_pf_coils - 1
        ] = cs_geometry.r_cs_coil_inner
        self.data.pf_coil.dz_cs_full = cs_geometry.dz_cs_full
        self.data.pf_coil.dr_cs_full = cs_geometry.dr_cs_full
        self.data.pf_coil.f_r_cs_outer_inner = cs_geometry.f_r_cs_outer_inner
        self.data.pf_coil.f_len_cs_upper_inner = cs_geometry.f_len_cs_upper_inner

        # Maximum current (MA-turns) in central Solenoid, at either BOP or EOF
        if self.data.pf_coil.j_cs_pulse_start > self.data.pf_coil.j_cs_flat_top_end:
            sgn = 1.0e0
            self.data.pf_coil.c_pf_cs_coils_peak_ma[
                self.data.pf_coil.n_cs_pf_coils - 1
            ] = (
                sgn
                * 1.0e-6
                * self.data.pf_coil.j_cs_pulse_start
                * self.data.pf_coil.a_cs_poloidal
            )
        else:
            sgn = -1.0e0
            self.data.pf_coil.c_pf_cs_coils_peak_ma[
                self.data.pf_coil.n_cs_pf_coils - 1
            ] = (
                sgn
                * 1.0e-6
                * self.data.pf_coil.j_cs_flat_top_end
                * self.data.pf_coil.a_cs_poloidal
            )

        # Number of turns
        self.data.pf_coil.n_pf_coil_turns[self.data.pf_coil.n_cs_pf_coils - 1] = (
            1.0e6
            * abs(
                self.data.pf_coil.c_pf_cs_coils_peak_ma[
                    self.data.pf_coil.n_cs_pf_coils - 1
                ]
            )
            / self.data.pf_coil.c_pf_coil_turn_peak_input[
                self.data.pf_coil.n_cs_pf_coils - 1
            ]
        )

        # Turn vertical cross-sectionnal area
        self.data.pf_coil.a_cs_turn = (
            self.data.pf_coil.a_cs_poloidal
            / self.data.pf_coil.n_pf_coil_turns[self.data.pf_coil.n_cs_pf_coils - 1]
        )

        eu_demo_turn_geometry = self.calculate_cs_turn_geometry_eu_demo(
            a_cs_turn=self.data.pf_coil.a_cs_turn,
            f_dr_dz_cs_turn=self.data.pf_coil.f_dr_dz_cs_turn,
            radius_cs_turn_corners=self.data.pf_coil.radius_cs_turn_corners,
            f_a_cs_turn_steel=self.data.pf_coil.f_a_cs_turn_steel,
        )

        self.data.pf_coil.dz_cs_turn = eu_demo_turn_geometry.dz_cs_turn
        self.data.pf_coil.dr_cs_turn = eu_demo_turn_geometry.dr_cs_turn
        self.data.pf_coil.radius_cs_turn_cable_space = (
            eu_demo_turn_geometry.radius_cs_turn_cable_space
        )
        self.data.cs_fatigue.dr_cs_turn_conduit = (
            eu_demo_turn_geometry.dr_cs_turn_conduit
        )
        self.data.cs_fatigue.dz_cs_turn_conduit = (
            eu_demo_turn_geometry.dz_cs_turn_conduit
        )

        # Non-steel area void fraction for coolant
        self.data.pf_coil.f_a_pf_coil_void[self.data.pf_coil.n_cs_pf_coils - 1] = (
            self.data.pf_coil.f_a_cs_void
        )

        # Peak field at the End-Of-Flattop (EOF)
        # Occurs at inner edge of coil; b_cs_self_peak_flat_top_end and
        # b_pf_inner_vertical are of opposite sign at EOF

        # Peak field due to central Solenoid itself
        b_cs_self_peak_flat_top_end = self.calculate_cs_self_peak_magnetic_field(
            j_cs=self.data.pf_coil.j_cs_flat_top_end,
            r_cs_inner=self.data.pf_coil.r_pf_coil_inner[
                self.data.pf_coil.n_cs_pf_coils - 1
            ],
            r_cs_outer=self.data.pf_coil.r_pf_coil_outer[
                self.data.pf_coil.n_cs_pf_coils - 1
            ],
            dz_cs_half=self.data.pf_coil.z_pf_coil_upper[
                self.data.pf_coil.n_cs_pf_coils - 1
            ],
        )

        # Peak field due to other PF coils plus plasma
        timepoint = 5
        _, _, b_pf_inner_vertical, b_pf_outer_vertical = peak_b_field_at_pf_coil(
            n_coil=self.data.pf_coil.n_cs_pf_coils,
            n_coil_group=99,
            t_b_field_peak=timepoint,
            data=self.data,
        )

        self.data.pf_coil.b_cs_peak_flat_top_end = abs(
            b_pf_inner_vertical - b_cs_self_peak_flat_top_end
        )

        # Peak field on outboard side of central Solenoid
        # (self-field is assumed to be zero - long solenoid approximation)

        self.data.pf_coil.b_cs_self_outer_midplane = 0.0

        bohco = abs(b_pf_outer_vertical)

        # Peak field at the Beginning-Of-Pulse (BOP)
        # Occurs at inner edge of coil; b_cs_peak_pulse_start and b_pf_inner_vertical
        # are of same sign at BOP
        self.data.pf_coil.b_cs_peak_pulse_start = (
            self.calculate_cs_self_peak_magnetic_field(
                j_cs=self.data.pf_coil.j_cs_pulse_start,
                r_cs_inner=self.data.pf_coil.r_pf_coil_inner[
                    self.data.pf_coil.n_cs_pf_coils - 1
                ],
                r_cs_outer=self.data.pf_coil.r_pf_coil_outer[
                    self.data.pf_coil.n_cs_pf_coils - 1
                ],
                dz_cs_half=self.data.pf_coil.z_pf_coil_upper[
                    self.data.pf_coil.n_cs_pf_coils - 1
                ],
            )
        )
        timepoint = 2
        _, _, b_pf_inner_vertical, b_pf_outer_vertical = peak_b_field_at_pf_coil(
            n_coil=self.data.pf_coil.n_cs_pf_coils,
            n_coil_group=99,
            t_b_field_peak=timepoint,
            data=self.data,
        )

        self.data.pf_coil.b_cs_peak_pulse_start = abs(
            self.data.pf_coil.b_cs_peak_pulse_start + b_pf_inner_vertical
        )

        # Maximum field values
        self.data.pf_coil.b_pf_coil_inner_peak[self.data.pf_coil.n_cs_pf_coils - 1] = (
            max(
                self.data.pf_coil.b_cs_peak_flat_top_end,
                abs(self.data.pf_coil.b_cs_peak_pulse_start),
            )
        )
        self.data.pf_coil.b_pf_coil_outer_peak[self.data.pf_coil.n_cs_pf_coils - 1] = (
            max(bohco, abs(b_pf_outer_vertical))
        )

        # Stress ==> cross-sectional area of supporting steel to use
        if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            # Superconducting coil

            # New calculation from M. N. Wilson for hoop stress
            self.data.pf_coil.stress_hoop_cs_inner = _cs_hoop_stress(
                r_stress_point=self.data.pf_coil.r_pf_coil_inner[
                    self.data.pf_coil.n_cs_pf_coils - 1
                ],
                r_cs_inner=self.data.pf_coil.r_pf_coil_inner[
                    self.data.pf_coil.n_cs_pf_coils - 1
                ],
                r_cs_outer=self.data.pf_coil.r_pf_coil_outer[
                    self.data.pf_coil.n_cs_pf_coils - 1
                ],
                j_cs=self.data.pf_coil.j_cs_pulse_start,
                b_cs_inner=self.data.pf_coil.b_cs_peak_pulse_start,
                f_poisson_cs_structure=self.data.tfcoil.poisson_steel,
                f_a_cs_turn_steel=self.data.pf_coil.f_a_cs_turn_steel,
            )

            (
                self.data.pf_coil.stress_z_cs_self_peak_midplane,
                self.data.pf_coil.forc_z_cs_self_peak_midplane,
            ) = _cs_self_peak_midplane_stress(
                r_cs_outer=self.data.pf_coil.r_pf_coil_outer[
                    self.data.pf_coil.n_cs_pf_coils - 1
                ],
                dz_cs_half=self.data.pf_coil.dz_cs_full / 2.0,
                c_cs_peak=self.data.pf_coil.c_pf_cs_coils_peak_ma[
                    self.data.pf_coil.n_cs_pf_coils - 1
                ]
                * 1.0e6,
                a_cs_toroidal=self.data.pf_coil.a_cs_toroidal,
            )

            # Create vertical profile of the self-axial stress in the CS coil,
            # for fatigue calculations
            for i, position in enumerate(_cs_stress_profile_positions(pf.z_cs_upper)):
                stress_value, _ = _cs_self_axial_stress(
                    z_stress_point=position,
                    r_cs_outer=self.data.pf_coil.r_pf_coil_outer[
                        self.data.pf_coil.n_cs_pf_coils - 1
                    ],
                    dz_cs_half=self.data.pf_coil.dz_cs_full / 2.0,
                    cur_cs=self.data.pf_coil.c_pf_cs_coils_peak_ma[
                        self.data.pf_coil.n_cs_pf_coils - 1
                    ]
                    * 1.0e6,
                    a_cs_toroidal=self.data.pf_coil.a_cs_toroidal,
                )
                # If the stress value is NaN (e.g., due to a division by zero or other
                # numerical issue), set it to 0.0
                # The value will always be NaN at the top and bottom of the coil
                self.data.pf_coil.stress_z_cs_self_profile[i] = (
                    0.0 if np.isnan(stress_value) else stress_value
                )

            self.data.pf_coil.stress_radial_cs_peak = _cs_radial_stress(
                r_stress_point=self.data.pf_coil.r_cs_middle,
                r_cs_inner=self.data.pf_coil.r_cs_inner,
                r_cs_outer=self.data.pf_coil.r_cs_outer,
                j_cs=self.data.pf_coil.j_cs_pulse_start,
                b_cs_inner=self.data.pf_coil.b_cs_peak_pulse_start,
                f_poisson_cs_structure=self.data.tfcoil.poisson_steel,
            )

            # In reality this is practially 0
            self.data.pf_coil.stress_radial_cs_inner = _cs_radial_stress(
                r_stress_point=self.data.pf_coil.r_cs_inner,
                r_cs_inner=self.data.pf_coil.r_cs_inner,
                r_cs_outer=self.data.pf_coil.r_cs_outer,
                j_cs=self.data.pf_coil.j_cs_pulse_start,
                b_cs_inner=self.data.pf_coil.b_cs_peak_pulse_start,
                f_poisson_cs_structure=self.data.tfcoil.poisson_steel,
            )

            # Calculation of CS fatigue
            # this is only valid for pulsed reactor design
            if self.data.physics.f_c_plasma_inductive > 0.0e-4:
                (self.data.cs_fatigue.n_cycle, self.data.cs_fatigue.t_crack_radial) = (
                    self.cs_fatigue.ncycle(
                        self.data.pf_coil.stress_hoop_cs_inner,
                        self.data.cs_fatigue.residual_sig_hoop,
                        self.data.cs_fatigue.t_crack_vertical,
                        self.data.cs_fatigue.dz_cs_turn_conduit,
                        self.data.cs_fatigue.dr_cs_turn_conduit,
                    )
                )

            # Now steel area fraction is iteration variable and constraint
            # equation is used for Central Solenoid stress

            # Area of steel in Central Solenoid
            self.data.pf_coil.a_cs_steel_poloidal = (
                self.data.pf_coil.f_a_cs_turn_steel * self.data.pf_coil.a_cs_poloidal
            )

            self.data.pf_coil.stress_shear_cs_peak = calculate_tresca_stress(
                stress_x=self.data.pf_coil.stress_hoop_cs_inner,
                stress_y=self.data.pf_coil.stress_z_cs_self_peak_midplane,
                stress_z=self.data.pf_coil.stress_radial_cs_peak,
            )

            self.data.pf_coil.stress_mises_cs_peak = calculate_von_mises_stress(
                stress_x=self.data.pf_coil.stress_hoop_cs_inner,
                stress_y=self.data.pf_coil.stress_z_cs_self_peak_midplane,
                stress_z=self.data.pf_coil.stress_radial_cs_peak,
                stress_shear_xy=0.0e0,
                stress_shear_yz=0.0e0,
                stress_shear_zx=0.0e0,
            )

            # Thickness of hypothetical steel cylinders assumed to encase the CS along
            # its inside and outside edges; in reality, the steel is distributed
            # throughout the conductor
            self.data.pf_coil.pfcaseth[self.data.pf_coil.n_cs_pf_coils - 1] = (
                0.25e0
                * self.data.pf_coil.a_cs_steel_poloidal
                / self.data.pf_coil.z_pf_coil_upper[self.data.pf_coil.n_cs_pf_coils - 1]
            )

        else:
            self.data.pf_coil.a_cs_steel_poloidal = (
                0.0e0  # Resistive Central Solenoid - no steel needed
            )
            self.data.pf_coil.pfcaseth[self.data.pf_coil.n_cs_pf_coils - 1] = 0.0e0

        # Weight of steel
        self.data.pf_coil.m_pf_coil_structure[self.data.pf_coil.n_cs_pf_coils - 1] = (
            self.data.pf_coil.a_cs_steel_poloidal
            * 2.0e0
            * np.pi
            * self.data.pf_coil.r_pf_coil_middle[self.data.pf_coil.n_cs_pf_coils - 1]
            * self.data.fwbs.den_steel
        )

        # Non-steel cross-sectional area
        self.data.pf_coil.a_cs_cable_space = (
            self.data.pf_coil.a_cs_poloidal - self.data.pf_coil.a_cs_steel_poloidal
        )

        # Issue #97. Fudge to ensure a_cs_cable_space is positive; result is continuous,
        # smooth and monotonically decreases

        da = 0.0001e0  # 1 cm^2
        if self.data.pf_coil.a_cs_cable_space < da:
            self.data.pf_coil.a_cs_cable_space = (
                da * da / (2.0e0 * da - self.data.pf_coil.a_cs_cable_space)
            )

        # Weight of conductor in central Solenoid
        if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            self.data.pf_coil.m_pf_coil_conductor[
                self.data.pf_coil.n_cs_pf_coils - 1
            ] = (
                self.data.pf_coil.a_cs_cable_space
                * (1.0e0 - self.data.pf_coil.f_a_cs_void)
                * 2.0e0
                * np.pi
                * self.data.pf_coil.r_pf_coil_middle[self.data.pf_coil.n_cs_pf_coils - 1]
                * SuperconductorModel(
                    self.data.pf_coil.i_cs_superconductor
                ).material.density
            )
        else:
            self.data.pf_coil.m_pf_coil_conductor[
                self.data.pf_coil.n_cs_pf_coils - 1
            ] = (
                self.data.pf_coil.a_cs_cable_space
                * (1.0e0 - self.data.pf_coil.f_a_cs_void)
                * 2.0e0
                * np.pi
                * self.data.pf_coil.r_pf_coil_middle[self.data.pf_coil.n_cs_pf_coils - 1]
                * constants.DEN_COPPER
            )

        if self.data.pf_coil.i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            # Allowable coil overall current density at EOF
            # (superconducting coils only)

            (
                jcritwp,
                self.data.pf_coil.jcableoh_eof,
                self.data.pf_coil.j_cs_conductor_critical_flat_top_end,
                tmarg1,
            ) = superconpf(
                b_pf_peak=self.data.pf_coil.b_cs_peak_flat_top_end,
                fhe=self.data.pf_coil.f_a_cs_void,
                fcu=self.data.pf_coil.fcuohsu,
                j_pf_wp=(
                    abs(
                        self.data.pf_coil.c_pf_cs_coils_peak_ma[
                            self.data.pf_coil.n_cs_pf_coils - 1
                        ]
                    )
                    / self.data.pf_coil.a_cs_cable_space
                )
                * 1.0e6,
                isumat=self.data.pf_coil.i_cs_superconductor,
                fhts=self.data.tfcoil.fhts,
                strain=self.data.tfcoil.str_cs_con_res,
                temp_pf_peak_field=self.data.pf_coil.temp_cs_superconductor_operating,
                bcritsc=self.data.tfcoil.bcritsc,
                tcritsc=self.data.tfcoil.tcritsc,
                dr_hts_tape=self.data.superconducting_tfcoil.dr_tf_hts_tape,
                dx_hts_tape_rebco=self.data.superconducting_tfcoil.dx_tf_hts_tape_rebco,
                dx_hts_tape_total=self.data.superconducting_tfcoil.dx_tf_hts_tape_total,
            )
            # Strand critical current calculation for costing in $/kAm
            # = superconducting filaments jc * (1 - strand copper fraction)
            if self.data.pf_coil.i_cs_superconductor in {2, 6, 8}:
                self.data.pf_coil.j_crit_str_cs = (
                    self.data.pf_coil.j_cs_conductor_critical_flat_top_end
                )
            else:
                self.data.pf_coil.j_crit_str_cs = (
                    self.data.pf_coil.j_cs_conductor_critical_flat_top_end
                    * (1 - self.data.pf_coil.fcuohsu)
                )

            self.data.pf_coil.j_cs_critical_flat_top_end = (
                jcritwp
                * self.data.pf_coil.a_cs_cable_space
                / self.data.pf_coil.a_cs_poloidal
            )

            # Allowable coil overall current density at BOP

            (
                jcritwp,
                self.data.pf_coil.jcableoh_bop,
                self.data.pf_coil.j_cs_conductor_critical_pulse_start,
                tmarg2,
            ) = superconpf(
                b_pf_peak=self.data.pf_coil.b_cs_peak_pulse_start,
                fhe=self.data.pf_coil.f_a_cs_void,
                fcu=self.data.pf_coil.fcuohsu,
                j_pf_wp=(
                    abs(
                        self.data.pf_coil.c_pf_cs_coils_peak_ma[
                            self.data.pf_coil.n_cs_pf_coils - 1
                        ]
                    )
                    / self.data.pf_coil.a_cs_cable_space
                )
                * 1.0e6,
                isumat=self.data.pf_coil.i_cs_superconductor,
                fhts=self.data.tfcoil.fhts,
                strain=self.data.tfcoil.str_cs_con_res,
                temp_pf_peak_field=self.data.pf_coil.temp_cs_superconductor_operating,
                bcritsc=self.data.tfcoil.bcritsc,
                tcritsc=self.data.tfcoil.tcritsc,
                dr_hts_tape=self.data.superconducting_tfcoil.dr_tf_hts_tape,
                dx_hts_tape_rebco=self.data.superconducting_tfcoil.dx_tf_hts_tape_rebco,
                dx_hts_tape_total=self.data.superconducting_tfcoil.dx_tf_hts_tape_total,
            )

            self.data.pf_coil.j_pf_wp_critical[self.data.pf_coil.n_cs_pf_coils - 1] = (
                jcritwp
                * self.data.pf_coil.a_cs_cable_space
                / self.data.pf_coil.a_cs_poloidal
            )
            self.data.pf_coil.j_cs_critical_pulse_start = (
                self.data.pf_coil.j_pf_wp_critical[self.data.pf_coil.n_cs_pf_coils - 1]
            )

            self.data.pf_coil.temp_cs_superconductor_margin = min(tmarg1, tmarg2)

        else:
            # Resistive power losses (non-superconducting coil)

            self.data.pf_coil.p_cs_resistive_flat_top = (
                2.0e0
                * np.pi
                * self.data.pf_coil.r_cs_middle
                * self.data.pf_coil.rho_pf_coil
                / (
                    self.data.pf_coil.a_cs_poloidal
                    * (1.0e0 - self.data.pf_coil.f_a_cs_void)
                )
                * (
                    1.0e6
                    * self.data.pf_coil.c_pf_cs_coils_peak_ma[
                        self.data.pf_coil.n_cs_pf_coils - 1
                    ]
                )
                ** 2
            )
            self.data.pf_coil.p_pf_coil_resistive_total_flat_top += (
                self.data.pf_coil.p_cs_resistive_flat_top
            )
        self.calculate_cs_self_midplane_axial_stress_time_profile()

    @staticmethod
    def calculate_cs_self_peak_magnetic_field(
        j_cs: float, r_cs_inner: float, r_cs_outer: float, dz_cs_half: float
    ) -> float:
        """Calculates the maximum field of a solenoid of circular winding and
        rectangular cross-section.

        Parameters
        ----------
        j_cs :
            Overall current density [A/m²].
        r_cs_inner :
            Solenoid inner radius [m].
        r_cs_outer :
            Solenoid outer radius [m].
        dz_cs_half :
            Solenoid half height [m].

        Returns
        -------
        :
            Maximum field of solenoid [T].
        """
        beta = dz_cs_half / r_cs_inner
        alpha = r_cs_outer / r_cs_inner

        # Field at the centre of the bore R=0, Z=0 of the solenoid
        b_cs_bore_centre = _cs_bore_field(
            j_cs=j_cs,
            r_cs_inner=r_cs_inner,
            r_cs_outer=r_cs_outer,
            dz_cs_half=dz_cs_half,
        )

        if not 1.003 <= alpha <= 2.0 or not 1.002 <= beta <= 5.0:
            logger.warning(
                "CS peak self-field surrogate is outside the range of validity: "
                f"1.003 <= {alpha=} <= 2.0, 1.002 <= {beta=} <= 5.0"
            )

        peak_ratio = _cs_peak_to_bore_ratio(alpha=alpha, beta=beta)

        return peak_ratio * b_cs_bore_centre

    def output_cs_structure(self) -> None:
        """Outputs the central solenoid structure parameters to the output file."""
        op.oheadr(self.outfile, "Central Solenoid Structure")

        op.osubhd(self.outfile, "CS coil geometry:")

        op.ovarre(
            self.outfile,
            "Inner radius of the CS coil [m]",
            "(r_cs_inner)",
            self.data.pf_coil.r_cs_inner,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Middle radius of the CS coil [m]",
            "(r_cs_middle)",
            self.data.pf_coil.r_cs_middle,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Outer radius of the CS coil [m]",
            "(r_cs_outer)",
            self.data.pf_coil.r_cs_outer,
            "OP ",
        )
        op.oblnkl(self.outfile)
        op.ovarre(
            self.outfile,
            "Full radial extent of the CS coil [m]",
            "(dr_cs_full)",
            self.data.pf_coil.dr_cs_full,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Radial thickness of the CS coil [m]",
            "(dr_cs)",
            self.data.build.dr_cs,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Radial thickness of the CS bore [m]",
            "(dr_cs_bore)",
            self.data.build.dr_cs_bore,
            "OP ",
        )
        op.oblnkl(self.outfile)
        op.ovarre(
            self.outfile,
            "Vertical top of the CS coil [m]",
            "(z_cs_upper)",
            self.data.pf_coil.z_cs_upper,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Vertical middle of the CS coil [m]",
            "(z_cs_middle)",
            self.data.pf_coil.z_cs_middle,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Vertical bottom of the CS coil [m]",
            "(z_cs_lower)",
            self.data.pf_coil.z_cs_lower,
            "OP ",
        )
        op.oblnkl(self.outfile)

        op.ovarre(
            self.outfile,
            "Full vertical extent of the CS coil [m]",
            "(dz_cs_full)",
            self.data.pf_coil.dz_cs_full,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Central solenoid to TF coil internal edge height [m]",
            "(f_z_cs_tf_internal)",
            self.data.pf_coil.f_z_cs_tf_internal,
            "OP ",
        )
        op.oblnkl(self.outfile)
        op.ovarre(
            self.outfile,
            "CS poloidal cross-sectional area [m²]",
            "(a_cs_poloidal)",
            self.data.pf_coil.a_cs_poloidal,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "CS total top-down toroidal cross-sectional area [m²]",
            "(a_cs_toroidal)",
            self.data.pf_coil.a_cs_toroidal,
            "OP ",
        )
        op.oblnkl(self.outfile)
        op.ovarre(
            self.outfile,
            "Ratio of outer to inner radius of the CS coil (α)",  # noqa: RUF001
            "(f_r_cs_outer_inner)",
            self.data.pf_coil.f_r_cs_outer_inner,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Ratio of the solenoid half height to its inner radius (β)",
            "(f_len_cs_upper_inner)",
            self.data.pf_coil.f_len_cs_upper_inner,
            "OP ",
        )

        op.oblnkl(self.outfile)
        op.ocmmnt(self.outfile, "----------------------------")
        op.osubhd(self.outfile, "CS turn structure:")

        op.ovarre(
            self.outfile,
            "Poloidal area of a CS turn [m²]",
            "(a_cs_turn)",
            self.data.pf_coil.a_cs_turn,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Vertical thickness of a CS turn [m]",
            "(dz_cs_turn)",
            self.data.pf_coil.dz_cs_turn,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Length of a CS turn [m]",
            "(dr_cs_turn)",
            self.data.pf_coil.dr_cs_turn,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Length to diameter ratio of a CS turn",
            "(f_dr_dz_cs_turn)",
            self.data.pf_coil.f_dr_dz_cs_turn,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Radius of CS turn cable space [m]",
            "(radius_cs_turn_cable_space)",
            self.data.pf_coil.radius_cs_turn_cable_space,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Radial thickness of steel conduit to cable space [m]",
            "(dr_cs_turn_conduit)",
            self.data.cs_fatigue.dr_cs_turn_conduit,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Vertical thickness of steel conduit to cable space [m]",
            "(dz_cs_turn_conduit)",
            self.data.cs_fatigue.dz_cs_turn_conduit,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "Corner radius of CS turn [m]",
            "(radius_cs_turn_corners)",
            self.data.pf_coil.radius_cs_turn_corners,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "CS conductor+void cross-sectional area [m²]",
            "(a_cs_cable_space)",
            self.data.pf_coil.a_cs_cable_space,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "CS conductor cross-sectional area [m²]",
            "(a_cs_cable_space*(1-f_a_cs_void))",
            self.data.pf_coil.a_cs_cable_space * (1.0e0 - self.data.pf_coil.f_a_cs_void),
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "CS void cross-sectional area [m²]",
            "(a_cs_cable_space*f_a_cs_void)",
            self.data.pf_coil.a_cs_cable_space * self.data.pf_coil.f_a_cs_void,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "CS steel cross-sectional area [m²]",
            "(a_cs_steel_poloidal)",
            self.data.pf_coil.a_cs_steel_poloidal,
            "OP ",
        )
        op.ovarre(
            self.outfile,
            "CS steel area fraction",
            "(f_a_cs_turn_steel)",
            self.data.pf_coil.f_a_cs_turn_steel,
        )
        op.ovarre(
            self.outfile,
            "Copper fraction in strand",
            "(fcuohsu)",
            self.data.pf_coil.fcuohsu,
        )
        # If REBCO material is used, print copperaoh_m2
        if self.data.pf_coil.i_cs_superconductor in {6, 8, 9}:
            op.ovarre(
                self.outfile,
                "CS current/copper area (A/m²)",
                "(copperaoh_m2)",
                self.data.rebco.copperaoh_m2,
            )
            op.ovarre(
                self.outfile,
                "Max CS current/copper area (A/m²)",
                "(copperaoh_m2_max)",
                self.data.rebco.copperaoh_m2_max,
            )

        op.ovarre(
            self.outfile,
            "Void (coolant) fraction in conductor",
            "(f_a_cs_void)",
            self.data.pf_coil.f_a_cs_void,
        )

    @staticmethod
    def calculate_cs_self_peak_midplane_axial_stress(
        r_cs_outer: float, dz_cs_half: float, c_cs_peak: float, a_cs_toroidal: float
    ) -> tuple[float, float]:
        """Calculate axial stress and axial force for the central solenoid.

        Parameters
        ----------
        r_cs_outer :
            Outer radius of the central solenoid [m].
        dz_cs_half :
            Half-height of the central solenoid [m].
        c_cs_peak :
            Peak CS coil current [A].
        a_cs_toroidal :
            Total top-down toroidal area of the CS [m²].

        Returns
        -------
        :
            A tuple containing the unsmeared axial stress and the axial force.
                The first element is the unsmeared axial stress in MPa.
                The second element is the axial force in newtons (N).

        Notes
        -----
        The axial force is computed using elliptic-integral based terms and the
        unsmeared axial stress is obtained by dividing the axial force by
        the effective steel area associated with the CS turns.

        References
        ----------
        [1] Case Studies in Superconducting Magnets. Boston, MA: Springer US, 2009.
            doi: https://doi.org/10.1007/b112047.
        """
        # kb term for elliptical integrals
        # kb2 = SQRT((4.0e0*b**2)/(4.0e0*b**2 + hl**2))
        kb2 = (4.0e0 * r_cs_outer**2) / (4.0e0 * r_cs_outer**2 + dz_cs_half**2)

        # k2b term for elliptical integrals
        # k2b2 = SQRT((4.0e0*b**2)/(4.0e0*b**2 + 4.0e0*hl**2))
        k2b2 = (4.0e0 * r_cs_outer**2) / (4.0e0 * r_cs_outer**2 + 4.0e0 * dz_cs_half**2)

        # term 1
        axial_term_1 = (
            -(constants.RMU0 / 2.0e0) * (c_cs_peak / (2.0e0 * dz_cs_half)) ** 2
        )

    def calculate_cs_self_midplane_axial_stress_time_profile(self) -> None:
        """
        Calculate profile for axial stress and axial force for the central solenoid.
        """
        for time in range(6):
            (self.data.pf_coil.stress_z_cs_self_midplane_profile[time], _) = (
                _cs_self_peak_midplane_stress(
                    r_cs_outer=self.data.pf_coil.r_pf_coil_outer[
                        self.data.pf_coil.n_cs_pf_coils - 1
                    ],
                    dz_cs_half=self.data.pf_coil.dz_cs_full / 2.0,
                    c_cs_peak=(
                        self.data.pf_coil.c_pf_coil_turn[
                            self.data.pf_coil.n_cs_pf_coils - 1, time
                        ]
                        * self.data.pf_coil.n_pf_coil_turns[
                            self.data.pf_coil.n_cs_pf_coils - 1
                        ]
                    ),
                    a_cs_toroidal=self.data.pf_coil.a_cs_toroidal,
                )
            )

    @staticmethod
    def calculate_cs_hoop_stress(
        r_stress_point: float | np.ndarray,
        r_cs_inner: float,
        r_cs_outer: float,
        j_cs: float,
        b_cs_inner: float,
        f_poisson_cs_structure: float,
        f_a_cs_turn_steel: float,
    ) -> float | np.ndarray:
        """Calculation of hoop stress of central solenoid.

        This routine calculates the hoop stress of the central solenoid
        from "Superconducting magnets", M. N. Wilson OUP

        Parameters
        ----------
        r_stress_point : np.ndarray
            Radial location at which to calculate the hoop stress [m].
        r_cs_inner :
            Inner radius of the central solenoid [m].
        r_cs_outer :
            Outer radius of the central solenoid [m].
        j_cs :
            Current density in the central solenoid [A/m^2].
        b_cs_inner :
            Magnetic field at the inner radius of the central solenoid [T].
        f_poisson_cs_structure :
            Poisson's ratio of the central solenoid structure [dimensionless].
        f_a_cs_turn_steel :
            Steel area fraction of the central solenoid turn cross-section
            [dimensionless].

        Returns
        -------
        :
            Hoop stress at the specified radial location [Pa].

        References
        ----------
        - M. N. Wilson, Superconducting Magnets. Oxford University Press, USA, 1983.
        """
        # alpha
        alpha = r_cs_outer / r_cs_inner

        # epsilon
        epsilon = r_stress_point / r_cs_inner

        # Field at outer radius of coil [T]
        # Assume to be 0 for now
        b_cs_outer = 0.0e0

        # K term
        k = ((alpha * b_cs_inner - b_cs_outer) * j_cs * r_cs_inner) / (alpha - 1.0e0)

        # M term
        m = ((b_cs_inner - b_cs_outer) * j_cs * r_cs_inner) / (alpha - 1.0e0)

        # calculate hoop stress terms
        hp_term_1 = k * ((2.0e0 + f_poisson_cs_structure) / (3.0e0 * (alpha + 1.0e0)))

        hp_term_2 = (
            alpha**2
            + alpha
            + 1.0e0
            + alpha**2 / epsilon**2
            - epsilon
            * (
                ((1.0e0 + 2.0e0 * f_poisson_cs_structure) * (alpha + 1.0e0))
                / (2.0e0 + f_poisson_cs_structure)
            )
        )

        hp_term_3 = m * ((3.0e0 + f_poisson_cs_structure) / (8.0e0))

        hp_term_4 = (
            alpha**2
            + 1.0e0
            + alpha**2 / epsilon**2
            - epsilon**2
            * (
                (1.0e0 + 3.0e0 * f_poisson_cs_structure)
                / (3.0e0 + f_poisson_cs_structure)
            )
        )

        s_hoop_nom = hp_term_1 * hp_term_2 - hp_term_3 * hp_term_4

        return s_hoop_nom / f_a_cs_turn_steel

    @staticmethod
    def calculate_cs_radial_stress(
        r_stress_point: float | np.ndarray,
        r_cs_inner: float,
        r_cs_outer: float,
        j_cs: float,
        b_cs_inner: float,
        f_poisson_cs_structure: float,
    ) -> float | np.ndarray:
        """Calculation of radial stress of central solenoid.

        This routine calculates the radial stress of the central solenoid
        from "Superconducting magnets", M. N. Wilson OUP

        Parameters
        ----------
        r_stress_point :
            Radial location at which to calculate the hoop stress [m].
        r_cs_inner :
            Inner radius of the central solenoid [m].
        r_cs_outer :
            Outer radius of the central solenoid [m].
        j_cs :
            Current density in the central solenoid [A/m²].
        b_cs_inner :
            Magnetic field at the inner radius of the central solenoid [T].
        f_poisson_cs_structure :
            Poisson's ratio of the central solenoid structure [dimensionless].

        Returns
        -------
        :
            Radial stress at the specified radial location [Pa].

        References
        ----------
        - M. N. Wilson, Superconducting Magnets. Oxford University Press, USA, 1983.
        """
        # alpha
        alpha = r_cs_outer / r_cs_inner

        # epsilon
        epsilon = r_stress_point / r_cs_inner

        # Field at outer radius of coil [T]
        # Assume to be 0 for now same as for an infinite solenoid
        b_cs_outer = 0.0e0

        # K term
        k = ((alpha * b_cs_inner - b_cs_outer) * j_cs * r_cs_inner) / (alpha - 1.0e0)

        # M term
        m = ((b_cs_inner - b_cs_outer) * j_cs * r_cs_inner) / (alpha - 1.0e0)

        # calculate hoop stress terms
        hp_term_1 = k * ((2.0e0 + f_poisson_cs_structure) / (3.0e0 * (alpha + 1.0e0)))

        hp_term_2 = (
            alpha**2
            + alpha
            + 1.0e0
            - (alpha**2 / epsilon**2)
            - epsilon * (alpha + 1.0e0)
        )
        if np.isclose(hp_term_2, 0.0):
            hp_term_2 = 0.0

        hp_term_3 = m * ((3.0e0 + f_poisson_cs_structure) / (8.0e0))

        hp_term_4 = alpha**2 + 1.0e0 - alpha**2 / epsilon**2 - epsilon**2
        if np.isclose(hp_term_4, 0.0):
            hp_term_4 = 0.0

    # Assume a zero field at the outer radius, as for an infinite solenoid.
    b_cs_outer = 0.0e0
    k = ((alpha * b_cs_inner - b_cs_outer) * j_cs * r_cs_inner) / (alpha - 1.0e0)
    m = ((b_cs_inner - b_cs_outer) * j_cs * r_cs_inner) / (alpha - 1.0e0)
    return alpha, epsilon, k, m


def _cs_hoop_stress(
    r_stress_point: float | np.ndarray,
    r_cs_inner: float,
    r_cs_outer: float,
    j_cs: float,
    b_cs_inner: float,
    f_poisson_cs_structure: float,
    f_a_cs_turn_steel: float,
) -> float | np.ndarray:
    """Return turn steel hoop stress (Pa); see Wilson, Superconducting Magnets."""
    alpha, epsilon, k, m = _cs_winding_stress_terms(
        r_stress_point, r_cs_inner, r_cs_outer, j_cs, b_cs_inner
    )
    hp_term_1 = k * ((2.0e0 + f_poisson_cs_structure) / (3.0e0 * (alpha + 1.0e0)))
    hp_term_2 = (
        alpha**2
        + alpha
        + 1.0e0
        + alpha**2 / epsilon**2
        - epsilon
        * (
            ((1.0e0 + 2.0e0 * f_poisson_cs_structure) * (alpha + 1.0e0))
            / (2.0e0 + f_poisson_cs_structure)
        )
    )
    hp_term_3 = m * ((3.0e0 + f_poisson_cs_structure) / (8.0e0))
    hp_term_4 = (
        alpha**2
        + 1.0e0
        + alpha**2 / epsilon**2
        - epsilon**2
        * ((1.0e0 + 3.0e0 * f_poisson_cs_structure) / (3.0e0 + f_poisson_cs_structure))
    )
    s_hoop_nom = hp_term_1 * hp_term_2 - hp_term_3 * hp_term_4
    return s_hoop_nom / f_a_cs_turn_steel


def _cs_radial_stress(
    r_stress_point: float | np.ndarray,
    r_cs_inner: float,
    r_cs_outer: float,
    j_cs: float,
    b_cs_inner: float,
    f_poisson_cs_structure: float,
) -> float | np.ndarray:
    """Return CS radial stress (Pa); see Wilson, Superconducting Magnets."""
    alpha, epsilon, k, m = _cs_winding_stress_terms(
        r_stress_point, r_cs_inner, r_cs_outer, j_cs, b_cs_inner
    )
    hp_term_1 = k * ((2.0e0 + f_poisson_cs_structure) / (3.0e0 * (alpha + 1.0e0)))
    hp_term_2 = (
        alpha**2 + alpha + 1.0e0 - (alpha**2 / epsilon**2) - epsilon * (alpha + 1.0e0)
    )
    if np.isclose(hp_term_2, 0.0):
        hp_term_2 = 0.0

    hp_term_3 = m * ((3.0e0 + f_poisson_cs_structure) / (8.0e0))
    hp_term_4 = alpha**2 + 1.0e0 - alpha**2 / epsilon**2 - epsilon**2
    if np.isclose(hp_term_4, 0.0):
        hp_term_4 = 0.0

    return hp_term_1 * hp_term_2 - hp_term_3 * hp_term_4


def _cs_self_peak_midplane_stress(
    r_cs_outer: float, dz_cs_half: float, c_cs_peak: float, a_cs_toroidal: float
) -> tuple[float, float]:
    """Return unsmeared CS midplane axial stress (Pa) and force (N).

    See Case Studies in Superconducting Magnets, doi:10.1007/b112047.
    """
    # Elliptic integral parameters for a half winding and the full winding.
    kb2 = (4.0e0 * r_cs_outer**2) / (4.0e0 * r_cs_outer**2 + dz_cs_half**2)
    k2b2 = (4.0e0 * r_cs_outer**2) / (4.0e0 * r_cs_outer**2 + 4.0e0 * dz_cs_half**2)
    axial_term_1 = -(constants.RMU0 / 2.0e0) * (c_cs_peak / (2.0e0 * dz_cs_half)) ** 2
    ekb2_1 = ellipk(kb2)
    ekb2_2 = ellipe(kb2)
    axial_term_2 = (
        2.0e0
        * dz_cs_half
        * math.sqrt(4.0e0 * r_cs_outer**2 + dz_cs_half**2)
        * (ekb2_1 - ekb2_2)
    )
    ek2b2_1 = ellipk(k2b2)
    ek2b2_2 = ellipe(k2b2)
    axial_term_3 = (
        2.0e0
        * dz_cs_half
        * math.sqrt(4.0e0 * r_cs_outer**2 + 4.0e0 * dz_cs_half**2)
        * (ek2b2_1 - ek2b2_2)
    )
    force = axial_term_1 * (axial_term_2 - axial_term_3)
    return force / (0.5 * a_cs_toroidal), force


def _cs_self_axial_stress(
    z_stress_point: float,
    r_cs_outer: float,
    dz_cs_half: float,
    cur_cs: float,
    a_cs_toroidal: float,
) -> tuple[float, float]:
    """Calculate axial stress and axial force for the central solenoid.

    Parameters
    ----------
    z_stress_point :
        Vertical position where the stress is evaluated [m].
    r_cs_outer :
        Outer radius of the central solenoid [m].
    dz_cs_half :
        Half-height of the central solenoid [m].
    cur_cs :
        CS coil current [A].
    a_cs_toroidal :
        Total top-down toroidal area of the CS [m²].

    Returns
    -------
    :
        A tuple containing the unsmeared axial stress and the axial force.
            The first element is the unsmeared axial stress in MPa.
            The second element is the axial force in newtons (N).

    Notes
    -----
    The axial force is computed using elliptic-integral based terms and the
    unsmeared axial stress is obtained by dividing the axial force by
    the effective steel area associated with the CS turns.

    References
    ----------
    [1] Case Studies in Superconducting Magnets. Boston, MA: Springer US, 2009.
        doi: https://doi.org/10.1007/b112047.
    """
    # Elliptic integral parameters for the full winding and the two partitions.
    k2b2 = (4.0e0 * r_cs_outer**2) / (4.0e0 * r_cs_outer**2 + 4.0e0 * dz_cs_half**2)
    kb_minus_2 = (4.0e0 * r_cs_outer**2) / (
        4.0e0 * r_cs_outer**2 + (dz_cs_half - z_stress_point) ** 2
    )
    kb_plus_2 = (4.0e0 * r_cs_outer**2) / (
        4.0e0 * r_cs_outer**2 + (dz_cs_half + z_stress_point) ** 2
    )
    axial_term_1 = -(constants.RMU0 / 2.0e0) * (cur_cs / (2.0e0 * dz_cs_half)) ** 2
    ekb2_1 = ellipk(kb_minus_2)
    ekb2_2 = ellipe(kb_minus_2)
    axial_term_2 = (
        (dz_cs_half - z_stress_point)
        * math.sqrt(4.0e0 * r_cs_outer**2 + (dz_cs_half - z_stress_point) ** 2)
        * (ekb2_1 - ekb2_2)
    )
    ek2b2_1 = ellipk(kb_plus_2)
    ek2b2_2 = ellipe(kb_plus_2)
    axial_term_3 = (
        (dz_cs_half + z_stress_point)
        * math.sqrt(4.0e0 * r_cs_outer**2 + (dz_cs_half + z_stress_point) ** 2)
        * (ek2b2_1 - ek2b2_2)
    )
    ek2b2_1 = ellipk(k2b2)
    ek2b2_2 = ellipe(k2b2)
    axial_term_4 = (
        (2 * dz_cs_half)
        * math.sqrt(4.0e0 * r_cs_outer**2 + 4.0e0 * dz_cs_half**2)
        * (ek2b2_1 - ek2b2_2)
    )
    force = axial_term_1 * (axial_term_2 + axial_term_3 - axial_term_4)
    return force / (0.5 * a_cs_toroidal), force


def _pf_matches_peak_current(current: float, peak_current: float) -> bool:
    """Check if the sampled and peak currents agree within the legacy tolerance."""
    return abs(current - peak_current) < 1.0e-12


def _cs_peak_filament_current(
    waveform: float, j_flat_top: float, orientation: float, area: float, count: int
) -> float:
    """Return the current (A) in one of the CS filaments at peak PF field."""
    return waveform * j_flat_top * orientation * area / count


def _cs_current_orientation(j_pulse_start: float, j_flat_top_end: float) -> float:
    """Return the sign used for the CS current at peak PF field."""
    return 1.0 if j_pulse_start > j_flat_top_end else -1.0


def _pf_lyle_filament_height(z_middle: float, height: float, offset: float) -> float:
    """Position a Lyle filament (m) at a signed fraction of winding height."""
    if offset < 0:
        return z_middle - height * -offset
    return z_middle + height * offset


def _pf_filament_current(peak_current_ma: float, waveform: float, scale: float) -> float:
    """Convert a weighted fraction of the coil peak current (MA) to amperes."""
    return peak_current_ma * waveform * scale


def _pf_transverse_field_magnitude(radial_field: float, vertical_field: float) -> float:
    """Return the radial-vertical magnetic-field magnitude (T)."""
    return math.sqrt(radial_field**2 + vertical_field**2)


def peak_b_field_at_pf_coil(
    n_coil: int, n_coil_group: int, t_b_field_peak: int, data: DataStructure
) -> tuple[float, float, float, float]:
    """Calculates the peak magnetic field components at the inner and outer edges
    of a given PF coil.

    Parameters
    ----------
    n_coil :
        Coil number (1-based index).
    n_coil_group :
        Group number (1-based index).
    t_b_field_peak :
        Time point at which the field is highest.
    data :
        data structure object.

    Returns
    -------
    :
        Tuple containing:
        - b_pf_inner_radial (float): Radial field at inner edge [T]
        - b_pf_outer_radial (float): Radial field at outer edge [T]
        - b_pf_inner_vertical (float): Vertical field at inner edge [T]
        - b_pf_outer_vertical (float): Vertical field at outer edge [T]


    Raises
    ------
    ProcessValueError
        Illegal value of t_b_field_peak: i.e. could not determine whether
        the peak current occurred at pulse start, flat-top, or pulse end.

    Notes
    -----
    This routine calculates the peak magnetic field components at the inner and
    outer edges of a given PF coil.
    The calculation includes the effects from all the coils and the plasma.
    """
    if (
        CSUseModel(data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID
        and n_coil == data.pf_coil.n_cs_pf_coils
    ):
        # Peak field is to be calculated at the Central Solenoid itself,
        # so exclude its own contribution; its self field is
        # dealt with externally using routine calculate_cs_self_peak_magnetic_field()
        kk = 0
    else:
        # Check different times for maximum current
        if (
            abs(
                data.pf_coil.c_pf_cs_coil_pulse_start_ma[n_coil - 1]
                - data.pf_coil.c_pf_cs_coils_peak_ma[n_coil - 1]
            )
            < 1.0e-12
        ):
            t_b_field_peak = 2
        elif (
            abs(
                data.pf_coil.c_pf_cs_coil_flat_top_ma[n_coil - 1]
                - data.pf_coil.c_pf_cs_coils_peak_ma[n_coil - 1]
            )
            < 1.0e-12
        ):
            t_b_field_peak = 4
        elif (
            abs(
                data.pf_coil.c_pf_cs_coil_pulse_end_ma[n_coil - 1]
                - data.pf_coil.c_pf_cs_coils_peak_ma[n_coil - 1]
            )
            < 1.0e-12
        ):
            t_b_field_peak = 5
        else:
            raise ProcessValueError(
                "Illegal value of t_b_field_peak; "
                "could not determine whether the peak current occurred at pulse start, "
                "flat-top, or pulse end. Possible rounding error",
                t_b_field_peak=t_b_field_peak,
            )

        if CSUseModel(data.build.i_cs_use) == CSUseModel.NO_CENTRAL_SOLENOID:
            # No Central Solenoid
            kk = 0
        else:
            sgn = (
                1.0
                if data.pf_coil.j_cs_pulse_start > data.pf_coil.j_cs_flat_top_end
                else -1.0
            )

            # Current in each filament representing part of the Central Solenoid
            for iohc in range(data.pf_coil.n_cs_current_filaments_total):
                data.pf_coil.c_pf_cs_current_filaments[iohc] = (
                    data.pf_coil.f_c_pf_cs_peak_time_array[
                        data.pf_coil.n_cs_pf_coils - 1, t_b_field_peak - 1
                    ]
                    * data.pf_coil.j_cs_flat_top_end
                    * sgn
                    * data.pf_coil.a_cs_poloidal
                    / data.pf_coil.n_cs_current_filaments_total
                )

            kk = data.pf_coil.n_cs_current_filaments_total

    # Non-Central Solenoid coils' contributions
    jj = 0
    for iii in range(data.pf_coil.n_pf_coil_groups):
        for _jjj in range(data.pf_coil.n_pf_coils_in_group[iii]):
            jj += 1
            # Radius, z-coordinate and current for each coil
            if iii == n_coil_group - 1:
                # Self field from coil (Lyle's Method)
                kk += 1

                dzpf = (
                    data.pf_coil.z_pf_coil_upper[jj - 1]
                    - data.pf_coil.z_pf_coil_lower[jj - 1]
                )
                data.pf_coil.r_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.r_pf_coil_middle[jj - 1]
                )
                data.pf_coil.z_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.z_pf_coil_middle[jj - 1] + dzpf * 0.125e0
                )
                data.pf_coil.c_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.c_pf_cs_coils_peak_ma[jj - 1]
                    * data.pf_coil.f_c_pf_cs_peak_time_array[jj - 1, t_b_field_peak - 1]
                    * 0.25e6
                )
                kk += 1
                data.pf_coil.r_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.r_pf_coil_middle[jj - 1]
                )
                data.pf_coil.z_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.z_pf_coil_middle[jj - 1] + dzpf * 0.375e0
                )
                data.pf_coil.c_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.c_pf_cs_coils_peak_ma[jj - 1]
                    * data.pf_coil.f_c_pf_cs_peak_time_array[jj - 1, t_b_field_peak - 1]
                    * 0.25e6
                )
                kk += 1
                data.pf_coil.r_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.r_pf_coil_middle[jj - 1]
                )
                data.pf_coil.z_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.z_pf_coil_middle[jj - 1] - dzpf * 0.125e0
                )
                data.pf_coil.c_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.c_pf_cs_coils_peak_ma[jj - 1]
                    * data.pf_coil.f_c_pf_cs_peak_time_array[jj - 1, t_b_field_peak - 1]
                    * 0.25e6
                )
                kk += 1
                data.pf_coil.r_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.r_pf_coil_middle[jj - 1]
                )
                data.pf_coil.z_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.z_pf_coil_middle[jj - 1] - dzpf * 0.375e0
                )
                data.pf_coil.c_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.c_pf_cs_coils_peak_ma[jj - 1]
                    * data.pf_coil.f_c_pf_cs_peak_time_array[jj - 1, t_b_field_peak - 1]
                    * 0.25e6
                )

            else:
                # Field from different coil
                kk += 1
                data.pf_coil.r_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.r_pf_coil_middle[jj - 1]
                )
                data.pf_coil.z_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.z_pf_coil_middle[jj - 1]
                )
                data.pf_coil.c_pf_cs_current_filaments[kk - 1] = (
                    data.pf_coil.c_pf_cs_coils_peak_ma[jj - 1]
                    * data.pf_coil.f_c_pf_cs_peak_time_array[jj - 1, t_b_field_peak - 1]
                    * 1.0e6
                )

    # Plasma contribution
    if t_b_field_peak > 2:
        kk += 1
        data.pf_coil.r_pf_cs_current_filaments[kk - 1] = data.physics.rmajor
        data.pf_coil.z_pf_cs_current_filaments[kk - 1] = 0.0e0
        data.pf_coil.c_pf_cs_current_filaments[kk - 1] = data.physics.plasma_current

    # Calculate the field at the inner and outer edges
    # of the coil of interest
    (
        data.pf_coil.ind_pf_coil_edge_mutual[:kk],
        b_pf_inner_radial,
        b_pf_inner_vertical,
        _psi,
    ) = calculate_b_field_at_point(
        r_current_loop=data.pf_coil.r_pf_cs_current_filaments[:kk],
        z_current_loop=data.pf_coil.z_pf_cs_current_filaments[:kk],
        c_current_loop=data.pf_coil.c_pf_cs_current_filaments[:kk],
        r_test_point=data.pf_coil.r_pf_coil_inner[n_coil - 1],
        z_test_point=data.pf_coil.z_pf_coil_middle[n_coil - 1],
    )
    (
        data.pf_coil.ind_pf_coil_edge_mutual[:kk],
        b_pf_outer_radial,
        b_pf_outer_vertical,
        _psi,
    ) = calculate_b_field_at_point(
        r_current_loop=data.pf_coil.r_pf_cs_current_filaments[:kk],
        z_current_loop=data.pf_coil.z_pf_cs_current_filaments[:kk],
        c_current_loop=data.pf_coil.c_pf_cs_current_filaments[:kk],
        r_test_point=data.pf_coil.r_pf_coil_outer[n_coil - 1],
        z_test_point=data.pf_coil.z_pf_coil_middle[n_coil - 1],
    )

    # b_pf_coil_inner_peak and b_pf_coil_outer_peak for the Central Solenoid are
    # calculated in ohcalc()
    if (CSUseModel(data.build.i_cs_use) != CSUseModel.NO_CENTRAL_SOLENOID) and (
        n_coil == data.pf_coil.n_cs_pf_coils
    ):
        return (
            b_pf_inner_radial,
            b_pf_outer_radial,
            b_pf_inner_vertical,
            b_pf_outer_vertical,
        )

    bpfin = math.sqrt(b_pf_inner_radial**2 + b_pf_inner_vertical**2)
    bpfout = math.sqrt(b_pf_outer_radial**2 + b_pf_outer_vertical**2)
    for n in range(data.pf_coil.n_pf_coils_in_group[n_coil_group - 1]):
        data.pf_coil.b_pf_coil_inner_peak[n_coil - 1 + n] = bpfin
        data.pf_coil.b_pf_coil_outer_peak[n_coil - 1 + n] = bpfout

    return (
        b_pf_inner_radial,
        b_pf_outer_radial,
        b_pf_inner_vertical,
        b_pf_outer_vertical,
    )


def superconpf(
    b_pf_peak: float,
    fhe: float,
    fcu: float,
    j_pf_wp: float,
    isumat: int,
    fhts: float,
    strain: float,
    temp_pf_peak_field: float,
    bcritsc: float,
    tcritsc: float,
    dr_hts_tape: float,
    dx_hts_tape_rebco: float,
    dx_hts_tape_total: float,
) -> tuple[float, float, float, float]:
    """Routine to calculate the PF coil superconductor properties.

    This routine calculates the superconductor critical winding pack
    current density for the PF coils, plus the temperature margin.
    It is based on the TF coil version, supercon.

    N.B. critical current density for a super conductor (j_crit_sc)
    is for the superconducting strands/tape, not including copper.
    Critical current density for a cable (j_crit_cable) accounts for
    both the fraction of the cable taken up by helium coolant channels,
    and the cable conductor copper fraction - i.e., the copper in the
    superconducting strands AND any addtional copper, such as REBCO
    tape support.

    Parameters
    ----------
    b_pf_peak :
        Peak field at conductor [T].
    fhe :
        Fraction of cable space that is for He cooling.
    fcu :
        Fraction of cable conductor that is copper.
    j_pf_wp :
        Actual winding pack current density [A/m²].
    isumat :
        Switch for conductor type
        1 = ITER Nb3Sn, standard parameters,
        2 = Bi-2212 High Temperature Superconductor,
        3 = NbTi,
        4 = ITER Nb3Sn, user-defined parameters
        5 = WST Nb3Sn parameterisation
        7 = Durham Ginzbug-Landau Nb-Ti parameterisation
    fhts :
        Adjustment factor (<= 1) to account for strain,
        radiation damage, fatigue or AC losses.
    strain :
        Strain on superconductor at operation conditions.
    temp_pf_peak_field :
        He temperature at peak field point [K].
    bcritsc :
        Critical field at zero temperature and strain [T] (isumat=4 only).
    tcritsc :
        Critical temperature at zero field and strain [K] (isumat=4 only).
    dr_hts_tape :
        Mean width of tape [m].
    dx_hts_tape_rebco :
        Thickness of REBCO layer in tape [m].
    dx_hts_tape_total :
        Thickness of tape, inc. all layers (hts, copper, substrate, etc.) [m].

    Returns
    -------
    :
        Critical winding pack current density [A/m²] (j_crit_wp),
        Critical cable current density [A/m²] (j_crit_cable)
        Superconducting strand non-copper critical current density [A/m²] (j_crit_sc)
        Temperature margin [K] (tmarg).

    Raises
    ------
    ProcessValueError
        If i_pf_superconductor not a valid SuperconductorModel
    """
    match SuperconductorModel(isumat):
        case SuperconductorModel.ITER_NB3SN:
            # ITER Nb3Sn critical surface parameterization
            # ITER Nb3Sn critical surface parameterization
            bc20m = (
                SuperconductorModel.ITER_NB3SN.b_crit_zero_field_strain
            )  # [T] critical field at 0 K and 0 strain
            tc0m = (
                SuperconductorModel.ITER_NB3SN.temp_crit_zero_field_strain
            )  # [K] critical temperature at 0 T and 0 strain

            # j_crit_sc returned by superconductors.itersc is
            # the critical current density in the superconductor
            # - not the whole strand, which contains copper

            j_crit_sc, _, _ = superconductors.itersc(
                temp_conductor=temp_pf_peak_field,
                b_conductor=b_pf_peak,
                strain=strain,
                b_c20max=bc20m,
                temp_c0max=tc0m,
            )
            j_crit_cable = j_crit_cable_frac(j_crit_sc, fcu, fhe)

        case SuperconductorModel.BI2212:
            # Bi-2212 high temperature superconductor parameterization
            # Bi-2212 high temperature superconductor parameterization

            # Current density in a strand of Bi-2212 conductor
            # N.B. jcrit returned by superconductors.bi2212 is the critical current
            # density in the strand, not just the superconducting portion.
            # The parameterization for j_crit_cable assumes a particular strand
            # composition that does not require a user-defined copper fraction,
            # so this is irrelevant in this model

            #  j_pf_wp / conductor fraction of cable
            jstrand = j_pf_wp / (1.0e0 - fhe)
            j_crit_cable, tmarg = superconductors.bi2212(
                b_conductor=b_pf_peak,
                jstrand=jstrand,
                temp_conductor=temp_pf_peak_field,
                f_strain=fhts,
            )
            #  j_crit_cable / non-copper fraction of conductor
            j_crit_sc = j_crit_cable / (1.0e0 - fcu)

        case SuperconductorModel.OLD_LUBELL_NBTI:
            # NbTi data
            bc20m = (
                SuperconductorModel.OLD_LUBELL_NBTI.b_crit_zero_field_strain
            )  # [T] critical field at 0 K and 0 strain
            tc0m = (
                SuperconductorModel.OLD_LUBELL_NBTI.temp_crit_zero_field_strain
            )  # [K] critical temperature at 0 T and 0 strain
            c0 = 1.0e10  # # [A/m²]
            j_crit_sc, _ = superconductors.jcrit_nbti(
                temp_conductor=temp_pf_peak_field,
                b_conductor=b_pf_peak,
                c0=c0,
                b_c20max=bc20m,
                temp_c0max=tc0m,
            )
            j_crit_cable = j_crit_cable_frac(j_crit_sc, fcu, fhe)

        case SuperconductorModel.USER_DEFINED_NB3SN:
            # As (1), but user-defined parameters
            bc20m = bcritsc
            tc0m = tcritsc
            j_crit_sc, _, _ = superconductors.itersc(
                temp_conductor=temp_pf_peak_field,
                b_conductor=b_pf_peak,
                strain=strain,
                b_c20max=bc20m,
                temp_c0max=tc0m,
            )
            j_crit_cable = j_crit_cable_frac(j_crit_sc, fcu, fhe)

        case SuperconductorModel.WST_NB3SN:
            # WST Nb3Sn parameterisation
            bc20m = (
                SuperconductorModel.WST_NB3SN.b_crit_zero_field_strain
            )  # [T] critical field at 0 K and 0 strain
            tc0m = (
                SuperconductorModel.WST_NB3SN.temp_crit_zero_field_strain
            )  # [K] critical temperature at 0 T and 0 strain

            # j_crit_sc returned by superconductors.itersc is the critical current
            # density in the superconductor - not the whole strand, which contains copper

            j_crit_sc, _, _ = superconductors.western_superconducting_nb3sn(
                temp_conductor=temp_pf_peak_field,
                b_conductor=b_pf_peak,
                strain=strain,
                b_c20max=bc20m,
                temp_c0max=tc0m,
            )
            j_crit_cable = j_crit_cable_frac(j_crit_sc, fcu, fhe)

        case SuperconductorModel.CROCO_REBCO:
            # "REBCO" 2nd generation HTS superconductor in CrCo strand
            b_c20m = (
                SuperconductorModel.CROCO_REBCO.b_crit_zero_field_strain
            )  # [T] critical field at 0 K and 0 strain
            t_c0m = (
                SuperconductorModel.CROCO_REBCO.temp_crit_zero_field_strain
            )  # [K] critical temperature at 0 T and 0 strain
            j_crit_sc, _, _, _ = superconductors.jcrit_rebco(
                temp_conductor=temp_pf_peak_field,
                b_conductor=b_pf_peak,
                b_c20_max=b_c20m,
                temp_c0_max=t_c0m,
            )
            j_crit_cable = j_crit_cable_frac(j_crit_sc, fcu, fhe)

        case SuperconductorModel.DURHAM_NBTI:
            # Durham Ginzburg-Landau critical surface model for Nb-Ti
            bc20m = (
                SuperconductorModel.DURHAM_NBTI.b_crit_zero_field_strain
            )  # [T] critical field at 0 K and 0 strain
            tc0m = (
                SuperconductorModel.DURHAM_NBTI.temp_crit_zero_field_strain
            )  # [K] critical temperature at 0 T and 0 strain
            j_crit_sc, _, _ = superconductors.gl_nbti(
                temp_conductor=temp_pf_peak_field,
                b_conductor=b_pf_peak,
                strain=strain,
                b_c20max=bc20m,
                t_c0=tc0m,
            )
            j_crit_cable = j_crit_cable_frac(j_crit_sc, fcu, fhe)

        case SuperconductorModel.DURHAM_REBCO:
            # Durham Ginzburg-Landau critical surface model for REBCO
            bc20m = (
                SuperconductorModel.DURHAM_REBCO.b_crit_zero_field_strain
            )  # [T] critical field at 0 K and 0 strain
            tc0m = (
                SuperconductorModel.DURHAM_REBCO.temp_crit_zero_field_strain
            )  # [K] critical temperature at 0 T and 0 strain
            j_crit_sc, _, _ = superconductors.gl_rebco(
                temp_conductor=temp_pf_peak_field,
                b_conductor=b_pf_peak,
                strain=strain,
                b_c20max=bc20m,
                t_c0=tc0m,
            )
            # A0 calculated for tape cross section already
            j_crit_cable = j_crit_cable_frac(j_crit_sc, fcu, fhe)

        case SuperconductorModel.HAZELTON_ZHAI_REBCO:
            # Hazelton experimental data + Zhai conceptual model for REBCO
            bc20m = (
                SuperconductorModel.HAZELTON_ZHAI_REBCO.b_crit_zero_field_strain
            )  # [T] critical field at 0 K and 0 strain
            tc0m = (
                SuperconductorModel.HAZELTON_ZHAI_REBCO.temp_crit_zero_field_strain
            )  # [K] critical temperature at 0 T and 0 strain
            j_crit_sc, _, _ = superconductors.hijc_rebco(
                temp_conductor=temp_pf_peak_field,
                b_conductor=b_pf_peak,
                b_c20max=bc20m,
                t_c0=tc0m,
                dr_hts_tape=dr_hts_tape,
                dx_hts_tape_rebco=dx_hts_tape_rebco,
                dx_hts_tape_total=dx_hts_tape_total,
            )
            # A0 calculated for tape cross section already
            j_crit_cable = j_crit_cable_frac(j_crit_sc, fcu, fhe)

        case _:
            # Error condition
            raise ProcessValueError(
                "Illegal value for i_pf_superconductor", isumat=isumat
            )

    #  Critical current density in winding pack
    jcritwp = j_crit_cable
    #  j_pf_wp / conductor fraction of cable
    jstrand = j_pf_wp / (1.0e0 - fhe)
    #  jstrand / non-copper fraction of conductor
    jsc = jstrand / (1.0e0 - fcu)

    # Temperature margin (already calculated in superconductors.bi2212 for isumat=2)
    # Find temperature at which current density margin = 0
    if isumat != SuperconductorModel.BI2212 or SuperconductorModel.CROCO_REBCO:
        if isumat == SuperconductorModel.OLD_LUBELL_NBTI:
            arguments = (
                isumat,
                jsc,
                b_pf_peak,
                strain,
                bc20m,
                tc0m,
                dr_hts_tape,
                dx_hts_tape_rebco,
                dx_hts_tape_total,
                c0,
            )
        else:
            arguments = (
                isumat,
                jsc,
                b_pf_peak,
                strain,
                bc20m,
                tc0m,
                dr_hts_tape,
                dx_hts_tape_rebco,
                dx_hts_tape_total,
            )

        another_estimate = 2 * temp_pf_peak_field
        t_zero_margin, _root_result = optimize.newton(
            func=superconductors.superconductor_current_density_margin,
            x0=temp_pf_peak_field,
            fprime=None,
            args=arguments,
            tol=1.0e-06,
            maxiter=50,
            fprime2=None,
            x1=another_estimate,
            rtol=1.0e-6,
            full_output=True,
            disp=False,
        )
        tmarg = t_zero_margin - temp_pf_peak_field

    return jcritwp, j_crit_cable, j_crit_sc, tmarg


@numba.njit(cache=True)
def calculate_b_field_at_point(
    r_current_loop: np.ndarray,
    z_current_loop: np.ndarray,
    c_current_loop: np.ndarray,
    r_test_point: float,
    z_test_point: float,
) -> tuple[np.ndarray, float, float, float]:
    """Calculate the magnetic field and mutual inductance at a point due to currents in
    circular poloidal conductor loops.

    Parameters
    ----------
    r_current_loop :
        Array of R coordinates of current loops [m].
    z_current_loop :
        Array of Z coordinates of current loops [m].
    c_current_loop :
        Array of currents in loops [A].
    r_test_point :
        R coordinate of the test point [m].
    z_test_point :
        Z coordinate of the test point [m].

    Returns
    -------
    :
        Tuple containing:
        - ind_mutual_array: Mutual inductances [H] between each loop and the test point
        - b_test_point_radial: Radial field component at the test point [T]
        - b_test_point_vertical: Vertical field component at the test point [T]
        - web_test_point_poloidal: Poloidal flux at the test point (Wb)

    Notes
    -----
    This routine calculates the magnetic field components and the poloidal flux
    at a given (R, Z) point, given the locations and currents of a set of
    conductor loops.
    The mutual inductances between the loops
    and a poloidal filament at the (R, Z) point of interest are also computed.
    """
    #  Elliptic integral coefficients

    a0 = 1.38629436112
    a1 = 0.09666344259
    a2 = 0.03590092383
    a3 = 0.03742563713
    a4 = 0.01451196212
    b0 = 0.5
    b1 = 0.12498593597
    b2 = 0.06880248576
    b3 = 0.03328355346
    b4 = 0.00441787012
    c1 = 0.44325141463
    c2 = 0.06260601220
    c3 = 0.04757383546
    c4 = 0.01736506451
    d1 = 0.24998368310
    d2 = 0.09200180037
    d3 = 0.04069697526
    d4 = 0.00526449639

    n_current_loops = len(r_current_loop)

    ind_mutual_array = np.empty((n_current_loops,))
    b_test_point_radial = 0
    b_test_point_vertical = 0
    web_test_point_poloidal = 0

    for i in range(n_current_loops):
        d = (r_test_point + r_current_loop[i]) ** 2 + (
            z_test_point - z_current_loop[i]
        ) ** 2
        s = 4.0 * r_test_point * r_current_loop[i] / d

        # Kludge: avoid s >= 1.0, a goes inf
        s = min(s, 0.999999)

        t = 1.0 - s
        a = np.log(1.0 / t)

        dz = z_test_point - z_current_loop[i]
        zs = dz**2
        dr = r_test_point - r_current_loop[i]
        sd = np.sqrt(d)

        if dr == 0.0:  # noqa: RUF069
            # Kludge to avoid NaNs
            dr = 1e-6

        #  Evaluation of elliptic integrals

        xk = (
            a0
            + t * (a1 + t * (a2 + t * (a3 + a4 * t)))
            + a * (b0 + t * (b1 + t * (b2 + t * (b3 + b4 * t))))
        )
        xe = (
            1.0
            + t * (c1 + t * (c2 + t * (c3 + c4 * t)))
            + a * t * (d1 + t * (d2 + t * (d3 + d4 * t)))
        )

        #  Mutual inductances

        ind_mutual_array[i] = 0.5 * constants.RMU0 * sd * ((2.0 - s) * xk - 2.0 * xe)

        #  Radial, vertical fields

        brx = (
            constants.RMU0
            * c_current_loop[i]
            * dz
            / (2 * np.pi * r_test_point * sd)
            * (-xk + (r_current_loop[i] ** 2 + r_test_point**2 + zs) / (dr**2 + zs) * xe)
        )
        bzx = (
            constants.RMU0
            * c_current_loop[i]
            / (2 * np.pi * sd)
            * (xk + (r_current_loop[i] ** 2 - r_test_point**2 - zs) / (dr**2 + zs) * xe)
        )

        #  Sum fields, flux

        b_test_point_radial += brx
        b_test_point_vertical += bzx
        web_test_point_poloidal += ind_mutual_array[i] * c_current_loop[i]

    return (
        ind_mutual_array,
        b_test_point_radial,
        b_test_point_vertical,
        web_test_point_poloidal,
    )


@numba.njit(cache=True)
def rsid(
    npts: int,
    brin: np.ndarray,
    bzin: np.ndarray,
    nfix: int,
    n_pf_coil_groups: int,
    cur_pf_group_equilibrium: np.ndarray,
    bfix: np.ndarray,
    gmat: np.ndarray,
) -> tuple[float, float, float, float, float]:
    """Computes the norm of the residual vectors.

    This routine calculates the residuals from the matrix
    equation for calculation of the currents in a group of ring coils.

    Parameters
    ----------
    npts :
        Number of data points at which field is  to be fixed;
        should be <= N_PF_FIELD_CONSTRAINT_POINTS_MAX.
    brin :
        Field components at data points [T].
    bzin :
        Field components at data points [T].
    nfix :
        Number of coils with fixed currents, <= nfixmx.
    n_pf_coil_groups :
        Number of coil groups, where all coils in a group have the
        same current, <= n_pf_groups_max.
    cur_pf_group_equilibrium :
        Coil currents in each group [A].
    bfix :
        Work array.
    gmat :
        Work array.

    Returns
    -------
    :
        Sum of squares of radial field residues (brssq), radial field
        residue norm (brnrm), sum of squares of vertical field residues (bzssq),
        vertical field residue norm (bznrm), sum of squares of elements of
        residual vector (ssq).
    """
    brnrm = 0.0e0
    brssq = 0.0e0

    for i in range(npts):
        svec = 0.0e0
        if nfix > 0:
            svec = bfix[i]

        for j in range(n_pf_coil_groups):
            svec += gmat[i, j] * cur_pf_group_equilibrium[j]

        rvec = svec - brin[i]
        brnrm += brin[i] ** 2
        brssq += rvec**2

    bznrm = 0.0e0
    bzssq = 0.0e0

    for i in range(npts):
        svec = 0.0e0
        if nfix > 0:
            svec = bfix[i + npts]
        for j in range(n_pf_coil_groups):
            svec += gmat[i + npts, j] * cur_pf_group_equilibrium[j]

        rvec = svec - bzin[i]
        bznrm += bzin[i] ** 2
        bzssq += rvec**2

    ssq = brssq / (1.0e0 + brnrm) + bzssq / (1.0e0 + bznrm)

    return brssq, brnrm, bzssq, bznrm, ssq


@numba.njit(cache=True)
def fixb(
    lrow1: int,
    npts: int,
    rpts: np.ndarray,
    zpts: np.ndarray,
    nfix: int,
    rfix: np.ndarray,
    zfix: np.ndarray,
    cfix: np.ndarray,
) -> np.ndarray:
    """Calculates the field from the fixed current loops.

    This routine calculates the fields at the points specified by
    (rpts,zpts) from the set of coils with fixed currents.

    Parameters
    ----------
    lrow1 :
        Row length of array bfix; should be >= N_PF_FIELD_CONSTRAINT_POINTS_MAX.
    npts :
        Number of data points at which field is to be fixed;
        should be <= N_PF_FIELD_CONSTRAINT_POINTS_MAX.
    rpts :
        Coords of data points [m].
    zpts :
        Coords of data points [m].
    nfix :
        Number of coils with fixed currents, <= nfixmx.
    rfix :
        Coordinates of coils with fixed currents [m].
    zfix :
        Coordinates of coils with fixed currents [m].
    cfix :
        Fixed currents [A].

    Returns
    -------
    :
        Fields at data points [T].
    """
    bfix = np.zeros(lrow1)

    if nfix <= 0:
        return bfix

    for i in range(npts):
        # calculate_b_field_at_point() only operates correctly on nfix slices of array
        # arguments, not entire arrays
        _, brw, bzw, _ = calculate_b_field_at_point(
            r_current_loop=rfix[:nfix],
            z_current_loop=zfix[:nfix],
            c_current_loop=cfix[:nfix],
            r_test_point=rpts[i],
            z_test_point=zpts[i],
        )
        bfix[i] = brw
        bfix[npts + i] = bzw

    return bfix


@numba.njit(cache=True)
def mtrx(
    lrow1: int,
    lcol1: int,
    npts: int,
    rpts: np.ndarray,
    zpts: np.ndarray,
    brin: np.ndarray,
    bzin: np.ndarray,
    n_pf_coil_groups: int,
    n_pf_coils_in_group: int,
    r_pf_coil_middle_group_array: np.ndarray,
    z_pf_coil_middle_group_array: np.ndarray,
    alfa: float,
    bfix: np.ndarray,
    n_pf_coils_in_group_max: int,
):
    """Calculate the currents in a group of ring coils.

    Set up the matrix equation to calculate the currents in a group of ring
    coils.

    Parameters
    ----------
    lrow1 :
        Row length of arrays bfix, bvec, gmat, umat, vmat; should
        be >= (2*N_PF_FIELD_CONSTRAINT_POINTS_MAX + n_pf_groups_max).
    lcol1 :
        Column length of arrays gmat, umat, vmat; should be >=
        n_pf_groups_max.
    npts :
        Number of data points at which field is to be fixed; should
        be <= N_PF_FIELD_CONSTRAINT_POINTS_MAX.
    rpts :
        Coords of data points [m].
    zpts :
        Coords of data points [m].
    brin :
        Field components at data points [T].
    bzin :
        Field components at data points [T].
    n_pf_coil_groups :
        Number of coil groups, where all coils in a group have the
        same current, <= n_pf_groups_max.
    n_pf_coils_in_group :
        Number of coils in each group, each value <= n_pf_coils_in_group_max.
    r_pf_coil_middle_group_array :
        Coords R(i,j), Z(i,j) of coil j in group i [m].
    z_pf_coil_middle_group_array :
        Coords R(i,j), Z(i,j) of coil j in group i [m].
    alfa :
        Smoothing parameter (0 = no smoothing, 1.0D-9 = large
        smoothing).
    bfix :
        Fields at data points [T].
    n_pf_coils_in_group_max :


    Returns
    -------
    :
        Actual number of rows to use, work array, work array,
        Coordinates of conductor loops [m], Coordinates of conductor loops [m],
        Currents in conductor loops [A], Mutual inductances [H].
    """
    bvec = np.zeros(lrow1)
    gmat = np.zeros((lrow1, lcol1))
    cc = np.ones(n_pf_coils_in_group_max)

    for i in range(npts):
        bvec[i] = brin[i] - bfix[i]
        bvec[i + npts] = bzin[i] - bfix[i + npts]

        for j in range(n_pf_coil_groups):
            nc = n_pf_coils_in_group[j]

            _, gmat[i, j], gmat[i + npts, j], _ = calculate_b_field_at_point(
                r_current_loop=r_pf_coil_middle_group_array[j, :nc],
                z_current_loop=z_pf_coil_middle_group_array[j, :nc],
                c_current_loop=cc[:nc],
                r_test_point=rpts[i],
                z_test_point=zpts[i],
            )

    # Add constraint equations
    nrws = 2 * npts

    bvec[nrws : nrws + n_pf_coil_groups] = 0.0
    np.fill_diagonal(
        gmat[nrws : nrws + n_pf_coil_groups, :n_pf_coil_groups],
        n_pf_coils_in_group[:n_pf_coil_groups] * alfa,
    )

    nrws = 2 * npts + n_pf_coil_groups

    # numba doesn't like np.zeros(..., order="F") so this acts as a work
    # around to that missing signature
    gmat = np.asfortranarray(gmat)

    return nrws, gmat, bvec
