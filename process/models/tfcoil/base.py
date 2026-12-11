"""TF coil models and utilities for PROCESS."""

from __future__ import annotations

import copy
import json
import logging
from dataclasses import dataclass
from enum import IntEnum, unique
from types import DynamicClassAttribute
from typing import TYPE_CHECKING, NamedTuple, TypeVar

import numba
import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.build_variables import TFCSRadialConfiguration
from process.data_structure.pfcoil_variables import PFConductorModel
from process.data_structure.physics_variables import DivertorNumberModels
from process.data_structure.superconducting_tf_coil_variables import TFWPIntegerTurnType
from process.models.engineering.materials import (
    calculate_tresca_stress,
    calculate_von_mises_stress,
)
from process.models.engineering.pumping import (
    reynolds_number_from_diameter as _coolant_reynolds,
)

if TYPE_CHECKING:
    import numpy.typing as npt

    from process.core.data_structure.base import DataStructure

logger = logging.getLogger(__name__)


@unique
class TFCoilShapeModel(IntEnum):
    """Enumeration for TF coil shape models.
    0: Auto-select
    1: D-shape
    2: Picture frame coil

    """

    DEFAULT = 0
    D_SHAPE = 1
    PICTURE_FRAME = 2


@unique
class TFConductorModel(IntEnum):
    """Enumeration for TF conductor models.

    0: Water cooled copper (GLIDCOP AL-15)
    1: Superconducting coil (SC)
    2: Helium cooled aluminium

    """

    WATER_COOLED_COPPER = 0
    SUPERCONDUCTING = 1
    HELIUM_COOLED_ALUMINIUM = 2


@unique
class TFPlasmaCaseType(IntEnum):
    """Enumeration for TF plasma-facing case types (i_tf_case_geom).

    0: Circular plasma facing front case
    1: Straight plasma facing front case

    """

    CIRCULAR = (0, "Circular edge plasma-facing front case")
    STRAIGHT = (1, "Straight edge plasma-facing front case")

    def __new__(cls, value: int, description: str):
        """Create a new instance of TFPlasmaCaseType with a description."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._description_ = description
        return obj

    @DynamicClassAttribute
    def description(self):
        """The description of the plasma-facing case type."""
        return self._description_


@dataclass
class TFGlobalGeometry:
    """
    A dataclass containing the calculated global geometry parameters of the TF coil."""

    rad_tf_coil_inboard_toroidal_half: float
    """Angular space of each TF coil in the toroidal direction [rad]"""
    tan_theta_coil: float
    """Tangent of the angle of the TF coil."""
    a_tf_inboard_total: float
    """Total mid-plane cross-sectional area of the inboard legs [m²]."""
    r_tf_outboard_in: float
    """Inner radius of the outboard leg [m]."""
    r_tf_outboard_out: float
    """Outer radius of the outboard leg [m]."""
    dx_tf_inboard_out_toroidal: float
    """Toroidal width of the inboard leg at the outer edge [m]."""
    a_tf_leg_outboard: float
    """Cross-sectional area of the outboard leg [m²]."""
    dr_tf_full_midplane: float
    """Full external coil width at mid-plane [m]."""
    dr_tf_internal_midplane: float
    """Full internal coil width at mid-plane [m]."""
    dr_tf_plasma_case: float
    """Thickness of the plasma-facing case [m]."""
    dx_tf_side_case_min: float
    """Minimum thickness of the sidewall case [m]."""


class RTZPoint(NamedTuple):
    """A generic container for data that has radial, toroidal and z components"""

    r: numba.float64[:]
    """Radial component [m]"""
    t: numba.float64[:]
    """Toroidal component [m]"""
    z: numba.float64[:]
    """Vertical component [m]"""


class YoungsModulusComponents(NamedTuple):
    """Components of Young's modulus"""

    axial: float | numba.float64[:]
    """Axial component of Young's modulus [Pa]"""
    trans: float | numba.float64[:]
    """Transverse component of Young's modulus [Pa]"""


@dataclass
class TFStressResults:
    """Stress results for tf coils"""

    sig_tf_max: RTZPoint
    sig_tf_vmises_max: npt.NDArray
    s_shear_tf_peak: npt.NDArray
    deflect: npt.NDArray
    eyoung: YoungsModulusComponents
    eyoung_wp: YoungsModulusComponents
    poisson_wp_trans: float
    radial_array: float
    s_shear_cea_tf_cond: float
    poisson_wp_axial: float
    sig_tf: RTZPoint
    sig_tf_smeared: RTZPoint
    s_shear_tf: float
    sig_tf_vmises: float
    str_tf: RTZPoint
    n_radial_array: int
    n_tf_bucking: int
    sig_tf_wp: float
    sig_tf_case: float
    sig_tf_cs_bucked: float
    strain_z_tf_inboard_wp: float
    casestr: float
    insstrain: float
    sig_tf_wp_av_z: float


wrapperT = TypeVar("wrapperT")


def _wrap_output(wrapper: wrapperT):

    def _wrap(func):
        def wrapped(*args, **kwargs) -> wrapperT:
            return wrapper(*func(*args, **kwargs))

        return wrapped

    return _wrap


class TFCoil(Model):
    """Calculates the parameters of a resistive TF coil system for a fusion
    power plant
    """

    def __init__(self):
        """Initialise Fortran module variables."""
        self.outfile = constants.NOUT  # output file unit

    def run(self):
        """Run main tfcoil subroutine."""
        self.cntrpst()

    def run_base_tf(self):
        """Run main tfcoil subroutine without outputting."""
        global_tf_geometry = self.tf_global_geometry(
            i_tf_case_geom=self.data.tfcoil.i_tf_case_geom,
            i_f_dr_tf_plasma_case=self.data.tfcoil.i_f_dr_tf_plasma_case,
            f_dr_tf_plasma_case=self.data.tfcoil.f_dr_tf_plasma_case,
            tfc_sidewall_is_fraction=self.data.tfcoil.tfc_sidewall_is_fraction,
            casths_fraction=self.data.tfcoil.casths_fraction,
            n_tf_coils=self.data.tfcoil.n_tf_coils,
            dr_tf_inboard=self.data.build.dr_tf_inboard,
            dr_tf_nose_case=self.data.tfcoil.dr_tf_nose_case,
            r_tf_inboard_out=self.data.build.r_tf_inboard_out,
            r_tf_inboard_in=self.data.build.r_tf_inboard_in,
            r_tf_outboard_mid=self.data.build.r_tf_outboard_mid,
            dr_tf_outboard=self.data.build.dr_tf_outboard,
            data=self.data,
        )

        self.data.superconducting_tfcoil.rad_tf_coil_inboard_toroidal_half = (
            global_tf_geometry.rad_tf_coil_inboard_toroidal_half
        )
        self.data.superconducting_tfcoil.tan_theta_coil = (
            global_tf_geometry.tan_theta_coil
        )
        self.data.tfcoil.a_tf_inboard_total = global_tf_geometry.a_tf_inboard_total
        self.data.superconducting_tfcoil.r_tf_outboard_in = (
            global_tf_geometry.r_tf_outboard_in
        )
        self.data.superconducting_tfcoil.r_tf_outboard_out = (
            global_tf_geometry.r_tf_outboard_out
        )
        self.data.tfcoil.dx_tf_inboard_out_toroidal = (
            global_tf_geometry.dx_tf_inboard_out_toroidal
        )
        self.data.tfcoil.a_tf_leg_outboard = global_tf_geometry.a_tf_leg_outboard
        self.data.tfcoil.dr_tf_full_midplane = global_tf_geometry.dr_tf_full_midplane
        self.data.tfcoil.dr_tf_internal_midplane = (
            global_tf_geometry.dr_tf_internal_midplane
        )
        self.data.tfcoil.dr_tf_plasma_case = global_tf_geometry.dr_tf_plasma_case
        self.data.tfcoil.dx_tf_side_case_min = global_tf_geometry.dx_tf_side_case_min

        self.data.tfcoil.r_b_tf_inboard_peak = _peak_field_radius(
            self.data.build.r_tf_inboard_out,
            self.data.tfcoil.dr_tf_plasma_case,
            self.data.tfcoil.dx_tf_wp_insulation,
            self.data.tfcoil.dx_tf_wp_insertion_gap,
        )

        (
            self.data.tfcoil.b_tf_inboard_peak_symmetric,
            self.data.tfcoil.c_tf_total,
            self.data.superconducting_tfcoil.c_tf_coil,
            self.data.tfcoil.j_tf_coil_full_area,
        ) = _tf_current(
            n_tf_coils=self.data.tfcoil.n_tf_coils,
            b_plasma_toroidal_on_axis=self.data.physics.b_plasma_toroidal_on_axis,
            rmajor=self.data.physics.rmajor,
            r_b_tf_inboard_peak=self.data.tfcoil.r_b_tf_inboard_peak,
            a_tf_inboard_total=self.data.tfcoil.a_tf_inboard_total,
        )

        (
            self.data.tfcoil.len_tf_coil,
            self.data.tfcoil.tfa,
            self.data.tfcoil.tfb,
            self.data.tfcoil.r_tf_arc,
            self.data.tfcoil.z_tf_arc,
        ) = self.tf_coil_shape_inner(
            i_tf_shape=self.data.tfcoil.i_tf_shape,
            itart=self.data.physics.itart,
            i_single_null=self.data.physics.i_single_null,
            r_tf_inboard_out=self.data.build.r_tf_inboard_out,
            r_cp_top=self.data.build.r_cp_top,
            rmajor=self.data.physics.rmajor,
            rminor=self.data.physics.rminor,
            r_tf_outboard_in=self.data.superconducting_tfcoil.r_tf_outboard_in,
            z_tf_inside_half=self.data.build.z_tf_inside_half,
            z_tf_top=self.data.build.z_tf_top,
            dr_tf_inboard=self.data.build.dr_tf_inboard,
            dr_tf_outboard=self.data.build.dr_tf_outboard,
            r_tf_outboard_mid=self.data.build.r_tf_outboard_mid,
            r_tf_inboard_mid=self.data.build.r_tf_inboard_mid,
        )

    def output(self):
        """Run main tfcoil subroutine and write output."""
        self.cntrpst(output=True)

    def run_and_output_stress(
        self,
        *,
        output: bool = True,
        n_rad_per_layer: int = 500,
        dx_tf_turn_steel: float | None = None,
    ):
        """Run the stress calculation and optionally print its results.

        Parameters
        ----------
        output :
            Whether to print the stress results.
        n_rad_per_layer :
            Number of radial points per layer.
        dx_tf_turn_steel :
            Turn structure thickness for the stress calculation. Defaults to the
            TF turn steel thickness.
        """
        self.data.tfcoil.n_rad_per_layer = n_rad_per_layer

        d_sc_tf = self.data.superconducting_tfcoil

        try:
            stress_data = self.stresscl(
                n_tf_layer=int(self.data.tfcoil.n_tf_stress_layers),
                n_radial_array=int(self.data.tfcoil.n_rad_per_layer),
                n_tf_wp_stress_layers=int(self.data.tfcoil.n_tf_wp_stress_layers),
                i_tf_bucking=int(self.data.tfcoil.i_tf_bucking),
                r_tf_inboard_in=float(self.data.build.r_tf_inboard_in),
                dr_bore=self.data.build.dr_bore,
                dr_cs=self.data.build.dr_cs,
                i_tf_inside_cs=self.data.build.i_tf_inside_cs,
                dr_tf_inboard=self.data.build.dr_tf_inboard,
                dr_cs_tf_gap=self.data.build.dr_cs_tf_gap,
                i_pf_conductor=self.data.pf_coil.i_pf_conductor,
                j_cs_flat_top_end=self.data.pf_coil.j_cs_flat_top_end,
                j_cs_pulse_start=self.data.pf_coil.j_cs_pulse_start,
                c_pf_coil_turn_peak_input=self.data.pf_coil.c_pf_coil_turn_peak_input,
                n_pf_coils_in_group=self.data.pf_coil.n_pf_coils_in_group,
                f_dr_dz_cs_turn=self.data.pf_coil.f_dr_dz_cs_turn,
                radius_cs_turn_corners=self.data.pf_coil.radius_cs_turn_corners,
                f_a_cs_turn_steel=self.data.pf_coil.f_a_cs_turn_steel,
                eyoung_steel=self.data.tfcoil.eyoung_steel,
                poisson_steel=self.data.tfcoil.poisson_steel,
                eyoung_cond_axial=self.data.tfcoil.eyoung_cond_axial,
                poisson_cond_axial=self.data.tfcoil.poisson_cond_axial,
                eyoung_cond_trans=self.data.tfcoil.eyoung_cond_trans,
                poisson_cond_trans=self.data.tfcoil.poisson_cond_trans,
                eyoung_ins=self.data.tfcoil.eyoung_ins,
                poisson_ins=self.data.tfcoil.poisson_ins,
                dx_tf_turn_insulation=self.data.tfcoil.dx_tf_turn_insulation,
                eyoung_copper=self.data.tfcoil.eyoung_copper,
                poisson_copper=self.data.tfcoil.poisson_copper,
                i_tf_sup=self.data.tfcoil.i_tf_sup,
                eyoung_res_tf_buck=self.data.tfcoil.eyoung_res_tf_buck,
                r_tf_wp_inboard_inner=d_sc_tf.r_tf_wp_inboard_inner,
                tan_theta_coil=d_sc_tf.tan_theta_coil,
                rad_tf_coil_inboard_toroidal_half=d_sc_tf.rad_tf_coil_inboard_toroidal_half,
                r_tf_wp_inboard_outer=d_sc_tf.r_tf_wp_inboard_outer,
                a_tf_coil_inboard_steel=d_sc_tf.a_tf_coil_inboard_steel,
                a_tf_plasma_case=d_sc_tf.a_tf_plasma_case,
                a_tf_coil_nose_case=d_sc_tf.a_tf_coil_nose_case,
                dx_tf_wp_insertion_gap=self.data.tfcoil.dx_tf_wp_insertion_gap,
                dx_tf_wp_insulation=self.data.tfcoil.dx_tf_wp_insulation,
                n_tf_coil_turns=self.data.tfcoil.n_tf_coil_turns,
                i_tf_turns_integer=int(self.data.tfcoil.i_tf_turns_integer),
                dx_tf_turn_cable_space_average=d_sc_tf.dx_tf_turn_cable_space_average,
                dr_tf_turn_cable_space=d_sc_tf.dr_tf_turn_cable_space,
                dia_tf_turn_coolant_channel=self.data.tfcoil.dia_tf_turn_coolant_channel,
                f_a_tf_turn_cable_copper=self.data.tfcoil.f_a_tf_turn_cable_copper,
                dx_tf_turn_steel=(
                    self.data.tfcoil.dx_tf_turn_steel
                    if dx_tf_turn_steel is None
                    else dx_tf_turn_steel
                ),
                dx_tf_side_case_average=d_sc_tf.dx_tf_side_case_average,
                dx_tf_wp_toroidal_average=d_sc_tf.dx_tf_wp_toroidal_average,
                a_tf_coil_inboard_insulation=d_sc_tf.a_tf_coil_inboard_insulation,
                a_tf_wp_steel=self.data.tfcoil.a_tf_wp_steel,
                a_tf_wp_conductor=self.data.tfcoil.a_tf_wp_conductor,
                a_tf_wp_with_insulation=d_sc_tf.a_tf_wp_with_insulation,
                eyoung_al=self.data.tfcoil.eyoung_al,
                poisson_al=self.data.tfcoil.poisson_al,
                fcoolcp=self.data.tfcoil.fcoolcp,
                n_tf_graded_layers=self.data.tfcoil.n_tf_graded_layers,
                c_tf_total=self.data.tfcoil.c_tf_total,
                dr_tf_plasma_case=self.data.tfcoil.dr_tf_plasma_case,
                i_tf_stress_model=self.data.tfcoil.i_tf_stress_model,
                vforce_inboard_tot=d_sc_tf.vforce_inboard_tot,
                i_tf_tresca=self.data.tfcoil.i_tf_tresca,
                a_tf_coil_inboard_case=self.data.tfcoil.a_tf_coil_inboard_case,
                vforce=self.data.tfcoil.vforce,
                a_tf_turn_steel=self.data.tfcoil.a_tf_turn_steel,
                a_cs_poloidal=self.data.pf_coil.a_cs_poloidal,
            )
        except ValueError as e:
            if e.args[1] == 245 and e.args[2] == 0:
                logger.warning(
                    "Invalid stress model (r_tf_inboard = 0), stress constraint "
                    "switched off"
                )
                self.data.tfcoil.sig_tf_case = 0.0
                self.data.tfcoil.sig_tf_wp = 0.0
        else:
            self.data.tfcoil.sig_tf_wp = stress_data.sig_tf_wp
            self.data.tfcoil.sig_tf_case = (
                self.data.tfcoil.sig_tf_case
                if self.data.tfcoil.sig_tf_case is None
                else stress_data.sig_tf_case
            )
            self.data.tfcoil.sig_tf_cs_bucked = (
                self.data.tfcoil.sig_tf_cs_bucked
                if self.data.tfcoil.sig_tf_cs_bucked is None
                else stress_data.sig_tf_cs_bucked
            )
            self.data.tfcoil.strain_z_tf_inboard_wp = (
                self.data.tfcoil.strain_z_tf_inboard_wp
                if self.data.tfcoil.strain_z_tf_inboard_wp is None
                else stress_data.strain_z_tf_inboard_wp
            )
            self.data.tfcoil.casestr = (
                self.data.tfcoil.casestr
                if self.data.tfcoil.casestr is None
                else stress_data.casestr
            )
            self.data.tfcoil.insstrain = (
                self.data.tfcoil.insstrain
                if self.data.tfcoil.insstrain is None
                else stress_data.insstrain
            )
            if output:
                self.out_stress(stress_data)

    @staticmethod
    def tf_global_geometry(
        i_tf_case_geom: int,
        i_f_dr_tf_plasma_case: bool,
        f_dr_tf_plasma_case: float,
        tfc_sidewall_is_fraction: bool,
        casths_fraction: float,
        n_tf_coils: int,
        dr_tf_inboard: float,
        dr_tf_nose_case: float,
        r_tf_inboard_out: float,
        r_tf_inboard_in: float,
        r_tf_outboard_mid: float,
        dr_tf_outboard: float,
        data: DataStructure,
    ) -> TFGlobalGeometry:
        """Calculate the global geometry of the Toroidal Field (TF) coil.

        This method computes the overall geometry of the TF coil, including:

        - Toroidal angular spacing and tangent of the angle.
        - Cross-sectional areas of the inboard and outboard legs.
        - Radii and widths of the inboard and outboard legs.
        - Case thicknesses for plasma-facing and sidewall regions.

        Parameters
        ----------
        i_tf_case_geom :
            Geometry type of the TF coil case (e.g., circular or straight plasma-facing
            front case).
        i_f_dr_tf_plasma_case :
            Whether the plasma-facing case thickness is specified as a fraction of the
            inboard thickness.
        f_dr_tf_plasma_case :
            Fraction of the inboard thickness used for the plasma-facing case thickness.
        tfc_sidewall_is_fraction :
            Whether the sidewall case thickness is specified as a fraction of the
            inboard radius.
        casths_fraction :
            Fraction of the inboard radius used for the sidewall case thickness.
        n_tf_coils :
            Number of TF coils.
        dr_tf_inboard :
            Radial thickness of the inboard leg of the TF coil [m].
        dr_tf_nose_case :
            Thickness of the inboard leg case at the nose region [m].
        r_tf_inboard_out :
            Outer radius of the inboard leg of the TF coil [m].
        r_tf_inboard_in :
            Inner radius of the inboard leg of the TF coil [m].
        r_tf_outboard_mid :
            Mid-plane radius of the outboard leg of the TF coil [m].
        dr_tf_outboard :
            Radial thickness of the outboard leg of the TF coil [m].

        Returns
        -------
        TFGlobalGeometry
            A dataclass containing the calculated global geometry parameters of the
            TF coil.

        """
        # The angular space of each TF coil in the toroidal direction [rad]
        # The angular space between each coil is the same as that of the coils

        rad_tf_coil_inboard_toroidal_half, tan_theta_coil = _coil_angles(n_tf_coils)

        # TF coil inboard legs total mid-plane cross-section area [m^2]
        match TFPlasmaCaseType(i_tf_case_geom):
            case TFPlasmaCaseType.CIRCULAR:
                # Circular plasma facing front case
                a_tf_inboard_total = _circular_case_area(
                    r_tf_inboard_out, r_tf_inboard_in
                )
            case TFPlasmaCaseType.STRAIGHT:
                # Straight plasma facing front case
                a_tf_inboard_total = _straight_case_area(
                    n_tf_coils,
                    rad_tf_coil_inboard_toroidal_half,
                    r_tf_inboard_out,
                    r_tf_inboard_in,
                )

        (
            dx_tf_inboard_out_toroidal,
            r_tf_outboard_in,
            r_tf_outboard_out,
            a_tf_leg_outboard,
            dr_tf_full_midplane,
            dr_tf_internal_midplane,
        ) = _coil_leg_midplane(
            r_tf_inboard_out,
            r_tf_inboard_in,
            rad_tf_coil_inboard_toroidal_half,
            r_tf_outboard_mid,
            dr_tf_outboard,
        )

        # ======================================================================

        # Plasma facing front case thickness [m]

        if i_f_dr_tf_plasma_case:
            # Set as fraction of the coil radial thickness
            dr_tf_plasma_case = _plasma_case_fraction(f_dr_tf_plasma_case, dr_tf_inboard)
        else:
            # Set directly as input
            dr_tf_plasma_case = data.tfcoil.dr_tf_plasma_case

        # This ensures that there is sufficient radial space for the WP to not
        # clip the edges of the plasma-facing front case

        dr_tf_plasma_case = _clip_plasma_case(
            dr_tf_plasma_case, r_tf_inboard_in, dr_tf_inboard, data.tfcoil.n_tf_coils
        )

        # Warn that the value has be forced to a minimum value at some point in
        # iteration
        logger.error(
            "dr_tf_plasma_case too small to accommodate the WP, forced to minimum value"
        )

        # ======================================================================

        # Case thickness of side wall [m]
        if tfc_sidewall_is_fraction:
            dx_tf_side_case_min = _sidewall_case_fraction(
                casths_fraction, r_tf_inboard_in, dr_tf_nose_case, n_tf_coils
            )
        else:
            dx_tf_side_case_min = data.tfcoil.dx_tf_side_case_min

        return TFGlobalGeometry(
            rad_tf_coil_inboard_toroidal_half=rad_tf_coil_inboard_toroidal_half,
            tan_theta_coil=tan_theta_coil,
            a_tf_inboard_total=a_tf_inboard_total,
            r_tf_outboard_in=r_tf_outboard_in,
            r_tf_outboard_out=r_tf_outboard_out,
            dx_tf_inboard_out_toroidal=dx_tf_inboard_out_toroidal,
            a_tf_leg_outboard=a_tf_leg_outboard,
            dr_tf_full_midplane=dr_tf_full_midplane,
            dr_tf_internal_midplane=dr_tf_internal_midplane,
            dr_tf_plasma_case=dr_tf_plasma_case,
            dx_tf_side_case_min=dx_tf_side_case_min,
        )

    @staticmethod
    def tf_current(
        n_tf_coils: int,
        b_plasma_toroidal_on_axis: float,
        rmajor: float,
        r_b_tf_inboard_peak: float,
        a_tf_inboard_total: float,
    ) -> tuple[float, float, float, float]:
        """Calculate the maximum B field and the corresponding TF current.

        Parameters
        ----------
        n_tf_coils :
            Number of TF coils.
        b_plasma_toroidal_on_axis :
            Toroidal magnetic field at the plasma center [T].
        rmajor :
            Major radius of the plasma [m].
        r_b_tf_inboard_peak :
            Radius at which the peak inboard B field occurs [m].
        a_tf_inboard_total :
            Cross-sectional area of the inboard leg of the TF coil [m²].

        Returns
        -------
        tuple[float, float, float, float]
            A tuple containing:
            - **b_tf_inboard_peak_symmetric** (*float*): Maximum B field on the
              magnet [T].
            - **c_tf_total** (*float*): Total current in TF coils [A].
            - **c_tf_coil** (*float*): Current per TF coil [A].
            - **j_tf_coil_full_area** (*float*):
                 Global inboard leg average current density in TF coils [A/m²].
        """
        return _tf_current(
            n_tf_coils,
            b_plasma_toroidal_on_axis,
            rmajor,
            r_b_tf_inboard_peak,
            a_tf_inboard_total,
        )

    @staticmethod
    def tf_coil_shape_inner(
        i_tf_shape: int,
        itart: int,
        i_single_null: int,
        r_tf_inboard_out: float,
        r_cp_top: float,
        rmajor: float,
        rminor: float,
        r_tf_outboard_in: float,
        z_tf_inside_half: float,
        z_tf_top: float,
        dr_tf_inboard: float,
        dr_tf_outboard: float,
        r_tf_outboard_mid: float,
        r_tf_inboard_mid: float,
    ) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Calculate the shape of the inside of the TF coil.

        This method approximates the TF coil by a straight inboard section and four
        elliptical arcs. The model is ad hoc and does not have a physics or engineering
        basis.

        Parameters
        ----------
        i_tf_shape :
            TF coil shape selection switch.
        itart :
            TART (tight aspect ratio tokamak) switch.
        i_single_null :
            Single null switch.
        r_tf_inboard_out :
            Outer radius of the inboard leg of the TF coil [m].
        r_cp_top :
            Centrepost outer radius at the top [m].
        rmajor :
            Major radius of the plasma [m].
        rminor :
            Minor radius of the plasma [m].
        r_tf_outboard_in :
            Inner radius of the outboard leg of the TF coil [m].
        z_tf_inside_half :
            Maximum inboard edge height [m].
        z_tf_top :
            Vertical position of the top of the TF coil [m].
        dr_tf_inboard :
            Radial thickness of the inboard leg of the TF coil [m].
        dr_tf_outboard :
            Radial thickness of the outboard leg of the TF coil [m].
        r_tf_outboard_mid :
            Mid-plane radius of the outboard leg of the TF coil [m].
        r_tf_inboard_mid :
            Mid-plane radius of the inboard leg of the TF coil [m].

        Returns
        -------
        tuple[float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]
            len_tf_coil (float): Total length of the TF coil.
            - tfa (np.ndarray): Arc segment lengths in R.
            - tfb (np.ndarray): Arc segment lengths in Z.
            - r_tf_arc (np.ndarray): R coordinates of arc points.
            - z_tf_arc (np.ndarray): Z coordinates of arc points.
        """
        len_tf_coil = 0.0
        r_tf_arc = np.zeros(5)
        z_tf_arc = np.zeros(5)
        tfa = np.zeros(4)
        tfb = np.zeros(4)

        match TFCoilShapeModel(i_tf_shape):
            case TFCoilShapeModel.D_SHAPE if itart == 0:
                # PROCESS D-shape parameterisation
                r_tf_arc = _d_shape_radial_arc(
                    r_tf_inboard_out, rmajor, rminor, r_tf_outboard_in
                )
                match DivertorNumberModels(i_single_null):
                    case DivertorNumberModels.DOUBLE_NULL:
                        z_tf_arc = _d_shape_vertical_arc(
                            z_tf_inside_half, z_tf_inside_half
                        )
                    case DivertorNumberModels.SINGLE_NULL:
                        z_tf_arc = _single_null_d_shape_vertical_arc(
                            z_tf_top, dr_tf_inboard, z_tf_inside_half
                        )

                len_tf_coil = _arc_difference(z_tf_arc)
                for ii in range(4):
                    tfa[ii], tfb[ii], aa, bb = _arc_axes(
                        r_tf_arc, z_tf_arc, ii, dr_tf_inboard
                    )
                    len_tf_coil = _add_quarter_arc(len_tf_coil, _circumference(aa, bb))

            case TFCoilShapeModel.D_SHAPE if itart == 1:
                # Centrepost with D-shaped
                r_tf_arc = _d_shape_radial_arc(
                    r_cp_top, rmajor, rminor, r_tf_outboard_in
                )
                z_tf_arc = _flat_top_vertical_arc(
                    z_tf_top, dr_tf_inboard, z_tf_inside_half
                )
                len_tf_coil = _flat_top_radial_length(r_tf_arc)

                for ii in range(1, 3):
                    tfa[ii], tfb[ii], aa, bb = _arc_axes(
                        r_tf_arc, z_tf_arc, ii, dr_tf_outboard
                    )
                    len_tf_coil = _add_quarter_arc(len_tf_coil, _circumference(aa, bb))

            case TFCoilShapeModel.PICTURE_FRAME:
                # Picture frame coil
                match itart:
                    case 0:
                        r_tf_arc[0] = r_tf_inboard_out
                    case 1:
                        r_tf_arc[0] = r_cp_top
                r_tf_arc = _picture_frame_radial_arc(r_tf_arc[0], r_tf_outboard_in)
                z_tf_arc = _flat_top_vertical_arc(
                    z_tf_top, dr_tf_inboard, z_tf_inside_half
                )

                match itart:
                    case 0:
                        len_tf_coil = _picture_frame_length(
                            z_tf_inside_half,
                            dr_tf_inboard,
                            r_tf_outboard_mid,
                            r_tf_inboard_mid,
                        )
                    case 1:
                        len_tf_coil = _centerpost_frame_length(
                            z_tf_inside_half, z_tf_top, r_tf_outboard_mid, r_cp_top
                        )

        return len_tf_coil, tfa, tfb, r_tf_arc, z_tf_arc

    @staticmethod
    def tf_stored_magnetic_energy(
        ind_tf_coil: float, c_tf_total: float, n_tf_coils: int
    ) -> tuple[float, float, float]:
        """Calculates the stored magnetic energy in a single TF coil.

        Parameters
        ----------
        ind_tf_coil :
            Self-inductance of the TF coil [H].
        c_tf_total :
            Current in all TF coils [A].
        n_tf_coils :
            Number of TF coils.

        Returns
        -------
        tuple[float, float, float]
            Tuple containing:
            - e_tf_magnetic_stored_total (float): Total stored magnetic energy in all
              TF coils [J].
            - e_tf_magnetic_stored_total_gj (float): Total stored magnetic energy in
              all TF coils [GJ].
            - e_tf_coil_magnetic_stored (float): Stored magnetic energy in a single
              TF coil [J].

        Notes
        -----
        - The stored magnetic energy in an inductor is given by:
          E = (1/2) * L * I² where E is the energy [J], L is the inductance [H],
          and I is the current [A].

        - Total energy is for all coils; per-coil energy is divided by n_tf_coils.

        References
        ----------
        [1] http://hyperphysics.phy-astr.gsu.edu/hbase/electric/indeng.html

        [2] https://en.wikipedia.org/wiki/Inductance#Self-inductance_and_magnetic_energy
        """
        return _tf_stored_magnetic_energy(ind_tf_coil, c_tf_total, n_tf_coils)

    def output_general_tf_info(self) -> None:
        """Writes generic TF coil parameters used by all types of TF coils to
        the output file.
        This should only contain variables calculated in the `TFCoil` class
        """
        # General coil parameters
        po.oheadr(self.outfile, "General TF Coil Parameters")
        po.ovarre(
            self.outfile,
            "TF conductor technology",
            "(i_tf_sup)",
            self.data.tfcoil.i_tf_sup,
        )
        po.ocmmnt(
            self.outfile,
            "TF conductor model selected: "
            f"{TFConductorModel(self.data.tfcoil.i_tf_sup).name}",
        )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        # Coil shape
        po.ovarre(
            self.outfile,
            "TF coil shape model used",
            "(i_tf_shape)",
            self.data.tfcoil.i_tf_shape,
        )
        match TFCoilShapeModel(self.data.tfcoil.i_tf_shape):
            case TFCoilShapeModel.D_SHAPE:
                po.oblnkl(self.outfile)
                po.ocmmnt(
                    self.outfile, "D-shape coil, inner surface shape approximated by"
                )
                po.ocmmnt(
                    self.outfile,
                    "by a straight segment and elliptical arcs between the "
                    "following points:",
                )
                po.oblnkl(self.outfile)
            case TFCoilShapeModel.PICTURE_FRAME:
                po.oblnkl(self.outfile)
                po.ocmmnt(
                    self.outfile, "Picture frame coil, inner surface approximated by"
                )
                po.ocmmnt(
                    self.outfile, "by a straight segment between the following points:"
                )
                po.oblnkl(self.outfile)

        po.write(self.outfile, "  Point          r(m)          z(m)")
        for ii in range(5):
            po.write(
                self.outfile,
                f"  {ii}              {self.data.tfcoil.r_tf_arc[ii]:.6e}  "
                f"{self.data.tfcoil.z_tf_arc[ii]:.6e}",
            )
            po.ovarre(
                constants.MFILE,
                f"TF coil arc point {ii} R (m)",
                f"(r_tf_arc({ii + 1}))",
                self.data.tfcoil.r_tf_arc[ii],
            )
            po.ovarre(
                constants.MFILE,
                f"TF coil arc point {ii} Z (m)",
                f"(z_tf_arc({ii + 1}))",
                self.data.tfcoil.z_tf_arc[ii],
            )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "TF plasma-facing case geometry type switch",
            "(i_tf_case_geom)",
            self.data.tfcoil.i_tf_case_geom,
        )
        po.ocmmnt(
            self.outfile,
            f"{TFPlasmaCaseType(self.data.tfcoil.i_tf_case_geom).description}",
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        # Joints strategy
        po.ovarre(
            self.outfile,
            "Presence of TF demountable joints",
            "(itart)",
            self.data.physics.itart,
        )
        if self.data.physics.itart == 1:
            po.ocmmnt(
                self.outfile, "  -> TF coil made of a Centerpost (CP) and outer legs"
            )
            po.ocmmnt(self.outfile, "     interfaced with demountable joints")
        else:
            po.ocmmnt(self.outfile, "  -> Coils without demountable joints")

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        po.oblnkl(self.outfile)

        # Centring forces support strategy
        po.ovarre(
            self.outfile,
            "TF inboard leg support strategy model switch",
            "(i_tf_bucking)",
            self.data.tfcoil.i_tf_bucking,
        )
        match self.data.tfcoil.i_tf_bucking:
            case 0:
                po.ocmmnt(self.outfile, "  -> No support structure")
            case 1:
                if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
                    po.ocmmnt(self.outfile, "  -> Steel casing")
                elif _is_steel_bucking_modulus(self.data.tfcoil.eyoung_res_tf_buck):
                    po.ocmmnt(self.outfile, "  -> Steel bucking cylinder")
                else:
                    po.ocmmnt(self.outfile, "  -> Bucking cylinder")

            case 2 | 3 if (
                self.data.build.i_tf_inside_cs == TFCSRadialConfiguration.TF_INSIDE_CS
            ):
                po.ocmmnt(
                    self.outfile,
                    "  -> TF in contact with dr_bore filler support "
                    "(bucked and weged design)",
                )

            case 2 | 3 if (
                self.data.build.i_tf_inside_cs == TFCSRadialConfiguration.TF_OUTSIDE_CS
            ):
                po.ocmmnt(
                    self.outfile, "  -> TF in contact with CS (bucked and wedged design)"
                )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")

        # TF coil geometry
        po.osubhd(self.outfile, "TF coil Geometry :")
        po.ovarre(
            self.outfile,
            "Number of TF coils",
            "(n_tf_coils)",
            int(self.data.tfcoil.n_tf_coils),
        )

        po.ovarre(
            self.outfile,
            "Inboard TF coil toroidal half angle [rad]",
            "(rad_tf_coil_inboard_toroidal_half)",
            self.data.superconducting_tfcoil.rad_tf_coil_inboard_toroidal_half,
            "OP ",
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Inboard leg inner radius (m)",
            "(r_tf_inboard_in)",
            self.data.build.r_tf_inboard_in,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Inboard leg centre radius (m)",
            "(r_tf_inboard_mid)",
            self.data.build.r_tf_inboard_mid,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Inboard leg outer radius (m)",
            "(r_tf_inboard_out)",
            self.data.build.r_tf_inboard_out,
            "OP ",
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Radial position of inner edge and centre of winding pack (m)",
            "(r_tf_wp_inboard_inner)",
            self.data.superconducting_tfcoil.r_tf_wp_inboard_inner,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Radial position of centre of winding pack (m)",
            "(r_tf_wp_inboard_centre)",
            self.data.superconducting_tfcoil.r_tf_wp_inboard_centre,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Radial position of outer edge and of winding pack (m)",
            "(r_tf_wp_inboard_outer)",
            self.data.superconducting_tfcoil.r_tf_wp_inboard_outer,
            "OP ",
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Outboard leg inner radius (m)",
            "(r_tf_outboard_in)",
            self.data.superconducting_tfcoil.r_tf_outboard_in,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Outboard leg centre radius (m)",
            "(r_tf_outboard_mid)",
            self.data.build.r_tf_outboard_mid,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total inboard leg radial thickness (m)",
            "(dr_tf_inboard)",
            self.data.build.dr_tf_inboard,
        )
        po.ovarre(
            self.outfile,
            "Total outboard leg radial thickness (m)",
            "(dr_tf_outboard)",
            self.data.build.dr_tf_outboard,
        )
        po.ovarre(
            self.outfile,
            "Inboard leg nose case radial thickness (m)",
            "(dr_tf_nose_case)",
            self.data.tfcoil.dr_tf_nose_case,
        )
        po.ovarre(
            self.outfile,
            "Inboard leg plasma side case thickness (m)",
            "(dr_tf_plasma_case)",
            self.data.tfcoil.dr_tf_plasma_case,
        )
        po.ovarre(
            self.outfile,
            "Full external coil radial width at mid-plane (m)",
            "(dr_tf_full_midplane)",
            self.data.tfcoil.dr_tf_full_midplane,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Full internal coil radial width at mid-plane (m)",
            "(dr_tf_internal_midplane)",
            self.data.tfcoil.dr_tf_internal_midplane,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Inboard leg case sidewall thickness at its narrowest point (m)",
            "(dx_tf_side_case_min)",
            self.data.tfcoil.dx_tf_side_case_min,
        )
        po.ovarre(
            self.outfile,
            "Inboard leg toroidal thickness at outer edge (m)",
            "(dx_tf_inboard_out_toroidal)",
            self.data.tfcoil.dx_tf_inboard_out_toroidal,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Maximum inboard edge height (m)",
            "(z_tf_inside_half)",
            self.data.build.z_tf_inside_half,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Height to top of TF coil (m)",
            "(z_tf_top)",
            self.data.build.z_tf_top,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Height difference in upper and lower TF from midplane (m)",
            "(dz_tf_upper_lower_midplane)",
            self.data.build.dz_tf_upper_lower_midplane,
            "OP ",
        )
        if self.data.physics.itart == 1:
            po.ovarre(
                self.outfile,
                "Mean coil circumference (inboard leg not included) (m)",
                "(len_tf_coil)",
                self.data.tfcoil.len_tf_coil,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Length of the inboard segment (m)",
                "(cplen)",
                self.data.tfcoil.cplen,
                "OP ",
            )
        else:
            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Mean coil circumference (including inboard leg length) (m)",
                "(len_tf_coil)",
                self.data.tfcoil.len_tf_coil,
                "OP ",
            )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total inboard area of all TF coils (m²)",
            "(a_tf_inboard_total)",
            self.data.tfcoil.a_tf_inboard_total,
        )
        po.ovarre(
            self.outfile,
            "Outboard leg area of single TF coil (m²)",
            "(a_tf_leg_outboard)",
            self.data.tfcoil.a_tf_leg_outboard,
        )

        # CP tapering geometry
        if (
            self.data.physics.itart == 1
            and self.data.tfcoil.i_tf_sup != TFConductorModel.SUPERCONDUCTING
        ):
            po.osubhd(self.outfile, "Tapered Centrepost TF coil Dimensions:")
            po.ovarre(
                self.outfile,
                "TF coil centrepost outer radius at midplane (m)",
                "(r_tf_inboard_out)",
                self.data.build.r_tf_inboard_out,
            )
            po.ovarre(
                self.outfile,
                "TF coil centrepost outer radius at its top (m)",
                "(r_cp_top)",
                self.data.build.r_cp_top,
            )
            po.ovarre(
                self.outfile,
                "Top/miplane TF CP radius ratio (-)",
                "(f_r_cp)",
                self.data.build.f_r_cp,
            )
            po.ovarre(
                self.outfile,
                "Distance from the midplane to the top of the tapered section (m)",
                "(z_cp_top)",
                self.data.superconducting_tfcoil.z_cp_top,
            )
            po.ovarre(
                self.outfile,
                "Distance from the midplane to the top of the centrepost (m)",
                "(z_tf_inside_half + dr_tf_outboard)",
                _centerpost_top_height(
                    self.data.build.z_tf_inside_half, self.data.build.dr_tf_outboard
                ),
            )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")

        # TF current and field
        po.osubhd(self.outfile, "Maximum B field and currents:")

        po.ovarre(
            self.outfile,
            "Radius of maximum field position on inboard TF coil (m)",
            "(r_b_tf_inboard_peak)",
            self.data.tfcoil.r_b_tf_inboard_peak,
            "OP ",
        )

        po.ovarre(
            self.outfile,
            "Nominal peak field on inboard TF coil assuming toroidal symmetry (T)",
            "(b_tf_inboard_peak_symmetric)",
            self.data.tfcoil.b_tf_inboard_peak_symmetric,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Actual peak field at discrete conductor (T)",
            "(b_tf_inboard_peak_with_ripple)",
            self.data.tfcoil.b_tf_inboard_peak_with_ripple,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Ratio of peak field with ripple to nominal axisymmetric peak field",
            "(f_b_tf_inboard_peak_ripple_symmetric)",
            self.data.superconducting_tfcoil.f_b_tf_inboard_peak_ripple_symmetric,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Current in a single TF coil (A)",
            "(c_tf_coil)",
            self.data.superconducting_tfcoil.c_tf_coil,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total current in all TF coils (A)",
            "(c_tf_total)",
            self.data.tfcoil.c_tf_total,
        )

        po.ovarre(
            self.outfile,
            "Inboard leg mid-plane full coil area current density (A/m²)",
            "(j_tf_coil_full_area)",
            self.data.tfcoil.j_tf_coil_full_area,
        )
        if self.data.physics.itart == 1:
            po.ovarre(
                self.outfile,
                "Outboard leg conductor current density (A/m²)",
                "(cdtfleg)",
                self.data.tfcoil.cdtfleg,
            )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")

        po.osubhd(self.outfile, "Self Inductances and Stored Magnetic Energy:")
        po.ovarre(
            self.outfile,
            "Self inductance of a TF coil (H)",
            "(ind_tf_coil)",
            self.data.tfcoil.ind_tf_coil,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total stored magnetic energy in a TF coil (J)",
            "(e_tf_coil_magnetic_stored)",
            self.data.tfcoil.e_tf_coil_magnetic_stored,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total stored magnetic energy in all TF coils (J)",
            "(e_tf_magnetic_stored_total)",
            self.data.tfcoil.e_tf_magnetic_stored_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total stored magnetic energy in all TF coils (GJ)",
            "(e_tf_magnetic_stored_total_gj)",
            self.data.tfcoil.e_tf_magnetic_stored_total_gj,
            "OP ",
        )

        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")
        # Ripple calculations
        po.osubhd(
            self.outfile, "Plasma outboard midplane toroidal ripple information (δₜ):"
        )
        if self.data.tfcoil.i_tf_shape == TFCoilShapeModel.D_SHAPE:
            po.ovarre(
                self.outfile,
                "Max allowed toroidal field ripple at plasma outboard midplane (%)",
                "(ripple_b_tf_plasma_edge_max)",
                self.data.tfcoil.ripple_b_tf_plasma_edge_max,
            )
            po.ovarre(
                self.outfile,
                "Toroidal field ripple at plasma outboard midplane (%)",
                "(ripple_b_tf_plasma_edge)",
                self.data.tfcoil.ripple_b_tf_plasma_edge,
                "OP ",
            )
        else:
            po.ovarre(
                self.outfile,
                "Max allowed toroidal field ripple at plasma outboard midplane (%)",
                "(ripple_b_tf_plasma_edge_max)",
                self.data.tfcoil.ripple_b_tf_plasma_edge_max,
            )
            po.ovarre(
                self.outfile,
                "Toroidal field ripple at plasma outboard midplane (%)",
                "(ripple_b_tf_plasma_edge)",
                self.data.tfcoil.ripple_b_tf_plasma_edge,
            )
        po.oblnkl(self.outfile)
        po.ocmmnt(self.outfile, "----------------------------")

        # TF forces
        po.osubhd(self.outfile, "TF Forces:")
        po.ovarre(
            self.outfile,
            "Inboard vertical tension per coil (N)",
            "(vforce)",
            self.data.tfcoil.vforce,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Outboard vertical tension per coil (N)",
            "(vforce_outboard)",
            self.data.tfcoil.vforce_outboard,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total inboard vertical tension (N)",
            "(vforce_inboard_total)",
            self.data.superconducting_tfcoil.vforce_inboard_tot,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Inboard vertical tension fraction (-)",
            "(f_vforce_inboard)",
            self.data.tfcoil.f_vforce_inboard,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Centring force per coil (N/m)",
            "(cforce)",
            self.data.tfcoil.cforce,
            "OP ",
        )
        po.oblnkl(self.outfile)

    @staticmethod
    def circumference(aaa, bbb):
        """Calculate ellipse arc circumference using Ramanujan approximation (m)
        See https://www.johndcook.com/blog/2013/05/05/ramanujan-circumference-ellipse/
        for a discussion of the precision of the formula

        An ellipse has the following formula: (x/a)² + (y/b)² = 1

        Parameters
        ----------
        aaa :
            The value of a in the formula of the ellipse.
        bbb :
            The value of b in the formula of the ellipse.

        Returns
        -------
        float
            An approximation of the circumference of the ellipse.
        """
        return _circumference(aaa, bbb)

    def cntrpst(self, output: bool = False):
        """Evaluates the properties of a TART centrepost

        This subroutine evaluates the parameters of the centrepost for a
        tight aspect ratio tokamak. The centrepost is assumed to be tapered,
        i.e. narrowest on the midplane (z=0).

        Raises
        ------
        ProcessValueError
            If the TART centrepost parameters are not properly defined.
        """
        # Vertical distance from the midplane to the top of the tapered section [m]
        if self.data.physics.itart == 1:
            self.data.superconducting_tfcoil.z_cp_top = _taper_top(
                self.data.build.z_plasma_xpoint_upper, self.data.tfcoil.dztop
            )

        if (
            self.data.physics.itart == 1
            and self.data.tfcoil.i_tf_sup != TFConductorModel.SUPERCONDUCTING
        ):
            self.data.tfcoil.dx_tf_inboard_out_toroidal = _taper_width(
                self.data.build.r_cp_top,
                self.data.superconducting_tfcoil.rad_tf_coil_inboard_toroidal_half,
            )

        # Temperature margin used in calculations (K)
        tmarg = 10.0e0

        # Number of integral step used for the coolant temperature rise
        n_tcool_it = 20

        # Coolant channels:
        (acool, dcool, lcool, self.data.tfcoil.n_cp_coolant_channels_total) = (
            _coolant_channels(
                self.data.tfcoil.a_cp_cool,
                self.data.tfcoil.n_tf_coils,
                self.data.tfcoil.radius_cp_coolant_channel,
                self.data.build.z_tf_inside_half,
                self.data.build.dr_tf_outboard,
            )
        )
        ro = _conductor_cooling_radius(
            self.data.tfcoil.vol_cond_cp,
            self.data.build.z_tf_inside_half,
            self.data.build.dr_tf_outboard,
            acool,
            self.data.tfcoil.n_cp_coolant_channels_total,
        )
        ptot = _centerpost_heating(
            self.data.tfcoil.p_cp_resistive, self.data.fwbs.pnuc_cp_tf
        )

        # Temperature calculations
        # -------------------------
        # Temperature rise in coolant (inlet to outlet)
        # **********************************************
        # Water coollant
        # --------------
        match TFConductorModel(self.data.tfcoil.i_tf_sup):
            case TFConductorModel.WATER_COOLED_COPPER:
                # Water coolant physical properties
                coolant_density = constants.DENH2O
                coolant_cp = constants.CPH2O
                coolant_visco = constants.MUH2O
                coolant_th_cond = constants.KH2O

                # Mass flow rate [kg/s]
                cool_mass_flow = _coolant_mass_flow(
                    acool, coolant_density, self.data.tfcoil.vel_cp_coolant_midplane
                )

                # Water temperature rise
                self.data.tfcoil.dtemp_cp_coolant = _coolant_heat_increment(
                    ptot, cool_mass_flow, coolant_cp
                )

                # Constant coolant velocity
                vcool_max = self.data.tfcoil.vel_cp_coolant_midplane
                # --------------

            # Helium coolant
            # --------------
            case TFConductorModel.HELIUM_COOLED_ALUMINIUM:
                # Inlet coolant density [kg/m3]
                coolant_density = self.he_density(self.data.tfcoil.temp_cp_coolant_inlet)

                # Mass flow rate [kg/s]
                cool_mass_flow = _coolant_mass_flow(
                    acool, coolant_density, self.data.tfcoil.vel_cp_coolant_midplane
                )

                # Infinitesimal power deposition used in the integral
                dptot = _heating_per_step(ptot, n_tcool_it)

                tcool_calc = copy.copy(self.data.tfcoil.temp_cp_coolant_inlet)  # K
                for _i in range(n_tcool_it):
                    # Thermal capacity Cp
                    coolant_cp = self.he_cp(tcool_calc)

                    # Temperature infinitesimal increase
                    tcool_calc += _coolant_heat_increment(
                        dptot, cool_mass_flow, coolant_cp
                    )

                # Outlet coolant density (minimal coolant density value)
                coolant_density = self.he_density(tcool_calc)

                # Maxium coolant velocity
                vcool_max = _coolant_exit_speed(cool_mass_flow, acool, coolant_density)

                # Getting the global in-outlet temperature increase
                self.data.tfcoil.dtemp_cp_coolant = _coolant_rise(
                    tcool_calc, self.data.tfcoil.temp_cp_coolant_inlet
                )
            case _:
                raise ProcessValueError("Unknown TF conductor model")
        # --------------

        # Average coolant temperature
        tcool_av = _average_coolant_temp(
            self.data.tfcoil.temp_cp_coolant_inlet, self.data.tfcoil.dtemp_cp_coolant
        )
        # **********************************************

        # Film temperature rise
        # *********************
        # Rem : The helium cooling properties are calculated using the outlet ones
        # this is not an exact approximation for average temperature rise

        # Helium viscosity
        if self.data.tfcoil.i_tf_sup == TFConductorModel.HELIUM_COOLED_ALUMINIUM:
            coolant_visco = self.he_visco(tcool_av)

        # Reynolds number
        reyn = _coolant_reynolds(
            coolant_density,
            self.data.tfcoil.vel_cp_coolant_midplane,
            dcool,
            coolant_visco,
        )

        # Helium thermal conductivity [W/(m.K)]
        if self.data.tfcoil.i_tf_sup == TFConductorModel.HELIUM_COOLED_ALUMINIUM:
            coolant_th_cond = self.he_th_cond(tcool_av)

        prndtl, nuselt, h = _coolant_heat_transfer(
            coolant_cp, coolant_visco, coolant_th_cond, reyn, dcool
        )
        dtfilmav, tcool_film = _coolant_film_temperature(
            ptot,
            h,
            self.data.tfcoil.radius_cp_coolant_channel,
            self.data.tfcoil.n_cp_coolant_channels_total,
            lcool,
            tcool_av,
        )
        # *********************

        # Temperature rise in conductor
        # ------------------------------
        # Conductor thermal conductivity
        # ******
        # Copper conductor
        match TFConductorModel(self.data.tfcoil.i_tf_sup):
            case TFConductorModel.WATER_COOLED_COPPER:
                conductor_th_cond = constants.K_COPPER
            case TFConductorModel.HELIUM_COOLED_ALUMINIUM:
                conductor_th_cond = self.al_th_cond(tcool_film)
            case _:
                raise ProcessValueError("Unknown TF conductor model")
        # ******

        # Average temperature rise : To be changed with Garry Voss' better documented
        # formula ?
        dtcncpav = _average_conductor_rise(
            ptot,
            self.data.tfcoil.vol_cond_cp,
            conductor_th_cond,
            ro,
            self.data.tfcoil.radius_cp_coolant_channel,
        )

        # Peak temperature rise : To be changed with Garry Voss' better
        # documented formula ?
        dtconcpmx = _peak_conductor_rise(
            ptot,
            self.data.tfcoil.vol_cond_cp,
            conductor_th_cond,
            ro,
            self.data.tfcoil.radius_cp_coolant_channel,
        )

        dtcncpav, average_clipped = _clamp_conductor_rise(dtcncpav)
        if average_clipped:
            logger.error("Negative conductor average temperature difference, set to 0")

        dtconcpmx, peak_clipped = _clamp_conductor_rise(dtconcpmx)
        if peak_clipped:
            logger.error("Negative conductor peak temperature difference, set to 0")

        # Average conductor temperature
        self.data.tfcoil.tcpav2 = _average_centerpost_temperature(
            self.data.tfcoil.temp_cp_coolant_inlet,
            dtcncpav,
            dtfilmav,
            self.data.tfcoil.dtemp_cp_coolant,
        )

        # Peak wall temperature
        self.data.tfcoil.temp_cp_peak = _peak_centerpost_temperature(
            self.data.tfcoil.temp_cp_coolant_inlet,
            self.data.tfcoil.dtemp_cp_coolant,
            dtfilmav,
            dtconcpmx,
        )
        tcoolmx = _peak_film_temperature(
            self.data.tfcoil.temp_cp_coolant_inlet,
            self.data.tfcoil.dtemp_cp_coolant,
            dtfilmav,
        )
        # -------------------------

        # Thermal hydraulics: friction factor from Z. Olujic, Chemical
        # Engineering, Dec. 1981, p. 91
        fricfac = _coolant_friction_factor(dcool, reyn)

        # Pumping efficiency
        match TFConductorModel(self.data.tfcoil.i_tf_sup):
            case TFConductorModel.WATER_COOLED_COPPER:
                self.data.tfcoil.etapump = 0.8e0
            case TFConductorModel.HELIUM_COOLED_ALUMINIUM:
                self.data.tfcoil.etapump = 0.6e0

        # Pressure drop calculation
        dpres = _coolant_pressure_drop(
            fricfac,
            lcool,
            dcool,
            coolant_density,
            self.data.tfcoil.vel_cp_coolant_midplane,
        )
        self.data.tfcoil.p_cp_coolant_pump_elec = _coolant_pump_power(
            dpres,
            acool,
            self.data.tfcoil.vel_cp_coolant_midplane,
            self.data.tfcoil.etapump,
        )
        presin = _coolant_inlet_pressure(tcoolmx, tmarg, dpres)

        # Output section
        if output:
            po.oheadr(self.outfile, "Centrepost Coolant Parameters")
            po.ovarre(
                self.outfile,
                "Centrepost coolant fraction",
                "(fcoolcp)",
                self.data.tfcoil.fcoolcp,
            )
            po.ovarre(
                self.outfile, "Average coolant channel diameter (m)", "(dcool)", dcool
            )
            po.ovarre(self.outfile, "Coolant channel length (m)", "(lcool)", lcool)
            po.ovarre(
                self.outfile,
                "Inlet coolant flow speed (m/s)",
                "(vel_cp_coolant_midplane)",
                self.data.tfcoil.vel_cp_coolant_midplane,
            )
            po.ovarre(
                self.outfile, "Outlet coolant flow speed (m/s)", "(vcool_max)", vcool_max
            )
            po.ovarre(
                self.outfile,
                "Coolant mass flow rate (kg/s)",
                "(cool_mass_flow)",
                cool_mass_flow,
            )
            po.ovarre(
                self.outfile,
                "Number of coolant tubes",
                "(n_cp_coolant_channels_total)",
                self.data.tfcoil.n_cp_coolant_channels_total,
            )
            po.ovarre(self.outfile, "Reynolds number", "(reyn)", reyn)
            po.ovarre(self.outfile, "Prandtl number", "(prndtl)", prndtl)
            po.ovarre(self.outfile, "Nusselt number", "(nuselt)", nuselt)

            po.osubhd(self.outfile, "Resistive Heating :")
            po.ovarre(
                self.outfile,
                "Average conductor resistivity (ohm.m)",
                "(rho_cp)",
                self.data.tfcoil.rho_cp,
            )
            po.ovarre(
                self.outfile,
                "Resistive heating (MW)",
                "(p_cp_resistive/1.0e6)",
                _power_in_megawatts(self.data.tfcoil.p_cp_resistive),
            )
            po.ovarre(
                self.outfile,
                "Nuclear heating (MW)",
                "(pnuc_cp_tf)",
                self.data.fwbs.pnuc_cp_tf,
            )
            po.ovarre(
                self.outfile,
                "Total heating (MW)",
                "(ptot/1.0e6)",
                _power_in_megawatts(ptot),
            )

            po.osubhd(self.outfile, "Temperatures :")
            po.ovarre(
                self.outfile,
                "Input coolant temperature (K)",
                "(self.data.tfcoil.temp_cp_coolant_inlet)",
                self.data.tfcoil.temp_cp_coolant_inlet,
            )
            po.ovarre(
                self.outfile,
                "Input-output coolant temperature rise (K)",
                "(dtemp_cp_coolant)",
                self.data.tfcoil.dtemp_cp_coolant,
            )
            po.ovarre(self.outfile, "Film temperature rise (K)", "(dtfilmav)", dtfilmav)
            po.ovarre(
                self.outfile,
                "Average temp gradient in conductor (K/m)",
                "(dtcncpav)",
                dtcncpav,
            )
            po.ovarre(
                self.outfile,
                "Average centrepost temperature (K)",
                "(tcpav2)",
                self.data.tfcoil.tcpav2,
            )
            po.ovarre(
                self.outfile,
                "Peak centrepost temperature (K)",
                "(temp_cp_peak)",
                self.data.tfcoil.temp_cp_peak,
            )

            po.osubhd(self.outfile, "Pump Power :")
            po.ovarre(self.outfile, "Coolant pressure drop (Pa)", "(dpres)", dpres)
            if (
                self.data.tfcoil.i_tf_sup == TFConductorModel.WATER_COOLED_COPPER
            ):  # Saturation pressure calculated with Water data .
                po.ovarre(
                    self.outfile, "Coolant inlet pressure (Pa)", "(presin)", presin
                )

            po.ovarre(
                self.outfile,
                "Pump power (W)",
                "(p_cp_coolant_pump_elec)",
                self.data.tfcoil.p_cp_coolant_pump_elec,
            )

    @staticmethod
    def tf_field_and_force(
        i_tf_sup: int,
        r_tf_wp_inboard_outer: float,
        r_tf_wp_inboard_inner: float,
        r_tf_outboard_in: float,
        dx_tf_wp_insulation: float,
        dx_tf_wp_insertion_gap: float,
        b_tf_inboard_peak_symmetric: float,
        c_tf_total: float,
        n_tf_coils: int,
        dr_tf_plasma_case: float,
        rmajor: float,
        b_plasma_toroidal_on_axis: float,
        r_cp_top: float,
        itart: int,
        i_cp_joints: int,
        f_vforce_inboard: float,
    ) -> tuple[float, float, float, float, float]:
        """Calculates the Toroidal Field (TF) coil field, forces, vacuum vessel
        (VV) quench considerations, and resistive magnet resistance/volume.

        Parameters
        ----------
        i_tf_sup :
            TF coil support type (1 = superconducting, 0 = resistive copper,
            2 = resistive aluminium)
        r_tf_wp_inboard_outer :
            Outer radius of the inboard winding pack [m].
        r_tf_wp_inboard_inner :
            Inner radius of the inboard winding pack [m].
        r_tf_outboard_in :
            Inner radius of the outboard leg [m].
        dx_tf_wp_insulation :
            Thickness of winding pack ground insulation [m].
        dx_tf_wp_insertion_gap :
            Thickness of winding pack insertion gap [m].
        b_tf_inboard_peak_symmetric :
            Peak inboard magnetic field [T].
        c_tf_total :
            Total current in TF coils [A].
        n_tf_coils :
            Number of TF coils.
        dr_tf_plasma_case :
            Plasma-facing case thickness [m].
        rmajor :
            Major radius of the plasma [m].
        b_plasma_toroidal_on_axis :
            Toroidal magnetic field at plasma center [T].
        r_cp_top :
            Centrepost outer radius at the top [m].
        itart :
            TART (tight aspect ratio tokamak) switch (0 = standard, 1 = TART).
        i_cp_joints :
            Centrepost joints switch (1 = with sliding joints, 0 = without).
        f_vforce_inboard :
            Inboard vertical tension fraction.

        Returns
        -------
        tuple[float, float, float, float]
            Tuple containing:
            - cforce (float): Centering force per TF coil [N/m]
            - vforce (float): Inboard vertical tension [N]
            - vforce_outboard (float): Outboard vertical tension [N]
            - vforce_inboard_tot (float): Total inboard vertical force [N]
            - f_vforce_inboard (float): Inboard vertical tension fraction
        """
        # Outer/inner WP radius removing the ground insulation layer and the
        # insertion gap [m]
        if i_tf_sup == 1:
            outer, inner = _gapped_conductor_radii(
                r_tf_wp_inboard_outer,
                r_tf_wp_inboard_inner,
                dx_tf_wp_insulation,
                dx_tf_wp_insertion_gap,
            )
        else:
            outer, inner = _insulated_conductor_radii(
                r_tf_wp_inboard_outer, r_tf_wp_inboard_inner, dx_tf_wp_insulation
            )

        dr = _conductor_thickness(outer, inner)
        cforce = _centering_force(b_tf_inboard_peak_symmetric, c_tf_total, n_tf_coils)

        # Vertical force per coil [N]
        # ***
        # Rem : this force does not depends on the TF shape or the presence of
        #        sliding joints, the in/outboard vertical tension repartition is
        # -#
        # Outboard leg WP plasma side radius without ground insulation/insertion gat [m]
        if i_tf_sup == 1:
            outboard = _outboard_gapped_radius(
                r_tf_outboard_in,
                dr_tf_plasma_case,
                dx_tf_wp_insulation,
                dx_tf_wp_insertion_gap,
            )
        else:
            outboard = _outboard_insulated_radius(r_tf_outboard_in, dx_tf_wp_insulation)

        inner = _nonzero_force_radius(inner)
        loading = _magnetic_loading(b_plasma_toroidal_on_axis, rmajor, c_tf_total)
        vforce_tot = _total_vertical_force(
            loading, n_tf_coils, dr, outer, inner, outboard
        )

        # Case of a centrepost (self.data.physics.itart == 1) with sliding joints
        # (the CP vertical are separated from the leg ones)
        # Rem SK : casing/insulation thickness not subtracted as part of the CP is
        # genuinely connected to the legs..
        if itart == 1 and i_cp_joints == 1:
            vforce, vforce_outboard, f_vforce_inboard = _sliding_joint_forces(
                loading, n_tf_coils, dr, outer, inner, r_cp_top, vforce_tot
            )
        else:
            vforce, vforce_outboard = _clamped_joint_forces(vforce_tot, f_vforce_inboard)

        vforce_inboard_tot = _all_coils_vertical_force(vforce, n_tf_coils)

        return cforce, vforce, vforce_outboard, vforce_inboard_tot, f_vforce_inboard

    @staticmethod
    def he_density(temp: float) -> float:
        """
        Subroutine calculating temperature dependent helium density at 100 bar
        from fit using the following data, valid in [4-50] K
        Ref : R.D. McCarty, Adv. Cryo. Eng., 1990, 35, 1465-1475.

        Parameters
        ----------
        temp :
            Helium temperature [K].

        Returns
        -------
        type
            density: Heliyn density [kg/m3].
        """
        # Fit range validation
        if temp < 4.0e0 or temp > 50.0e0:
            logger.error(
                "Helium temperature out of helium property fiting range [4-50] K. %s",
                temp,
            )

        return _he_density(temp)

    @staticmethod
    def he_cp(temp: float) -> float:
        """
        Subroutine calculating temperature dependent thermal capacity at
        constant pressures at 100 Bar from fit using the following data
        valid in [4-50] K
        Ref : R.D. McCarty, Adv. Cryo. Eng., 1990, 35, 1465-1475.

        Parameters
        ----------
        temp :
            Helium temperature [K].

        Returns
        -------
        :
            Themal capacity at constant pressure [K/[kg.K]].
        """
        # Fit range validation
        if temp < 4.0e0 or temp > 50.0e0:
            logger.error(
                "Helium temperature out of helium property fiting range [4-50] K. %s",
                temp,
            )

        return _he_cp(temp)

    @staticmethod
    def he_visco(temp: float) -> float:
        """
        Subroutine calculating temperature dependent He viscosity at 100 Bar
        from fit using the following data, valid in [4-50] K
        Ref : V.D. Arp,; R.D. McCarty ; Friend, D.G., Technical Note 1334, National
        Institute of Standards and Technology, Boulder, CO, 1998, 0.

        Parameters
        ----------
        temp :
            Helium temperature [K].

        Returns
        -------
        :
            Themal capacity at constant pressure [Pa.s].
        """
        if temp < 4.0e0 or temp > 50.0e0:
            logger.error(
                "Helium temperature out of helium property fiting range [4-50] K. %s",
                temp,
            )

        return _he_visco(temp)

    @staticmethod
    def he_th_cond(temp: float) -> float:
        """
        Subroutine calculating temperature dependent He thermal conductivity
        at 100 Bar from fit using the following data, valid in [4-50] K
        Ref : B.A. Hands B.A., Cryogenics, 1981, 21, 12, 697-703.

        Parameters
        ----------
        temp :
            Helium temperature [K].

        Returns
        -------
        :
            Themal conductivity [W/[m.K]].
        """
        # Fit range validation
        if temp < 4.0e0 or temp > 50.0e0:
            logger.error(
                "Helium temperature out of helium property fiting range [4-50] K. %s",
                temp,
            )

        return _he_th_cond(temp)

    @staticmethod
    def al_th_cond(temp: float) -> float:
        """
        Subroutine calculating temperature dependent Al thermal conductivity

        Parameters
        ----------
        temp :
            Helium temperature [K].

        Returns
        -------
        :
            Themal conductivity [W/[m.K]].
        """
        # Fiting range verification
        if temp < 15.0e0 or temp > 150.0e0:
            logger.error(
                "Aluminium temperature out of the th conductivity fit range "
                "[15-60] K. %s",
                temp,
            )

        return _al_th_cond(temp)

    @staticmethod
    @numba.njit(cache=True)
    def tf_coil_self_inductance(
        dr_tf_inboard: float,
        r_tf_arc: np.ndarray,
        z_tf_arc: np.ndarray,
        itart: int,
        i_tf_shape: int,
        z_tf_inside_half: float,
        dr_tf_outboard: float,
        r_tf_outboard_mid: float,
        r_tf_inboard_mid: float,
    ) -> float:
        """Calculates the self-inductance of a TF coil.

        This function numerically integrates the magnetic field energy to estimate
        the self-inductance of a toroidal field (TF) coil, using the geometry
        defined by the arc points and the inboard thickness.

        Parameters
        ----------
        dr_tf_inboard :
            Radial thickness of the inboard leg of the TF coil [m].
        r_tf_arc : numpy.ndarray
            Array of R coordinates of arc points (length 5).
        z_tf_arc : numpy.ndarray
            Array of Z coordinates of arc points (length 5).
        itart :
            TART (tight aspect ratio tokamak) switch (0 = standard, 1 = TART).
        i_tf_shape :
            TF coil shape selection switch (1 = D-shape, 2 = picture frame).
        z_tf_inside_half :
            Maximum inboard edge height [m].
        dr_tf_outboard :
            Radial thickness of the outboard leg of the TF coil [m].
        r_tf_outboard_mid :
            Mid-plane radius of the outboard leg of the TF coil [m].
        r_tf_inboard_mid :
            Mid-plane radius of the inboard leg of the TF coil [m].

        Returns
        -------
        float
            Self-inductance of the TF coil [H].

        Notes
        -----
        For the D-shaped coil (i_tf_shape == 1) in a standard (non-TART) configuration
        (itart == 0), the integration is performed over the coil cross-section,
        including both the inboard and outboard arcs. The field is computed for
        unit current, and the contribution from the coil's own cross-sectional area
        is included by taking the field as B(r)/2. Top/bottom symmetry is assumed.

        """
        # Keep this adapter compiled for callers of the original Numba API.
        if itart == 0 and i_tf_shape == 1:
            return _d_shape_inductance(dr_tf_inboard, r_tf_arc, z_tf_arc)
        return _picture_frame_inductance(
            z_tf_inside_half, dr_tf_outboard, r_tf_outboard_mid, r_tf_inboard_mid
        )

    def generic_tf_coil_area_and_masses(self):
        """Subroutine to calculate the TF coil areas and masses"""
        # Surface areas (for cryo system) [m²]
        wbtf = _inboard_case_width(
            self.data.build.r_tf_inboard_out,
            self.data.superconducting_tfcoil.rad_tf_coil_inboard_toroidal_half,
            self.data.build.r_tf_inboard_in,
            self.data.superconducting_tfcoil.tan_theta_coil,
        )
        self.data.tfcoil.tfocrn = _inboard_case_corner(
            self.data.build.r_tf_inboard_in,
            self.data.superconducting_tfcoil.tan_theta_coil,
        )
        self.data.tfcoil.tficrn = _outboard_case_corner(self.data.tfcoil.tfocrn, wbtf)

        # Total surface area of two toroidal shells covering the TF coils [m2]
        # (inside and outside surfaces)
        # = 2 * centroid coil length * 2 pi R, where R is average of i/b and o/b centres
        self.data.tfcoil.tfcryoarea = _tf_cryo_area(
            self.data.tfcoil.len_tf_coil,
            self.data.build.r_tf_inboard_mid,
            self.data.build.r_tf_outboard_mid,
        )

    @staticmethod
    @_wrap_output(TFStressResults)
    @numba.njit(cache=True)
    def stresscl(  # noqa: PLR0917
        n_tf_layer,
        n_radial_array,
        n_tf_wp_stress_layers,
        i_tf_bucking,
        r_tf_inboard_in,
        dr_bore,
        dr_cs,
        i_tf_inside_cs,
        dr_tf_inboard,
        dr_cs_tf_gap,
        i_pf_conductor,
        j_cs_flat_top_end,
        j_cs_pulse_start,
        c_pf_coil_turn_peak_input,
        n_pf_coils_in_group,
        f_dr_dz_cs_turn,
        radius_cs_turn_corners,
        f_a_cs_turn_steel,
        eyoung_steel,
        poisson_steel,
        eyoung_cond_axial,
        poisson_cond_axial,
        eyoung_cond_trans,
        poisson_cond_trans,
        eyoung_ins,
        poisson_ins,
        dx_tf_turn_insulation,
        eyoung_copper,
        poisson_copper,
        i_tf_sup,
        eyoung_res_tf_buck,
        r_tf_wp_inboard_inner,
        tan_theta_coil,
        rad_tf_coil_inboard_toroidal_half,
        r_tf_wp_inboard_outer,
        a_tf_coil_inboard_steel,
        a_tf_plasma_case,
        a_tf_coil_nose_case,
        dx_tf_wp_insertion_gap,
        dx_tf_wp_insulation,
        n_tf_coil_turns,
        i_tf_turns_integer,
        dx_tf_turn_cable_space_average,
        dr_tf_turn_cable_space,
        dia_tf_turn_coolant_channel,
        f_a_tf_turn_cable_copper,
        dx_tf_turn_steel,
        dx_tf_side_case_average,
        dx_tf_wp_toroidal_average,
        a_tf_coil_inboard_insulation,
        a_tf_wp_steel,
        a_tf_wp_conductor,
        a_tf_wp_with_insulation,
        eyoung_al,
        poisson_al,
        fcoolcp,
        n_tf_graded_layers,
        c_tf_total,
        dr_tf_plasma_case,
        i_tf_stress_model,
        vforce_inboard_tot,
        i_tf_tresca,
        a_tf_coil_inboard_case,
        vforce,
        a_tf_turn_steel,
        a_cs_poloidal: float,
    ):
        """TF coil stress routine

        This subroutine sets up the stress calculations for the
        TF coil set.
        PROCESS Superconducting TF Coil Model, J. Morris, CCFE, 1st May 2014

        Parameters
        ----------
        n_tf_layer :

        n_radial_array :

        n_tf_wp_stress_layers :

        i_tf_bucking :

        r_tf_inboard_in :

        dr_bore :

        dr_cs :

        i_tf_inside_cs :

        dr_tf_inboard :

        dr_cs_tf_gap :

        i_pf_conductor :

        j_cs_flat_top_end :

        j_cs_pulse_start :

        c_pf_coil_turn_peak_input :

        n_pf_coils_in_group :

        f_dr_dz_cs_turn :

        radius_cs_turn_corners :

        f_a_cs_turn_steel :

        eyoung_steel :

        poisson_steel :

        eyoung_cond_axial :

        poisson_cond_axial :

        eyoung_cond_trans :

        poisson_cond_trans :

        eyoung_ins :

        poisson_ins :

        dx_tf_turn_insulation :

        eyoung_copper :

        poisson_copper :

        i_tf_sup :

        eyoung_res_tf_buck :

        r_tf_wp_inboard_inner :

        tan_theta_coil :

        rad_tf_coil_inboard_toroidal_half :

        r_tf_wp_inboard_outer :

        a_tf_coil_inboard_steel :

        a_tf_plasma_case :

        a_tf_coil_nose_case :

        dx_tf_wp_insertion_gap :

        dx_tf_wp_insulation :

        n_tf_coil_turns :

        i_tf_turns_integer :

        dx_tf_turn_cable_space_average :

        dr_tf_turn_cable_space :

        dia_tf_turn_coolant_channel :

        f_a_tf_turn_cable_copper :

        dx_tf_turn_steel :

        dx_tf_side_case_average :

        dx_tf_wp_toroidal_average :

        a_tf_coil_inboard_insulation :

        a_tf_wp_steel :

        a_tf_wp_conductor :

        a_tf_wp_with_insulation :

        eyoung_al :

        poisson_al :

        fcoolcp :

        n_tf_graded_layers :

        c_tf_total :

        dr_tf_plasma_case :

        i_tf_stress_model :

        vforce_inboard_tot :

        i_tf_tresca :

        a_tf_coil_inboard_case :

        vforce :

        a_tf_turn_steel :

        a_cs_poloidal :
            Area of the CS poloidal cross-section [m²].

        Raises
        ------
        ProcessValueError
            If r_tf_inboard_in is approximately zero and i_tf_stress_model is not 2

        """
        jeff = np.zeros((n_tf_layer,))
        # Effective current density [A/m2]

        radtf = np.zeros((n_tf_layer + 1,))
        # Radii used to define the layers used in the stress models [m]
        # Layers are labelled from inboard to outbard

        eyoung_trans = np.zeros((n_tf_layer,))
        # Young's moduli (one per layer) of the TF coil in the
        # transverse (radial/toroidal) direction. Used in the stress
        # models [Pa]

        poisson_trans = np.zeros((n_tf_layer,))
        # Poisson's ratios (one per layer) of the TF coil between the
        # two transverse directions (radial and toroidal). Used in the
        # stress models.

        eyoung_member_array = np.zeros((n_tf_wp_stress_layers,))
        # Array to store the Young's moduli of the members to composite into smeared
        # properties [Pa]

        poisson_member_array = np.zeros((n_tf_wp_stress_layers,))
        # Array to store the Poisson's ratios of the members to composite into smeared
        # properti

        l_member_array = np.zeros((n_tf_wp_stress_layers,))
        # Array to store the linear dimension (thickness) of the members to composite
        # into smeared properties [m]

        eyoung_axial = np.zeros((n_tf_layer,))
        # Young's moduli (one per layer) of the TF coil in the vertical
        # direction used in the stress models [Pa]

        poisson_axial = np.zeros((n_tf_layer,))
        # Poisson's ratios (one per layer) of the TF coil between the
        # vertical and transverse directions (in that order). Used in the
        # stress models. d(transverse strain)/d(vertical strain) with
        # only vertical stress.

        sig_tf_wp_av_z = np.zeros(((n_tf_layer - i_tf_bucking) * n_radial_array,))
        # TF Inboard leg WP smeared vertical stress r distribution at mid-plane [Pa]

        sig_tf_r_max = np.zeros((n_tf_layer,))
        # Radial stress of the point of maximum shear stress of each layer [Pa]

        sig_tf_t_max = np.zeros((n_tf_layer,))
        # Toroidal stress of the point of maximum shear stress of each layer [Pa]

        sig_tf_z_max = np.zeros((n_tf_layer,))
        # Vertical stress of the point of maximum shear stress of each layer [Pa]
        # Rem : Currently constant but will be r dependent in the future

        sig_tf_vmises_max = np.zeros((n_tf_layer,))
        # Von-Mises stress of the point of maximum shear stress of each layer [Pa]

        s_shear_tf_peak = np.zeros((n_tf_layer,))
        # Maximum shear stress, for the Tresca yield criterion of each layer [Pa]
        # If the CEA correction is addopted, the CEA corrected value is used

        sig_tf_z = np.zeros((n_tf_layer * n_radial_array,))
        # TF Inboard leg vertical tensile stress at mid-plane [Pa]

        sig_tf_smeared_r = np.zeros((n_tf_layer * n_radial_array,))
        # TF Inboard leg radial smeared stress r distribution at mid-plane [Pa]

        sig_tf_smeared_t = np.zeros((n_tf_layer * n_radial_array,))
        # TF Inboard leg tangential smeared stress r distribution at mid-plane [Pa]

        sig_tf_smeared_z = np.zeros((n_tf_layer * n_radial_array,))
        # TF Inboard leg vertical smeared stress r distribution at mid-plane [Pa]

        fac_sig_z_wp_av = 0.0
        # WP averaged vertical stress unsmearing factor

        str_tf_r = np.zeros((n_radial_array * n_tf_layer,))
        str_tf_t = np.zeros((n_radial_array * n_tf_layer,))
        str_tf_z = np.zeros((n_radial_array * n_tf_layer,))

        sig_tf_case = None
        sig_tf_cs_bucked = None
        strain_z_tf_inboard_wp = None
        casestr = None
        insstrain = None

        # New extended plane strain model can handle it
        if _stress_bore_is_zero(r_tf_inboard_in) and i_tf_stress_model != 2:
            raise ProcessValueError("r_tf_inboard_in is ~= 0", 245)

        # LAYER ELASTIC PROPERTIES
        # ------------------------
        # Number of bucking layers
        n_tf_bucking = i_tf_bucking

        # CS properties (bucked and wedged)
        # ---
        if i_tf_bucking >= 2:
            # Calculation performed at CS flux swing (no current on CS)
            jeff[0] = 0.0e0

            # Inner radius of the CS
            if i_tf_inside_cs == TFCSRadialConfiguration.TF_INSIDE_CS:
                # CS not used as wedge support i_tf_inside_cs = 1 (TF inside CS)
                radtf[0] = 0.001
            else:
                radtf[0] = dr_bore

            # Superconducting CS
            if i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
                # Getting the turn dimention from scratch
                # as the TF is called before CS in caller.f90
                # -#

                a_cs_turn = _cs_turn_area(
                    j_cs_flat_top_end,
                    j_cs_pulse_start,
                    a_cs_poloidal,
                    c_pf_coil_turn_peak_input,
                    n_pf_coils_in_group,
                )
                t_cond_oh, t_cable_oh = _cs_stadium_thicknesses(
                    a_cs_turn, f_dr_dz_cs_turn, radius_cs_turn_corners, f_a_cs_turn_steel
                )
                # -#

                # Smeared elastic properties of the CS
                # These smearing functions were written assuming transverse-
                # isotropic materials; that is not true of the CS, where the
                # stiffest dimension is toroidal and the radial and vertical
                # dimension are less stiff. Nevertheless this attempts to
                # hit the mark.
                # [EDIT: eyoung_cond is for the TF coil, not the CS coil]

                # Get transverse properties
                eyoung_trans[0], poisson_trans[0] = _cs_transverse_modulus(
                    eyoung_steel,
                    f_a_cs_turn_steel,
                    poisson_steel,
                    eyoung_cond_axial,
                    poisson_cond_axial,
                )

                # Smear the three concentric conductor, steel and insulation members.
                eyoung_axial[0], poisson_axial[0], eyoung_cs_stiffest_leg = (
                    _cs_axial_modulus(
                        eyoung_member_array,
                        poisson_member_array,
                        l_member_array,
                        eyoung_cond_trans,
                        poisson_cond_trans,
                        t_cable_oh,
                        eyoung_steel,
                        poisson_steel,
                        t_cond_oh,
                        eyoung_ins,
                        poisson_ins,
                        dx_tf_turn_insulation,
                    )
                )

            # resistive CS (copper)
            else:
                # Here is a rough approximation
                eyoung_trans[0] = eyoung_copper
                eyoung_axial[0] = eyoung_copper
                poisson_trans[0] = poisson_copper
                poisson_axial[0] = poisson_copper

        # ---

        # CS-TF interlayer properties
        # ---
        if i_tf_bucking == 3:
            # No current in this layer
            jeff[1] = 0.0e0

            # Outer radius of the CS
            if i_tf_inside_cs == TFCSRadialConfiguration.TF_INSIDE_CS:
                radtf[1] = _tf_inside_cs_radius(dr_bore, dr_tf_inboard, dr_cs_tf_gap)
            else:
                radtf[1] = _outer_cs_radius(dr_bore, dr_cs)

            # Assumed to be Kapton for the moment
            # Ref : https://www.dupont.com/content/dam/dupont/products-and-services/membranes-and-films/polyimde-films/documents/DEC-Kapton-summary-of-properties.pdf
            eyoung_trans[1] = 2.5e9
            eyoung_axial[1] = 2.5e9
            poisson_trans[1] = 0.34e0  # Default value for young modulus
            poisson_axial[1] = 0.34e0  # Default value for young modulus

        # ---

        # bucking cylinder/casing properties
        # ---
        if i_tf_bucking >= 1:
            # No current in bucking cylinder/casing.
            layer = n_tf_bucking - 1
            jeff[layer] = 0.0e0
            eyoung_buck = eyoung_steel if i_tf_sup == 1 else eyoung_res_tf_buck
            eyoung_trans[layer] = eyoung_buck
            eyoung_axial[layer] = eyoung_buck
            poisson_trans[layer] = poisson_steel  # Seek better value for resistive TF.
            poisson_axial[layer] = poisson_steel
            radtf[layer] = r_tf_inboard_in

        # ---

        # (Super)conductor layer properties
        # ---
        # SC coil
        if i_tf_sup == 1:
            # Inner/outer radii of the layer representing the WP in stress
            # calculations [m]
            # These radii are chosen to preserve the true WP area; see Issue #1048
            r_wp_inner_eff, r_wp_outer_eff, a_wp_steel_eff = _effective_wp_geometry(
                r_tf_wp_inboard_inner,
                r_tf_wp_inboard_outer,
                tan_theta_coil,
                rad_tf_coil_inboard_toroidal_half,
                a_tf_coil_inboard_steel,
                a_tf_plasma_case,
                a_tf_coil_nose_case,
            )
            t_ins_eff = _wp_insulation_thickness(
                dx_tf_turn_insulation,
                dx_tf_wp_insertion_gap,
                dx_tf_wp_insulation,
                n_tf_coil_turns,
            )

            # Effective WP young modulus in the toroidal direction [Pa]
            # The toroidal property drives the stress calculation (J. Last report no 4)
            # Hence, the radial direction is relevant for the property smearing
            # Rem : This assumption might be re-defined for bucked and wedged design

            # Non-integer or interger number of turns
            t_cable_eyng = (
                dx_tf_turn_cable_space_average
                if i_tf_turns_integer == TFWPIntegerTurnType.NON_INTEGER
                else dr_tf_turn_cable_space
            )

            eyoung_wp_trans, poisson_wp_trans, eyoung_wp_stiffest_leg = (
                _wp_transverse_modulus(
                    n_tf_wp_stress_layers,
                    eyoung_cond_trans,
                    poisson_cond_trans,
                    eyoung_copper,
                    poisson_copper,
                    eyoung_steel,
                    poisson_steel,
                    eyoung_ins,
                    poisson_ins,
                    dia_tf_turn_coolant_channel,
                    t_cable_eyng,
                    dx_tf_turn_steel,
                    t_ins_eff,
                    f_a_tf_turn_cable_copper,
                )
            )
            eyoung_wp_trans_eff, poisson_wp_trans_eff = _lateral_case_correction(
                eyoung_wp_trans,
                dx_tf_wp_toroidal_average,
                poisson_wp_trans,
                eyoung_steel,
                dx_tf_side_case_average,
                poisson_steel,
            )

            eyoung_wp_axial, a_wp_working, poisson_wp_axial = _wp_axial_modulus(
                n_tf_wp_stress_layers,
                eyoung_steel,
                poisson_steel,
                eyoung_ins,
                poisson_ins,
                eyoung_copper,
                poisson_copper,
                eyoung_cond_axial,
                poisson_cond_axial,
                a_tf_wp_steel,
                a_tf_coil_inboard_insulation,
                a_tf_wp_conductor,
                a_tf_wp_with_insulation,
                f_a_tf_turn_cable_copper,
            )
            eyoung_wp_axial_eff, _, poisson_wp_axial_eff = eyoung_parallel(
                eyoung_steel,
                a_wp_steel_eff - a_tf_wp_steel,
                poisson_steel,
                eyoung_wp_axial,
                a_wp_working,
                poisson_wp_axial,
            )

        # Resistive coil
        else:
            # Picking the conductor material Young's modulus
            if i_tf_sup == 0:
                eyoung_cond = eyoung_copper
                poisson_cond = poisson_copper
            elif i_tf_sup == 2:
                eyoung_cond = eyoung_al
                poisson_cond = poisson_al

            # Effective WP young modulus in the toroidal direction [Pa]
            # Rem : effect of cooling pipes and insulation not taken into account
            #       for now as it needs a radially dependent Young modulus
            eyoung_wp_trans_eff = eyoung_cond
            eyoung_wp_trans = np.double(eyoung_cond)
            poisson_wp_trans_eff = np.double(poisson_cond)
            poisson_wp_trans = np.double(poisson_cond)

            a_wp_eff = (
                r_tf_wp_inboard_outer**2 - r_tf_wp_inboard_inner**2
            ) * rad_tf_coil_inboard_toroidal_half
            eyoung_wp_axial, poisson_wp_axial = _resistive_wp_axial_modulus(
                eyoung_cond,
                poisson_cond,
                eyoung_ins,
                poisson_ins,
                a_wp_eff,
                a_tf_coil_inboard_insulation,
                fcoolcp,
            )

            # Effective young modulus used in stress calculations
            eyoung_wp_axial_eff = eyoung_wp_axial
            poisson_wp_axial_eff = poisson_wp_axial

            # Effect conductor layer inner/outer radius
            r_wp_inner_eff = np.double(r_tf_wp_inboard_inner)
            r_wp_outer_eff = np.double(r_tf_wp_inboard_outer)

        (
            jeff,
            radtf,
            eyoung_trans,
            eyoung_axial,
            poisson_trans,
            poisson_axial,
            f_tf_stress_front_case,
        ) = _stress_front_layers(
            jeff,
            radtf,
            eyoung_trans,
            eyoung_axial,
            poisson_trans,
            poisson_axial,
            n_tf_layer,
            n_tf_bucking,
            n_tf_graded_layers,
            r_wp_inner_eff,
            r_wp_outer_eff,
            c_tf_total,
            eyoung_wp_trans_eff,
            eyoung_wp_axial_eff,
            poisson_wp_trans_eff,
            poisson_wp_axial_eff,
            eyoung_steel,
            poisson_steel,
            dr_tf_plasma_case,
            a_tf_plasma_case,
            rad_tf_coil_inboard_toroidal_half,
        )

        # ---
        # ------------------------

        # RADIAL STRESS SUBROUTINES CALL
        # ------------------------------
        # Stress model not valid the TF does not contain any hole
        # (Except if i_tf_plane_stress == 2; see Issue 1414)
        # Current action : trigger and error and add a little hole
        #                  to allow stress calculations
        # Rem SK : Can be easily ameneded playing around the boundary conditions
        # New extended plane strain model can handle it
        if _stress_bore_is_zero(radtf[0]) and i_tf_stress_model != 2:
            radtf[0] = 1.0e-9
        # ---

        # Old generalized plane stress model
        # ---
        if i_tf_stress_model == 1:
            # Plane stress calculation (SC) [Pa]

            (sig_tf_r, sig_tf_t, deflect, radial_array) = plane_stress(
                nu=poisson_trans,
                rad=radtf,
                ey=eyoung_trans,
                j=jeff,
                nlayers=int(n_tf_layer),
                n_radial_array=int(n_radial_array),
            )

            sig_tf_z[:] = _vertical_plane_stress(
                vforce, a_tf_coil_inboard_case, a_tf_turn_steel, n_tf_coil_turns
            )
            strain_z_tf_inboard_wp = _plane_stress_axial_strain(
                sig_tf_z, n_tf_bucking, eyoung_wp_axial_eff
            )
            casestr = _plane_stress_axial_strain(
                sig_tf_z, n_tf_bucking - 1, eyoung_steel
            )
            insstrain = _plane_stress_insulator_strain(
                sig_tf_r,
                n_radial_array,
                eyoung_wp_stiffest_leg,
                eyoung_wp_trans_eff,
                eyoung_ins,
            )
        # ---

        # New generalized plane strain formulation
        # ---
        # See #1670 for why i_tf_stress_model=0 was removed
        elif i_tf_stress_model in {0, 2}:
            # Extended plane strain calculation [Pa]
            # Issues #1414 and #998
            # Permits self.data.build.dr_bore >= 0, O(n) in layers
            # If self.data.build.dr_bore > 0, same result as generalized plane
            # strain calculation

            (
                radial_array,
                sig_tf_r,
                sig_tf_t,
                sig_tf_z,
                str_tf_r,
                str_tf_t,
                str_tf_z,
                deflect,
            ) = extended_plane_strain(
                poisson_trans,
                poisson_axial,
                eyoung_trans,
                eyoung_axial,
                radtf,
                jeff,
                vforce_inboard_tot,
                int(n_tf_layer),
                int(n_radial_array),
                int(n_tf_bucking),
            )

            # Strain in TF conductor material
            strain_z_tf_inboard_wp = _wp_axial_strain(
                str_tf_z, n_tf_bucking, n_radial_array
            )

        # ---

        # Storing the smeared properties for output

        sig_tf_smeared_r[:] = sig_tf_r  # Array equation
        sig_tf_smeared_t[:] = sig_tf_t  # Array equation
        sig_tf_smeared_z[:] = sig_tf_z  # Array equation

        # ------------------------------

        # STRESS DISTRIBUTIONS CORRECTIONS
        # --------------------------------
        # SC central solenoid coil stress unsmearing (bucked and wedged only)
        # ---
        if i_tf_bucking >= 2 and i_pf_conductor == PFConductorModel.SUPERCONDUCTING:
            sig_tf_r, sig_tf_t, sig_tf_z = _unsmear_cs_stress(
                sig_tf_r,
                sig_tf_t,
                sig_tf_z,
                n_radial_array,
                eyoung_cs_stiffest_leg,
                eyoung_axial[0],
                eyoung_steel,
                eyoung_trans[0],
            )

        # ---

        # No TF vertical forces on CS and CS-TF layer (bucked and wedged only)
        # ---
        # This correction is only applied if the plane stress model is used
        # as the generalized plane strain calculates the vertical stress properly
        if i_tf_bucking >= 2 and i_tf_stress_model == 1:
            sig_tf_z = _zero_cs_axial_stress(sig_tf_z, n_tf_bucking, n_radial_array)

        # ---

        # Toroidal coil unsmearing
        # ---
        # Copper magnets
        if i_tf_sup == 0:
            # Vertical force unsmearing factor
            fac_sig_z = _stress_modulus_ratio(eyoung_copper, eyoung_wp_axial_eff)

            # Toroidal WP steel stress unsmearing factor
            fac_sig_t = 1.0e0
            fac_sig_r = 1.0e0

        elif i_tf_sup == 1:
            # Vertical WP steel stress unsmearing factor
            if i_tf_stress_model != 1:
                fac_sig_z = _stress_modulus_ratio(eyoung_steel, eyoung_wp_axial_eff)
                fac_sig_z_wp_av = _stress_modulus_ratio(
                    eyoung_wp_axial, eyoung_wp_axial_eff
                )
            else:
                fac_sig_z = 1.0e0

            # Toroidal WP steel conduit stress unsmearing factor
            fac_sig_t = _stress_modulus_ratio(
                eyoung_wp_stiffest_leg, eyoung_wp_trans_eff
            )

            # Radial WP steel conduit stress unsmearing factor
            fac_sig_r = _stress_modulus_ratio(
                eyoung_wp_stiffest_leg, eyoung_wp_trans_eff
            )

        elif i_tf_sup == 2:
            # Vertical WP steel stress unsmearing factor
            fac_sig_z = _stress_modulus_ratio(eyoung_al, eyoung_wp_axial_eff)

            # Toroidal WP steel stress unsmearing factor
            # NO CALCULTED FOR THE MOMENT (to be done later)
            fac_sig_t = 1.0e0
            fac_sig_r = 1.0e0

        sig_tf_r, sig_tf_t, sig_tf_z, sig_tf_wp_av_z = _unsmear_winding_stress(
            sig_tf_r,
            sig_tf_t,
            sig_tf_z,
            sig_tf_wp_av_z,
            n_tf_bucking,
            n_tf_graded_layers,
            n_tf_layer,
            n_radial_array,
            fac_sig_r,
            fac_sig_t,
            fac_sig_z,
            fac_sig_z_wp_av,
            f_tf_stress_front_case,
        )
        # ---

        # Tresca / Von Mises yield criteria calculations
        # -----------------------------
        # Array equation

        s_shear_tf = calculate_tresca_stress(
            stress_x=sig_tf_r, stress_y=sig_tf_t, stress_z=sig_tf_z
        )

        # Array equation

        sig_tf_vmises = calculate_von_mises_stress(
            stress_x=sig_tf_r,
            stress_y=sig_tf_t,
            stress_z=sig_tf_z,
            stress_shear_xy=0.0,
            stress_shear_yz=0.0,
            stress_shear_zx=0.0,
        )

        # Array equation
        s_shear_cea_tf_cond = s_shear_tf.copy()

        # SC conducting layer stress distribution corrections
        # ---
        if i_tf_sup == 1:
            sig_tf_vmises, s_shear_cea_tf_cond = _winding_yield_corrections(
                sig_tf_r,
                sig_tf_t,
                sig_tf_z,
                sig_tf_vmises,
                s_shear_cea_tf_cond,
                n_tf_bucking * n_radial_array,
                n_tf_layer * n_radial_array,
            )

        # ---
        # -----------------------------

        # Output formating : Maximum shear stress of each layer for the
        # Tresca yield criterion
        # ----------------
        for ii in range(n_tf_layer):
            # Select the numerical distribution for the per-layer peak scan.
            if i_tf_tresca == 1 and i_tf_sup == 0 and ii >= i_tf_bucking + 1:
                ii_max = _layer_peak_index(s_shear_cea_tf_cond, ii, n_radial_array)
            else:
                ii_max = _layer_peak_index(s_shear_tf, ii, n_radial_array)

            # OUT.DAT output

            sig_tf_r_max[ii] = sig_tf_r[ii_max]
            sig_tf_t_max[ii] = sig_tf_t[ii_max]
            sig_tf_z_max[ii] = sig_tf_z[ii_max]
            sig_tf_vmises_max[ii] = sig_tf_vmises[ii_max]

            # Maximum shear stress for the Tresca yield criterion
            # (or CEA OOP correction)

            if i_tf_tresca == 1 and i_tf_sup == 1 and ii >= i_tf_bucking + 1:
                s_shear_tf_peak[ii] = s_shear_cea_tf_cond[ii_max]
            else:
                s_shear_tf_peak[ii] = s_shear_tf[ii_max]

        # Constraint equation for the Tresca yield criterion

        sig_tf_wp = s_shear_tf_peak[n_tf_bucking]
        # Maximum assumed in the first graded layer

        if i_tf_bucking >= 1:
            sig_tf_case = s_shear_tf_peak[n_tf_bucking - 1]
        if i_tf_bucking >= 2:
            sig_tf_cs_bucked = s_shear_tf_peak[0]
        # ----------------

        return (
            RTZPoint(r=sig_tf_r_max, t=sig_tf_t_max, z=sig_tf_z_max),
            sig_tf_vmises_max,
            s_shear_tf_peak,
            deflect,
            YoungsModulusComponents(axial=eyoung_axial, trans=eyoung_trans),
            YoungsModulusComponents(axial=eyoung_wp_axial, trans=eyoung_wp_trans),
            poisson_wp_trans,
            radial_array,
            s_shear_cea_tf_cond,
            poisson_wp_axial,
            RTZPoint(r=sig_tf_r, t=sig_tf_t, z=sig_tf_z),
            RTZPoint(r=sig_tf_smeared_r, t=sig_tf_smeared_t, z=sig_tf_smeared_z),
            s_shear_tf,
            sig_tf_vmises,
            RTZPoint(r=str_tf_r, t=str_tf_t, z=str_tf_z),
            n_radial_array,
            n_tf_bucking,
            sig_tf_wp,
            sig_tf_case,
            sig_tf_cs_bucked,
            strain_z_tf_inboard_wp,
            casestr,
            insstrain,
            sig_tf_wp_av_z,
        )

    def out_stress(self, tf_stress: TFStressResults):
        """Subroutine showing the writing the TF midplane stress analysis
        in the output file and the stress distribution in the SIG_TF.json
        file used to plot stress distributions

        Parameters
        ----------
        tf_stress :
            Results of the TF stress calculation.

        """

        def table_format_arrays(a, mult=1, delim="\t\t"):
            return delim.join([str(_scale_report_quantity(i, mult)) for i in a])

        # Stress output section
        po.oheadr(self.outfile, "TF coils ")
        po.osubhd(self.outfile, "TF Coil Stresses (CCFE model) :")

        if self.data.tfcoil.i_tf_stress_model == 1:
            po.ocmmnt(self.outfile, "Plane stress model with smeared properties")
        else:
            po.ocmmnt(self.outfile, "Generalized plane strain model")

        po.ovarre(
            self.outfile,
            "Allowable maximum shear stress in TF coil case (Tresca criterion) (Pa)",
            "(sig_tf_case_max)",
            self.data.tfcoil.sig_tf_case_max,
        )

        po.ovarre(
            self.outfile,
            "Allowable maximum shear stress in TF coil conduit (Tresca criterion) (Pa)",
            "(sig_tf_wp_max)",
            self.data.tfcoil.sig_tf_wp_max,
        )
        if (
            self.data.tfcoil.i_tf_tresca == 1
            and self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING
        ):
            po.ocmmnt(
                self.outfile,
                "WP conduit Tresca criterion corrected using CEA formula "
                "(i_tf_tresca = 1)",
            )

        if self.data.tfcoil.i_tf_bucking >= 3:
            po.ocmmnt(
                self.outfile, "No stress limit imposed on the TF-CS interface layer"
            )
            po.ocmmnt(
                self.outfile, "  -> Too much unknow on it material choice/properties"
            )

        # OUT.DAT data on maximum shear stress values for the Tresca criterion
        po.ocmmnt(
            self.outfile,
            "Materal stress of the point of maximum shear stress (Tresca criterion) "
            "for each layer",
        )
        po.ocmmnt(
            self.outfile,
            "Please use utilities/plot_stress_tf.py for radial plots plots summary",
        )

        match self.data.tfcoil.i_tf_bucking:
            case 0:
                if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
                    po.write(self.outfile, "  Layers \t\t\t\t WP \t\t Outer case")
                else:
                    po.write(self.outfile, "  Layers \t\t\t\t conductor \t\t Outer case")

            case 1:
                if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
                    po.write(
                        self.outfile,
                        "  Layers \t\t\t\t Steel case \t\t WP \t\t Outer case",
                    )
                else:
                    po.write(
                        self.outfile,
                        "  Layers \t\t\t\t bucking \t\t conductor \t\t Outer case",
                    )

            case 2:
                if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
                    po.write(
                        self.outfile,
                        "  Layers \t\t\t\t CS \t\t Steel case \t\t WP \t\t Outer case",
                    )
                else:
                    po.write(
                        self.outfile,
                        "  Layers \t\t\t\t CS \t\t bucking \t\t conductor \t\t "
                        "Outer case",
                    )

            case 3:
                if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
                    po.write(
                        self.outfile,
                        "  Layers \t\t\t\t CS \t\t interface \t\t Steel case \t\t WP"
                        "\t\t Outer case",
                    )
                else:
                    po.write(
                        self.outfile,
                        "  Layers \t\t\t\t CS \t\t interface \t\t bucking \t\t conductor"
                        "\t\t Outer case",
                    )

        po.write(
            self.outfile,
            f"  Radial stress \t\t\t (MPa) \t\t"
            f"{table_format_arrays(tf_stress.sig_tf_max.r, 1e-6)}",
        )
        po.write(
            self.outfile,
            f"  Toroidal stress \t\t\t (MPa) \t\t"
            f"{table_format_arrays(tf_stress.sig_tf_max.t, 1e-6)}",
        )
        po.write(
            self.outfile,
            f"  Vertical stress \t\t\t (MPa) \t\t"
            f"{table_format_arrays(tf_stress.sig_tf_max.z, 1e-6)}",
        )
        po.write(
            self.outfile,
            f"  Von-Mises stress \t\t\t (MPa) \t\t"
            f"{table_format_arrays(tf_stress.sig_tf_vmises_max, 1e-6)}",
        )

        if (
            self.data.tfcoil.i_tf_tresca == 1
            and self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING
        ):
            po.write(
                self.outfile,
                f"  Shear (CEA Tresca) \t\t\t (MPa) \t\t"
                f"{table_format_arrays(tf_stress.s_shear_tf_peak, 1e-6)}",
            )
        else:
            po.write(
                self.outfile,
                f"  Shear (Tresca) \t\t\t (MPa) \t\t"
                f"{table_format_arrays(tf_stress.s_shear_tf_peak, 1e-6)}",
            )

        po.write(self.outfile, "")
        po.write(
            self.outfile,
            f"  Toroidal modulus \t\t\t (GPa) \t\t"
            f"{table_format_arrays(tf_stress.eyoung.trans, 1e-9)}",
        )
        po.write(
            self.outfile,
            f"  Vertical modulus \t\t\t (GPa) \t\t"
            f"{table_format_arrays(tf_stress.eyoung.axial, 1e-9)}",
        )
        po.write(self.outfile, "")
        po.ovarre(
            self.outfile,
            "WP transverse modulus (GPa)",
            "(eyoung_wp_trans*1.0d-9)",
            _scale_report_quantity(tf_stress.eyoung_wp.trans, 1.0e-9),
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "WP vertical modulus (GPa)",
            "(eyoung_wp_axial*1.0d-9)",
            _scale_report_quantity(tf_stress.eyoung_wp.axial, 1.0e-9),
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "WP transverse Poissons ratio",
            "(poisson_wp_trans)",
            tf_stress.poisson_wp_trans,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "WP vertical-transverse Pois. rat.",
            "(poisson_wp_axial)",
            tf_stress.poisson_wp_axial,
            "OP ",
        )

        # MFILE.DAT data
        for ii in range(tf_stress.n_tf_bucking + 2):
            po.ovarre(
                constants.MFILE,
                f"Radial    stress at maximum shear of layer {ii + 1} (Pa)",
                f"(sig_tf_r_max({ii + 1}))",
                tf_stress.sig_tf_max.r[ii],
            )
            po.ovarre(
                constants.MFILE,
                f"toroidal  stress at maximum shear of layer {ii + 1} (Pa)",
                f"(sig_tf_t_max({ii + 1}))",
                tf_stress.sig_tf_max.t[ii],
            )
            po.ovarre(
                constants.MFILE,
                f"Vertical  stress at maximum shear of layer {ii + 1} (Pa)",
                f"(sig_tf_z_max({ii + 1}))",
                tf_stress.sig_tf_max.z[ii],
            )
            po.ovarre(
                constants.MFILE,
                f"Von-Mises stress at maximum shear of layer {ii + 1} (Pa)",
                f"(sig_tf_vmises_max({ii + 1}))",
                tf_stress.sig_tf_vmises_max[ii],
            )
            if (
                self.data.tfcoil.i_tf_tresca == 1
                and self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING
            ):
                po.ovarre(
                    constants.MFILE,
                    f"Maximum shear stress for CEA Tresca yield criterion {ii + 1} (Pa)",
                    f"(s_shear_tf_peak({ii + 1}))",
                    tf_stress.s_shear_tf_peak[ii],
                )
            else:
                po.ovarre(
                    constants.MFILE,
                    f"Maximum shear stress for the Tresca yield criterion {ii + 1} (Pa)",
                    f"(s_shear_tf_peak({ii + 1}))",
                    tf_stress.s_shear_tf_peak[ii],
                )

        # SIG_TF.json storage
        sig_file_data = {
            "Points per layers": tf_stress.n_radial_array,
            "Radius (m)": tf_stress.radial_array,
            "Radial stress (MPa)": _scale_report_quantity(tf_stress.sig_tf.r, 1e-6),
            "Toroidal stress (MPa)": _scale_report_quantity(tf_stress.sig_tf.t, 1e-6),
            "Vertical stress (MPa)": _scale_report_quantity(tf_stress.sig_tf.z, 1e-6),
            "Radial smear stress (MPa)": _scale_report_quantity(
                tf_stress.sig_tf_smeared.r, 1e-6
            ),
            "Toroidal smear stress (MPa)": _scale_report_quantity(
                tf_stress.sig_tf_smeared.t, 1e-6
            ),
            "Vertical smear stress (MPa)": _scale_report_quantity(
                tf_stress.sig_tf_smeared.z, 1e-6
            ),
            "Von-Mises stress (MPa)": _scale_report_quantity(
                tf_stress.sig_tf_vmises, 1e-6
            ),
            "CEA Tresca stress (MPa)": _scale_report_quantity(
                tf_stress.s_shear_cea_tf_cond
                if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING
                else tf_stress.s_shear_tf,
                1e-6,
            ),
            "rad. displacement (mm)": _scale_report_quantity(tf_stress.deflect, 1e3),
        }
        if self.data.tfcoil.i_tf_stress_model != 1:
            sig_file_data = {
                **sig_file_data,
                "Radial strain": tf_stress.str_tf.r,
                "Toroidal strain": tf_stress.str_tf.t,
                "Vertical strain": tf_stress.str_tf.z,
            }

        if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
            sig_file_data = {
                **sig_file_data,
                "WP smeared stress (MPa)": _scale_report_quantity(
                    tf_stress.sig_tf_wp_av_z, 1.0e-6
                ),
            }

        sig_file_data = {
            k: list(v) if isinstance(v, np.ndarray) else v
            for k, v in sig_file_data.items()
        }

        sig_filename = self.data.globals.output_prefix + "SIG_TF.json"
        with open(sig_filename, "w") as f:
            json.dump(sig_file_data, f)

        # Quantities from the plane stress stress formulation (no resitive coil output)
        if (
            self.data.tfcoil.i_tf_stress_model == 1
            and self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING
        ):
            # Other quantities (displacement strain, etc.)
            po.ovarre(
                self.outfile,
                "Maximum radial deflection at midplane (m)",
                "(deflect)",
                tf_stress.deflect[tf_stress.n_radial_array - 1],
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Vertical strain on casing",
                "(casestr)",
                self.data.tfcoil.casestr,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Radial strain on insulator",
                "(insstrain)",
                self.data.tfcoil.insstrain,
                "OP ",
            )


def _is_steel_bucking_modulus(modulus: float) -> bool | np.bool_:
    """Check whether the bucking modulus [Pa] matches steel at legacy tolerance."""
    return abs(modulus - 205.0e9) < np.finfo(float(modulus)).eps


def _centerpost_top_height(z_tf_inside_half: float, dr_tf_outboard: float) -> float:
    """Return the elevation of the top of the centrepost above the midplane [m]."""
    return z_tf_inside_half + dr_tf_outboard


def _power_in_megawatts(power: float) -> float:
    """Convert watts to megawatts using the legacy division."""
    return power / 1.0e6


def _scale_report_quantity(
    value: float | np.ndarray, factor: float
) -> float | np.ndarray:
    """Apply a unit conversion without changing the input scalar or array."""
    return value * factor


@numba.njit(cache=True)
def _unsmear_cs_stress(
    sig_r, sig_t, sig_z, n_samples, stiffest, axial, steel, transverse
):
    """Return CS stresses [Pa] with conduit smearing undone in the first layer."""
    r = sig_r.copy()
    t = sig_t.copy()
    z = sig_z.copy()
    for ii in range(n_samples):
        r[ii] = r[ii] * stiffest / axial
        t[ii] = t[ii] * steel / transverse
        z[ii] = z[ii] * stiffest / axial
    return r, t, z


@numba.njit(cache=True)
def _zero_cs_axial_stress(
    sig_z: np.ndarray, n_bucking: int, n_radial: int
) -> np.ndarray:
    """Return axial stress [Pa] with the unloaded layers zeroed."""
    result = sig_z.copy()
    for ii in range((n_bucking - 1) * n_radial):
        result[ii] = 0.0e0
    return result


@numba.njit(cache=True)
def _stress_modulus_ratio(material: float, effective: float) -> float:
    """Divide the constituent material modulus by the effective composite modulus."""
    return material / effective


@numba.njit(cache=True)
def _unsmear_winding_stress(
    sig_r,
    sig_t,
    sig_z,
    axial_average,
    n_before_wp,
    n_wp,
    n_layers,
    n_radial,
    fr,
    ft,
    fz,
    fz_av,
    case_factor,
):
    """Return unsmeared radial, toroidal, axial and mean axial stresses [Pa]."""
    r = sig_r.copy()
    t = sig_t.copy()
    z = sig_z.copy()
    wp_z = axial_average.copy()
    start = n_before_wp * n_radial
    stop = (n_before_wp + n_wp) * n_radial
    for ii in range(start, stop):
        wp_z[ii - start] = z[ii] * fz_av
        r[ii] *= fr
        t[ii] *= ft
        z[ii] *= fz
    # Issue #1509: undo the front case axial stiffness correction.
    for ii in range(stop, n_layers * n_radial):
        z[ii] /= case_factor
    return r, t, z, wp_z


@numba.njit(cache=True)
def _winding_yield_corrections(r, t, z, von_mises, shear, start, stop):
    """Return corrected Von Mises and CEA shear distributions [Pa]."""
    vm = von_mises.copy()
    cea = shear.copy()
    for ii in range(start, stop):
        svmxz = calculate_von_mises_stress(0.0e0, t[ii], z[ii], 0.0e0, 0.0e0, 0.0e0)
        svmyz = calculate_von_mises_stress(r[ii], 0.0e0, z[ii], 0.0e0, 0.0e0, 0.0e0)
        vm[ii] = max(svmxz, svmyz)
        cea[ii] = 1.02e0 * abs(r[ii]) + 1.6e0 * z[ii]
    return vm, cea


@numba.njit(cache=True)
def _layer_peak_index(shear: np.ndarray, layer: int, n_radial: int) -> int:
    """Find the first strictly positive shear maximum, defaulting to index zero."""
    sig_max = 0.0e0
    peak = 0
    for jj in range(layer * n_radial, (layer + 1) * n_radial):
        if sig_max < shear[jj]:
            sig_max = shear[jj]
            peak = jj
    return peak


@numba.njit(cache=True)
def _stress_bore_is_zero(radius: float) -> bool:
    """Test whether the bore radius is within floating point epsilon of zero."""
    return abs(radius) < np.finfo(float(radius)).eps


@numba.njit(cache=True)
def _stress_front_layers(  # noqa: PLR0917
    jeff,
    radtf,
    eyoung_trans,
    eyoung_axial,
    poisson_trans,
    poisson_axial,
    n_tf_layer,
    n_before_wp,
    n_tf_graded_layers,
    r_inner,
    r_outer,
    current,
    young_trans,
    young_axial,
    nu_trans,
    nu_axial,
    eyoung_steel,
    poisson_steel,
    case_thickness,
    case_area,
    half_angle,
):
    """Return layer current densities, radii, elastic properties and stiffness ratio.

    Input arrays are read-only. The counts are physical layer counts.
    """
    jeff = jeff.copy()
    radtf = radtf.copy()
    eyoung_trans = eyoung_trans.copy()
    eyoung_axial = eyoung_axial.copy()
    poisson_trans = poisson_trans.copy()
    poisson_axial = poisson_axial.copy()
    dr_wp_layer = (r_outer - r_inner) / n_tf_graded_layers
    for ii in range(np.intc(n_tf_graded_layers)):
        layer = n_before_wp + ii
        jeff[layer] = current / (np.pi * (r_outer**2 - r_inner**2))
        radtf[layer] = r_inner + ii * dr_wp_layer
        eyoung_trans[layer] = young_trans
        eyoung_axial[layer] = young_axial
        poisson_trans[layer] = nu_trans
        poisson_axial[layer] = nu_axial
    # Steel case on the plasma side of the inboard TF coil (Issue #1509).
    jeff[n_tf_layer - 1] = 0.0e0
    radtf[n_tf_layer - 1] = r_outer
    eyoung_trans[n_tf_layer - 1] = eyoung_steel
    eyoung_axial[n_tf_layer - 1] = eyoung_steel
    poisson_trans[n_tf_layer - 1] = poisson_steel
    poisson_axial[n_tf_layer - 1] = poisson_steel
    radtf[n_tf_layer] = r_outer + case_thickness
    # Correct the missing axial stiffness by the true-to-model case area ratio.
    factor = (
        case_area / half_angle / (radtf[n_tf_layer] ** 2 - radtf[n_tf_layer - 1] ** 2)
    )
    eyoung_axial[n_tf_layer - 1] *= factor
    return jeff, radtf, eyoung_trans, eyoung_axial, poisson_trans, poisson_axial, factor


@numba.njit(cache=True)
def _vertical_plane_stress(
    force: float, case_area: float, steel_area: float, turns: float
) -> float:
    """Return vertical stress [Pa] in the steel and case."""
    return force / (case_area + steel_area * turns)


@numba.njit(cache=True)
def _plane_stress_axial_strain(sig_tf_z, layer, modulus):
    """Return the axial strain in the selected mechanical layer."""
    return sig_tf_z[layer] / modulus


@numba.njit(cache=True)
def _plane_stress_insulator_strain(
    sig_tf_r, n_radial_array, stiffest_trans, eyoung_wp_trans, eyoung_ins
):
    """Return the transverse insulator strain at the last radial sample."""
    return sig_tf_r[n_radial_array - 1] * stiffest_trans / eyoung_wp_trans / eyoung_ins


@numba.njit(cache=True)
def _wp_axial_strain(str_tf_z: np.ndarray, wp_index: int, n_radial_array: int) -> float:
    """Return axial strain at the first winding-pack layer."""
    return str_tf_z[wp_index * n_radial_array]


@numba.njit(cache=True)
def _effective_wp_geometry(
    inner: float,
    outer: float,
    tan_theta_coil: float,
    half_angle: float,
    total_steel: float,
    plasma_case: float,
    nose_case: float,
) -> tuple[float, float, float]:
    """Return equivalent winding-pack radii [m] and steel section [m²]."""
    r_inner = inner * np.sqrt(tan_theta_coil / half_angle)
    r_outer = outer * np.sqrt(tan_theta_coil / half_angle)
    return r_inner, r_outer, total_steel - plasma_case - nose_case


@numba.njit(cache=True)
def _wp_insulation_thickness(
    turn_insulation: float, insertion_gap: float, wp_insulation: float, turns: float
) -> float:
    """Return insulation thickness including groundwall and insertion gap [m]."""
    return turn_insulation + (insertion_gap + wp_insulation) / turns


@numba.njit(cache=True)
def _wp_transverse_modulus(
    n_members: int,
    eyoung_cond: float,
    poisson_cond: float,
    eyoung_copper: float,
    poisson_copper: float,
    eyoung_steel: float,
    poisson_steel: float,
    eyoung_ins: float,
    poisson_ins: float,
    diameter: float,
    cable: float,
    turn_steel: float,
    t_ins_eff: float,
    copper_fraction: float,
) -> tuple[float, float, float]:
    """Smear concentric winding-pack members for transverse stress (Fig. 10)."""
    modulus = np.zeros(n_members)
    poisson = np.zeros(n_members)
    length = np.zeros(n_members)
    modulus[0], poisson[0], length[0] = 0e0, poisson_steel, diameter
    modulus[1], length[1], poisson[1] = eyoung_series(
        np.double(eyoung_cond),
        (cable - diameter) * (1.0e0 - copper_fraction),
        np.double(poisson_cond),
        np.double(eyoung_copper),
        (cable - diameter) * copper_fraction,
        np.double(poisson_copper),
    )
    modulus[2], poisson[2], length[2] = eyoung_steel, poisson_steel, 2 * turn_steel
    modulus[3], poisson[3], length[3] = eyoung_ins, poisson_ins, 2 * t_ins_eff
    eyoung, _, nu, stiffest = eyoung_t_nested_squares(4, modulus, length, poisson)
    return eyoung, nu, stiffest


@numba.njit(cache=True)
def _lateral_case_correction(
    wp_modulus: float,
    dx_tf_wp: float,
    wp_poisson: float,
    steel_modulus: float,
    dx_side_case: float,
    steel_poisson: float,
) -> tuple[float, float]:
    """Return the effective transverse modulus [Pa] and Poisson ratio."""
    modulus, _, poisson = eyoung_series(
        wp_modulus,
        np.double(dx_tf_wp),
        wp_poisson,
        np.double(steel_modulus),
        2.0e0 * dx_side_case,
        np.double(steel_poisson),
    )
    return modulus, np.double(poisson)


@numba.njit(cache=True)
def _wp_axial_modulus(
    n_members: int,
    eyoung_steel: float,
    poisson_steel: float,
    eyoung_ins: float,
    poisson_ins: float,
    eyoung_copper: float,
    poisson_copper: float,
    eyoung_cond: float,
    poisson_cond: float,
    a_steel: float,
    a_ins: float,
    a_conductor: float,
    a_wp: float,
    copper_fraction: float,
) -> tuple[float, float, float]:
    """Return bare WP axial modulus [Pa], working area [m²], and Poisson ratio."""
    modulus = np.zeros(n_members)
    poisson = np.zeros(n_members)
    area = np.zeros(n_members)
    modulus[0], poisson[0], area[0] = eyoung_steel, poisson_steel, a_steel
    modulus[1], poisson[1], area[1] = eyoung_ins, poisson_ins, a_ins
    modulus[2], poisson[2] = eyoung_copper, poisson_copper
    area[2] = a_conductor * copper_fraction
    modulus[3], poisson[3] = eyoung_cond, poisson_cond
    area[3] = a_conductor * (1.0e0 - copper_fraction)
    modulus[4], poisson[4], area[4] = (
        0e0,
        poisson_steel,
        a_wp - a_conductor - a_ins - a_steel,
    )
    return eyoung_parallel_array(5, modulus, area, poisson)


@numba.njit(cache=True)
def _resistive_wp_axial_modulus(
    eyoung_cond: float,
    poisson_cond: float,
    eyoung_ins: float,
    poisson_ins: float,
    a_wp_eff: float,
    insulation_area: float,
    coolant_fraction: float,
) -> tuple[float, float]:
    """Return the axial modulus [Pa] and Poisson ratio of a cooled resistive layer."""
    eyoung, a_working, nu = eyoung_parallel(
        eyoung_cond,
        (a_wp_eff - insulation_area) * (1.0e0 - coolant_fraction),
        poisson_cond,
        eyoung_ins,
        insulation_area,
        poisson_ins,
    )
    eyoung, _, nu = eyoung_parallel(
        0e0,
        (a_wp_eff - insulation_area) * coolant_fraction,
        poisson_cond,
        eyoung,
        a_working,
        nu,
    )
    return eyoung, nu


@numba.njit(cache=True)
def _cs_transverse_modulus(
    eyoung_steel: float,
    steel_fraction: float,
    poisson_steel: float,
    eyoung_cond_axial: float,
    poisson_cond_axial: float,
) -> tuple[float, float]:
    """Return the transverse CS modulus [Pa] and Poisson ratio of a composite turn."""
    modulus, _, poisson = eyoung_parallel(
        eyoung_steel,
        steel_fraction,
        poisson_steel,
        eyoung_cond_axial,
        1e0 - steel_fraction,
        poisson_cond_axial,
    )
    return modulus, poisson


@numba.njit(cache=True)
def _cs_axial_modulus(
    member_modulus,
    member_poisson,
    member_thickness,
    eyoung_cond,
    poisson_cond,
    t_cond,
    eyoung_steel,
    poisson_steel,
    t_steel,
    eyoung_ins,
    poisson_ins,
    t_ins,
):
    """Return axial modulus [Pa], Poisson ratio and stiffest CS member modulus."""
    modulus = member_modulus.copy()
    poisson = member_poisson.copy()
    thickness = member_thickness.copy()
    modulus[0], poisson[0], thickness[0] = eyoung_cond, poisson_cond, t_cond
    modulus[1], poisson[1], thickness[1] = eyoung_steel, poisson_steel, 2 * t_steel
    modulus[2], poisson[2], thickness[2] = eyoung_ins, poisson_ins, 2 * t_ins
    eyoung, _, nu, stiffest = eyoung_t_nested_squares(3, modulus, thickness, poisson)
    return eyoung, nu, stiffest


@numba.njit(cache=True)
def _cs_turn_area(
    j_cs_flat_top_end: float,
    j_cs_pulse_start: float,
    a_cs_poloidal: float,
    c_pf_coil_turn_peak_input: np.ndarray,
    n_pf_coils_in_group: np.ndarray,
) -> float:
    """Return the CS turn cross-section from the peak current per turn [m²]."""
    curr_oh_max = (
        1.0e-6 * np.maximum(j_cs_flat_top_end, j_cs_pulse_start) * a_cs_poloidal
    )
    n_oh_turns = (
        1.0e6 * curr_oh_max / c_pf_coil_turn_peak_input[sum(n_pf_coils_in_group)]
    )
    return a_cs_poloidal / n_oh_turns


@numba.njit(cache=True)
def _cs_stadium_thicknesses(
    a_cs_turn: float,
    f_dr_dz_cs_turn: float,
    radius_cs_turn_corners: float,
    f_a_cs_turn_steel: float,
) -> tuple[float, float]:
    """Return steel conduit and cable-space thicknesses for a CS turn [m]."""
    # Stadium turn geometry: https://doi.org/10.1016/j.fusengdes.2017.04.052
    dz_cs_turn = (a_cs_turn / f_dr_dz_cs_turn) ** 0.5
    dr_cs_turn = f_dr_dz_cs_turn * dz_cs_turn
    p1 = ((dr_cs_turn - dz_cs_turn) / np.pi) ** 2
    p2 = (
        (dr_cs_turn * dz_cs_turn)
        - (4 - np.pi) * (radius_cs_turn_corners**2)
        - (a_cs_turn * f_a_cs_turn_steel)
    ) / np.pi
    radius_cs_turn_cable_space = -((dr_cs_turn - dz_cs_turn) / np.pi) + np.sqrt(p1 + p2)
    return (dz_cs_turn / 2) - radius_cs_turn_cable_space, radius_cs_turn_cable_space * 2


@numba.njit(cache=True)
def _tf_inside_cs_radius(dr_bore: float, dr_tf_inboard: float, gap: float) -> float:
    """Return the CS layer boundary when TF is inside CS [m]."""
    return dr_bore - dr_tf_inboard - gap


@numba.njit(cache=True)
def _outer_cs_radius(dr_bore: float, dr_cs: float) -> float:
    """Return the outer boundary of a CS inside TF [m]."""
    return dr_bore + dr_cs


def _taper_top(z_plasma_xpoint_upper: float, dztop: float) -> float:
    """Return the taper top elevation [m]."""
    return z_plasma_xpoint_upper + dztop


def _taper_width(r_cp_top: float, half_angle: float) -> float:
    """Return toroidal width at the taper top [m]."""
    return 2.0e0 * r_cp_top * np.sin(half_angle)


def _coolant_channels(
    area_per_coil: float, n_coils: int, radius: float, height: float, thickness: float
) -> tuple[float, float, float, float]:
    """Return coolant area [m²], diameter and length [m], and channel count."""
    acool = area_per_coil * n_coils
    dcool = 2.0e0 * radius
    lcool = 2.0e0 * (height + thickness)
    return acool, dcool, lcool, acool / (np.pi * radius**2)


def _conductor_cooling_radius(
    volume: float, height: float, thickness: float, acool: float, n_channels: float
) -> float:
    """Return the equivalent cooled conductor radius [m]."""
    acpav = 0.5e0 * volume / (height + thickness) + acool
    return (acpav / (np.pi * n_channels)) ** 0.5


def _centerpost_heating(resistive: float, nuclear_mw: float) -> float:
    """Return total centerpost heating power [W]."""
    return resistive + nuclear_mw * 1.0e6


def _coolant_mass_flow(area: float, density: float, speed: float) -> float:
    """Return coolant mass flow [kg/s]."""
    return area * density * speed


def _heating_per_step(power: float, n_steps: int) -> float:
    """Return the heating power in one integration step [W]."""
    return power / n_steps


def _coolant_heat_increment(power: float, mass_flow: float, cp: float) -> float:
    """Return the coolant temperature increase for a heat input [K]."""
    return power / (mass_flow * cp)


def _coolant_exit_speed(mass_flow: float, area: float, density: float) -> float:
    """Return coolant outlet speed [m/s]."""
    return mass_flow / (area * density)


def _coolant_rise(outlet: float, inlet: float) -> float:
    """Return the inlet-to-outlet temperature rise [K]."""
    return outlet - inlet


def _average_coolant_temp(inlet: float, rise: float) -> float:
    """Return mean coolant temperature [K]."""
    return inlet + 0.5e0 * rise


def _coolant_heat_transfer(
    cp: float, mu: float, conductivity: float, reyn: float, diameter: float
) -> tuple[float, float, float]:
    """Return Prandtl, Nusselt, and film heat transfer coefficient [W/(m²·K)]."""
    prndtl = cp * mu / conductivity
    # Dittus-Boelter correlation: exponent 0.4 for a fluid being heated.
    nuselt = 0.023e0 * reyn**0.8e0 * prndtl**0.4e0
    return prndtl, nuselt, nuselt * conductivity / diameter


def _coolant_film_temperature(
    power: float, h: float, radius: float, n_channels: float, length: float, mean: float
) -> tuple[float, float]:
    """Return coolant film temperature difference and average film temperature [K]."""
    dtfilmav = power / (h * 2.0e0 * np.pi * radius * n_channels * length)
    return dtfilmav, mean + dtfilmav


def _average_conductor_rise(
    power: float, volume: float, conductivity: float, ro: float, radius: float
) -> float:
    """Return the average conductor-to-coolant film temperature rise [K]."""
    return (
        (power / volume)
        / (2.0e0 * conductivity * (ro**2 - radius**2))
        * (
            ro**2 * radius**2
            - 0.25e0 * radius**4
            - 0.75e0 * ro**4
            + ro**4 * np.log(ro / radius)
        )
    )


def _peak_conductor_rise(
    power: float, volume: float, conductivity: float, ro: float, radius: float
) -> float:
    """Return the peak conductor-to-coolant film temperature rise [K]."""
    return (
        (power / volume)
        / (2.0e0 * conductivity)
        * ((radius**2 - ro**2) / 2.0e0 + ro**2 * np.log(ro / radius))
    )


def _clamp_conductor_rise(rise: float) -> tuple[float, bool]:
    """Clamp a negative rise to zero and report whether the clamp fired."""
    if rise < 0.0e0:
        return 0.0e0, True
    return rise, False


def _average_centerpost_temperature(
    inlet: float, conductor_rise: float, film_rise: float, coolant_rise: float
) -> float:
    """Return average centerpost conductor temperature [K]."""
    return inlet + conductor_rise + film_rise + 0.5e0 * coolant_rise


def _peak_centerpost_temperature(
    inlet: float, coolant_rise: float, film_rise: float, conductor_rise: float
) -> float:
    """Return peak centerpost temperature [K]."""
    return _peak_film_temperature(inlet, coolant_rise, film_rise) + conductor_rise


def _peak_film_temperature(inlet: float, coolant_rise: float, film_rise: float) -> float:
    """Return peak coolant film temperature [K]."""
    return inlet + coolant_rise + film_rise


def _coolant_friction_factor(diameter: float, reyn: float) -> float:
    """Return coolant friction factor (Olujic, Chemical Engineering, Dec. 1981)."""
    roughrat = 4.6e-5 / diameter
    return (
        1.0e0
        / (
            -2.0e0
            * np.log10(
                roughrat / 3.7e0
                - 5.02e0 / reyn * np.log10(roughrat / 3.7e0 + 14.5e0 / reyn)
            )
        )
        ** 2
    )


def _coolant_pressure_drop(
    fricfac: float, length: float, diameter: float, density: float, speed: float
) -> float:
    """Return coolant pressure drop [Pa]."""
    return fricfac * (length / diameter) * density * 0.5e0 * speed**2


def _coolant_pump_power(
    dpres: float, acool: float, speed: float, efficiency: float
) -> float:
    """Return coolant pump electrical power [W]."""
    return dpres * acool * speed / efficiency


def _coolant_inlet_pressure(tcoolmx: float, margin: float, dpres: float) -> float:
    """Return inlet pressure from the legacy water saturation fit [Pa]."""
    # Keenan, Keyes, Hill, Moore, Steam Tables, Wiley & Sons (1969).
    pcrt = 2.24e7
    tclmx = tcoolmx + margin
    tclmxs = min(tclmx, 374.0e0)
    fc = 0.65e0 - 0.01e0 * tclmxs
    sum_ = (
        -741.9242e0
        - 29.721e0 * fc
        - 11.55286e0 * fc**2
        - 0.8685635e0 * fc**3
        + 0.1094098e0 * fc**4
        + 0.439993e0 * fc**5
        + 0.2520658e0 * fc**6
        + 0.0518684e0 * fc**7
    )
    psat = pcrt * np.exp(0.01e0 / (tclmxs + 273.0e0) * (374.0e0 - tclmxs) * sum_)
    return psat + dpres


@numba.njit(cache=True)
def _d_shape_inductance(
    dr_tf_inboard: float, r_tf_arc: np.ndarray, z_tf_arc: np.ndarray
) -> float:
    """Integrate the unit-current field over both arcs to obtain inductance [H]."""
    x0 = r_tf_arc[1]
    y0 = z_tf_arc[1]
    ind_tf_coil = _inboard_arc_inductance(dr_tf_inboard, r_tf_arc, z_tf_arc, x0, y0)
    return _outboard_arc_inductance(
        dr_tf_inboard, r_tf_arc, z_tf_arc, x0, y0, ind_tf_coil
    )


@numba.njit(cache=True)
def _inboard_arc_inductance(
    thickness: float, r_tf_arc: np.ndarray, z_tf_arc: np.ndarray, x0: float, y0: float
) -> float:
    """Accumulate inboard arc and straight-leg inductance [H]."""
    n_intervals = 100
    ai = r_tf_arc[1] - r_tf_arc[0]
    # Average the upper and lower halves, which may differ for single null.
    bi = (z_tf_arc[1] - z_tf_arc[3]) / 2.0e0 - z_tf_arc[0]
    ao = ai + thickness
    bo = bi + thickness
    dr = ao / n_intervals
    r = x0 - dr / 2.0e0
    ind_tf_coil = 0
    for _ in range(n_intervals):
        b = constants.RMU0 / (2.0e0 * np.pi * r)
        if x0 - r < ai:
            h_bore = y0 + bi * np.sqrt(1 - ((r - x0) / ai) ** 2)
            h_thick = bo * np.sqrt(1 - ((r - x0) / ao) ** 2) - h_bore
        else:
            h_bore = 0.0e0
            h_thick = bo * np.sqrt(1 - ((r - x0) / ao) ** 2) + z_tf_arc[0]
        # Assume B in the coil is half B in the bore; count both halves.
        ind_tf_coil += b * dr * (2.0e0 * h_bore + h_thick)
        r -= dr
    return ind_tf_coil


@numba.njit(cache=True)
def _outboard_arc_inductance(
    thickness: float,
    r_tf_arc: np.ndarray,
    z_tf_arc: np.ndarray,
    x0: float,
    y0: float,
    ind_tf_coil: float,
) -> float:
    """Add the outboard arc contribution to the running inductance [H]."""
    n_intervals = 100
    ai = r_tf_arc[2] - r_tf_arc[1]
    bi = (z_tf_arc[1] - z_tf_arc[3]) / 2.0e0
    ao = ai + thickness
    bo = bi + thickness
    dr = ao / n_intervals
    r = x0 + dr / 2.0e0
    for _ in range(n_intervals):
        b = constants.RMU0 / (2.0e0 * np.pi * r)
        if r - x0 < ai:
            h_bore = y0 + bi * np.sqrt(1 - ((r - x0) / ai) ** 2)
            h_thick = bo * np.sqrt(1 - ((r - x0) / ao) ** 2) - h_bore
        else:
            h_bore = 0.0e0
            h_thick = bo * np.sqrt(1 - ((r - x0) / ao) ** 2)
        ind_tf_coil += b * dr * (2.0e0 * h_bore + h_thick)
        r += dr
    return ind_tf_coil


@numba.njit(cache=True)
def _picture_frame_inductance(
    z_tf_inside_half: float,
    dr_tf_outboard: float,
    r_tf_outboard_mid: float,
    r_tf_inboard_mid: float,
) -> float:
    """Return rectangular-frame self-inductance [H]."""
    return (
        (z_tf_inside_half + dr_tf_outboard)
        * constants.RMU0
        / np.pi
        * np.log(r_tf_outboard_mid / r_tf_inboard_mid)
    )


def _gapped_conductor_radii(
    outer: float, inner: float, insulation: float, gap: float
) -> tuple[float, float]:
    """Return conductor outer and inner radii after insulation and gap [m]."""
    return outer - insulation - gap, inner + insulation + gap


def _insulated_conductor_radii(
    outer: float, inner: float, insulation: float
) -> tuple[float, float]:
    """Return conductor outer and inner radii after insulation [m]."""
    return outer - insulation, inner + insulation


def _conductor_thickness(outer: float, inner: float) -> float:
    """Return radial conductor thickness [m]."""
    return outer - inner


def _centering_force(bpeak: float, current: float, n_coils: int) -> float:
    """Return the inwards radial force per unit length per coil [N/m]."""
    return 0.5e0 * bpeak * current / n_coils


def _outboard_gapped_radius(
    radius: float, plasma_case: float, insulation: float, gap: float
) -> float:
    """Return the inner outboard conductor radius with case and gap [m]."""
    return radius + plasma_case + insulation + gap


def _outboard_insulated_radius(radius: float, insulation: float) -> float:
    """Return the inner outboard conductor radius after insulation [m]."""
    return radius + insulation


def _nonzero_force_radius(radius: float) -> float:
    """Avoid division by zero for coils without a bore."""
    if abs(radius) < np.finfo(float(radius)).eps:
        return 1.0e-9
    return radius


def _magnetic_loading(b_on_axis: float, rmajor: float, current: float) -> float:
    """Return the common magnetic loading operand [T·m·A]."""
    return b_on_axis * rmajor * current


def _total_vertical_force(
    loading: float, n_coils: int, dr: float, outer: float, inner: float, outboard: float
) -> float:
    """Return the total vertical force per coil [N]."""
    return (
        0.5e0
        * loading
        / (n_coils * dr**2)
        * (
            outer**2 * np.log(outer / inner)
            + outboard**2 * np.log((outboard + dr) / outboard)
            + dr**2 * np.log((outboard + dr) / inner)
            - dr * (outer + outboard)
            + 2.0e0
            * dr
            * (
                outer * np.log(inner / outer)
                + outboard * np.log((outboard + dr) / outboard)
            )
        )
    )


def _sliding_joint_forces(
    loading: float,
    n_coils: int,
    dr: float,
    outer: float,
    inner: float,
    r_cp_top: float,
    vforce_tot: float,
) -> tuple[float, float, float]:
    """Return the inboard/outboard forces [N] and inboard force fraction."""
    vforce = (
        0.25e0
        * loading
        / (n_coils * dr**2)
        * (
            2.0e0 * outer**2 * np.log(outer / inner)
            + 2.0e0 * dr**2 * np.log(r_cp_top / inner)
            + 3.0e0 * dr**2
            - 2.0e0 * dr * outer
            + 4.0e0 * dr * outer * np.log(inner / outer)
        )
    )
    vforce_outboard = vforce_tot - vforce
    return vforce, vforce_outboard, vforce / vforce_tot


def _clamped_joint_forces(vforce_tot: float, fraction: float) -> tuple[float, float]:
    """Return the inboard and outboard forces for a prescribed force split [N]."""
    vforce = fraction * vforce_tot
    return vforce, vforce * ((1.0e0 / fraction) - 1.0e0)


def _all_coils_vertical_force(vforce: float, n_coils: int) -> float:
    """Return the inboard vertical force summed over TF coils [N]."""
    return vforce * n_coils


def _d_shape_radial_arc(
    r_inner: float, rmajor: float, rminor: float, r_tf_outboard_in: float
) -> np.ndarray:
    """Return five radial D-shape arc coordinates [m]."""
    arc = np.zeros(5)
    arc[0] = r_inner
    arc[1] = rmajor - 0.2e0 * rminor
    arc[2] = r_tf_outboard_in
    arc[3] = arc[1]
    arc[4] = arc[0]
    return arc


def _d_shape_vertical_arc(z_upper: float, z_tf_inside_half: float) -> np.ndarray:
    """Return five vertical D-shape arc coordinates [m]."""
    arc = np.zeros(5)
    arc[0] = 0.6 * z_upper
    arc[1] = z_upper
    arc[3] = -z_tf_inside_half
    arc[4] = -0.6 * z_tf_inside_half
    return arc


def _single_null_d_shape_vertical_arc(
    z_tf_top: float, dr_tf_inboard: float, z_tf_inside_half: float
) -> np.ndarray:
    """Return vertical arc coordinates for the unequal upper/lower heights [m]."""
    return _d_shape_vertical_arc(z_tf_top - dr_tf_inboard, z_tf_inside_half)


def _flat_top_vertical_arc(
    z_tf_top: float, dr_tf_inboard: float, z_tf_inside_half: float
) -> np.ndarray:
    """Return five vertical arc points for a horizontal upper and lower leg [m]."""
    arc = np.zeros(5)
    arc[0] = z_tf_top - dr_tf_inboard
    arc[1] = z_tf_top - dr_tf_inboard
    arc[3] = -z_tf_inside_half
    arc[4] = -z_tf_inside_half
    return arc


def _picture_frame_radial_arc(r_inner: float, r_outer: float) -> np.ndarray:
    """Return five radial arc coordinates for a rectangular frame [m]."""
    arc = np.zeros(5)
    arc[0] = r_inner
    arc[1] = r_outer
    arc[2] = arc[1]
    arc[3] = arc[1]
    arc[4] = arc[0]
    return arc


def _arc_difference(z_tf_arc: np.ndarray) -> float:
    """Return the length of the straight inboard leg [m]."""
    return z_tf_arc[0] - z_tf_arc[4]


def _flat_top_radial_length(r_tf_arc: np.ndarray) -> float:
    """Return the combined length of the straight radial segments [m]."""
    return 2 * (r_tf_arc[1] - r_tf_arc[0])


def _arc_axes(
    r_tf_arc: np.ndarray, z_tf_arc: np.ndarray, ii: int, thickness: float
) -> tuple[float, float, float, float]:
    """Return inner and centroid semiaxes of one elliptical segment [m]."""
    a = abs(r_tf_arc[ii + 1] - r_tf_arc[ii])
    b = abs(z_tf_arc[ii + 1] - z_tf_arc[ii])
    return a, b, a + 0.5e0 * thickness, b + 0.5e0 * thickness


def _add_quarter_arc(length: float, circumference: float) -> float:
    """Add the length of a quarter ellipse [m]."""
    return length + 0.25e0 * circumference


def _picture_frame_length(
    z_tf_inside_half: float,
    dr_tf_inboard: float,
    r_tf_outboard_mid: float,
    r_tf_inboard_mid: float,
) -> float:
    """Return the ordinary picture-frame coil length [m]."""
    return 2.0e0 * (
        2.0e0 * z_tf_inside_half + dr_tf_inboard + r_tf_outboard_mid - r_tf_inboard_mid
    )


def _centerpost_frame_length(
    z_tf_inside_half: float, z_tf_top: float, r_tf_outboard_mid: float, r_cp_top: float
) -> float:
    """Return the centerpost picture-frame coil length [m]."""
    return z_tf_inside_half + z_tf_top + 2.0e0 * (r_tf_outboard_mid - r_cp_top)


def _peak_field_radius(
    r_tf_inboard_out: float,
    dr_tf_plasma_case: float,
    dx_tf_wp_insulation: float,
    dx_tf_wp_insertion_gap: float,
) -> float:
    """Return the radius of the peak inboard field [m]."""
    return (
        r_tf_inboard_out
        - dr_tf_plasma_case
        - dx_tf_wp_insulation
        - dx_tf_wp_insertion_gap
    )


def _coil_angles(n_tf_coils: int) -> tuple[float, float]:
    """Return the toroidal half-angle [rad] and its tangent."""
    half_angle = np.pi / n_tf_coils
    return half_angle, np.tan(half_angle)


def _circular_case_area(r_tf_inboard_out: float, r_tf_inboard_in: float) -> float:
    """Return the circular inboard case cross-section [m²]."""
    return np.pi * (r_tf_inboard_out**2 - r_tf_inboard_in**2)


def _straight_case_area(
    n_tf_coils: int, half_angle: float, r_tf_inboard_out: float, r_tf_inboard_in: float
) -> float:
    """Return the straight-sided inboard case cross-section [m²]."""
    return (
        n_tf_coils * np.sin(half_angle) * np.cos(half_angle) * r_tf_inboard_out**2
        - np.pi * r_tf_inboard_in**2
    )


def _coil_leg_midplane(
    r_tf_inboard_out: float,
    r_tf_inboard_in: float,
    half_angle: float,
    r_tf_outboard_mid: float,
    dr_tf_outboard: float,
) -> tuple[float, float, float, float, float, float]:
    """Return toroidal width, outer-leg radii, outboard area and midplane widths."""
    dx_tf_inboard_out_toroidal = 2.0e0 * r_tf_inboard_out * np.sin(half_angle)
    r_tf_outboard_in = r_tf_outboard_mid - (dr_tf_outboard * 0.5e0)
    r_tf_outboard_out = r_tf_outboard_mid + (dr_tf_outboard * 0.5e0)
    a_tf_leg_outboard = dx_tf_inboard_out_toroidal * dr_tf_outboard
    dr_tf_full_midplane = r_tf_outboard_out - r_tf_inboard_in
    dr_tf_internal_midplane = r_tf_outboard_in - r_tf_inboard_out
    return (
        dx_tf_inboard_out_toroidal,
        r_tf_outboard_in,
        r_tf_outboard_out,
        a_tf_leg_outboard,
        dr_tf_full_midplane,
        dr_tf_internal_midplane,
    )


def _plasma_case_fraction(f_dr_tf_plasma_case: float, dr_tf_inboard: float) -> float:
    """Return the plasma-facing thickness specified as an inboard fraction [m]."""
    return f_dr_tf_plasma_case * dr_tf_inboard


def _clip_plasma_case(
    dr_tf_plasma_case: float,
    r_tf_inboard_in: float,
    dr_tf_inboard: float,
    n_tf_coils: int,
) -> float:
    """Enforce radial clearance for the winding pack [m]."""
    if dr_tf_plasma_case < (r_tf_inboard_in + dr_tf_inboard) * (
        1 - (np.cos(np.pi / n_tf_coils))
    ):
        return (
            1.0 * (r_tf_inboard_in + dr_tf_inboard) * (1 - (np.cos(np.pi / n_tf_coils)))
        )
    return dr_tf_plasma_case


def _sidewall_case_fraction(
    casths_fraction: float,
    r_tf_inboard_in: float,
    dr_tf_nose_case: float,
    n_tf_coils: int,
) -> float:
    """Return the sidewall thickness specified as a fraction [m]."""
    return (
        casths_fraction
        * (r_tf_inboard_in + dr_tf_nose_case)
        * np.tan(np.pi / n_tf_coils)
    )


def _he_density(temp: float) -> float:
    """Fit helium density [kg/m³] at 100 bar for temperature in K."""
    # Third-order fit, linear interpolation, and second-order fit.
    if temp < 29.5e0:
        return (
            217.753831e0
            - 1.66564525e0 * temp
            - 0.160654724e0 * temp**2
            + 0.00339003258e0 * temp**3
        )
    if temp < 30.5e0:
        return 231.40661479377616e0 - 3.917589985552496e0 * temp
    return 212.485251e0 - 4.18059786e0 * temp + 0.0289632937e0 * temp**2


def _he_cp(temp: float) -> float:
    """Fit helium specific heat [J/(kg·K)] at 100 bar for temperature in K."""
    # Third-order fit, linear interpolation, and linear fit in [30-60] K.
    if temp < 29.5e0:
        cp = (
            -0.834218557e0
            + 0.637079569e0 * temp
            - 0.0208839696e0 * temp**2
            + 0.000233433748e0 * temp**3
        )
    elif temp < 30.5e0:
        cp = 4.924018467550791e0 + 0.028953709588498633e0 * temp
    else:
        cp = 6.11883125e0 - 0.01022048e0 * temp
    return cp * 1.0e3


def _he_visco(temp: float) -> float:
    """Fit helium viscosity [Pa·s] at 100 bar for temperature in K."""
    # Fourth-order exponential fit in [4-25] K.
    if temp < 22.5e0:
        return np.exp(
            -9.19688182e0
            - 4.83007225e-1 * temp
            + 3.47720002e-2 * temp**2
            - 1.17501538e-3 * temp**3
            + 1.54218249e-5 * temp**4
        )
    # Linear interpolation followed by the linear fit in [25-60] K.
    if temp < 27.5e0:
        return 6.708587487790973e-6 + 5.776427353055518e-9 * temp
    return 5.41565319e-6 + 5.279222e-8 * temp


def _he_th_cond(temp: float) -> float:
    """Fit helium thermal conductivity [W/(m·K)] at 100 bar."""
    if temp < 24.0e0:
        return (
            -7.56066334e-3
            + 1.62626819e-2 * temp
            - 1.3633619e-3 * temp**2
            + 4.84227752e-5 * temp**3
            - 6.31264281e-7 * temp**4
        )
    if temp < 25.0e0:
        return 0.05858194642349288e0 - 5.706361831471496e-5 * temp
    if temp < 50.0e0:
        return (
            0.0731268577e0
            - 0.0013826223e0 * temp
            + 3.55551245e-5 * temp**2
            - 2.32185411e-7 * temp**3
        )
    if temp < 51.0e0:
        return 4.450475632499988e-2 + 3.871124250000024e-4 * temp
    return 0.04235676e0 + 0.00042923e0 * temp


def _al_th_cond(temp: float) -> float:
    """Fit aluminium thermal conductivity [W/(m·K)] for temperature in K."""
    # Third-order fit in [15-60] K and interpolation up to 70 K.
    if temp < 60.0e0:
        return (
            16332.2073e0
            - 776.91775e0 * temp
            + 13.405688e0 * temp**2
            - 8.01e-02 * temp**3
        )
    if temp < 70.0e0:
        return 1587.9108966527328e0 - 15.19819661087886e0 * temp
    # Second-order fit in [70-150] K, then constant at the fit's upper limit.
    if temp < 150.0e0:
        return 1782.77406e0 - 24.7778504e0 * temp + 9.70842050e-2 * temp**2
    return 250.4911087866094e0


def _tf_current(
    n_tf_coils: int,
    b_plasma_toroidal_on_axis: float,
    rmajor: float,
    r_b_tf_inboard_peak: float,
    a_tf_inboard_total: float,
) -> tuple[float, float, float, float]:
    """Return inboard field [T], total and per-coil current [A], and density [A/m²]."""
    b_tf_inboard_peak_symmetric = (
        b_plasma_toroidal_on_axis * rmajor / r_b_tf_inboard_peak
    )
    c_tf_total = (
        b_tf_inboard_peak_symmetric * r_b_tf_inboard_peak * (2 * np.pi / constants.RMU0)
    )
    c_tf_coil = c_tf_total / n_tf_coils
    j_tf_coil_full_area = c_tf_total / a_tf_inboard_total
    return b_tf_inboard_peak_symmetric, c_tf_total, c_tf_coil, j_tf_coil_full_area


def _tf_stored_magnetic_energy(
    ind_tf_coil: float, c_tf_total: float, n_tf_coils: int
) -> tuple[float, float, float]:
    """Return total energy [J, GJ] and energy per coil [J]."""
    e_tf_magnetic_stored_total = 0.5 * ind_tf_coil * c_tf_total**2
    e_tf_magnetic_stored_total_gj = e_tf_magnetic_stored_total * 1.0e-9
    e_tf_coil_magnetic_stored = e_tf_magnetic_stored_total / n_tf_coils
    return (
        e_tf_magnetic_stored_total,
        e_tf_magnetic_stored_total_gj,
        e_tf_coil_magnetic_stored,
    )


def _circumference(aaa: float, bbb: float) -> float:
    """Approximate the ellipse circumference from its semiaxes [m]."""
    hh = (aaa - bbb) ** 2 / (aaa + bbb) ** 2
    return (
        np.pi
        * (aaa + bbb)
        * (1.0e0 + (3.0e0 * hh) / (10.0e0 + np.sqrt(4.0e0 - 3.0e0 * hh)))
    )


def _inboard_case_width(
    r_tf_inboard_out: float,
    rad_tf_coil_inboard_toroidal_half: float,
    r_tf_inboard_in: float,
    tan_theta_coil: float,
) -> float:
    """Return the toroidal width between the case corners [m]."""
    return r_tf_inboard_out * np.sin(rad_tf_coil_inboard_toroidal_half) - (
        r_tf_inboard_in * tan_theta_coil
    )


def _inboard_case_corner(r_tf_inboard_in: float, tan_theta_coil: float) -> float:
    """Return the corner coordinate at the inner radius [m]."""
    return r_tf_inboard_in * tan_theta_coil


def _outboard_case_corner(tfocrn: float, wbtf: float) -> float:
    """Return the opposite corner coordinate [m]."""
    return tfocrn + wbtf


def _tf_cryo_area(
    len_tf_coil: float, r_tf_inboard_mid: float, r_tf_outboard_mid: float
) -> float:
    """Return the area of both toroidal surfaces covering the TF coils [m²]."""
    return (
        2.0e0
        * len_tf_coil
        * 2.0
        * np.pi
        * 0.5e0
        * (r_tf_inboard_mid + r_tf_outboard_mid)
    )


@numba.njit(cache=True)
def eyoung_parallel(
    eyoung_j_1, a_1, poisson_j_perp_1, eyoung_j_2, a_2, poisson_j_perp_2
):
    """
    See Issue #1205 for derivation PDF
    This subroutine gives the smeared elastic properties of two
    members that are carrying a force in parallel with each other.
    The force goes in direction j.
    Members 1 and 2 are the individual members to be smeared.
    Member 3 is the effective smeared member (output).
    This is pretty easy because the smeared properties are simply
    the average weighted by the cross-sectional areas perpendicular
    to j.
    The assumption is that the strains in j are equal.
    If you're dealing with anisotropy, please pay attention to the
    fact that the specific Young's Modulus used here is that in
    the j direction, and the specific Poisson's ratio used here is
    that between the j and transverse directions in that order.
    (transverse strain / j strain, under j stress)
    The smeared Poisson's ratio is computed assuming the transverse
    dynamics are isotropic, and that the two members are free to
    shrink/expand under Poisson effects without interference from
    each other. This may not be true of your case.

    To build up a composite smeared member of any number of
    individual members, you can pass the same properties for
    members 2 and 3, and call it successively, using the properties
    of each member as the first triplet of arguments. This way, the
    last triplet acts as a "working sum":
    call eyoung_parallel(triplet1, triplet2, tripletOUT)
    call eyoung_parallel(triplet3, tripletOUT, tripletOUT)
    call eyoung_parallel(triplet4, tripletOUT, tripletOUT)
    . etc.
    So that tripletOUT would eventually have the smeared properties
    of the total composite member.

    Parameters
    ----------
    eyoung_j_1 :

    a_1 :

    poisson_j_perp_1 :

    eyoung_j_2 :

    a_2 :

    poisson_j_perp_2 :

    """
    # Both members have zero area (e.g. no steel conduit): nothing to composite
    if a_1 + a_2 == 0:
        return 0.0, 0.0, 0.0

    poisson_j_perp_3 = (poisson_j_perp_1 * a_1 + poisson_j_perp_2 * a_2) / (a_1 + a_2)
    eyoung_j_3 = (eyoung_j_1 * a_1 + eyoung_j_2 * a_2) / (a_1 + a_2)
    a_3 = a_1 + a_2

    return eyoung_j_3, a_3, poisson_j_perp_3


@numba.njit(cache=True, error_model="numpy")
def extended_plane_strain(
    nu_t, nu_zt, ey_t, ey_z, rad, d_curr, v_force, nlayers, n_radial_array, i_tf_bucking
):
    """
    There is a writeup of the derivation of this model on the gitlab server.
    https://git.ccfe.ac.uk/process/process/-/issues/1414
    This surboutine estimates the radial displacement, stresses, and strains of
    the inboard midplane of the TF. It assumes that structures are axisymmetric
    and long in the axial (z) direction, the "axisymmetric extended plane strain"
    problem. The TF is assumed to be constructed from some number of layers,
    within which materials properties and current densities are uniform.
    The 1D radially-resolved solution is reduced to a 0D matrix inversion problem
    using analytic solutions to Lame's thick cylinder problem. Materials may be
    transverse-isotropic in Young's modulus and Poisson's ratio. The consraints
    are: Either zero radial stress or zero radial displacement at the inner
    surface (depending on whether the inner radius is zero), zero radial stress
    at the outer surface, total axial force (tension) is equal to the input,
    and optionally the axial force of an inner subset of cylinders is zero (slip
    conditions between the inner and outer subset). The matrix inversion / linear
    solve is always 4x4, no matter how many layers there are.
    The problem is formulated around a solution vector (A,B,eps_z,1.0,eps_z_slip)
    where A and B are the parameters in Lame's solution where u = A*r + B/r, u
    is the radial displacement. eps_z is the axial strain on the outer, force-
    carrying layers. eps_z_slip is the axial strain on the inner, non-force-
    carrying layers (optionally). The solution vector is A,B at the outermost
    radius, and is transformed via matrix multiplication into those A,B
    values at other radii. The constraints are inner products with this vector,
    and so when stacked form a matrix to invert.

    Parameters
    ----------
    nu_t :

    nu_zt :

    ey_t :

    ey_z :

    rad :

    d_curr :

    v_force :

    nlayers :

    n_radial_array :

    i_tf_bucking :
        Resolved winding-pack layer index. The legacy argument name is retained
        for keyword callers; only its numerical value is used here.

    """
    # outputs
    sigr = np.zeros((n_radial_array * nlayers,))
    # Stress distribution in the radial direction (r) [Pa]

    sigt = np.zeros((n_radial_array * nlayers,))
    # Stress distribution in the toroidal direction (t) [Pa]

    sigz = np.zeros((n_radial_array * nlayers,))
    # Stress distribution in the vertical direction (z)

    str_r = np.zeros((n_radial_array * nlayers,))
    # Strain distribution in the radial direction (r)

    str_t = np.zeros((n_radial_array * nlayers,))
    # Strain distribution in the toroidal direction (t)

    str_z = np.zeros((n_radial_array * nlayers,))
    # Uniform strain in the vertical direction (z)

    r_deflect = np.zeros((n_radial_array * nlayers,))
    # Radial displacement radial distribution [m]

    rradius = np.zeros((n_radial_array * nlayers,))
    # Radius array [m]

    # local arrays
    # Stiffness form of compliance tensor
    nu_tz = np.zeros((nlayers,))
    # Transverse-axial Poisson's ratio
    # (ratio of axial strain to transverse strain upon transverse stress)
    ey_bar_z = np.zeros((nlayers,))
    # Axial effective Young's modulus (zero cross-strains, not stresses) [Pa]
    ey_bar_t = np.zeros((nlayers,))
    # Transverse effective Young's modulus [Pa]
    nu_bar_t = np.zeros((nlayers,))
    # Transverse effective Poisson's ratio
    nu_bar_tz = np.zeros((nlayers,))
    # Transverse-axial effective Poisson's ratio
    nu_bar_zt = np.zeros((nlayers,))
    # Axial-transverse effective Poisson's ratio

    # Lorentz force parameters
    currents = np.zeros((nlayers,))
    # Currents in each layer [A]
    currents_enclosed = np.zeros((nlayers,))
    # Currents enclosed by inner radius of each layer [A]
    f_lin_fac = np.zeros((nlayers,))
    # Factor that multiplies r linearly in the force density
    f_rec_fac = np.zeros((nlayers,))
    # Factor that multiplies r reciprocally in the force density
    f_int_a = np.zeros((nlayers,))
    # Force density integral that adds to Lame parameter A
    f_int_b = np.zeros((nlayers,))
    # Force density integral that adds to Lame parameter B

    # Layer transfer matrices
    m_int = np.zeros((5, 5, nlayers))
    # Matrix that transforms the Lame parmeter vector from the
    # outer radius to the inner radius of each layer
    m_ext = np.zeros((5, 5, nlayers))
    # Matrix that transforms the Lame parmeter vector from the
    # inner radius of one layer to the outer radius of the
    # next inner.
    m_tot = np.zeros((5, 5, nlayers))
    # Matrix that transforms the Lame parmeter vector from the
    # outer radius of the outer layer to the inner radius of
    # each.

    # Axial force inner product
    v_force_row = np.zeros((1, 5))
    # Row vector (matrix multiplication is inner product) to
    # obtain the axial force from the force-carrying layers
    v_force_row_slip = np.zeros((1, 5))
    # Row vector (matrix multiplication is inner product) to
    # obtain the axial force inner slip layers (no net force)
    rad_row_helper = np.zeros((1, 5))
    # A helper variable to store [radius, 1, 0, 0, 0] in row

    # Boundary condition matrix
    m_bc = np.zeros((4, 5))
    # Boundary condition matrix. Multiply this with the
    # outermost solution vector, (A,B,eps_z,1.0,eps_z_slip),
    # to obtain a zero vector.
    m_toinv = np.zeros((4, 4))
    # Matrix to invert to get the solution
    RHS_vec = np.zeros((4,))
    # Right-hand-side vector to divide m_toinv
    a_vec_solution = np.zeros((5,))
    # Solution vector, Lame parameters at outer radius, strain
    # of force-carrying layers, and strain of slip layers
    # (A,B,eps_z,1,eps_z_slip)

    # Constructing the solution everywhere
    a_vec_layer = np.zeros((5,))
    # Lame parameters and strains vector at outer radius
    # of each layer

    # The stress calculation differential equations is analytically sloved
    # The final solution is given by the layer boundary conditions on
    # radial stress and displacement between layers solved
    # The problem is set as aa.cc = bb, cc being the constant we search

    # Inner slip layers parameters
    # Section 15 in the writeup
    # Innermost layer that takes axial force. Layers inner of this
    # have zero net axial force, to include CS decoupling.
    # This configuration JUST HAPPENS to work out because of
    # the layer order assembled by the calling adapter; if that changes,
    # will need a switch here.
    nonslip_layer = i_tf_bucking

    nonslip_layer = max(nonslip_layer, 1)

    # Stiffness tensor factors
    # Section 3 in the writeup
    # With Section 12 anisotropic materials properties
    # ***
    # Dependent Poisson's ratio: nu-transverse-axial
    # from nu-axial-transverse and the Young's moduli
    nu_tz[:] = nu_zt * ey_t / ey_z

    # Effective Young's Moduli and Poisson's ratios
    # holding strain, not stress, cross-terms constant
    ey_bar_z[:] = ey_z * (1 - nu_t) / (1 - nu_t - 2 * nu_tz * nu_zt)
    ey_bar_t[:] = (
        ey_t * (1 - nu_tz * nu_zt) / (1 - nu_t - 2 * nu_tz * nu_zt) / (1 + nu_t)
    )

    nu_bar_t[:] = (nu_t + nu_tz * nu_zt) / (1 - nu_tz * nu_zt)
    nu_bar_tz[:] = nu_tz / (1 - nu_t)
    nu_bar_zt[:] = nu_zt * (1 + nu_t) / (1 - nu_tz * nu_zt)

    # Lorentz force parameters
    # Section 13 in the writeup
    # ***
    # Currents in each layer [A]
    currents[:] = np.pi * d_curr * (rad[1 : nlayers + 1] ** 2 - rad[:nlayers] ** 2)
    # Currents enclosed by inner radius of each layer [A]
    currents_enclosed[0] = 0.0e0

    for ii in range(1, nlayers):
        currents_enclosed[ii] = currents_enclosed[ii - 1] + currents[ii - 1]
    # Factor that multiplies r linearly in the force density
    f_lin_fac[:] = constants.RMU0 / 2.0e0 * d_curr**2
    # Factor that multiplies r reciprocally in the force density
    f_rec_fac[:] = (
        constants.RMU0
        / 2.0e0
        * (d_curr * currents_enclosed / np.pi - d_curr**2 * rad[:nlayers] ** 2)
    )
    # Force density integral that adds to Lame parameter A
    f_int_a[:] = 0.5e0 * f_lin_fac * (
        rad[1 : nlayers + 1] ** 2 - rad[:nlayers] ** 2
    ) + f_rec_fac * np.log(rad[1 : nlayers + 1] / rad[:nlayers])
    if f_rec_fac[0] == 0e0:  # noqa: RUF069
        f_int_a[0] = 0.5e0 * f_lin_fac[0] * (rad[1] ** 2 - rad[0] ** 2)

    # Force density integral that adds to Lame parameter B
    f_int_b[:] = 0.25e0 * f_lin_fac * (
        rad[1 : nlayers + 1] ** 4 - rad[:nlayers] ** 4
    ) + 0.5e0 * f_rec_fac * (rad[1 : nlayers + 1] ** 2 - rad[:nlayers] ** 2)

    # Transformation matrix from outer to inner Lame parameters
    # Section 5 in the writeup
    # With Section 12 anisotropic materials properties
    # ***
    # m_int[kk] multiplies Lame parameter vector of layer kk (A,B,eps_z,1.0,eps_z_slip)
    # and transforms the values at the outer radius to the values at the inner radius
    for kk in range(nlayers):
        m_int[0, 0, kk] = 1.0e0
        m_int[1, 1, kk] = 1.0e0
        m_int[2, 2, kk] = 1.0e0
        m_int[3, 3, kk] = 1.0e0
        m_int[4, 4, kk] = 1.0e0

        m_int[0, 3, kk] = -0.5e0 / ey_bar_t[kk] * f_int_a[kk]
        m_int[1, 3, kk] = 0.5e0 / ey_bar_t[kk] * f_int_b[kk]

    # Transformation matrix between layers
    # Section 6 in the writeup
    # With Section 12 anisotropic materials properties
    # With Section 15 inner slip-decoupled layers
    # ***
    # m_ext[kk] multiplies Lame parameter vector of layer kk (A,B,eps_z,1.0,eps_z_slip)
    # and transforms the values at the inner radius to the values at the outer radius
    # of layer kk-1
    for kk in range(1, nonslip_layer - 1):
        ey_fac = ey_bar_t[kk] / ey_bar_t[kk - 1]
        m_ext[0, 2, kk] = 0.0e0
        m_ext[0, 4, kk] = 0.5e0 * (ey_fac * nu_bar_zt[kk] - nu_bar_zt[kk - 1])

    if nonslip_layer > 1:
        ey_fac = ey_bar_t[nonslip_layer - 1] / ey_bar_t[nonslip_layer - 2]
        m_ext[0, 2, nonslip_layer - 1] = 0.5e0 * ey_fac * nu_bar_zt[nonslip_layer - 1]
        m_ext[0, 4, nonslip_layer - 1] = 0.5e0 * (-nu_bar_zt[nonslip_layer - 2])

    for kk in range(nonslip_layer, nlayers):
        ey_fac = ey_bar_t[kk] / ey_bar_t[kk - 1]
        m_ext[0, 2, kk] = 0.5e0 * (ey_fac * nu_bar_zt[kk] - nu_bar_zt[kk - 1])
        m_ext[0, 4, kk] = 0.0e0

    for kk in range(1, nlayers):
        ey_fac = ey_bar_t[kk] / ey_bar_t[kk - 1]
        m_ext[0, 0, kk] = 0.5e0 * (ey_fac * (1 + nu_bar_t[kk]) + 1 - nu_bar_t[kk - 1])
        if rad[kk] > 0e0:
            m_ext[0, 1, kk] = (
                0.5e0
                / rad[kk] ** 2
                * (1 - nu_bar_t[kk - 1] - ey_fac * (1 - nu_bar_t[kk]))
            )

        m_ext[1, 0, kk] = rad[kk] ** 2 * (1 - m_ext[0, 0, kk])
        m_ext[1, 1, kk] = 1 - rad[kk] ** 2 * m_ext[0, 1, kk]
        m_ext[1, 2, kk] = -(rad[kk] ** 2) * m_ext[0, 2, kk]
        m_ext[1, 4, kk] = -(rad[kk] ** 2) * m_ext[0, 4, kk]
        m_ext[2, 2, kk] = 1.0e0
        m_ext[3, 3, kk] = 1.0e0
        m_ext[4, 4, kk] = 1.0e0

    # Total transformation matrix, from Lame parmeters at outside to
    # Lame parameters at inside of each layer
    # Section 7 in the writeup
    # ***
    m_tot[:, :, nlayers - 1] = m_int[:, :, nlayers - 1]

    for kk in range(nlayers - 2, -1, -1):
        m_tot[:, :, kk] = np.ascontiguousarray(m_int[:, :, kk]) @ (
            np.ascontiguousarray(m_ext[:, :, kk + 1])
            @ np.ascontiguousarray(m_tot[:, :, kk + 1])
        )

    # Axial force inner product. Dot-product this with the
    # outermost solution vector, (A,B,eps_z,1.0,eps_z_slip),
    # to obtain the axial force.
    # Section 8 in the writeup
    # ***
    # Axial stiffness products
    ey_bar_z_area = np.pi * sum(
        ey_bar_z[nonslip_layer - 1 : nlayers]
        * (rad[nonslip_layer : nlayers + 1] ** 2 - rad[nonslip_layer - 1 : nlayers] ** 2)
    )
    ey_bar_z_area_slip = np.pi * sum(
        ey_bar_z[: nonslip_layer - 1]
        * (rad[1:nonslip_layer] ** 2 - rad[: nonslip_layer - 1] ** 2)
    )

    # Axial stiffness inner product, for layers which carry axial force
    rad_row_helper[0, :] = [rad[nlayers] ** 2, 1e0, 0e0, 0e0, 0e0]
    v_force_row[:, :] = (
        2e0 * np.pi * ey_bar_z[nlayers - 1] * nu_bar_tz[nlayers - 1] * rad_row_helper
    )
    rad_row_helper[0, :] = [rad[nonslip_layer - 1] ** 2, 1e0, 0e0, 0e0, 0e0]
    v_force_row[:, :] = v_force_row - 2e0 * np.pi * ey_bar_z[
        nonslip_layer - 1
    ] * nu_bar_tz[nonslip_layer - 1] * (
        rad_row_helper @ np.ascontiguousarray(m_tot[:, :, nonslip_layer - 1])
    )
    for kk in range(nonslip_layer, nlayers):
        rad_row_helper[0, :] = [rad[kk] ** 2, 1e0, 0e0, 0e0, 0e0]
        v_force_row[:, :] = v_force_row + 2e0 * np.pi * (
            ey_bar_z[kk - 1] * nu_bar_tz[kk - 1] - ey_bar_z[kk] * nu_bar_tz[kk]
        ) * (rad_row_helper @ np.ascontiguousarray(m_tot[:, :, kk]))

    # Include the effect of axial stiffness
    v_force_row[0, 2] += ey_bar_z_area

    # Axial stiffness inner product, for layers which DON'T carry force
    if nonslip_layer > 1:
        rad_row_helper[0, :] = [rad[nonslip_layer - 1] ** 2, 1e0, 0e0, 0e0, 0e0]
        v_force_row_slip[:, :] = (
            2e0
            * np.pi
            * ey_bar_z[nonslip_layer - 2]
            * nu_bar_tz[nonslip_layer - 2]
            * (rad_row_helper @ np.ascontiguousarray(m_tot[:, :, nonslip_layer - 1]))
        )
        rad_row_helper[0, :] = [rad[0] ** 2, 1e0, 0e0, 0e0, 0e0]
        v_force_row_slip[:, :] -= (
            2e0
            * np.pi
            * ey_bar_z[0]
            * nu_bar_tz[0]
            * (rad_row_helper @ np.ascontiguousarray(m_tot[:, :, 0]))
        )
        for kk in range(1, nonslip_layer - 1):
            rad_row_helper[0, :] = [rad[kk] ** 2, 1e0, 0e0, 0e0, 0e0]
            v_force_row_slip[:, :] += (
                2e0
                * np.pi
                * (ey_bar_z[kk - 1] * nu_bar_tz[kk - 1] - ey_bar_z[kk] * nu_bar_tz[kk])
                * (rad_row_helper @ np.ascontiguousarray(m_tot[:, :, kk]))
            )
        # Include the effect of axial stiffness
        v_force_row_slip[0, 4] += ey_bar_z_area_slip
    else:
        # If there's no inner slip layer, still need a finite 5th
        # element to ensure no singular matrix
        v_force_row_slip[0, :] = [0e0, 0e0, 0e0, 0e0, 1e0]

    # Boundary condition matrix. Multiply this with the
    # outermost solution vector, (A,B,eps_z,1.0,eps_z_slip),
    # to obtain a zero vector.
    # Solved to get the Lame parameters.
    # Section 9 in the writeup
    # ***
    # Outer boundary condition row, zero radial stress
    m_bc[0, :] = [
        (1e0 + nu_bar_t[nlayers - 1]) * rad[nlayers] ** 2,
        -1e0 + nu_bar_t[nlayers - 1],
        nu_bar_zt[nlayers - 1] * rad[nlayers] ** 2,
        0e0,
        0e0,
    ]
    # Inner boundary condition row, zero radial stress
    # or zero displacement if rad(1)=0
    if nonslip_layer > 1:
        m_bc[1, :] = [
            (1e0 + nu_bar_t[0]) * rad[0] ** 2,
            -1e0 + nu_bar_t[0],
            0e0,
            0e0,
            nu_bar_zt[0] * rad[0] ** 2,
        ]
    else:
        m_bc[1, :] = [
            (1e0 + nu_bar_t[0]) * rad[0] ** 2,
            -1e0 + nu_bar_t[0],
            nu_bar_zt[0] * rad[0] ** 2,
            0e0,
            0e0,
        ]

    m_bc[1, :] = np.ascontiguousarray(m_bc[1, :]) @ np.ascontiguousarray(m_tot[:, :, 0])
    # Axial force boundary condition
    m_bc[2, :] = v_force_row[0, :]
    m_bc[2, 3] -= v_force
    # Axial force boundary condition of slip layers
    m_bc[3, :] = v_force_row_slip[0, :]

    # The solution, the outermost Lame parameters A,B
    # and the axial strains of the force-carrying and
    # slip layers eps_z and eps_z_slip.
    # Section 10 in the writeup
    # ***
    m_toinv[:, :3] = m_bc[:, :3]
    m_toinv[:, 3] = m_bc[:, 4]
    RHS_vec[:] = -m_bc[:, 3]

    a_vec_solution[:4] = np.linalg.solve(m_toinv, RHS_vec)

    a_vec_solution[4] = a_vec_solution[3]
    a_vec_solution[3] = 1

    # Radial/toroidal/vertical stress radial distribution
    # ------
    # Radial displacement, stress and strain distributions

    a_vec_layer[:] = a_vec_solution[:]
    for ii in range(nlayers - 1, -1, -1):
        a_layer = a_vec_layer[0]
        b_layer = a_vec_layer[1]

        dradius = (rad[ii + 1] - rad[ii]) / (n_radial_array - 1)

        for jj in range(ii * n_radial_array, (ii + 1) * n_radial_array):
            rradius[jj] = rad[ii] + dradius * (jj - (n_radial_array * ii))

            f_int_a_plot = 0.5e0 * f_lin_fac[ii] * (
                rad[ii + 1] ** 2 - rradius[jj] ** 2
            ) + f_rec_fac[ii] * np.log(rad[ii + 1] / (rradius[jj]))
            f_int_b_plot = 0.25e0 * f_lin_fac[ii] * (
                rad[ii + 1] ** 4 - rradius[jj] ** 4
            ) + 0.5e0 * f_rec_fac[ii] * (rad[ii + 1] ** 2 - rradius[jj] ** 2)
            a_plot = a_layer - 0.5e0 / ey_bar_t[ii] * f_int_a_plot
            b_plot = b_layer + 0.5e0 / ey_bar_t[ii] * f_int_b_plot

            # Radial displacement
            r_deflect[jj] = a_plot * rradius[jj] + b_plot / rradius[jj]

            # Radial strain
            str_r[jj] = a_plot - b_plot / rradius[jj] ** 2
            # Azimuthal strain
            str_t[jj] = a_plot + b_plot / rradius[jj] ** 2
            # Axial strain
            if ii < nonslip_layer - 1:
                str_z[jj] = a_vec_solution[4]
            else:
                str_z[jj] = a_vec_solution[2]

            # Radial stress
            sigr[jj] = ey_bar_t[ii] * (
                str_r[jj] + (nu_bar_t[ii] * str_t[jj]) + (nu_bar_zt[ii] * str_z[jj])
            )
            # Aximuthal stress
            sigt[jj] = ey_bar_t[ii] * (
                str_t[jj] + (nu_bar_t[ii] * str_r[jj]) + (nu_bar_zt[ii] * str_z[jj])
            )
            # Axial stress
            sigz[jj] = ey_bar_z[ii] * (
                str_z[jj] + (nu_bar_tz[ii] * (str_r[jj] + str_t[jj]))
            )

        a_vec_layer = np.ascontiguousarray(m_tot[:, :, ii]) @ a_vec_solution
        a_vec_layer = np.ascontiguousarray(m_ext[:, :, ii]) @ a_vec_layer
    # ------

    return rradius, sigr, sigt, sigz, str_r, str_t, str_z, r_deflect


@numba.njit(cache=True)
def plane_stress(nu, rad, ey, j, nlayers, n_radial_array):
    """Calculates the stresses in a superconductor TF coil
    inboard leg at the midplane using the plain stress approximation

    This routine calculates the stresses in a superconductor TF coil
    inboard leg at midplane.
    <P>A 2 layer plane stress model developed by CCFE is used. The first layer
    is the steel case inboard of the winding pack, and the second
    layer is the winding pack itself.
    PROCESS Superconducting TF Coil Model, J. Morris, CCFE, 1st May 2014

    Parameters
    ----------
    nu :

    rad :

    ey :

    j :

    nlayers :

    n_radial_array :

    """
    alpha = np.zeros((nlayers,))
    beta = np.zeros((nlayers,))
    # Lorentz body force parametres

    area = np.zeros((nlayers,))
    # Layer area

    aa = np.zeros((2 * nlayers, 2 * nlayers))
    # Matrix encoding the integration constant cc coeficients

    bb = np.zeros((2 * nlayers,))
    # Vector encoding the alpha/beta (lorentz forces) contribution

    cc = np.zeros((2 * nlayers,))
    c1 = np.zeros((nlayers,))
    c2 = np.zeros((nlayers,))
    # Integration constants vector (solution)

    rradius = np.zeros((nlayers * n_radial_array,))
    # Radius array [m]

    sigr = np.zeros((nlayers * n_radial_array,))
    # Radial stress radial distribution [Pa]

    sigt = np.zeros((nlayers * n_radial_array,))
    # Toroidal stress radial distribution [Pa]

    r_deflect = np.zeros((nlayers * n_radial_array,))
    # Radial deflection (displacement) radial distribution [m]

    kk = ey / (1 - nu**2)

    # Lorentz forces parameterisation coeficients (array equation)
    alpha = 0.5e0 * constants.RMU0 * j**2 / kk

    inner_layer_curr = 0.0e0
    for ii in range(nlayers):
        beta[ii] = (
            0.5e0
            * constants.RMU0
            * j[ii]
            * (inner_layer_curr - np.pi * j[ii] * rad[ii] ** 2)
            / (np.pi * kk[ii])
        )

        # Layer area
        area[ii] = np.pi * (rad[ii + 1] ** 2 - rad[ii] ** 2)

        # Total current carried by the inners layers
        inner_layer_curr += area[ii] * j[ii]
    # ***

    # Null radial stress at R(1)
    aa[0, 0] = kk[0] * (1.0e0 + nu[0])
    aa[0, 1] = -kk[0] * (1.0e0 - nu[0]) / (rad[0] ** 2)

    # Inter-layer boundary conditions
    if nlayers != 1:
        for ii in range(nlayers - 1):
            # Continuous radial normal stress at R(ii+1)
            aa[2 * ii + 1, 2 * ii] = kk[ii] * (1.0e0 + nu[ii])
            aa[2 * ii + 1, 2 * ii + 1] = -kk[ii] * (1.0e0 - nu[ii]) / rad[ii + 1] ** 2
            aa[2 * ii + 1, 2 * ii + 2] = -kk[ii + 1] * (1.0e0 + nu[ii + 1])
            aa[2 * ii + 1, 2 * ii + 3] = (
                kk[ii + 1] * (1.0e0 - nu[ii + 1]) / rad[ii + 1] ** 2
            )

            # Continuous displacement at R(ii+1)
            aa[2 * ii + 2, 2 * ii] = rad[ii + 1]
            aa[2 * ii + 2, 2 * ii + 1] = 1.0e0 / rad[ii + 1]
            aa[2 * ii + 2, 2 * ii + 2] = -rad[ii + 1]
            aa[2 * ii + 2, 2 * ii + 3] = -1.0e0 / rad[ii + 1]

    # Radial stress = 0
    aa[2 * (nlayers - 1) + 1, 2 * (nlayers - 1)] = kk[nlayers - 1] * (
        1.0e0 + nu[nlayers - 1]
    )
    aa[2 * (nlayers - 1) + 1, 2 * (nlayers - 1) + 1] = (
        -kk[nlayers - 1] * (1.0e0 - nu[nlayers - 1]) / rad[nlayers] ** 2
    )
    # ***

    # Right hand side vector bb
    # ***
    # Null radial stress at R(1)
    bb[0] = -kk[0] * (
        0.125e0 * alpha[0] * (3.0e0 + nu[0]) * rad[0] ** 2
        + 0.5e0 * beta[0] * (1.0e0 + (1.0e0 + nu[0]) * np.log(rad[0]))
    )

    # Inter-layer boundary conditions
    if nlayers != 1:
        for ii in range(nlayers - 1):
            # Continuous radial normal stress at R[ii+1]
            bb[2 * ii + 1] = -kk[ii] * (
                0.125e0 * alpha[ii] * (3.0e0 + nu[ii]) * rad[ii + 1] ** 2
                + 0.5e0 * beta[ii] * (1.0e0 + (1.0e0 + nu[ii]) * np.log(rad[ii + 1]))
            ) + kk[ii + 1] * (
                0.125e0 * alpha[ii + 1] * (3.0e0 + nu[ii + 1]) * rad[ii + 1] ** 2
                + 0.5e0
                * beta[ii + 1]
                * (1.0e0 + (1.0e0 + nu[ii + 1]) * np.log(rad[ii + 1]))
            )

            # Continuous displacement at R(ii+1)
            bb[2 * ii + 2] = (
                -0.125e0 * alpha[ii] * rad[ii + 1] ** 3
                - 0.5e0 * beta[ii] * rad[ii + 1] * np.log(rad[ii + 1])
                + 0.125e0 * alpha[ii + 1] * rad[ii + 1] ** 3
                + 0.5e0 * beta[ii + 1] * rad[ii + 1] * np.log(rad[ii + 1])
            )

    # Null radial stress at R(nlayers+1)
    bb[2 * (nlayers - 1) + 1] = -kk[nlayers - 1] * (
        0.125e0 * alpha[nlayers - 1] * (3.0e0 + nu[nlayers - 1]) * rad[nlayers] ** 2
        + 0.5e0
        * beta[nlayers - 1]
        * (1.0e0 + (1.0e0 + nu[nlayers - 1]) * np.log(rad[nlayers]))
    )
    # ***

    #  Find solution vector cc
    # ***
    # This context manager runs the code in Python by copying the data
    # out of numba, running the code, and then copying the result
    # back in. This means that the linear algebra solve is not compiled and runs
    # as if it were written in normal Python.
    # This is done because numba compiles against the SciPy algebra library,
    # not the Numpy one. We have observed some odd behaviour when using the
    # SciPy library for this specific problem and so opt for using the numpy library
    # instead.
    # https://github.com/ukaea/PROCESS/issues/3027
    # https://github.com/scipy/scipy/issues/23639
    with numba.objmode(cc="float64[:]"):
        # These matrices can often end up being very ill-conditioned which can lead
        # to numerical instability when solving below.
        # Scaling the matrix can help reduce numerical instability by reducing the
        # condition of matrix. Here, we scale aa such that the largest element on a
        # given row is 1.0. This does not change the solution provided each element of
        # a given row is scaled by the same scalar and the corresponding entry in bb is
        # also scaled the same amount. NOTE: this does not entirely solve the numerical
        # instability and you can get above-floating point differences in the result
        # of this function depending on system.
        row_scale = np.max(np.abs(aa), axis=1)
        # The transpose below ensures the scale is repeated along the row, not the
        # column
        aa /= np.broadcast_to(row_scale, aa.shape).T
        bb /= row_scale

        cc = np.linalg.solve(aa, bb)

    #  Multiply c by (-1) (John Last, internal CCFE memorandum, 21/05/2013)
    for ii in range(nlayers):
        c1[ii] = cc[2 * ii]
        c2[ii] = cc[2 * ii + 1]
    # ***
    # ------

    # Radial/toroidal/vertical stress radial distribution
    # ------

    for ii in range(nlayers):
        dradius = (rad[ii + 1] - rad[ii]) / n_radial_array
        for jj in range(ii * n_radial_array, (ii + 1) * n_radial_array):
            rad_c = rad[ii] + dradius * (jj - n_radial_array * ii)
            rradius[jj] = rad_c

            # Radial stress radial distribution [Pa]
            sigr[jj] = kk[ii] * (
                (1.0e0 + nu[ii]) * c1[ii]
                - ((1.0e0 - nu[ii]) * c2[ii]) / rad_c**2
                + 0.125e0 * (3.0e0 + nu[ii]) * alpha[ii] * rad_c**2
                + 0.5e0 * beta[ii] * (1.0e0 + (1.0e0 + nu[ii]) * np.log(rad_c))
            )

            # Radial stress radial distribution [Pa]
            sigt[jj] = kk[ii] * (
                (1.0e0 + nu[ii]) * c1[ii]
                + (1.0e0 - nu[ii]) * c2[ii] / rad_c**2
                + 0.125e0 * (1.0e0 + 3.0e0 * nu[ii]) * alpha[ii] * rad_c**2
                + 0.5e0 * beta[ii] * (nu[ii] + (1.0e0 + nu[ii]) * np.log(rad_c))
            )

            #  Deflection [m]
            r_deflect[jj] = (
                c1[ii] * rad_c
                + c2[ii] / rad_c
                + 0.125e0 * alpha[ii] * rad_c**3
                + 0.5e0 * beta[ii] * rad_c * np.log(rad_c)
            )

    return sigr, sigt, r_deflect, rradius


@numba.njit(cache=True)
def eyoung_parallel_array(n, eyoung_j_in, a_in, poisson_j_perp_in):
    """
    See Issue #1205 for derivation PDF
    This subroutine gives the smeared elastic properties of two
    members that are carrying a force in parallel with each other.
    The force goes in direction j.
    Members 1 and 2 are the individual members to be smeared.
    Member 3 is the effective smeared member (output).
    This is pretty easy because the smeared properties are simply
    the average weighted by the cross-sectional areas perpendicular
    to j.
    The assumption is that the strains in j are equal.
    If you're dealing with anisotropy, please pay attention to the
    fact that the specific Young's Modulus used here is that in
    the j direction, and the specific Poisson's ratio used here is
    that between the j and transverse directions in that order.
    (transverse strain / j strain, under j stress)
    The smeared Poisson's ratio is computed assuming the transverse
    dynamics are isotropic, and that the two members are free to
    shrink/expand under Poisson effects without interference from
    each other. This may not be true of your case.

    To build up a composite smeared member of any number of
    individual members, you can pass the same properties for
    members 2 and 3, and call it successively, using the properties
    of each member as the first triplet of arguments. This way, the
    last triplet acts as a "working sum":
    call eyoung_parallel(triplet1, triplet2, tripletOUT)
    call eyoung_parallel(triplet3, tripletOUT, tripletOUT)
    call eyoung_parallel(triplet4, tripletOUT, tripletOUT)
    . etc.
    So that tripletOUT would eventually have the smeared properties
    of the total composite member.

    Parameters
    ----------
    n :

    eyoung_j_in :

    a_in :

    poisson_j_perp_in :

    """
    eyoung_j_out = 0
    a_out = 0
    poisson_j_perp_out = 0

    # Parallel-composite them all together
    for ii in range(n):
        eyoung_j_out, a_out, poisson_j_perp_out = eyoung_parallel(
            eyoung_j_in[ii],
            a_in[ii],
            poisson_j_perp_in[ii],
            eyoung_j_out,
            a_out,
            poisson_j_perp_out,
        )

    return eyoung_j_out, a_out, poisson_j_perp_out


@numba.njit(cache=True)
def eyoung_t_nested_squares(n, eyoung_j_in, l_in, poisson_j_perp_in):
    """
    Gives the smeared transverse elastic
    properties of n members whose cross sectional areas are
    nested squares. It uses the subroutines eyoung_series and
    eyoung_parallel, above, so please be aware of the assumptions
    inherent in those subroutines.

    It assumes that each "leg" of the square cross section
    (vertical slice, as described in Figure 10 of the TF coil
    documentation) is composed of several layers under stress in
    series, and each leg is under stress in parallel with every
    other leg.

    Parameters
    ----------
    n :

    eyoung_j_in :

    l_in :

    poisson_j_perp_in :

    """
    eyoung_j_working = np.zeros((n,))
    l_working = np.zeros((n,))
    poisson_j_perp_working = np.zeros((n,))

    # First member
    eyoung_j_working[0] = eyoung_j_in[0]
    l_working[0] = l_in[0]
    poisson_j_perp_working[0] = poisson_j_perp_in[0]

    for ii in range(1, n):
        # Initialize the leg of which this is the new member
        eyoung_j_working[ii] = eyoung_j_in[ii]
        l_working[ii] = l_working[ii - 1] + l_in[ii]
        poisson_j_perp_working[ii] = poisson_j_perp_in[ii]

        # Serial-composite the new layer of this member into the previous legs
        # changed from range(ii-1) because range(0) == []
        for jj in range(ii):
            (eyoung_j_working[jj], l_working[jj], poisson_j_perp_working[jj]) = (
                eyoung_series(
                    eyoung_j_working[ii],
                    l_in[ii],
                    poisson_j_perp_working[ii],
                    eyoung_j_working[jj],
                    l_working[jj],
                    poisson_j_perp_working[jj],
                )
            )

    # Find stiffest leg
    eyoung_stiffest = max(eyoung_j_working)

    eyoung_j_out = 0
    l_out = 0
    poisson_j_perp_out = 0

    # Parallel-composite them all together
    for ii in range(n):
        eyoung_j_out, l_out, poisson_j_perp_out = eyoung_parallel(
            eyoung_j_working[ii],
            l_in[ii],
            poisson_j_perp_working[ii],
            eyoung_j_out,
            l_out,
            poisson_j_perp_out,
        )

    return eyoung_j_out, l_out, poisson_j_perp_out, eyoung_stiffest


@numba.njit(cache=True)
def eyoung_series(eyoung_j_1, l_1, poisson_j_perp_1, eyoung_j_2, l_2, poisson_j_perp_2):
    """
    See Issue #1205 for derivation PDF
    This subroutine gives the smeared elastic properties of two
    members that are carrying a force in series with each other.
    The force goes in direction j.
    The assumption is that the stresses in j are equal.
    The smeared Young's modulus is the inverse of the average of
    the inverse of the Young's moduli, weighted by the length
    of the members in j.
    Members 1 and 2 are the individual members to be smeared.
    Member 3 is the effective smeared member (output).
    The smeared Poisson's ratio is the averaged of the Poisson's
    ratios, weighted by the quantity (Young's modulus / length of
    the members in j).

    If you're dealing with anisotropy, please pay attention to the
    fact that the specific Young's Modulus used here is that in
    the j direction, and the specific Poisson's ratio used here is
    that between the j and transverse directions in that order.
    (transverse strain / j strain, under j stress)
    The smeared Poisson's ratio is computed assuming the transverse
    dynamics are isotropic, and that the two members are free to
    shrink/expand under Poisson effects without interference from
    each other. This may not be true of your case.

    To build up a composite smeared member of any number of
    individual members, you can pass the same properties for
    members 2 and 3, and call it successively, using the properties
    of each member as the first triplet of arguments. This way, the
    last triplet acts as a "working sum":
    call eyoung_series(triplet1, triplet2, tripletOUT)
    call eyoung_series(triplet3, tripletOUT, tripletOUT)
    call eyoung_series(triplet4, tripletOUT, tripletOUT)
    . etc.
    So that tripletOUT would eventually have the smeared properties
    of the total composite member.

    Parameters
    ----------
    eyoung_j_1 :

    l_1 :

    poisson_j_perp_1 :

    eyoung_j_2 :

    l_2 :

    poisson_j_perp_2 :

    """
    if eyoung_j_1 * eyoung_j_2 == 0:
        # poisson_j_perp_3 = 0
        poisson_j_perp_3 = poisson_j_perp_1 if eyoung_j_1 == 0 else poisson_j_perp_2

        eyoung_j_3 = 0.0
        l_3 = l_1 + l_2
    else:
        poisson_j_perp_3 = (
            poisson_j_perp_1 * l_1 / eyoung_j_1 + poisson_j_perp_2 * l_2 / eyoung_j_2
        ) / (l_1 / eyoung_j_1 + l_2 / eyoung_j_2)
        eyoung_j_3 = (l_1 + l_2) / (l_1 / eyoung_j_1 + l_2 / eyoung_j_2)
        l_3 = l_1 + l_2

    poisson_j_perp_3 = np.array(poisson_j_perp_3)

    return eyoung_j_3, l_3, poisson_j_perp_3
