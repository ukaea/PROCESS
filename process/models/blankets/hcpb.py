"""Module containing the PROCESS CCFE HCPB blanket model"""

import logging

import numpy as np

from process.core import constants
from process.core import (
    process_output as po,
)
from process.core.coolprop_interface import FluidProperties
from process.core.exceptions import ProcessValueError
from process.models.blankets.blanket_library import InboardBlanket, OutboardBlanket
from process.models.engineering.ivc_functions import (
    calculate_pipe_bend_radius,
    pumping_powers_as_fractions,
)
from process.models.engineering.pumping import (
    CoolantType,
    pipe_hydraulic_diameter,
)
from process.models.power import PumpingPowerModelTypes
from process.models.tfcoil.base import TFConductorModel

logger = logging.getLogger(__name__)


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
            r_sh_inboard_out_top = (
                self.data.physics.rmajor
                - self.data.physics.rminor * self.data.physics.triang
                - 3 * self.data.build.dr_fw_plasma_gap_inboard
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
        self.data.ccfe_hcpb.pnuc_tot_blk_sector = (
            self.data.fwbs.p_fw_nuclear_heat_total_mw
            + self.data.fwbs.p_blkt_nuclear_heat_total_mw
            + self.data.fwbs.p_shld_nuclear_heat_mw
            + self.data.fwbs.p_tf_nuclear_heat_mw
        )

        # Solid angle fraction taken by the breeding blankets/shields
        f_geom_blanket = (
            1
            - self.data.divertor.n_divertors * self.data.fwbs.f_ster_div_single
            - f_geom_cp
        )

        # Power to the first wall (MW)
        self.data.fwbs.p_fw_nuclear_heat_total_mw = (
            (
                self.data.fwbs.p_fw_nuclear_heat_total_mw
                / self.data.ccfe_hcpb.pnuc_tot_blk_sector
            )
            * self.data.fwbs.f_p_blkt_multiplication
            * f_geom_blanket
            * self.data.physics.p_neutron_total_mw
        )

        # Power to the blanket (MW)
        self.data.fwbs.p_blkt_nuclear_heat_total_mw = (
            (
                self.data.fwbs.p_blkt_nuclear_heat_total_mw
                / self.data.ccfe_hcpb.pnuc_tot_blk_sector
            )
            * self.data.fwbs.f_p_blkt_multiplication
            * f_geom_blanket
            * self.data.physics.p_neutron_total_mw
        )

        # Power to the shield(MW)
        # The power deposited in the CP shield is added back in powerflow_calc
        self.data.fwbs.p_shld_nuclear_heat_mw = (
            (
                self.data.fwbs.p_shld_nuclear_heat_mw
                / self.data.ccfe_hcpb.pnuc_tot_blk_sector
            )
            * self.data.fwbs.f_p_blkt_multiplication
            * f_geom_blanket
            * self.data.physics.p_neutron_total_mw
        )

        # Power to the TF coils (MW)
        # The power deposited in the CP conductor is added back here
        self.data.fwbs.p_tf_nuclear_heat_mw = (
            (
                self.data.fwbs.p_tf_nuclear_heat_mw
                / self.data.ccfe_hcpb.pnuc_tot_blk_sector
            )
            * self.data.fwbs.f_p_blkt_multiplication
            * f_geom_blanket
            * self.data.physics.p_neutron_total_mw
            + self.data.fwbs.pnuc_cp_tf
        )

        # Power deposited in the CP
        self.data.fwbs.p_cp_shield_nuclear_heat_mw = (
            f_geom_cp * self.data.physics.p_neutron_total_mw - self.data.fwbs.pnuc_cp_tf
        )

        # New code, a bit simpler
        self.data.fwbs.p_blkt_multiplication_mw = (
            (self.data.fwbs.f_p_blkt_multiplication - 1)
            * f_geom_blanket
            * self.data.physics.p_neutron_total_mw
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

        # Start adding components of the coolant mass:
        # Divertor coolant volume (m3)
        coolvol = (
            self.data.divertor.a_div_surface_total
            * self.data.divertor.f_vol_div_coolant
            * self.data.divertor.dx_div_plate
        )

        # Blanket coolant volume (m3)
        coolvol += (
            self.data.fwbs.vol_blkt_total * self.data.fwbs.f_a_blkt_cooling_channels
        )

        # Shield coolant volume (m3)
        coolvol += self.data.fwbs.vol_shld_total * self.data.fwbs.vfshld

        # First wall coolant volume (m3)
        coolvol = (
            coolvol
            + self.data.first_wall.a_fw_inboard
            * self.data.build.dr_fw_inboard
            * self.data.fwbs.f_a_fw_coolant_inboard
            + self.data.first_wall.a_fw_outboard
            * self.data.build.dr_fw_outboard
            * self.data.fwbs.f_a_fw_coolant_outboard
        )

        # Mass of He coolant = volume * density at typical coolant temperatures
        # and pressures (kg)
        self.data.fwbs.m_fw_blkt_div_coolant_total = coolvol * 1.517

        # Average first wall coolant fraction, only used by old routines in fispact.f90,
        # safety.f90
        self.data.fwbs.fwclfr = (
            self.data.first_wall.a_fw_inboard
            * self.data.build.dr_fw_inboard
            * self.data.fwbs.f_a_fw_coolant_inboard
            + self.data.first_wall.a_fw_outboard
            * self.data.build.dr_fw_outboard
            * self.data.fwbs.f_a_fw_coolant_outboard
        ) / (
            self.data.first_wall.a_fw_total
            * 0.5
            * (self.data.build.dr_fw_inboard + self.data.build.dr_fw_outboard)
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
        self.data.divertor.a_div_surface_total = (
            self.data.divertor.fdiva
            * 2.0
            * np.pi
            * self.data.physics.rmajor
            * self.data.physics.rminor
        )
        if self.data.divertor.n_divertors == 2:
            self.data.divertor.a_div_surface_total *= 2.0
        self.data.divertor.m_div_plate = (
            self.data.divertor.a_div_surface_total
            * self.data.divertor.den_div_structure
            * (1.0 - self.data.divertor.f_vol_div_coolant)
            * self.data.divertor.dx_div_plate
        )

        # Shield mass (kg)
        self.data.fwbs.whtshld = (
            self.data.fwbs.vol_shld_total
            * self.data.fwbs.den_steel
            * (1.0 - self.data.fwbs.vfshld)
        )

        # Penetration shield mass (set = internal shield) (kg)
        self.data.fwbs.wpenshld = self.data.fwbs.whtshld

        # First wall volume (m^3)
        self.data.fwbs.vol_fw_total = (
            self.data.first_wall.a_fw_inboard
            * self.data.build.dr_fw_inboard
            * (1.0 - self.data.fwbs.f_a_fw_coolant_inboard)
            + self.data.first_wall.a_fw_outboard
            * self.data.build.dr_fw_outboard
            * (1.0 - self.data.fwbs.f_a_fw_coolant_outboard)
        )

        # First wall mass, excluding armour (kg)
        self.data.fwbs.m_fw_total = (
            self.data.fwbs.den_steel * self.data.fwbs.vol_fw_total
        )

        # First wall armour volume (m^3)
        self.data.fwbs.fw_armour_vol = (
            self.data.physics.a_plasma_surface * self.data.fwbs.fw_armour_thickness
        )

        # First wall armour mass (kg)
        self.data.fwbs.fw_armour_mass = (
            self.data.fwbs.fw_armour_vol * constants.DEN_TUNGSTEN
        )

        self.data.fwbs.breeder_f = max(self.data.fwbs.breeder_f, 1.0e-10)
        self.data.fwbs.breeder_f = min(self.data.fwbs.breeder_f, 1.0)

        # f_vol_blkt_tibe12 = f_vol_blkt_li4sio4 * (1 - breeder_f)/breeder_f
        # New combined variable breeder_multiplier
        # Lithium orthosilicate fraction:
        self.data.fwbs.f_vol_blkt_li4sio4 = (
            self.data.fwbs.breeder_f * self.data.fwbs.breeder_multiplier
        )

        # Titanium beryllide fraction, and mass (kg):
        self.data.fwbs.f_vol_blkt_tibe12 = (
            self.data.fwbs.breeder_multiplier - self.data.fwbs.f_vol_blkt_li4sio4
        )
        self.data.fwbs.m_blkt_tibe12 = (
            self.data.fwbs.vol_blkt_total * self.data.fwbs.f_vol_blkt_tibe12 * 2260.0
        )

        # Blanket Lithium orthosilicate mass (kg)
        # Ref: www.rockwoodlithium.com...
        self.data.fwbs.m_blkt_li4sio4 = (
            self.data.fwbs.vol_blkt_total * self.data.fwbs.f_vol_blkt_li4sio4 * 2400.0
        )

        # TODO sort this out so that costs model uses new variables.
        # #327 For backwards compatibility, set the old blanket masses the same:
        self.data.fwbs.m_blkt_beryllium = self.data.fwbs.m_blkt_tibe12
        self.data.fwbs.m_blkt_li2o = self.data.fwbs.m_blkt_li4sio4

        # Steel fraction by volume is the remainder:
        self.data.fwbs.f_vol_blkt_steel = (
            1.0
            - self.data.fwbs.f_vol_blkt_li4sio4
            - self.data.fwbs.f_vol_blkt_tibe12
            - self.data.fwbs.vfcblkt
            - self.data.fwbs.vfpblkt
        )

        # Steel mass (kg)
        self.data.fwbs.m_blkt_steel_total = (
            self.data.fwbs.vol_blkt_total
            * self.data.fwbs.f_vol_blkt_steel
            * self.data.fwbs.den_steel
        )

        # Total blanket mass (kg)
        self.data.fwbs.m_blkt_total = (
            self.data.fwbs.m_blkt_tibe12
            + self.data.fwbs.m_blkt_li4sio4
            + self.data.fwbs.m_blkt_steel_total
        )

        # Total mass of first wall and blanket
        self.data.fwbs.armour_fw_bl_mass = (
            self.data.fwbs.fw_armour_mass
            + self.data.fwbs.m_fw_total
            + self.data.fwbs.m_blkt_total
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
        # Model factors and coefficients
        a = 2.830  # Exponential factor (m2/tonne)
        b = 0.583  # Exponential factor (m2/tonne)
        e = 9.062  # Pre-factor (1/kg). Corrected see issue #272

        # First wall void fractions

        # inboard FW coolant void fraction
        self.data.fwbs.f_a_fw_coolant_inboard = (
            np.pi
            * self.data.fwbs.radius_fw_channel**2
            / (self.data.fwbs.dx_fw_module * self.data.build.dr_fw_inboard)
        )

        # outboard FW coolant void fraction
        self.data.fwbs.f_a_fw_coolant_outboard = self.data.fwbs.f_a_fw_coolant_inboard

        # mean FW coolant void fraction
        vffwm = self.data.fwbs.f_a_fw_coolant_inboard

        # Calculate smeared densities of blanket sections
        # gaseous He coolant in armour, FW & blanket: He mass is neglected
        self.data.ccfe_hcpb.armour_density = constants.DEN_TUNGSTEN * (1.0 - vffwm)
        self.data.ccfe_hcpb.fw_density = self.data.fwbs.den_steel * (1.0 - vffwm)
        self.data.ccfe_hcpb.blanket_density = (
            self.data.fwbs.m_blkt_total / self.data.fwbs.vol_blkt_total
        )
        self.data.ccfe_hcpb.shield_density = (
            self.data.fwbs.whtshld / self.data.fwbs.vol_shld_total
        )
        # Picking the largest value for VV thickness
        d_vv_all = self.data.build.dr_vv_inboard
        d_vv_all = max(d_vv_all, self.data.build.dr_vv_outboard)

        if d_vv_all > 1.0e-6:
            self.data.ccfe_hcpb.vv_density = self.data.fwbs.m_vv / self.data.fwbs.vol_vv
        else:
            self.data.ccfe_hcpb.vv_density = 0.0

        # Calculation of average blanket/shield thickness [m]
        if self.data.physics.itart == 1:
            # There is no inner blanket for TART design [m]
            th_blanket_av = self.data.build.dr_blkt_outboard

            # The CP shield in considered in a separate calculation [m]
            th_shield_av = self.data.build.dr_shld_outboard

        else:
            # Average breeding blanket thickness [m]
            th_blanket_av = 0.5 * (
                self.data.build.dr_blkt_outboard + self.data.build.dr_blkt_inboard
            )

            # Average neutronic shield thickness [m]
            th_shield_av = 0.5 * (
                self.data.build.dr_shld_outboard + self.data.build.dr_shld_inboard
            )

        # Exponents (tonne/m2)
        # Blanket exponent (/1000 for kg -> tonnes)
        self.data.ccfe_hcpb.x_blanket = (
            self.data.ccfe_hcpb.armour_density * self.data.fwbs.fw_armour_thickness
            + self.data.ccfe_hcpb.fw_density
            * (self.data.build.dr_fw_inboard + self.data.build.dr_fw_outboard)
            / 2.0
            + self.data.ccfe_hcpb.blanket_density * th_blanket_av
        ) / 1000.0

        # Shield exponent(/1000 for kg -> tonnes)
        self.data.ccfe_hcpb.x_shield = (
            self.data.ccfe_hcpb.shield_density * th_shield_av
            + self.data.ccfe_hcpb.vv_density
            * (self.data.build.dr_vv_inboard + self.data.build.dr_vv_outboard)
            / 2.0
        ) / 1000.0

        # If spherical tokamak, this is outboard only. pnuc_cp_tf is evaluated separately
        if self.data.physics.itart == 1:
            # Nuclear heating in outobard TF coil legs (m_tf_return_legs_total)
            # Unit heating (W/kg/GW of fusion power) x legs mass only (kg)
            self.data.ccfe_hcpb.tfc_nuc_heating = (
                e
                * np.exp(-a * self.data.ccfe_hcpb.x_blanket)
                * np.exp(-b * self.data.ccfe_hcpb.x_shield)
                * self.data.tfcoil.m_tf_return_legs_total
            )
        else:
            # Nuclear heating in TF coil
            # Unit heating (W/kg/GW of fusion power) x total mass (kg)
            self.data.ccfe_hcpb.tfc_nuc_heating = (
                e
                * np.exp(-a * self.data.ccfe_hcpb.x_blanket)
                * np.exp(-b * self.data.ccfe_hcpb.x_shield)
                * self.data.tfcoil.m_tf_coils_total
            )

        # Total heating (MW)
        self.data.fwbs.p_tf_nuclear_heat_mw = (
            self.data.ccfe_hcpb.tfc_nuc_heating
            * (self.data.physics.p_fusion_total_mw / 1000.0)
            / 1.0e6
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
        m_fw_total: float,
        fw_armour_u_nuc_heating: float,
        p_fusion_total_mw: float,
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
        p_fw_nuclear_heat_total_mw = (
            m_fw_total
            # Unit heating of FW and armour (W/kg per W of fusion power)
            * fw_armour_u_nuc_heating
            * p_fusion_total_mw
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
        # Blanket nuclear heating coefficient and exponent
        a = 0.764
        b = 2.476e-3  # 1/tonne

        # Mass of the blanket in tonnes
        m_blkt_total_tonnes = m_blkt_total / 1000

        # Total blanket nuclear heating (MW)
        exp_blanket = 1 - np.exp(-b * m_blkt_total_tonnes)
        p_blkt_nuclear_heat_total_mw = p_fusion_total_mw * a * exp_blanket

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
        # Shield nuclear heating coefficients and exponents
        f = 6.88e2  # Shield nuclear heating coefficient (W/kg/W)
        g = 2.723  # Shield nuclear heating exponent m²/tonne
        h = 0.798  # Shield nuclear heating exponent m²/tonne

        # Calculation of average blanket/shield thickness [m]
        if itart == 1:
            # The CP shield in considered in a separate calculation
            dr_shld_average = dr_shld_outboard
        else:
            # Average neutronic shield thickness [m]
            dr_shld_average = 0.5 * (dr_shld_outboard + dr_shld_inboard)

        # Decay length [m-2]
        y = (shield_density / 1000) * dr_shld_average

        # Unit nuclear heating of shield (W/kg/GW of fusion power) x mass
        exp_shield1 = np.exp(-g * x_blanket)
        exp_shield2 = np.exp(-h * y)
        shld_u_nuc_heating = whtshld * f * exp_shield1 * exp_shield2

        # Total nuclear heating in shield (MW)
        p_shld_nuclear_heat_mw = shld_u_nuc_heating * (p_fusion_total_mw / 1000) / 1.0e6

        return p_shld_nuclear_heat_mw, exp_shield1, exp_shield2, shld_u_nuc_heating

    def powerflow_calc(self, output: bool):
        """Calculations for powerflow

        Parameters
        ----------
        output:

        """
        # Radiation power incident on HCD apparatus (MW)
        self.data.fwbs.p_fw_hcd_rad_total_mw = (
            self.data.physics.p_plasma_rad_mw * self.data.fwbs.f_a_fw_outboard_hcd
        )

        # Radiation power incident on first wall (MW)
        self.data.fwbs.p_fw_rad_total_mw = (
            self.data.physics.p_plasma_rad_mw
            - self.data.fwbs.p_div_rad_total_mw
            - self.data.fwbs.p_fw_hcd_rad_total_mw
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
        # All of the fast particle losses go to the outer wall.
        self.data.fwbs.psurffwo = (
            self.data.fwbs.p_fw_rad_total_mw
            * self.data.first_wall.a_fw_outboard
            / self.data.first_wall.a_fw_total
            + self.data.current_drive.p_beam_orbit_loss_mw
            + self.data.physics.p_fw_alpha_mw
        )
        self.data.fwbs.psurffwi = self.data.fwbs.p_fw_rad_total_mw * (
            1 - self.data.first_wall.a_fw_outboard / self.data.first_wall.a_fw_total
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
                self.data.heat_transport.p_shld_coolant_pump_mw = (
                    self.data.heat_transport.f_p_shld_coolant_pump_total_heat
                    * (
                        self.data.fwbs.p_shld_nuclear_heat_mw
                        + self.data.fwbs.p_cp_shield_nuclear_heat_mw
                    )
                )
                self.data.heat_transport.p_div_coolant_pump_mw = (
                    self.data.heat_transport.f_p_div_coolant_pump_total_heat
                    * (
                        self.data.physics.p_plasma_separatrix_mw
                        + self.data.fwbs.p_div_nuclear_heat_total_mw
                        + self.data.fwbs.p_div_rad_total_mw
                    )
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
                pfactor = (
                    self.data.primary_pumping.p_he
                    / (self.data.primary_pumping.p_he - self.data.primary_pumping.dp_he)
                ) ** (
                    (self.data.primary_pumping.gamma_he - 1)
                    / self.data.primary_pumping.gamma_he
                )
                # N.B. Currenlty i_p_coolant_pumping==3 uses separate variables found in
                # primary_pumping_variables rather than self.data.fwbs.
                # The pressure (p_he) is assumed to be the pressure at the
                # blanket inlet/pump oulet.
                # The pressures (found in fwbs_variables) for coolants using
                # i_p_coolant_pumping==2 are assumed to be the pressure at the
                # blanket oulet/pump inlet.
                # The equation below is used for i_p_coolant_pumping==2:
                # pfactor = ((pressure+deltap)/pressure)**((gamma-1.0d0)/gamma)
                t_in_compressor = self.data.primary_pumping.t_in_bb / pfactor
                dt_he = (
                    self.data.primary_pumping.t_out_bb
                    - self.data.primary_pumping.t_in_bb
                )
                fpump = t_in_compressor / (self.data.fwbs.etaiso * dt_he) * (pfactor - 1)
                p_plasma = (
                    self.data.fwbs.p_fw_nuclear_heat_total_mw
                    + self.data.fwbs.psurffwi
                    + self.data.fwbs.psurffwo
                    + self.data.fwbs.p_blkt_nuclear_heat_total_mw
                )
                self.data.primary_pumping.p_fw_blkt_coolant_pump_mw = (
                    self.data.primary_pumping.f_p_fw_blkt_pump
                    * fpump
                    / (1 - fpump)
                    * p_plasma
                )

                # For divertor and shield, mechanical pumping power is a fraction of
                # thermal power removed by coolant
                self.data.heat_transport.p_shld_coolant_pump_mw = (
                    self.data.heat_transport.f_p_shld_coolant_pump_total_heat
                    * (
                        self.data.fwbs.p_shld_nuclear_heat_mw
                        + self.data.fwbs.p_cp_shield_nuclear_heat_mw
                    )
                )
                self.data.heat_transport.p_div_coolant_pump_mw = (
                    self.data.heat_transport.f_p_div_coolant_pump_total_heat
                    * (
                        self.data.physics.p_plasma_separatrix_mw
                        + self.data.fwbs.p_div_nuclear_heat_total_mw
                        + self.data.fwbs.p_div_rad_total_mw
                    )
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
        # Fraction of fast neutrons originating from the outer wall reflection [-]
        f_neut_flux_out_wall = 1

        # Tungsten density may vary with different manufacturing processes.
        f_wc_density = 2

        # Fraction of steel structures
        f_steel_struct = 0.1

        # CP fast neutron flux (E > 0.1 MeV) [m^{-2}.s^}{-1}]
        neut_flux_cp = 0

        if self.data.tfcoil.i_tf_sup == TFConductorModel.SUPERCONDUCTING:
            # Effecting shield width, removing steel structures
            sh_width_eff = sh_width * (1.0 - f_steel_struct)

            # Fit [10^{-13}.cm^{-2}]
            neut_flux_cp = 5.835 * np.exp(-15.392 * sh_width_eff) + 39.70 * (
                sh_width_eff / rmajor
            ) * np.exp(-24.722 * sh_width_eff)

            # Units conversion [10^{-13}.cm^{-2}] -> [m^{-2}]
            neut_flux_cp *= 1.0e17

            # Scaling to the actual plasma neutron power
            neut_flux_cp = (
                f_wc_density
                * f_neut_flux_out_wall
                * neut_flux_cp
                * (p_neutron_total_mw / 800)
            )

        return neut_flux_cp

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
        # Outer wall reflection TF nuclear heating enhancement factor [-]
        f_pnuc_cp_tf = 1

        # Outer wall reflection shield nuclear heating enhancement factor [-]
        f_pnuc_cp_sh = 1.7

        # Tungsten density may vary with different manufacturing processes.
        f_wc_density = 2

        # Fraction of steel structures
        f_steel_struct = 0.1

        # Former nuclear heating calculations for Copper magnets
        # Commented out as no nuclear shielding was included
        # ---
        # ! Fraction of the nuclear power absorbed by the copper centrepost
        # ! (0.08 m e-folding decay length)
        # f_neut_absorb_cp = 1.0D0 - exp( -2.0D0*dr_tf_inboard / 0.08D0)
        #
        # ! Nuclear power
        # pnuc_cp = pneut * f_geom_cp * f_neut_absorb_cp
        # ---

        # Steel support structure effective WC shield thickness reduction
        sh_width_eff = sh_width * (1 - f_steel_struct)

        # Aluminium CP
        # ------------
        # From Pfus = 1 GW ST MCNP neutronic calculations assuming
        # Tungsten carbide with 13% water cooling fraction
        if self.data.tfcoil.i_tf_sup == TFConductorModel.HELIUM_COOLED_ALUMINIUM:
            pnuc_cp_tf = (pneut / 800) * np.exp(3.882 - 16.69 * sh_width_eff)

            # WARINING, this is an extraoilation from TF heat ...
            # DO NOT TRUST THIS VALUE !!
            p_cp_shield_nuclear_heat_mw = (pneut / 800.0) * np.exp(3.882) - pnuc_cp_tf
            # ------------

        # Superconducting / copper CP
        # ---------------------------
        # MCNP calculations made with a TF magnet model with very large WP
        # so the TF is mostly copper, making the calculation also valid for
        # Copper TF centrepost
        else:
            # This subroutine uses an shielding length per decade
            # (/10 drop in neutron heating)
            # of 15.5 cm, within to the "15 - 16 cm" of Menard et al. 2016.
            # (This is an e-folding lenth of 6.72 cm.)

            # Nuclear powers fits for a 800 MW plasma neutron source
            # ***
            # Nuclear power deposited in the CP winding pack by gammas [MW]
            pnuc_cp_wp_gam = 16.3 * np.exp(
                -14.63 * sh_width_eff
            ) + 143.08 * sh_width_eff * (sh_width / self.data.physics.rmajor) * np.exp(
                -21.747 * sh_width_eff
            )

            # Nuclear power deposited in the CP winding pack by neutrons [MW]
            pnuc_cp_wp_n = 1.403 * np.exp(
                -16.535 * sh_width_eff
            ) + 3.812 * sh_width_eff * (sh_width / self.data.physics.rmajor) * np.exp(
                -23.631 * sh_width_eff
            )

            # Nuclear power deposited in the CP steel case by gammas [MW]
            pnuc_cp_case_gam = 1.802 * np.exp(
                -13.993 * sh_width_eff
            ) + 38.592 * sh_width * (sh_width_eff / self.data.physics.rmajor) * np.exp(
                -27.051 * sh_width_eff
            )

            # Nuclear power deposited in the CP steel case by neutrons [MW]
            pnuc_cp_case_n = 0.158 * np.exp(
                -55.046 * sh_width_eff
            ) + 2.0742 * sh_width_eff * (sh_width / self.data.physics.rmajor) * np.exp(
                -24.401 * sh_width_eff
            )

            # Nuclear power density deposited in the
            # tungsten carbide shield by photons [MW]
            pnuc_cp_sh_gam = sh_width_eff * (
                596 * np.exp(-4.130 * sh_width_eff)
                + 90.586 * np.exp(0.6837 * sh_width_eff)
            )

            # Nuclear power density deposited in the
            # tungsten carbide shield by neutrons [MW]
            pnuc_cp_sh_n = sh_width_eff * (
                202.10 * np.exp(-10.533 * sh_width_eff)
                + 80.510 * np.exp(-0.9801 * sh_width_eff)
            )

            # Fit generalisation
            # ***
            # Correction for the actual 14 MeV plasma neutron power
            pnuc_cp_wp_gam = (pneut / 800) * pnuc_cp_wp_gam
            pnuc_cp_wp_n = (pneut / 800) * pnuc_cp_wp_n
            pnuc_cp_case_gam = (pneut / 800) * pnuc_cp_case_gam
            pnuc_cp_case_n = (pneut / 800) * pnuc_cp_case_n
            pnuc_cp_sh_gam = (pneut / 800) * pnuc_cp_sh_gam
            pnuc_cp_sh_n = (pneut / 800) * pnuc_cp_sh_n

            # Correction for neutron reflected by the outer wall hitting the CP
            pnuc_cp_wp_gam = f_pnuc_cp_tf * pnuc_cp_wp_gam
            pnuc_cp_wp_n = f_pnuc_cp_tf * pnuc_cp_wp_n
            pnuc_cp_case_gam = f_pnuc_cp_tf * pnuc_cp_case_gam
            pnuc_cp_case_n = f_pnuc_cp_tf * pnuc_cp_case_n
            pnuc_cp_sh_gam = f_pnuc_cp_sh * pnuc_cp_sh_gam
            pnuc_cp_sh_n = f_pnuc_cp_sh * pnuc_cp_sh_n

            # TF nuclear heat [MW]
            pnuc_cp_tf = (
                pnuc_cp_wp_gam + pnuc_cp_wp_n + pnuc_cp_case_gam + pnuc_cp_case_n
            )

            # Tungsten density correction
            pnuc_cp_tf *= f_wc_density

            # Shield nuclear heat [MW]
            p_cp_shield_nuclear_heat_mw = pnuc_cp_sh_gam + pnuc_cp_sh_n

        # Total CP nuclear heat [MW]
        pnuc_cp = pnuc_cp_tf + p_cp_shield_nuclear_heat_mw

        return pnuc_cp_tf, p_cp_shield_nuclear_heat_mw, pnuc_cp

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
            self.outfile,
            "Vacuum vessel mass (kg)",
            "(m_vv)",
            self.data.fwbs.m_vv,
            "OP ",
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
