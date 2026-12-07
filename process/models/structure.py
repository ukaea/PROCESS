"""Module containing support structure calculations"""

import logging
import math

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.model import Model
from process.data_structure.pfcoil_variables import PFConductorModel

logger = logging.getLogger(__name__)


def _fence_and_intercoil_mass(
    ai: float, r0: float, a: float, akappa: float, b0: float, tf_h_width: float
) -> tuple[float, float]:
    """Calculate the outer PF fence and intercoil support masses in kg."""
    # Outer PF coil fence (1990 ITER fit)
    fncmass = 2.1e-11 * ai * ai * r0 * akappa * a
    # Intercoil support between TF coils (scaled to 1990 ITER fit)
    aintmass = 1.4e6 * (ai / 2.2e7) * b0 / 4.85e0 * tf_h_width**2 / 50.0e0
    return fncmass, aintmass


def _coil_mass(tfmass: float, pfmass: float, aintmass: float, dewmass: float) -> float:
    """Calculate total coil, support, vessel and cryostat mass in kg."""
    return tfmass + pfmass + aintmass + dewmass


def _cold_tf_mass(
    coldmass: float, tfmass: float, aintmass: float, dewmass: float
) -> float:
    """Add the TF coil, intercoil support, vessel and cryostat masses in kg."""
    return coldmass + tfmass + aintmass + dewmass


def _coil_gravity_mass(coilmass: float, r0: float) -> float:
    """Calculate coil gravity support mass in kg."""
    dens = 7.8e3
    sigal = 2.5e7
    return coilmass * (r0 / 6.0e0) * 9.1e0 * 9.807e0 * dens / sigal


def _torus_leg_mass(
    coolant: float, first_wall: float, blanket: float, shield: float, divertor: float
) -> tuple[float, float]:
    """Calculate supported torus mass and torus leg mass in kg."""
    dens = 7.8e3
    sigal = 2.5e7
    # Gravity support masses scaled from Spears algorithms (9/90).
    ws1 = coolant + first_wall + blanket + shield + divertor
    gsm1 = 5.0e0 * 9.807e0 * ws1 * dens / sigal
    return ws1, gsm1


def _ring_support_masses(
    ws1: float,
    tfmass: float,
    pfmass: float,
    aintmass: float,
    clgsmass: float,
    r0: float,
    tfhmax: float,
) -> tuple[float, float]:
    """Calculate ring beam and leg masses in kg."""
    dens = 7.8e3
    ws2 = ws1 + tfmass + pfmass + aintmass + clgsmass
    gsm2 = 1.0e-3 * 34.77e0 * (r0 + 1.0e0) * math.sqrt(0.001e0 * ws2) * dens
    # Ring legs (JG: this term may be too big, need to check).
    gsm3 = 1.0e-6 * 0.3e0 * (tfhmax + 2.0e0) * ws2 * dens
    return gsm2, gsm3


def _gravity_total(gsm1: float, gsm2: float, gsm3: float) -> float:
    """Calculate total gravity support mass in kg."""
    return gsm1 + gsm2 + gsm3


class Structure(Model):
    """Class containing support structure calculations

    This class contains routines for calculating the
    parameters of the support structure for a
    fusion power plant.
    """

    def __init__(self):
        self.outfile = constants.NOUT  # output file unit

    def output(self):
        """Write the results to the main output file (OUT.DAT)."""
        self.run(output=True)

    def run(self, output: bool = False):
        """Structure calculation caller

        This subroutine calls the support structure mass calculations.

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.
        """
        # Total weight of the PF coil conductor and its structure
        total_weight_pf = (
            self.data.pf_coil.m_pf_coil_conductor_total
            + self.data.pf_coil.m_pf_coil_structure_total
        )

        (
            self.data.structure.fncmass,
            self.data.structure.aintmass,
            self.data.structure.clgsmass,
            self.data.structure.coldmass,
            self.data.structure.gsmass,
        ) = self.structure(
            self.data.physics.plasma_current,
            self.data.physics.rmajor,
            self.data.physics.rminor,
            self.data.physics.kappa,
            self.data.physics.b_plasma_toroidal_on_axis,
            self.data.tfcoil.i_tf_sup,
            self.data.pf_coil.i_pf_conductor,
            self.data.build.dr_tf_inner_bore
            + self.data.build.dr_tf_outboard
            + self.data.build.dr_tf_inboard,
            self.data.build.z_tf_inside_half,
            self.data.fwbs.whtshld,
            self.data.divertor.m_div_plate,
            total_weight_pf,
            self.data.tfcoil.m_tf_coils_total,
            self.data.fwbs.m_fw_total,
            self.data.fwbs.m_blkt_total,
            self.data.fwbs.m_fw_blkt_div_coolant_total,
            self.data.fwbs.dewmkg,
            output=output,
        )

    def structure(
        self,
        ai: float,
        r0: float,
        a: float,
        akappa: float,
        b0: float,
        i_tf_sup: int,
        i_pf_conductor: int,
        tf_h_width: float,
        tfhmax: float,
        shldmass: float,
        dvrtmass: float,
        pfmass: float,
        tfmass: float,
        m_fw_total: float,
        blmass: float,
        m_fw_blkt_div_coolant_total: float,
        dewmass: float,
        *,
        output: bool,
    ) -> tuple[float, float, float, float, float]:
        """Method to calculate mass of support structure

        Programmed to match the ITER (i.e. B. Spears) rules.

        Parameters
        ----------
        ai :
            Plasma current (max design value) [A].
        r0 :
            Plasma major radius [m].
        a :
            Plasma minor radius [m].
        akappa :
            Plasma elongation.
        b0 :
            Axial B-field [T].
        i_tf_sup :
            Switch denoting whether TF coils are superconducting.
        i_pf_conductor :
            Switch denoting whether PF & CS coils are resistive.
        tf_h_width :
            TF coil horizontal dr_bore [m].
        tfhmax :
            TF coil max height [m].
        shldmass :
            Total mass of shield [kg].
        dvrtmass :
            Total mass of divertor and assoc. structure [kg].
        pfmass :
            Total mass of PF coils plus cases [kg].
        tfmass :
            Total mass of TF coils plus cases [kg].
        blmass :
            Blanket mass [kg].
        m_fw_total :
            First wall mass [kg].
        m_fw_blkt_div_coolant_total :
            Total water coolant mass [kg].
        dewmass :
            Vacuum vessel + cryostat mass [kg].
        output :
            Indicate whether output should be written to the output file, or not.


        Returns
        -------
        :
            Fncmass (`float`) mass of outer pf coil support fence [kg]
            - aintmass (`float`) mass of intercoil support [kg]
            - clgsmass (`float`) coil gravity support mass [kg]
            - coldmass (`float`) total mass of cryogenic temp. stuff [kg]
            - gsm (`float`) gravity support for magnets, and shield/blanket [kg]
        """
        fncmass, aintmass = _fence_and_intercoil_mass(ai, r0, a, akappa, b0, tf_h_width)
        if np.isinf(aintmass):
            logger.error("aintmass is inf. Kludging to 1e10.")
            aintmass = 1e10

        #  Total mass of coils plus support plus vacuum vessel + cryostat
        coilmass = _coil_mass(tfmass, pfmass, aintmass, dewmass)

        #  Total mass of cooled components
        coldmass = 0.0e0
        if i_tf_sup == 1:
            coldmass = _cold_tf_mass(coldmass, tfmass, aintmass, dewmass)
        if i_pf_conductor != PFConductorModel.RESISTIVE:
            coldmass += pfmass

        clgsmass = _coil_gravity_mass(coilmass, r0)
        ws1, gsm1 = _torus_leg_mass(
            m_fw_blkt_div_coolant_total, m_fw_total, blmass, shldmass, dvrtmass
        )
        gsm2, gsm3 = _ring_support_masses(
            ws1, tfmass, pfmass, aintmass, clgsmass, r0, tfhmax
        )
        gsm = _gravity_total(gsm1, gsm2, gsm3)

        #  Output section

        if output:
            po.oheadr(self.outfile, "Support Structure")
            po.ovarre(
                self.outfile,
                "Outer PF coil fence mass (kg)",
                "(fncmass)",
                fncmass,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Intercoil support structure mass (kg)",
                "(aintmass)",
                aintmass,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Mass of cooled components (kg)",
                "(coldmass)",
                coldmass,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Gravity support structure mass (kg)",
                "(clgsmass)",
                clgsmass,
                "OP ",
            )
            po.ovarre(self.outfile, "Torus leg support mass (kg)", "(gsm1)", gsm1, "OP ")
            po.ovarre(self.outfile, "Ring beam mass (kg)", "(gsm2)", gsm2, "OP ")
            po.ovarre(self.outfile, "Ring legs mass (kg)", "(gsm3)", gsm3, "OP ")

        return fncmass, aintmass, clgsmass, coldmass, gsm
