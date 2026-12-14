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
    ai: float,
    r0: float,
    a: float,
    akappa: float,
    b0: float,
    dr_tf_inner_bore: float,
    dr_tf_outboard: float,
    dr_tf_inboard: float,
) -> tuple[float, float]:
    """Calculate the outer PF fence and intercoil support masses in kg."""
    # Outer PF coil fence (1990 ITER fit)
    fncmass = 2.1e-11 * ai * ai * r0 * akappa * a
    # Intercoil support between TF coils (scaled to 1990 ITER fit)
    aintmass = (
        1.4e6
        * (ai / 2.2e7)
        * b0
        / 4.85e0
        * (dr_tf_inner_bore + dr_tf_outboard + dr_tf_inboard) ** 2
        / 50.0e0
    )
    if np.isinf(aintmass):
        logger.error("aintmass is inf. Kludging to 1e10.")
        aintmass = 1e10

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


def total_weight_pf(
    m_pf_coil_conductor_total: float, m_pf_coil_structure_total: float
) -> float:
    """Calculate total PF coil conductor and structure mass in kg."""
    return m_pf_coil_conductor_total + m_pf_coil_structure_total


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
        """Calculate support structure masses using the ITER rules.

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.
        """
        total_weight_pf_mass = total_weight_pf(
            self.data.pf_coil.m_pf_coil_conductor_total,
            self.data.pf_coil.m_pf_coil_structure_total,
        )

        self.data.structure.fncmass, self.data.structure.aintmass = (
            _fence_and_intercoil_mass(
                self.data.physics.plasma_current,
                self.data.physics.rmajor,
                self.data.physics.rminor,
                self.data.physics.kappa,
                self.data.physics.b_plasma_toroidal_on_axis,
                self.data.build.dr_tf_inner_bore,
                self.data.build.dr_tf_outboard,
                self.data.build.dr_tf_inboard,
            )
        )

        # Total mass of coils plus support plus vacuum vessel + cryostat
        coilmass = _coil_mass(
            self.data.tfcoil.m_tf_coils_total,
            total_weight_pf_mass,
            self.data.structure.aintmass,
            self.data.fwbs.dewmkg,
        )

        if self.data.tfcoil.i_tf_sup == 1:
            coldmass = 0.0
            if self.data.pf_coil.i_pf_conductor != PFConductorModel.RESISTIVE:
                coldmass = total_weight_pf_mass

            self.data.structure.coldmass = _cold_tf_mass(
                coldmass,
                self.data.tfcoil.m_tf_coils_total,
                self.data.structure.aintmass,
                self.data.fwbs.dewmkg,
            )
        elif self.data.pf_coil.i_pf_conductor != PFConductorModel.RESISTIVE:
            self.data.structure.coldmass = total_weight_pf_mass
        else:
            self.data.structure.coldmass = 0.0

        self.data.structure.clgsmass = _coil_gravity_mass(
            coilmass, self.data.physics.rmajor
        )

        ws1, gsm1 = _torus_leg_mass(
            self.data.fwbs.m_fw_blkt_div_coolant_total,
            self.data.fwbs.m_fw_total,
            self.data.fwbs.m_blkt_total,
            self.data.fwbs.whtshld,
            self.data.divertor.m_div_plate,
        )
        gsm2, gsm3 = _ring_support_masses(
            ws1,
            self.data.tfcoil.m_tf_coils_total,
            total_weight_pf_mass,
            self.data.structure.aintmass,
            self.data.structure.clgsmass,
            self.data.physics.rmajor,
            self.data.build.z_tf_inside_half,
        )
        self.data.structure.gsmass = _gravity_total(gsm1, gsm2, gsm3)

        if output:
            po.oheadr(self.outfile, "Support Structure")
            po.ovarre(
                self.outfile,
                "Outer PF coil fence mass (kg)",
                "(fncmass)",
                self.data.structure.fncmass,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Intercoil support structure mass (kg)",
                "(aintmass)",
                self.data.structure.aintmass,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Mass of cooled components (kg)",
                "(coldmass)",
                self.data.structure.coldmass,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Gravity support structure mass (kg)",
                "(clgsmass)",
                self.data.structure.clgsmass,
                "OP ",
            )
            po.ovarre(self.outfile, "Torus leg support mass (kg)", "(gsm1)", gsm1, "OP ")
            po.ovarre(self.outfile, "Ring beam mass (kg)", "(gsm2)", gsm2, "OP ")
            po.ovarre(self.outfile, "Ring legs mass (kg)", "(gsm3)", gsm3, "OP ")
