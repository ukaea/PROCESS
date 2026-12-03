"""Module containing cryostat routines"""

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.model import Model


def _pf_max(values: np.ndarray) -> float:
    """Return the maximum PF coil coordinate [m]."""
    return np.max(values)


def _cryostat_radius(pf_radius: float, clearance: float) -> float:
    """Return the internal cryostat radius [m]."""
    return pf_radius + clearance


def _pf_clearance(scale: float, radius: float) -> float:
    """Return the PF-to-lid clearance [m] using the ITER scaling."""
    return scale * (2.0 * radius) / 28.440


def _cryostat_height(pf_height: float, clearance: float) -> float:
    """Return the internal cryostat half-height [m]."""
    return pf_height + clearance


def _tf_clearance(height: float, tf_height: float, tf_width: float) -> float:
    """Return the vertical TF-to-cryostat clearance [m]."""
    return height - (tf_height + tf_width)


def _internal_volume(radius: float, height: float) -> float:
    """Return the internal cryostat volume [m³]."""
    return np.pi * radius**2 * 2 * height


def _structure_volume(
    radius: float, thickness: float, height: float, internal_volume: float
) -> float:
    """Return cryostat structure volume [m³]."""
    return ((np.pi * (radius + thickness) ** 2) * 2 * (thickness + height)) - (
        internal_volume
    )


def _combined_mass(
    vessel_volume: float, structure_volume: float, density: float
) -> float:
    """Return vacuum vessel and cryostat mass [kg]."""
    return (vessel_volume + structure_volume) * density


class Cryostat(Model):
    """Calculate cryostat parameters"""

    def __init__(self):
        self.outfile = constants.NOUT

    def run(self):
        """Run the cryostat calculations.

        This method runs the cryostat calculations,
        including the calculation of the cryostat geometry.
        """
        # Calculate cryostat geometry
        self.external_cryo_geometry()

    def external_cryo_geometry(self):
        """Calculate cryostat geometry.

        This method calculates the geometry of the cryostat, i
        ncluding the inboard radius,
        the vertical clearance between the uppermost PF coil and the cryostat lid,
        the half-height of the cryostat,
        the vertical clearance between the TF coil and the cryostat,
        the cryostat volume,
        the vacuum vessel mass,
        and the sum of internal vacuum vessel and cryostat masses.
        """
        # Cryostat radius [m]
        # Take radius of furthest PF coil and add clearance
        self.data.fwbs.r_cryostat_inboard = _cryostat_radius(
            _pf_max(self.data.pf_coil.r_pf_coil_outer), self.data.fwbs.dr_pf_cryostat
        )

        # Clearance between uppermost PF coil and cryostat lid [m].
        # Scaling from ITER by M. Kovari
        self.data.blanket.dz_pf_cryostat = _pf_clearance(
            self.data.build.f_z_cryostat, self.data.fwbs.r_cryostat_inboard
        )

        # Half-height of cryostat [m]
        # Take height of furthest PF coil and add clearance
        self.data.fwbs.z_cryostat_half_inside = _cryostat_height(
            _pf_max(self.data.pf_coil.z_pf_coil_upper), self.data.blanket.dz_pf_cryostat
        )

        # Vertical clearance between TF coil and cryostat (m)
        self.data.buildings.dz_tf_cryostat = _tf_clearance(
            self.data.fwbs.z_cryostat_half_inside,
            self.data.build.z_tf_inside_half,
            self.data.build.dr_tf_inboard,
        )

        # Internal cryostat space volume [m^3]
        self.data.fwbs.vol_cryostat_internal = _internal_volume(
            self.data.fwbs.r_cryostat_inboard, self.data.fwbs.z_cryostat_half_inside
        )

        # Cryostat structure volume [m^3]
        # Calculate by taking the volume of the outer cryostat
        # and subtracting the volume of the inner cryostat
        self.data.fwbs.vol_cryostat = _structure_volume(
            self.data.fwbs.r_cryostat_inboard,
            self.data.build.dr_cryostat,
            self.data.fwbs.z_cryostat_half_inside,
            self.data.fwbs.vol_cryostat_internal,
        )

        # Sum of internal vacuum vessel and cryostat masses (kg)
        self.data.fwbs.dewmkg = _combined_mass(
            self.data.fwbs.vol_vv, self.data.fwbs.vol_cryostat, self.data.fwbs.den_steel
        )

    def output(self):
        """Outputs the cryostat geometry details to the output file."""
        po.oheadr(self.outfile, "Cryostat build")

        po.ovarre(
            self.outfile,
            "Cryostat thickness (m)",
            "(dr_cryostat)",
            self.data.build.dr_cryostat,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Cryostat internal radius (m)",
            "(r_cryostat_inboard)",
            self.data.fwbs.r_cryostat_inboard,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Cryostat internal half height (m)",
            "(z_cryostat_half_inside)",
            self.data.fwbs.z_cryostat_half_inside,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Vertical clearance from highest PF coil to cryostat (m)",
            "(dz_pf_cryostat)",
            self.data.blanket.dz_pf_cryostat,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Cryostat structure volume (m³)",
            "(vol_cryostat)",
            self.data.fwbs.vol_cryostat,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Cryostat internal volume (m³)",
            "(vol_cryostat_internal)",
            self.data.fwbs.vol_cryostat_internal,
            "OP ",
        )
