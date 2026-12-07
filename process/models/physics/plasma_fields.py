"""Module for calculating plasma magnetic fields."""

import logging
from typing import overload

import numba as nb
import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.model import Model
from process.data_structure.physics_variables import PlasmaCurrentModel
from process.models.physics.plasma_current import PlasmaCurrent

logger = logging.getLogger(__name__)


def _surface_averaged_poloidal_field_ampere(
    cur_plasma: float, len_plasma_poloidal: float
) -> float:
    """Surface-averaged poloidal field from Ampere's law.

    Parameters
    ----------
    cur_plasma :
        Plasma current [A].
    len_plasma_poloidal :
        Plasma poloidal length [m].

    Returns
    -------
    :
        surface-averaged poloidal field in Tesla ⟨Bₚ(a)⟩.
    """
    return constants.RMU0 * cur_plasma / len_plasma_poloidal


def _surface_averaged_poloidal_field_peng(
    b_plasma_toroidal_on_axis: float, q95: float, aspect: float, ff1: float, ff2: float
) -> float:
    """Surface-averaged poloidal field from the Peng, Galambos and Shipe (1992)
    relation, given the poloidal field coefficients ff1 and ff2.

    Parameters
    ----------
    b_plasma_toroidal_on_axis :
        Toroidal field on axis [T].
    q95 :
        95% flux surface safety factor.
    aspect :
        Plasma aspect ratio.
    ff1 :
        First poloidal field coefficient from PlasmaCurrent.plascar_bpol
    ff2 :
        Second poloidal field coefficient from PlasmaCurrent.plascar_bpol

    Returns
    -------
    :
        surface-averaged poloidal field in Tesla ⟨Bₚ(a)⟩.
    """
    # Transform q95 to qbar by inverting q95 = 1.3 * qbar * (1 - eps)^0.6
    # (Muldrew et al., Fusion Eng. Des. 154 (2020) 111530, Eq. 19),
    # consistent with PlasmaCurrent.calculate_plasma_current_peng
    qbar = q95 / (1.3e0 * (1.0e0 - (1 / aspect)) ** 0.6e0)

    return b_plasma_toroidal_on_axis * (ff1 + ff2) / (2.0 * np.pi * qbar)


@overload
def _toroidal_field_at_radius(r0_b0: float, radius: float) -> float: ...


@overload
def _toroidal_field_at_radius(r0_b0: float, radius: np.ndarray) -> np.ndarray: ...


@nb.njit(cache=True, inline="always")
def _toroidal_field_at_radius(
    r0_b0: float, radius: float | np.ndarray
) -> float | np.ndarray:
    """Evaluate the vacuum toroidal field [T] from R₀B₀ [T m] and R [m]."""
    return r0_b0 / radius


@nb.njit(cache=True)
def _plasma_inboard_toroidal_field(
    b_plasma_toroidal_on_axis: float, rmajor: float, rminor: float
) -> float:
    """Toroidal field at the plasma inboard midplane (Bᴛ(R₀-a)).

    Parameters
    ----------
    b_plasma_toroidal_on_axis :
        Toroidal field on axis [T].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].

    Returns
    -------
    :
        Toroidal field at the plasma inboard midplane [T].
    """
    return _toroidal_field_at_radius(rmajor * b_plasma_toroidal_on_axis, rmajor - rminor)


@nb.njit(cache=True)
def _plasma_outboard_toroidal_field(
    b_plasma_toroidal_on_axis: float, rmajor: float, rminor: float
) -> float:
    """Toroidal field at the plasma outboard midplane (Bᴛ(R₀+a)).

    Parameters
    ----------
    b_plasma_toroidal_on_axis :
        Toroidal field on axis [T].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].

    Returns
    -------
    :
        Toroidal field at the plasma outboard midplane [T].
    """
    return _toroidal_field_at_radius(rmajor * b_plasma_toroidal_on_axis, rmajor + rminor)


@nb.njit(cache=True)
def _toroidal_field_profile(
    b_plasma_toroidal_on_axis: float,
    rmajor: float,
    rminor: float,
    n_plasma_profile_elements: int,
) -> np.ndarray:
    """Toroidal field profile across the plasma midplane.

    Parameters
    ----------
    b_plasma_toroidal_on_axis :
        Toroidal field on axis [T].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].
    n_plasma_profile_elements :
        Number of elements to use in the plasma profile calculation.

    Returns
    -------
    :
        Toroidal field profile [T], length 2 * n_plasma_profile_elements
    """
    # Calculate the toroidal field across the plasma
    # Calculate the toroidal field profile across the plasma (1/R dependence)
    # Double element size to include both sides of the plasma
    rho = np.linspace(rmajor - rminor, rmajor + rminor, 2 * n_plasma_profile_elements)

    # Avoid division by zero at the magnetic axis
    rho = np.where(rho == 0, 1e-10, rho)
    return _toroidal_field_at_radius(rmajor * b_plasma_toroidal_on_axis, rho)


@nb.njit(cache=True)
def _total_magnetic_field(b_plasma_toroidal: float, b_plasma_poloidal: float) -> float:
    """Total magnetic field from toroidal and poloidal components.

    Parameters
    ----------
    b_plasma_toroidal :
        Toroidal field at point of interest [T].
    b_plasma_poloidal :
        Poloidal field at point of interest [T].

    Returns
    -------
    :
        Total magnetic field at the plasma edge [T].
    """
    return np.sqrt(b_plasma_toroidal**2 + b_plasma_poloidal**2)


def _plasma_magnetic_flux_angle(
    b_plasma_toroidal: float, b_plasma_poloidal: float
) -> float:
    """Magnetic flux angle from the midplane.

    Parameters
    ----------
    b_plasma_toroidal :
        Toroidal field at point of interest [T].
    b_plasma_poloidal :
        Poloidal field at point of interest [T].

    Returns
    -------
    :
        Magnetic flux angle at the plasma edge [degrees].
    """
    return np.degrees(np.arctan(b_plasma_poloidal / b_plasma_toroidal))


class PlasmaFields(Model):
    """Model for calculating plasma magnetic fields."""

    def __init__(self):
        self.outfile = constants.NOUT
        self.mfile = constants.MFILE
        self.current = PlasmaCurrent()

    def run(self):
        """Run the model. This model cannot yet be 'run'."""

    def calculate_surface_averaged_poloidal_field(
        self,
        i_plasma_current: int,
        cur_plasma: float,
        q95: float,
        aspect: float,
        b_plasma_toroidal_on_axis: float,
        kappa: float,
        triang: float,
        len_plasma_poloidal: float,
    ) -> float:
        """Function to calculate surface-averaged poloidal field (⟨Bₚ(a)⟩) from the
        plasma current

        This function calculates the surface-averaged poloidal field from the plasma
        current in Tesla, using a simple calculation using Ampere's law for conventional
        tokamaks, or for TARTs, a scaling from Peng, Galambos and
        Shipe (1992).

        Parameters
        ----------
        i_plasma_current :
            Current scaling model to use.
        cur_plasma :
            Plasma current [A].
        q95 :
            95% flux surface safety factor.
        aspect :
            Plasma aspect ratio.
        b_plasma_toroidal_on_axis :
            Toroidal field on axis [T].
        kappa :
            Plasma elongation.
        triang :
            Plasma triangularity.
        len_plasma_poloidal :
            Plasma poloidal length [m].

        Returns
        -------
        :
            surface-averaged poloidal field in Tesla ⟨Bₚ(a)⟩.


        References
        ----------
        [1] J D Galambos, STAR Code : Spherical Tokamak Analysis and Reactor Code,
        unpublished internal Oak Ridge document

        [2] Peng, Y. K. M., Galambos, J. D., & Shipe, P. C. (1992).
        'Small Tokamaks for Fusion Technology Testing'. Fusion Technology, 21(3P2A),
        1729-1738. https://doi.org/10.13182/FST92-A29971

        """
        # Use Ampere's law using the plasma poloidal cross-section this simply returns
        # ⟨Bₚ(a)⟩
        if i_plasma_current != PlasmaCurrentModel.PENG_DIVERTOR_SCALING:
            return _surface_averaged_poloidal_field_ampere(
                cur_plasma, len_plasma_poloidal
            )
        # Use the relation from Peng, Galambos and Shipe (1992) [STAR code] otherwise
        ff1, ff2, _, _ = self.current.plascar_bpol(
            aspect=aspect, eps=(1 / aspect), kappa=kappa, triang=triang
        )

        return _surface_averaged_poloidal_field_peng(
            b_plasma_toroidal_on_axis, q95, aspect, ff1, ff2
        )

    @staticmethod
    def calculate_plasma_inboard_toroidal_field(
        b_plasma_toroidal_on_axis: float, rmajor: float, rminor: float
    ) -> float:
        """Calculate the toroidal field at the plasma inboard midplane (Bᴛ(R₀-a))

        Parameters
        ----------
        b_plasma_toroidal_on_axis :
            Toroidal field on axis [T].
        rmajor :
            Plasma major radius [m].
        rminor :
            Plasma minor radius [m].

        Returns
        -------
        :
            Toroidal field at the plasma inboard midplane [T].
        """
        return _plasma_inboard_toroidal_field(b_plasma_toroidal_on_axis, rmajor, rminor)

    @staticmethod
    def calculate_plasma_outboard_toroidal_field(
        b_plasma_toroidal_on_axis: float, rmajor: float, rminor: float
    ) -> float:
        """Calculate the toroidal field at the plasma outboard midplane (Bᴛ(R₀+a))

        Parameters
        ----------
        b_plasma_toroidal_on_axis :
            Toroidal field on axis [T].
        rmajor :
            Plasma major radius [m].
        rminor :
            Plasma minor radius [m].

        Returns
        -------
        :
            Toroidal field at the plasma outboard midplane [T].
        """
        return _plasma_outboard_toroidal_field(b_plasma_toroidal_on_axis, rmajor, rminor)

    @staticmethod
    def calculate_toroidal_field_profile(
        b_plasma_toroidal_on_axis: float,
        rmajor: float,
        rminor: float,
        n_plasma_profile_elements: int,
    ) -> np.ndarray:
        """Calculate the toroidal field profile across the plasma midplane

        Parameters
        ----------
        b_plasma_toroidal_on_axis :
            Toroidal field on axis [T].
        rmajor :
            Plasma major radius [m].
        rminor :
            Plasma minor radius [m].
        n_plasma_profile_elements :
            Number of elements to use in the plasma profile calculation.
        """
        return _toroidal_field_profile(
            b_plasma_toroidal_on_axis, rmajor, rminor, n_plasma_profile_elements
        )

    @staticmethod
    def calculate_total_magnetic_field(
        b_plasma_toroidal: float, b_plasma_poloidal: float
    ) -> float:
        """Calculate the total magnetic field at the plasma edge

        Parameters
        ----------
        b_plasma_toroidal :
            Toroidal field at point of interest [T].
        b_plasma_poloidal :
            Poloidal field at point of interest [T].

        Returns
        -------
        :
            Total magnetic field at the plasma edge [T].
        """
        return _total_magnetic_field(b_plasma_toroidal, b_plasma_poloidal)

    @staticmethod
    def calculate_plasma_magnetic_flux_angle(
        b_plasma_toroidal: float, b_plasma_poloidal: float
    ) -> float:
        """Calculate the magnetic flux angle from the midplane in the plasma based on
        the toroidal and poloidal magnetic fields strengths

        Parameters
        ----------
        b_plasma_toroidal :
            Toroidal field at point of interest [T].
        b_plasma_poloidal :
            Poloidal field at point of interest [T].

        Returns
        -------
        :
            Magnetic flux angle at the plasma edge [degrees].
        """
        return _plasma_magnetic_flux_angle(b_plasma_toroidal, b_plasma_poloidal)

    def output(self):
        """Output plasma magnetic fields data."""
        po.oheadr(self.outfile, "Plasma magnetic fields")

        po.ovarre(
            self.outfile,
            "Vertical field at plasma (Bᵥ) [T]",
            "(b_plasma_vertical_required)",
            self.data.physics.b_plasma_vertical_required,
            "OP ",
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Vacuum toroidal field at R₀ (Bᴛ(R₀)) [T]",
            "(b_plasma_toroidal_on_axis)",
            self.data.physics.b_plasma_toroidal_on_axis,
        )
        po.ovarre(
            self.outfile,
            "Toroidal field at plasma inboard (Bᴛ(R₀-a)) [T]",
            "(b_plasma_inboard_toroidal)",
            self.data.physics.b_plasma_inboard_toroidal,
        )
        po.ovarre(
            self.outfile,
            "Toroidal field at plasma outboard (Bᴛ(R₀+a)) [T]",
            "(b_plasma_outboard_toroidal)",
            self.data.physics.b_plasma_outboard_toroidal,
        )

        for i in range(len(self.data.physics.b_plasma_toroidal_profile)):
            po.ovarre(
                self.mfile,
                f"Toroidal field in plasma at point {i}",
                f"b_plasma_toroidal_profile{i}",
                self.data.physics.b_plasma_toroidal_profile[i],
            )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Plasma surface averaged poloidal field (⟨Bₚₒₗ(a)⟩) [T]",
            "(b_plasma_surface_poloidal_average)",
            self.data.physics.b_plasma_surface_poloidal_average,
            "OP ",
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Outboard plasma magnetic flux angle from midplane [deg]",
            "(deg_b_plasma_outboard_flux_midplane)",
            self.data.physics.deg_b_plasma_outboard_flux_midplane,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Inboard plasma magnetic flux angle from midplane [deg]",
            "(deg_b_plasma_inboard_flux_midplane)",
            self.data.physics.deg_b_plasma_inboard_flux_midplane,
            "OP ",
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Total field (Bₜₒₜ) [T]",
            "(b_plasma_total)",
            self.data.physics.b_plasma_total,
            "OP ",
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Total field at inboard (Bₜₒₜ(R₀-a)) [T]",
            "(b_plasma_inboard_total)",
            self.data.physics.b_plasma_inboard_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total field at outboard (Bₜₒₜ(R₀+a)) [T]",
            "(b_plasma_outboard_total)",
            self.data.physics.b_plasma_outboard_total,
            "OP ",
        )
