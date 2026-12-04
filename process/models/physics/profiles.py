"""Module for plasma profile definitions and utilities.

This module provides abstract base classes and implementations for creating
and managing plasma profiles such as temperature and density distributions.

Numerical calculations are implemented as module-level kernels that receive
resolved numerical operands only. Model selection (``IntEnum`` conversion and
``match``/``if`` dispatch) and state effects (writes, logging, exceptions) remain
in the adapter methods of the profile classes.
"""

import logging
from abc import ABC, abstractmethod
from enum import IntEnum, unique
from types import DynamicClassAttribute

import numpy as np
import scipy as sp

from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.models.physics.density_limit import PlasmaDensityLimit

logger = logging.getLogger(__name__)


@unique
class PlasmaProfileShapeType(IntEnum):
    """Enum for i_plasma_pedestal method types"""

    PARABOLIC_PROFILE = (0, "Parabolic Profile (L-mode)")
    PEDESTAL_PROFILE = (1, "Pedestal Profile (H-mode)")

    def __new__(cls, value: int, description: str):
        """Create a new PlasmaProfileShapeType instance."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._description_ = description
        return obj

    @DynamicClassAttribute
    def description(self):
        """The description of the plasma profile shape."""
        return self._description_


class Profile(Model, ABC):
    """Abstract base class used to create and hold profiles (temperature, density)"""

    def __init__(self):
        """
        Initialize a Profiles object.

        Attributes
        ----------
        - profile_size (int): The size of the profile.
        - profile_x (ndarray): An array of values ranging from 0 to profile_size-1.
        - profile_y (ndarray): An array of zeros with length profile_size.
        - profile_integ (int): The integral of the profile_y array.
        - profile_dx (int): The step size between consecutive values in profile_x.
        """
        self.profile_integ = 0
        self.profile_dx = 0

    def run(self):
        """Initialise profile_x and profile_y"""
        self.profile_x = np.arange(
            self.data.physics.n_plasma_profile_elements, dtype=float
        )
        self.profile_y = np.zeros(self.data.physics.n_plasma_profile_elements)

    def output(self):
        """Profile model doesn't have any output"""

    def normalise_profile_x(self) -> None:
        """Normalizes the x-dimension of the profile.

        This method divides the values in the `profile_x` attribute by the maximum value
        in the `profile_x` array, resulting in a normalized version of the x-dimension.

        Example:
            If `profile_x` is [1, 2, 3, 4, 5], after normalization it will become
            [0.2, 0.4, 0.6, 0.8, 1.0].

        Note:
            This method modifies the `profile_x` attribute in-place.


        """
        self.profile_x[...] = normalised_profile_x(self.profile_x)

    def calculate_profile_dx(self) -> None:
        """Calculates the differential between points in the profile.

        This method calculates the differential between points in the profile by
        dividing the maximum x value in the profile by the difference in size between
        the points. The result is stored in the `profile_dx` attribute.
        """
        self.profile_dx = profile_spacing(
            self.profile_x, self.data.physics.n_plasma_profile_elements
        )

    @abstractmethod
    def calculate_profile_y(self) -> None:
        """Use a profile function to act on self.profile_x to calculate and set the
        values of self.profile_y.
        """

    def integrate_profile_y(self) -> None:
        """Integrate profile_y values using scipy.integrate.simpson() function.

        This method calculates the integral of the profile_y values using the Simpson's
        rule provided by the scipy.integrate.simpson() function. The integral is stored
        in the `profile_integ` attribute.
        """
        self.profile_integ = profile_integral(
            self.profile_y, self.profile_x, self.profile_dx
        )


@unique
class DensityProfilePedestalType(IntEnum):
    """Enum for i_nd_plasma_pedestal_separatrix types"""

    USER_INPUT = (0, "User input direct values")
    GREENWALD_FRACTION = (1, "Fractions of the Greenwald limit")

    def __new__(cls, value: int, description: str):
        """Create a new DensityProfilePedestalType instance.

        Parameters
        ----------
            value: Integer value for the enum member.
            description: Human-readable description for the enum member.
        """
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._description_ = description
        return obj

    @DynamicClassAttribute
    def description(self):
        """The description of the plasma profile shape."""
        return self._description_


def normalised_profile_x(profile_x: np.ndarray) -> np.ndarray:
    """Normalise a profile x-grid by its maximum value.

    Parameters
    ----------
    profile_x :
        The x-values of the profile (unnormalised) [dimensionless].

    Returns
    -------
    :
        A new array equal to ``profile_x / max(profile_x)``.
    """
    return profile_x / max(profile_x)


def profile_spacing(profile_x: np.ndarray, n_profile_elements: int) -> float:
    """Calculate the uniform spacing between profile points.

    Parameters
    ----------
    profile_x :
        The normalised x-values of the profile [dimensionless].
    n_profile_elements :
        The number of points in the profile.

    Returns
    -------
    :
        The spacing ``max(profile_x) / (n_profile_elements - 1)`` [dimensionless].
    """
    return max(profile_x) / (n_profile_elements - 1)


def profile_integral(
    profile_y: np.ndarray, profile_x: np.ndarray, profile_dx: float
) -> float:
    """Integrate a profile using Simpson's rule.

    Parameters
    ----------
    profile_y :
        The y-values of the profile.
    profile_x :
        The x-values of the profile.
    profile_dx :
        The spacing between consecutive x-values in the profile.

    Returns
    -------
    :
        The integral of ``profile_y`` over ``profile_x``.
    """
    return sp.integrate.simpson(profile_y, x=profile_x, dx=profile_dx)


def density_parabolic_profile_y(
    rho: np.ndarray, nd_on_axis: float, alphan: float
) -> np.ndarray:
    """Calculate a parabolic electron density profile.

    Parameters
    ----------
    rho :
        Normalised minor radius (ρ) vector.
    nd_on_axis :
        Central number density (n₀) [m⁻³].
    alphan :
        Density peaking parameter (αₙ).

    Returns
    -------
    :
        Electron density at each ρ position [m⁻³].
    """  # noqa: RUF002
    return nd_on_axis * (1 - rho**2) ** alphan


def density_pedestal_profile_y(
    rho: np.ndarray,
    radius_plasma_pedestal_density_norm: float,
    nd_on_axis: float,
    nd_pedestal: float,
    nd_separatrix: float,
    alphan: float,
) -> np.ndarray:
    """Calculate a pedestalised electron density profile.

    Parameters
    ----------
    rho :
        Normalised minor radius (ρ) vector.
    radius_plasma_pedestal_density_norm :
        Normalised minor radius pedestal position (ρₙ,pedestal).
    nd_on_axis :
        Central number density (n₀) [m⁻³].
    nd_pedestal :
        Pedestal density (n_pedestal) [m⁻³].
    nd_separatrix :
        Separatrix density (n_sep) [m⁻³].
    alphan :
        Density peaking parameter (αₙ).

    Returns
    -------
    :
        A new array of electron density at each ρ position [m⁻³].
    """  # noqa: RUF002
    profile_y = np.zeros(rho.shape)
    rho_index = rho <= radius_plasma_pedestal_density_norm
    profile_y[rho_index] = (
        nd_pedestal
        + (nd_on_axis - nd_pedestal)
        * (1 - (rho[rho_index] / radius_plasma_pedestal_density_norm) ** 2) ** alphan
    )
    # Invert the rho_index
    profile_y[~rho_index] = nd_separatrix + (nd_pedestal - nd_separatrix) * (
        1 - rho[~rho_index]
    ) / (1 - radius_plasma_pedestal_density_norm)
    return profile_y


def pedestal_density_on_axis(
    radius_plasma_pedestal_density_norm: float,
    nd_pedestal: float,
    nd_separatrix: float,
    nd_vol_average: float,
    alphan: float,
) -> float:
    """Calculate the raw core density (n₀) of a pedestalised profile.

    Parameters
    ----------
    radius_plasma_pedestal_density_norm :
        Normalised minor radius pedestal position (ρₙ,pedestal).
    nd_pedestal :
        The pedestal density (n_pedestal) [m⁻³].
    nd_separatrix :
        The separatrix density (n_sep) [m⁻³].
    nd_vol_average :
        The volume averaged density (⟨n⟩) [m⁻³].
    alphan :
        The density peaking parameter (αₙ).

    Returns
    -------
    :
        The core on-axis density (n₀) [m⁻³], before any non-negativity fallback.
    """
    return (
        1
        / (3 * radius_plasma_pedestal_density_norm**2)
        * (
            3 * nd_vol_average * (1 + alphan)
            + nd_separatrix
            * (1 + alphan)
            * (
                -2
                + radius_plasma_pedestal_density_norm
                + radius_plasma_pedestal_density_norm**2
            )
            - nd_pedestal
            * (
                (1 + alphan) * (1 + radius_plasma_pedestal_density_norm)
                + (alphan - 2) * radius_plasma_pedestal_density_norm**2
            )
        )
    )


def parabolic_density_on_axis(nd_vol_average: float, alphan: float) -> float:
    """Calculate the raw core density (n₀) of a parabolic profile.

    Parameters
    ----------
    nd_vol_average :
        The volume averaged density (⟨n⟩) [m⁻³].
    alphan :
        The density peaking parameter (αₙ).

    Returns
    -------
    :
        The core on-axis density (n₀) [m⁻³], before any non-negativity fallback.
    """
    return nd_vol_average * (1.0 + alphan)


def clip_negative_density_on_axis(nd_on_axis: float) -> tuple[float, bool]:
    """Apply the non-negative fallback to a core density.

    Parameters
    ----------
    nd_on_axis :
        The raw core density (n₀) [m⁻³].

    Returns
    -------
    :
        A tuple ``(nd_on_axis, clamped)``. ``nd_on_axis`` is ``1.0e-6`` [m⁻³] when the
        raw value is negative, otherwise the raw value. ``clamped`` is ``True`` when
        the fallback was applied.
    """
    if nd_on_axis < 0.0:
        return 1.0e-6, True
    return nd_on_axis, False


def _resolve_density_on_axis(nd_on_axis_raw: float) -> float:
    """Apply the non-negative fallback to a core density and log when it is used.

    Parameters
    ----------
    nd_on_axis_raw :
        The raw core density (n₀) [m⁻³].

    Returns
    -------
    :
        The core density (n₀) [m⁻³] after the fallback.
    """
    nd_on_axis, clamped = clip_negative_density_on_axis(nd_on_axis_raw)
    if clamped:
        # Allows solver to continue and
        # warns the user to raise the lower bound on nd_plasma_electrons_vol_avg
        # if the run did not converge
        logger.error(
            "nd_on_axis is going negative when solving. Please raise the value of "
            "nd_plasma_electrons_vol_avg (⟨nₑ⟩) and/or its lower limit."
        )
    return nd_on_axis


def greenwald_fraction_from_density(nd: float, nd_greenwald_limit: float) -> float:
    """Convert a density to a fraction of the Greenwald density limit.

    Parameters
    ----------
    nd :
        Density [m⁻³].
    nd_greenwald_limit :
        Greenwald density limit [m⁻³].

    Returns
    -------
    :
        Fraction of the Greenwald density limit [dimensionless].
    """
    return nd / nd_greenwald_limit


def density_from_greenwald_fraction(
    greenwald_fraction: float, nd_greenwald_limit: float
) -> float:
    """Convert a fraction of the Greenwald density limit to a density.

    Parameters
    ----------
    greenwald_fraction :
        Fraction of the Greenwald density limit [dimensionless].
    nd_greenwald_limit :
        Greenwald density limit [m⁻³].

    Returns
    -------
    :
        Density [m⁻³].
    """
    return greenwald_fraction * nd_greenwald_limit


def ion_density_on_axis(
    nd_ions_total_vol_avg: float, nd_electrons_vol_avg: float, nd_electron_on_axis: float
) -> float:
    """Scale the electron core density to the total ion core density.

    Parameters
    ----------
    nd_ions_total_vol_avg :
        Volume averaged total ion density (⟨nᵢ⟩) [m⁻³].
    nd_electrons_vol_avg :
        Volume averaged electron density (⟨nₑ⟩) [m⁻³].
    nd_electron_on_axis :
        Central electron density (n₀,ₑ) [m⁻³].

    Returns
    -------
    :
        Central total ion density [m⁻³].
    """
    return nd_ions_total_vol_avg / nd_electrons_vol_avg * nd_electron_on_axis


class ElectronDensityProfile(Profile):
    """Electron density (nₑ) profile class. Contains a function to calculate the electron
    density profile and store the data.
    """

    def run(self):
        """Subroutine which calls profile functions and stores neprofile data."""
        super().run()
        self.normalise_profile_x()
        self.calculate_profile_dx()
        self.set_physics_variables()
        self.calculate_profile_y(
            rho=self.profile_x,
            radius_plasma_pedestal_density_norm=self.data.physics.radius_plasma_pedestal_density_norm,
            nd_on_axis=self.data.physics.nd_plasma_electron_on_axis,
            nd_pedestal=self.data.physics.nd_plasma_pedestal_electron,
            nd_separatrix=self.data.physics.nd_plasma_separatrix_electron,
            alphan=self.data.physics.alphan,
        )
        self.integrate_profile_y()

    def calculate_profile_y(
        self,
        rho: np.ndarray,
        radius_plasma_pedestal_density_norm: float,
        nd_on_axis: float,
        nd_pedestal: float,
        nd_separatrix: float,
        alphan: float,
    ) -> None:
        """Calculates the number density at each normalised minor radius (ρ) position.

        Parameters
        ----------
        rho :
            Normalised minor radius (ρ) vector.
        radius_plasma_pedestal_density_norm :
            Normalised minor radius pedestal position (ρₙ,pedestal).
        nd_on_axis :
            Central number density (n₀) [m⁻³].
        nd_pedestal :
            Pedestal density (n_pedestal) [m⁻³].
        nd_separatrix :
            Separatrix density (n_sep) [m⁻³].
        alphan :
            Density peaking parameter (αₙ).
        """  # noqa: RUF002
        if (
            PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal)
            == PlasmaProfileShapeType.PARABOLIC_PROFILE
        ):
            self.profile_y = density_parabolic_profile_y(rho, nd_on_axis, alphan)

        # Input checks

        if nd_on_axis < nd_pedestal:
            logger.info(
                "NPROFILE: Pedestal density is higher than core density. nd_pedestal=%s,"
                " nd_on_axis=%s",
                nd_pedestal,
                nd_on_axis,
            )
        # Written in place; this overwrites the parabolic values on the parabolic path.
        self.profile_y[...] = density_pedestal_profile_y(
            rho,
            radius_plasma_pedestal_density_norm,
            nd_on_axis,
            nd_pedestal,
            nd_separatrix,
            alphan,
        )

    @staticmethod
    def calculate_pedestal_profile_on_axis_density(
        radius_plasma_pedestal_density_norm: float,
        nd_pedestal: float,
        nd_separatrix: float,
        nd_vol_average: float,
        alphan: float,
    ) -> float:
        """Calculates the core density (n₀) of a pedestalised profile.

        Parameters
        ----------
        radius_plasma_pedestal_density_norm :
            Normalised minor radius pedestal position (ρₙ,pedestal).
        nd_pedestal: float,
            The pedestal density (n_pedestal) [m⁻³].
        nd_separatrix: float,
            The separatrix density (n_sep) [m⁻³].
        nd_vol_average: float,
            The volume averaged density (⟨n⟩) [m⁻³].
        alphan: float,
            The density peaking parameter (αₙ).

        Returns
        -------
        :
            The core on-axis density (n₀) [m⁻³].
        """
        return _resolve_density_on_axis(
            pedestal_density_on_axis(
                radius_plasma_pedestal_density_norm=radius_plasma_pedestal_density_norm,
                nd_pedestal=nd_pedestal,
                nd_separatrix=nd_separatrix,
                nd_vol_average=nd_vol_average,
                alphan=alphan,
            )
        )

    @staticmethod
    def calculate_parabolic_profile_on_axis_density(
        nd_vol_average: float, alphan: float
    ) -> float:
        """Calculates the core density (n₀) of a parabolic profile.

        Parameters
        ----------
        nd_vol_average: float,
            The volume averaged density (⟨n⟩) [m⁻³].
        alphan: float,
            The density peaking parameter (αₙ).

        Returns
        -------
        :
            The core on-axis density (n₀) [m⁻³].
        """
        return _resolve_density_on_axis(
            parabolic_density_on_axis(nd_vol_average=nd_vol_average, alphan=alphan)
        )

    def set_pedestal_and_separatrix_values(self):
        """Sets the pedestal and separatrix density values based on the user input
        or greenwald fraction method.
        """
        match DensityProfilePedestalType(
            self.data.physics.i_nd_plasma_pedestal_separatrix
        ):
            case DensityProfilePedestalType.USER_INPUT:
                self.data.physics.f_nd_plasma_pedestal_greenwald = greenwald_fraction_from_density(  # noqa: E501
                    nd=self.data.physics.nd_plasma_pedestal_electron,
                    nd_greenwald_limit=PlasmaDensityLimit.calculate_greenwald_density_limit(
                        c_plasma=self.data.physics.plasma_current,
                        rminor=self.data.physics.rminor,
                    ),
                )

                self.data.physics.f_nd_plasma_separatrix_greenwald = greenwald_fraction_from_density(  # noqa: E501
                    nd=self.data.physics.nd_plasma_separatrix_electron,
                    nd_greenwald_limit=PlasmaDensityLimit.calculate_greenwald_density_limit(
                        c_plasma=self.data.physics.plasma_current,
                        rminor=self.data.physics.rminor,
                    ),
                )
            case DensityProfilePedestalType.GREENWALD_FRACTION:
                self.data.physics.nd_plasma_pedestal_electron = density_from_greenwald_fraction(  # noqa: E501
                    greenwald_fraction=self.data.physics.f_nd_plasma_pedestal_greenwald,
                    nd_greenwald_limit=PlasmaDensityLimit.calculate_greenwald_density_limit(
                        c_plasma=self.data.physics.plasma_current,
                        rminor=self.data.physics.rminor,
                    ),
                )
                self.data.physics.nd_plasma_separatrix_electron = density_from_greenwald_fraction(  # noqa: E501
                    greenwald_fraction=self.data.physics.f_nd_plasma_separatrix_greenwald,
                    nd_greenwald_limit=PlasmaDensityLimit.calculate_greenwald_density_limit(
                        c_plasma=self.data.physics.plasma_current,
                        rminor=self.data.physics.rminor,
                    ),
                )

    def set_physics_variables(self):
        """Calculates and sets physics variables required for the profile."""
        match DensityProfilePedestalType(
            self.data.physics.i_nd_plasma_pedestal_separatrix
        ):
            case PlasmaProfileShapeType.PARABOLIC_PROFILE:
                self.data.physics.nd_plasma_electron_on_axis = (
                    self.calculate_parabolic_profile_on_axis_density(
                        nd_vol_average=self.data.physics.nd_plasma_electrons_vol_avg,
                        alphan=self.data.physics.alphan,
                    )
                )

            case PlasmaProfileShapeType.PEDESTAL_PROFILE:
                self.data.physics.nd_plasma_electron_on_axis = self.calculate_pedestal_profile_on_axis_density(  # noqa: E501
                    radius_plasma_pedestal_density_norm=self.data.physics.radius_plasma_pedestal_density_norm,
                    nd_pedestal=self.data.physics.nd_plasma_pedestal_electron,
                    nd_separatrix=self.data.physics.nd_plasma_separatrix_electron,
                    nd_vol_average=self.data.physics.nd_plasma_electrons_vol_avg,
                    alphan=self.data.physics.alphan,
                )
        self.data.physics.nd_plasma_ions_on_axis = ion_density_on_axis(
            nd_ions_total_vol_avg=self.data.physics.nd_plasma_ions_total_vol_avg,
            nd_electrons_vol_avg=self.data.physics.nd_plasma_electrons_vol_avg,
            nd_electron_on_axis=self.data.physics.nd_plasma_electron_on_axis,
        )


def temp_parabolic_profile_y(
    rho: np.ndarray, temp_on_axis_kev: float, alphat: float
) -> np.ndarray:
    """Calculate a parabolic electron temperature profile.

    Parameters
    ----------
    rho :
        Normalised minor radius (ρ) vector.
    temp_on_axis_kev :
        Central on-axis temperature (T₀) [keV].
    alphat :
        Temperature peaking parameter (αₜ).

    Returns
    -------
    :
        Electron temperature at each ρ position [keV], floored at ``1e-8`` [keV].
    """  # noqa: RUF002
    # profile values of 0 cause divide by 0 errors so ensure the profile value
    # is at least 1e-8
    # which is small enough that it won't make a difference to any calculations
    return np.maximum(temp_on_axis_kev * (1 - rho**2) ** alphat, 1e-8)


def temp_pedestal_profile_y(
    rho: np.ndarray,
    radius_plasma_pedestal_temp_norm: float,
    temp_on_axis_kev: float,
    temp_pedestal_kev: float,
    temp_separatrix_kev: float,
    alphat: float,
    tbeta: float,
) -> np.ndarray:
    """Calculate a pedestalised electron temperature profile.

    Parameters
    ----------
    rho :
        Normalised minor radius (ρ) vector.
    radius_plasma_pedestal_temp_norm :
        Normalised minor radius pedestal position (ρₜ,pedestal).
    temp_on_axis_kev :
        Central on-axis temperature (T₀) [keV].
    temp_pedestal_kev :
        Pedestal temperature (T_pedestal) [keV].
    temp_separatrix_kev :
        Separatrix temperature (T_separatrix) [keV].
    alphat :
        Temperature peaking parameter (αₜ).
    tbeta :
        Second temperature exponent (βₜ).

    Returns
    -------
    :
        A new array of electron temperature at each ρ position [keV].
    """  # noqa: RUF002
    profile_y = np.zeros(rho.shape)
    rho_index = rho <= radius_plasma_pedestal_temp_norm
    profile_y[rho_index] = (
        temp_pedestal_kev
        + (temp_on_axis_kev - temp_pedestal_kev)
        * (1 - (rho[rho_index] / radius_plasma_pedestal_temp_norm) ** tbeta) ** alphat
    )
    profile_y[~rho_index] = temp_separatrix_kev + (
        temp_pedestal_kev - temp_separatrix_kev
    ) * (1 - rho[~rho_index]) / (1 - radius_plasma_pedestal_temp_norm)
    return profile_y


def pedestal_temperature_on_axis(
    radius_plasma_pedestal_temp_norm: float,
    temp_pedestal_kev: float,
    temp_separatrix_kev: float,
    temp_vol_avg_kev: float,
    alphat: float,
    tbeta: float,
) -> float:
    """Calculate the core on-axis temperature (T₀) of a pedestalised profile.

    Parameters
    ----------
    radius_plasma_pedestal_temp_norm :
        Normalised minor radius pedestal position (ρₜ,pedestal).
    temp_pedestal_kev :
        Pedestal temperature (T_pedestal) [keV].
    temp_separatrix_kev :
        Separatrix temperature (T_separatrix) [keV].
    temp_vol_avg_kev :
        Volume average temperature (⟨T⟩) [keV].
    alphat :
        Temperature peaking parameter (αₜ).
    tbeta :
        Second temperature exponent (βₜ).

    Returns
    -------
    :
        The core on-axis temperature (T₀) [keV]

    """
    #  Calculate core temperature

    return temp_pedestal_kev + (
        (
            tbeta
            * (
                3 * temp_vol_avg_kev
                + temp_separatrix_kev
                * (
                    -2.0
                    + radius_plasma_pedestal_temp_norm
                    + radius_plasma_pedestal_temp_norm**2
                )
                - temp_pedestal_kev
                * (
                    1
                    + radius_plasma_pedestal_temp_norm
                    + radius_plasma_pedestal_temp_norm**2
                )
            )
        )
        / (
            6
            * radius_plasma_pedestal_temp_norm**2
            * sp.special.beta(1 + alphat, 2 / tbeta)
        )
    )


def parabolic_temperature_on_axis(temp_vol_avg_kev: float, alphat: float) -> float:
    """Calculate the core on-axis temperature (T₀) of a parabolic profile.

    Parameters
    ----------
    temp_vol_avg_kev :
        Volume average temperature (⟨T⟩) [keV].
    alphat :
        Temperature peaking parameter (αₜ).

    Returns
    -------
    :
        The core on-axis temperature (T₀) [keV]

    """
    #  Calculate core temperature

    return temp_vol_avg_kev * (1.0 + alphat)


class ElectronTemperatureProfile(Profile):
    """Electron temperature (Tₑ) profile class. Contains a function to calculate the
    temperature profile and store the data.
    """

    def run(self):
        """Subroutine to initialise neprofile and execute calculations."""
        super().run()
        self.normalise_profile_x()
        self.calculate_profile_dx()
        self.set_physics_variables()
        self.calculate_profile_y(
            rho=self.profile_x,
            radius_plasma_pedestal_temp_norm=self.data.physics.radius_plasma_pedestal_temp_norm,
            temp_on_axis_kev=self.data.physics.temp_plasma_electron_on_axis_kev,
            temp_pedestal_kev=self.data.physics.temp_plasma_pedestal_electron_kev,
            temp_separatrix_kev=self.data.physics.temp_plasma_separatrix_electron_kev,
            alphat=self.data.physics.alphat,
            tbeta=self.data.physics.tbeta,
        )
        self.integrate_profile_y()

    def calculate_profile_y(
        self,
        rho: np.ndarray,
        radius_plasma_pedestal_temp_norm: float,
        temp_on_axis_kev: float,
        temp_pedestal_kev: float,
        temp_separatrix_kev: float,
        alphat: float,
        tbeta: float,
    ) -> None:
        """Calculates the temperature at each normalised minor radius (ρ) position.

        Parameters
        ----------
        rho :
            Normalised minor radius (ρ) vector
        radius_plasma_pedestal_temp_norm :
            Normalised minor radius pedestal position (ρₜ,pedestal).
        temp_on_axis_kev :
            Central on-axis temperature (T₀) [keV].
        temp_pedestal_kev :
            Pedestal temperature (T_pedestal) [keV].
        temp_separatrix_kev :
            Separatrix temperature (T_separatrix) [keV].
        alphat :
            Temperature peaking parameter (αₜ).
        tbeta :
            Second temperature exponent (βₜ).

        Raises
        ------
        ProcessValueError
            If negative temperature in plasma profile

        """  # noqa: RUF002
        if (
            PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal)
            == PlasmaProfileShapeType.PARABOLIC_PROFILE
        ):
            self.profile_y = temp_parabolic_profile_y(rho, temp_on_axis_kev, alphat)
            return

        if temp_on_axis_kev < temp_pedestal_kev:
            logger.info(
                "TPROFILE: Pedestal temperature is higher than core temperature. "
                "temp_pedestal_kev=%s, temp_on_axis_kev=%s",
                temp_pedestal_kev,
                temp_on_axis_kev,
            )

        # Written in place so that the values remain visible before the check below.
        self.profile_y[...] = temp_pedestal_profile_y(
            rho,
            radius_plasma_pedestal_temp_norm,
            temp_on_axis_kev,
            temp_pedestal_kev,
            temp_separatrix_kev,
            alphat,
            tbeta,
        )

        # Check for any negative temperature in profile: always fatal in
        # later models eventually
        if (self.profile_y < 0).any():
            raise ProcessValueError("Negative temperature in plasma profile")

    @staticmethod
    def calculate_pedestal_profile_on_axis_temperature(
        radius_plasma_pedestal_temp_norm: float,
        temp_pedestal_kev: float,
        temp_separatrix_kev: float,
        temp_vol_avg_kev: float,
        alphat: float,
        tbeta: float,
    ) -> float:
        """Calculates the core on-axis temperature (T₀) of a pedestalised profile.

        Parameters
        ----------
        radius_plasma_pedestal_temp_norm :
            Normalised minor radius pedestal position (ρₜ,pedestal).
        temp_pedestal_kev :
            Pedestal temperature (T_pedestal) [keV].
        temp_separatrix_kev :
            Separatrix temperature (T_separatrix) [keV].
        temp_vol_avg_kev :
            Volume average temperature (⟨T⟩) [keV].
        alphat :
            Temperature peaking parameter (αₜ).
        tbeta :
            Second temperature exponent (βₜ).

        Returns
        -------
        :
            The core on-axis temperature (T₀) [keV]

        """
        return pedestal_temperature_on_axis(
            radius_plasma_pedestal_temp_norm=radius_plasma_pedestal_temp_norm,
            temp_pedestal_kev=temp_pedestal_kev,
            temp_separatrix_kev=temp_separatrix_kev,
            temp_vol_avg_kev=temp_vol_avg_kev,
            alphat=alphat,
            tbeta=tbeta,
        )

    @staticmethod
    def calculate_parabolic_profile_on_axis_temperature(
        temp_vol_avg_kev: float, alphat: float
    ) -> float:
        """Calculates the core on-axis temperature (T₀) of a parabolic profile.

        Parameters
        ----------
        temp_vol_avg_kev :
            Volume average temperature (⟨T⟩) [keV].
        alphat :
            Temperature peaking parameter (αₜ).

        Returns
        -------
        :
            The core on-axis temperature (T₀) [keV]

        """
        return parabolic_temperature_on_axis(
            temp_vol_avg_kev=temp_vol_avg_kev, alphat=alphat
        )

    def set_physics_variables(self):
        """Calculates and sets physics variables required for the temperature profile."""
        match PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal):
            case PlasmaProfileShapeType.PARABOLIC_PROFILE:
                self.data.physics.temp_plasma_electron_on_axis_kev = self.calculate_parabolic_profile_on_axis_temperature(  # noqa: E501
                    temp_vol_avg_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
                    alphat=self.data.physics.alphat,
                )
            case PlasmaProfileShapeType.PEDESTAL_PROFILE:
                self.data.physics.temp_plasma_electron_on_axis_kev = self.calculate_pedestal_profile_on_axis_temperature(  # noqa: E501
                    radius_plasma_pedestal_temp_norm=self.data.physics.radius_plasma_pedestal_temp_norm,
                    temp_pedestal_kev=self.data.physics.temp_plasma_pedestal_electron_kev,
                    temp_separatrix_kev=self.data.physics.temp_plasma_separatrix_electron_kev,
                    temp_vol_avg_kev=self.data.physics.temp_plasma_electron_vol_avg_kev,
                    alphat=self.data.physics.alphat,
                    tbeta=self.data.physics.tbeta,
                )


def calculate_vol_avg_of_profile(
    profile_x: np.ndarray, profile_y: np.ndarray, profile_dx: float | None = None
) -> float:
    """Calculate the volume averaged value (⟨profile_y⟩) of a radially normalised
    profile.

    Parameters
    ----------
    profile_x :
        The x-values of the profile.
    profile_y :
        The y-values of the profile.
    profile_dx :
        The spacing between consecutive x-values in the profile.

    Returns
    -------
    float :
        The volume-averaged value (⟨profile_y⟩) of the profile.

    Raises
    ------
    ValueError
        If profile_x is not a 1D array, contains fewer than 2 points,
        does not span from 0 to 1,or is not strictly increasing.


    Notes
    -----
    - The 2 factor in the calculation arises using both sides of the profile and the
    radial normalisation of the profile.


    """
    if profile_x.ndim != 1:
        raise ValueError("profile_x must be a 1D array.")

    if profile_x.size < 2:
        raise ValueError("profile_x must contain at least 2 points.")

    if not np.isclose(profile_x[0], 0.0) or not np.isclose(profile_x[-1], 1.0):
        raise ValueError("profile_x must span from 0 to 1.")

    if np.any(np.diff(profile_x) <= 0):
        raise ValueError("profile_x must be strictly increasing.")

    return 2.0 * sp.integrate.simpson(
        profile_y * profile_x,
        x=profile_x,
        dx=profile_dx if profile_dx is not None else profile_x[1] - profile_x[0],
    )


def scale_ion_temperature(
    f_temp_plasma_ion_electron: float, temp_electron_kev: float
) -> float:
    """Scale an electron temperature to the ion temperature.

    Parameters
    ----------
    f_temp_plasma_ion_electron :
        Ion-to-electron volume-averaged temperature ratio [dimensionless].
    temp_electron_kev :
        Electron temperature [keV].

    Returns
    -------
    :
        Ion temperature [keV].
    """
    return f_temp_plasma_ion_electron * temp_electron_kev


def ion_temperature_profile_y(
    electron_profile_y: np.ndarray, f_temp_plasma_ion_electron: float
) -> np.ndarray:
    """Scale an electron temperature profile to the ion temperature profile.

    Parameters
    ----------
    electron_profile_y :
        Electron temperature at each radial point [keV].
    f_temp_plasma_ion_electron :
        Ion-to-electron volume-averaged temperature ratio [dimensionless].

    Returns
    -------
    :
        A new array of ion temperature at each radial point [keV].
    """
    return electron_profile_y * f_temp_plasma_ion_electron


class IonTemperatureProfile(Profile):
    """Ion temperature (Tᵢ) profile class. Represents the same profile shape as an
    [`ElectronTemperatureProfile`]
    """

    def __init__(self, electron_temperature_profile: ElectronTemperatureProfile):
        """
        Parameters
        ----------
        electron_temperature_profile :
            The electron temperature profile whose shape is scaled to produce the ion
            temperature profile.
        """
        super().__init__()
        self.electron_temperature_profile = electron_temperature_profile

    def run(self):
        """Scale the electron temperature profile by the ion-to-electron
        volume-averaged temperature ratio to obtain the ion temperature profile.
        """
        self.profile_x = self.electron_temperature_profile.profile_x
        self.profile_dx = self.electron_temperature_profile.profile_dx
        self.calculate_profile_y()
        self.integrate_profile_y()

        self.data.physics.temp_plasma_ion_on_axis_kev = scale_ion_temperature(
            f_temp_plasma_ion_electron=self.data.physics.f_temp_plasma_ion_electron,
            temp_electron_kev=self.data.physics.temp_plasma_electron_on_axis_kev,
        )

        self.data.physics.temp_plasma_pedestal_ion_kev = scale_ion_temperature(
            f_temp_plasma_ion_electron=self.data.physics.f_temp_plasma_ion_electron,
            temp_electron_kev=self.data.physics.temp_plasma_pedestal_electron_kev,
        )
        self.data.physics.temp_plasma_separatrix_ion_kev = scale_ion_temperature(
            f_temp_plasma_ion_electron=self.data.physics.f_temp_plasma_ion_electron,
            temp_electron_kev=self.data.physics.temp_plasma_separatrix_electron_kev,
        )

    def calculate_profile_y(self):
        """Calculate the ion temperature profile based on the electron temperature
        profile and the ion-to-electron volume-averaged temperature ratio.
        """
        self.profile_y = ion_temperature_profile_y(
            electron_profile_y=self.electron_temperature_profile.profile_y,
            f_temp_plasma_ion_electron=self.data.physics.f_temp_plasma_ion_electron,
        )


def calculate_profile_shell_contributions(
    profile_x: np.ndarray,
    profile_y: np.ndarray,
    vol_plasma: float,
    profile_dx: float | None = None,
) -> np.ndarray:
    """Calculates the local absolute contributions of a per volume density profile given
    in units of [/m³] and in normalised radial units.

    This represents the contribution of each radial shell to the total quantity
    within the plasma volume.

    Parameters
    ----------
    profile_x :
        The x-values of the profile.
    profile_y :
        The y-values of the profile.
    vol_plasma :
        The total plasma volume [m³].
    profile_dx :
        The spacing between consecutive x-values in the profile.

    Returns
    -------
    np.ndarray :
        The local absolute contributions of each radial shell to the total quantity
        within the plasma volume.

    Raises
    ------
    ValueError
        If profile_x is not a 1D array, contains fewer than 2 points,
        does not span from 0 to 1,or is not strictly increasing.

    Notes
    -----
    - The 2 factor in the calculation arises using both sides of the profile and the
    radial normalisation of the profile.

    """
    if profile_x.ndim != 1:
        raise ValueError("profile_x must be a 1D array.")

    if profile_x.size < 2:
        raise ValueError("profile_x must contain at least 2 points.")

    if not np.isclose(profile_x[0], 0.0) or not np.isclose(profile_x[-1], 1.0):
        raise ValueError("profile_x must span from 0 to 1.")

    if np.any(np.diff(profile_x) <= 0):
        raise ValueError("profile_x must be strictly increasing.")

    return (
        2.0
        * vol_plasma
        * profile_y
        * profile_x
        * (profile_dx if profile_dx is not None else profile_x[1] - profile_x[0])
    )
