"""Plasma profiles module.

This module provides classes and functions for managing plasma profiles,
including electron density and temperature profiles.
"""

import logging

import jax
import jax.numpy as jnp
import jax.scipy as jsp
import quadax
from jax import lax

from process.core import constants
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.models.physics.profiles import (
    ElectronDensityProfile,
    ElectronTemperatureProfile,
    IonTemperatureProfile,
    PlasmaProfileShapeType,
)

logger = logging.getLogger(__name__)


class PlasmaProfile(Model):
    """Plasma profile class. Initiates the electron density and electron temperature
    profiles and handles the required physics variables.
    """

    def __init__(
        self,
        ne_profile: ElectronDensityProfile,
        te_profile: ElectronTemperatureProfile,
        ti_profile: IonTemperatureProfile,
    ):
        """
        Initialize the PlasmaProfile class.

        Args:
            ne_profile (ElectronDensityProfile): An instance of the
            ElectronDensityProfile class.
            te_profile (ElectronTemperatureProfile): An instance of the
            ElectronTemperatureProfile class.
            ti_profile (IonTemperatureProfile): An instance of the
            IonTemperatureProfile class.

        """
        # Default profile_size = 201, but it's possible to experiment with this value.
        # See `n_plasma_profile_elements`
        self.outfile = constants.NOUT
        self.neprofile = ne_profile
        self.teprofile = te_profile
        self.tiprofile = ti_profile

    def run(self):
        """Subroutine to execute PlasmaProfile functions.

        This method calls the parameterise_plasma() method to initialize the plasma
        profiles.
        """
        self.parameterise_plasma()

    def output(self):
        """PlasmaProfile model doesn't have any output"""

    def parameterise_plasma(self):
        """Initializes the density and temperature
        profile averages and peak values, given the main
        parameters describing these profiles.

        References
        ----------
        T&M/PKNIGHT/LOGBOOK24, pp.4-7
        """
        #  Volume-averaged ion temperature
        #  (input value used directly if f_temp_plasma_ion_electron=0.0)

        self.data.physics.temp_plasma_ion_vol_avg_kev = _ion_vol_avg_temperature_kev(
            self.data.physics.f_temp_plasma_ion_electron,
            self.data.physics.temp_plasma_electron_vol_avg_kev,
            self.data.physics.temp_plasma_ion_vol_avg_kev,
        )

        # Parabolic profile case
        if (
            PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal)
            == PlasmaProfileShapeType.PARABOLIC_PROFILE
        ):
            self.parabolic_parameterisation()
            self.calculate_profile_factors()
            self.calculate_parabolic_profile_factors()
        # Pedestal profile case
        else:
            self.pedestal_parameterisation()
            self.calculate_profile_factors()

    def parabolic_parameterisation(self):
        """Parameterise plasma profiles in the case where i_plasma_pedestal == 0.

        This routine calculates the parameterization of plasma profiles in the case
        where i_plasma_pedestal=0.
        It sets the necessary physics variables for the parabolic profile case.
        """
        # Reset pedestal values to agree with original parabolic profiles
        # ruff: disable[RUF069]
        if (
            self.data.physics.radius_plasma_pedestal_temp_norm != 1.0
            or self.data.physics.radius_plasma_pedestal_density_norm != 1.0
            or self.data.physics.temp_plasma_pedestal_electron_kev != 0.0
            or self.data.physics.temp_plasma_separatrix_electron_kev != 0.0
            or self.data.physics.temp_plasma_pedestal_ion_kev != 0.0
            or self.data.physics.temp_plasma_separatrix_ion_kev != 0.0
            or self.data.physics.nd_plasma_pedestal_electron != 0.0
            or self.data.physics.nd_plasma_separatrix_electron != 0.0
            or self.data.physics.tbeta != 2.0
        ):
            logger.error(
                "Parabolic plasma profiles is used for an L-Mode plasma, "
                "but the physics variables do not describe an L-Mode plasma. "
                "'radius_plasma_pedestal_temp_norm', "
                "'radius_plasma_pedestal_density_norm', "
                "'temp_plasma_pedestal_electron_kev', "
                "'temp_plasma_separatrix_electron_kev', "
                "'temp_plasma_pedestal_ion_kev', "
                "'temp_plasma_separatrix_ion_kev', "
                "'nd_plasma_pedestal_electron', "
                "'nd_plasma_separatrix_electron', "
                "and 'tbeta' have all been reset to L-Mode appropriate values"
            )

            self.data.physics.radius_plasma_pedestal_temp_norm = 1.0
            self.data.physics.radius_plasma_pedestal_density_norm = 1.0
            self.data.physics.temp_plasma_pedestal_electron_kev = 0.0
            self.data.physics.temp_plasma_separatrix_electron_kev = 0.0
            self.data.physics.temp_plasma_pedestal_ion_kev = 0.0
            self.data.physics.temp_plasma_separatrix_ion_kev = 0.0
            self.data.physics.nd_plasma_pedestal_electron = 0.0
            self.data.physics.nd_plasma_separatrix_electron = 0.0
            self.data.physics.tbeta = 2.0
        # ruff: enable[RUF069]
        # Re-calculate core and profile values
        self.teprofile.run()
        self.neprofile.run()
        self.tiprofile.run()

        #  Profile factor; ratio of density-weighted to volume-averaged
        #  temperature

        self.data.physics.f_temp_plasma_electron_density_vol_avg = (
            _parabolic_density_weighted_temperature_factor(
                self.data.physics.alphan, self.data.physics.alphat
            )
        )

        # Line averaged electron density (IPDG89)
        # Taken by integrating the parabolic profile over rho in the bounds of 0 and
        # 1 and dividng by the width of the integration bounds

        self.data.physics.nd_plasma_electron_line = _parabolic_line_average(
            self.data.physics.nd_plasma_electrons_vol_avg, self.data.physics.alphan
        )

        self.data.physics.temp_plasma_electron_line_avg_kev = _parabolic_line_average(
            self.data.physics.temp_plasma_electron_vol_avg_kev, self.data.physics.alphat
        )

        #  Density-weighted temperatures

        (
            self.data.physics.temp_plasma_electron_density_weighted_kev,
            self.data.physics.temp_plasma_ion_density_weighted_kev,
        ) = _parabolic_density_weighted_temperatures_kev(
            self.data.physics.temp_plasma_electron_vol_avg_kev,
            self.data.physics.temp_plasma_ion_vol_avg_kev,
            self.data.physics.f_temp_plasma_electron_density_vol_avg,
        )

        #  Central values for temperature (keV) and density (m^-3)

        (
            self.data.physics.temp_plasma_electron_on_axis_kev,
            self.data.physics.temp_plasma_ion_on_axis_kev,
        ) = _parabolic_on_axis_temperatures_kev(
            self.data.physics.temp_plasma_electron_vol_avg_kev,
            self.data.physics.temp_plasma_ion_vol_avg_kev,
            self.data.physics.alphat,
        )

        self.data.physics.f_temp_plasma_electron_on_axis_vol_avg = _temperature_ratio(
            self.data.physics.temp_plasma_electron_on_axis_kev,
            self.data.physics.temp_plasma_electron_vol_avg_kev,
        )

        (
            self.data.physics.nd_plasma_electron_on_axis,
            self.data.physics.nd_plasma_ions_on_axis,
        ) = _parabolic_on_axis_densities_m3(
            self.data.physics.nd_plasma_electrons_vol_avg,
            self.data.physics.nd_plasma_ions_total_vol_avg,
            self.data.physics.alphan,
        )

    def pedestal_parameterisation(self):
        """Instance temperature and density profiles then integrate them, setting
        physics variables temp_plasma_electron_density_weighted_kev and
        `temp_plasma_ion_density_weighted_kev`.

        This routine instances temperature and density profiles and integrates them to
        calculate the values of the physics variables
        `temp_plasma_electron_density_weighted_kev` and
        `temp_plasma_ion_density_weighted_kev`.
        """
        #  Run ElectronTemperatureProfile and ElectronDensityProfile class methods:
        #  Re-calculate core and profile values

        self.teprofile.run()
        self.tiprofile.run()
        self.neprofile.run()

        #  Perform integrations to calculate ratio of density-weighted
        #  to volume-averaged temperature, etc.
        #  Density-weighted temperature = ∫(n.T dV) / ∫(n dV)
        #  which is approximately equal to the ratio
        #  ∫(ρ.n(ρ).T(ρ) dρ) / ∫(ρ.n(ρ) dρ) # noqa: RUF003

        drho = self.neprofile.profile_dx
        dens = self.neprofile.profile_y
        temp = self.teprofile.profile_y
        rho = self.neprofile.profile_x

        #  Density-weighted temperatures
        self.data.physics.temp_plasma_electron_density_weighted_kev = (
            _density_weighted_temperature_kev(rho, dens, temp, drho)
        )
        self.data.physics.temp_plasma_ion_density_weighted_kev = (
            _density_weighted_ion_temperature_kev(
                self.data.physics.temp_plasma_ion_vol_avg_kev,
                self.data.physics.temp_plasma_electron_vol_avg_kev,
                self.data.physics.temp_plasma_electron_density_weighted_kev,
            )
        )
        #  Profile factor; ratio of density-weighted to volume-averaged
        #  temperature

        self.data.physics.f_temp_plasma_electron_density_vol_avg = _temperature_ratio(
            self.data.physics.temp_plasma_electron_density_weighted_kev,
            self.data.physics.temp_plasma_electron_vol_avg_kev,
        )

        #  Line-averaged electron density and temperature
        #  = ∫(n(ρ).dρ) # noqa: RUF003

        self.data.physics.nd_plasma_electron_line = self.neprofile.profile_integ

        self.data.physics.temp_plasma_electron_line_avg_kev = (
            self.teprofile.profile_integ
        )

        self.data.physics.f_temp_plasma_electron_on_axis_vol_avg = _temperature_ratio(
            self.data.physics.temp_plasma_electron_on_axis_kev,
            self.data.physics.temp_plasma_electron_vol_avg_kev,
        )

        #  Scrape-off density / volume averaged density
        #  (Input value is used if i_plasma_pedestal = 0)

        self.data.divertor.prn1 = _scrape_off_density_ratio(
            self.data.physics.nd_plasma_separatrix_electron,
            self.data.physics.nd_plasma_electrons_vol_avg,
        )  # Preventing division by zero later

    def calculate_profile_factors(self):
        """Calculate and set the central pressure (pres_plasma_thermal_on_axis) using
        the ideal gas law and the pressure profile index (alphap).

        This method calculates the central pressure (pres_plasma_thermal_on_axis) using
        the ideal gas law and the pressure profile index (alphap).
        It sets the value of the physics variable `pres_plasma_thermal_on_axis`.
        """
        #  Central pressure (Pa), from ideal gas law : p = nkT

        # Central pressure (Pa), from ideal gas law : p = nkT
        self.data.physics.pres_plasma_thermal_on_axis = _thermal_pressure_on_axis_pa(
            self.data.physics.nd_plasma_electron_on_axis,
            self.data.physics.temp_plasma_electron_on_axis_kev,
            self.data.physics.nd_plasma_ions_on_axis,
            self.data.physics.temp_plasma_ion_on_axis_kev,
        )

        # Electron pressure profile (Pa)
        self.data.physics.pres_plasma_electron_profile = _electron_pressure_profile_pa(
            self.neprofile.profile_y, self.teprofile.profile_y
        )

        # Total ion pressure profile (Pa)
        self.data.physics.pres_plasma_ion_total_profile = _ion_pressure_profile_pa(
            self.data.physics.nd_plasma_ions_total_vol_avg,
            self.neprofile.profile_y,
            self.data.physics.nd_plasma_electrons_vol_avg,
            self.tiprofile.profile_y,
        )

        # Total pressure profile (Pa)
        self.data.physics.pres_plasma_thermal_total_profile = (
            _total_thermal_pressure_profile_pa(
                self.data.physics.pres_plasma_electron_profile,
                self.data.physics.pres_plasma_ion_total_profile,
            )
        )

        # Calculate pedestal and separatrix pressures for pedestal profile case
        if (
            PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal)
            == PlasmaProfileShapeType.PEDESTAL_PROFILE
        ):
            # Pedestal pressure is taken at the lower of the temperature and
            # density normalised pedestal radii
            (
                self.data.physics.pres_plasma_pedestal_thermal,
                self.data.physics.pres_plasma_separatrix_thermal,
            ) = _pedestal_and_separatrix_pressures_pa(
                self.neprofile.profile_x,
                self.data.physics.pres_plasma_thermal_total_profile,
                self.data.physics.radius_plasma_pedestal_temp_norm,
                self.data.physics.radius_plasma_pedestal_density_norm,
            )

        # Fuel ion pressure profile (Pa)
        self.data.physics.pres_plasma_fuel_profile = _ion_pressure_profile_pa(
            self.data.physics.nd_plasma_fuel_ions_vol_avg,
            self.neprofile.profile_y,
            self.data.physics.nd_plasma_electrons_vol_avg,
            self.tiprofile.profile_y,
        )

        #  Pressure profile index (only true for a parabolic profile)
        #  N.B. pres_plasma_thermal_on_axis is NOT equal to <p> * (1 + alphap),
        #  but p(ρ) = n(ρ)*T(ρ) # noqa: RUF003
        #  and <p> = <n>.T_n where <...> denotes volume-averages and T_n is the
        #  density-weighted temperature

        self.data.physics.alphap = _pressure_profile_index(
            self.data.physics.alphan, self.data.physics.alphat
        )

        # Calculate the volume averaged plasma thermal pressure from the
        # density-weighted temperatures
        # Density-weighted temperatures are used as <nT> != <n>*<T>
        self.data.physics.pres_plasma_thermal_vol_avg = _thermal_pressure_vol_avg_pa(
            self.data.physics.nd_plasma_electrons_vol_avg,
            self.data.physics.temp_plasma_electron_density_weighted_kev,
            self.data.physics.nd_plasma_ions_total_vol_avg,
            self.data.physics.temp_plasma_ion_density_weighted_kev,
        )

        self.data.physics.f_pres_plasma_thermal_on_axis_vol_avg = _pressure_ratio(
            self.data.physics.pres_plasma_thermal_on_axis,
            self.data.physics.pres_plasma_thermal_vol_avg,
        )

        # Central plasma current density (A/m²)
        # Assumes a parabolic profile for the current density
        self.data.physics.j_plasma_on_axis = _current_density_on_axis_am2(
            self.data.physics.plasma_current,
            self.data.physics.alphaj,
            self.data.physics.a_plasma_poloidal,
        )

    def calculate_parabolic_profile_factors(self):
        """Calculate the gradient information for i_plasma_pedestal = 0.

        This function calculates the gradient information for the plasma profiles at
        the pedestal region
        when the value of i_plasma_pedestal is 0. It is used by the stellarator routines.

        The function uses analytical parametric formulas to calculate the gradient
        information. The maximum normalized radius (rho_max) is obtained by equating the
        second derivative to zero.

        Raises
        ------
        ProcessValueError
            If alphat or alphan is negative.
        """
        if (
            PlasmaProfileShapeType(self.data.physics.i_plasma_pedestal)
            == PlasmaProfileShapeType.PARABOLIC_PROFILE
        ):
            # Temperature extrema; raises for invalid alphat before alphan is checked
            rho_te_max, dtdrho_max, te_max = _parabolic_temperature_gradient_extrema(
                self.data.physics.alphat,
                self.data.physics.temp_plasma_electron_on_axis_kev,
            )
            # Density extrema; raises for invalid alphan with no gradient writes
            rho_ne_max, dndrho_max, ne_max = _parabolic_density_gradient_extrema(
                self.data.physics.alphan, self.data.physics.nd_plasma_electron_on_axis
            )

            # set normalized gradient length
            # te at rho_te_max
            self.data.physics.gradient_length_te = _normalised_gradient_length(
                dtdrho_max, self.data.physics.rminor, rho_te_max, te_max
            )
            # same for density:
            self.data.physics.gradient_length_ne = _normalised_gradient_length(
                dndrho_max, self.data.physics.rminor, rho_ne_max, ne_max
            )


@jax.jit
def _parabolic_temperature_gradient_extrema(
    alphat: float, temp_plasma_electron_on_axis_kev: float
) -> tuple[float, float, float]:
    """Location and values of the largest electron temperature gradient for a
    parabolic profile.

    Parameters
    ----------
    alphat : float
        Temperature profile index [dimensionless].
    temp_plasma_electron_on_axis_kev : float
        Central electron temperature [keV].

    Returns
    -------
    tuple[float, float, float]
        (rho_te_max, dtdrho_max, te_max): normalised radius of the maximum
        gradient, temperature gradient there [keV], and temperature there [keV].

    Raises
    ------
    ProcessValueError
        If alphat is not positive.
    """
    lax.cond(
        alphat <= 0.0, lambda a: _negative_error("alphat", a), lambda _: None, alphat
    )

    # alphat < 1 makes the profiles very 'boxy'
    # The gradient diverges here at the edge so define some 'wrong' value of
    # 0.9 to approximate the gradient
    # Rho (normalized radius), where temperature derivative is largest
    rho_te_max = lax.cond(
        alphat > 1.0, lambda a: 1.0 / jnp.sqrt(-1.0 + 2.0 * a), lambda _: 0.9, alphat
    )
    dtdrho_max = lax.cond(
        alphat > 1.0,
        lambda a, t, _: (
            -(2.0**a) * (-1.0 + a) ** (-1.0 + a) * a * (-1.0 + 2.0 * a) ** (0.5 - a) * t
        ),
        lambda a, t, r: -2.0 * a * r * (1 - r**2) ** (-1.0 + a) * t,
        alphat,
        temp_plasma_electron_on_axis_kev,
        rho_te_max,
    )

    te_max = temp_plasma_electron_on_axis_kev * (1 - rho_te_max**2) ** alphat

    return rho_te_max, dtdrho_max, te_max


@jax.jit
def _parabolic_density_gradient_extrema(
    alphan: float, nd_plasma_electron_on_axis: float
) -> tuple[float, float, float]:
    """Location and values of the largest electron density gradient for a
    parabolic profile.

    Parameters
    ----------
    alphan : float
        Density profile index [dimensionless].
    nd_plasma_electron_on_axis : float
        Central electron density [m^-3].

    Returns
    -------
    tuple[float, float, float]
        (rho_ne_max, dndrho_max, ne_max): normalised radius of the maximum
        gradient, density gradient there [m^-3], and density there [m^-3].

    Raises
    ------
    ProcessValueError
        If alphan is not positive.
    """
    lax.cond(
        alphan <= 0.0, lambda a: _negative_error("alphan", a), lambda _: None, alphan
    )

    # alphan <= 1 makes the profiles very 'boxy'
    # The gradient diverges here at the edge so define some 'wrong' value of
    # 0.9 to approximate the gradient
    rho_ne_max = lax.cond(
        alphan > 1.0, lambda a: 1.0 / jnp.sqrt(-1.0 + 2.0 * a), lambda _: 0.9, alphan
    )

    dndrho_max = lax.cond(
        alphan > 1.0,
        lambda a, n, _: (
            -(2.0**a) * (-1.0 + a) ** (-1.0 + a) * a * (-1.0 + 2.0 * a) ** (0.5 - a) * n
        ),
        lambda a, n, r: -2.0 * a * r * (1 - r**2) ** (-1.0 + a) * n,
        alphan,
        nd_plasma_electron_on_axis,
        rho_ne_max,
    )

    ne_max = nd_plasma_electron_on_axis * (1 - rho_ne_max**2) ** alphan

    return rho_ne_max, dndrho_max, ne_max


@jax.jit
def _normalised_gradient_length(
    dydrho_max: float, rminor: float, rho_max: float, y_max: float
) -> float:
    """Normalised gradient length of a parabolic profile at its maximum gradient.

    Parameters
    ----------
    dydrho_max : float
        Gradient of the profile at rho_max (units of y_max).
    rminor : float
        Minor radius [m].
    rho_max : float
        Normalised radius of the maximum gradient [dimensionless].
    y_max : float
        Profile value at rho_max (units of y_max).

    Returns
    -------
    float
        Gradient length [m].
    """
    return -dydrho_max * rminor * rho_max / y_max


@jax.jit
def _density_weighted_temperature_kev(
    rho: jnp.ndarray, dens: jnp.ndarray, temp: jnp.ndarray, drho: float
) -> float:
    """Density-weighted electron temperature from integrated profiles.

    Computes  int(n.T dV) / int(n dV)  as
    int(rho.n(rho).T(rho) drho) / int(rho.n(rho) drho)  using Simpson's rule.

    Parameters
    ----------
    rho : jnp.ndarray
        Normalised radius grid [dimensionless].
    dens : jnp.ndarray
        Electron density profile [m^-3].
    temp : jnp.ndarray
        Electron temperature profile [keV].
    drho : float
        Grid spacing in normalised radius [dimensionless].

    Returns
    -------
    float
        Density-weighted electron temperature [keV].
    """
    integ1 = quadax.simpson(rho * dens * temp, x=rho, dx=drho)
    integ2 = quadax.simpson(rho * dens, x=rho, dx=drho)

    return integ1 / integ2


@jax.jit
def _density_weighted_ion_temperature_kev(
    temp_plasma_ion_vol_avg_kev: float,
    temp_plasma_electron_vol_avg_kev: float,
    temp_plasma_electron_density_weighted_kev: float,
) -> float:
    """Density-weighted ion temperature scaled from the electron value.

    Parameters
    ----------
    temp_plasma_ion_vol_avg_kev : float
        Volume-averaged ion temperature [keV].
    temp_plasma_electron_vol_avg_kev : float
        Volume-averaged electron temperature [keV].
    temp_plasma_electron_density_weighted_kev : float
        Density-weighted electron temperature [keV].

    Returns
    -------
    float
        Density-weighted ion temperature [keV].
    """
    return (
        temp_plasma_ion_vol_avg_kev
        / temp_plasma_electron_vol_avg_kev
        * temp_plasma_electron_density_weighted_kev
    )


@jax.jit
def _ion_vol_avg_temperature_kev(
    f_temp_plasma_ion_electron: float,
    temp_plasma_electron_vol_avg_kev: float,
    temp_plasma_ion_vol_avg_kev: float,
) -> float:
    """Volume-averaged ion temperature, overridden by the electron temperature when
    f_temp_plasma_ion_electron > 0.

    Parameters
    ----------
    f_temp_plasma_ion_electron : float
        Ratio of ion to electron temperature [dimensionless]. Values <= 0 keep the
        input ion temperature.
    temp_plasma_electron_vol_avg_kev : float
        Volume-averaged electron temperature [keV].
    temp_plasma_ion_vol_avg_kev : float
        Input volume-averaged ion temperature [keV].

    Returns
    -------
    float
        Volume-averaged ion temperature [keV].
    """
    return lax.cond(
        f_temp_plasma_ion_electron > 0.0,
        lambda f, te, _: f * te,
        lambda _f, _te, ti: ti,
        f_temp_plasma_ion_electron,
        temp_plasma_electron_vol_avg_kev,
        temp_plasma_ion_vol_avg_kev,
    )


@jax.jit
def _temperature_ratio(numerator_kev: float, denominator_kev: float) -> float:
    """Ratio of two temperatures (dimensionless).

    Parameters
    ----------
    numerator_kev : float
        Numerator temperature [keV].
    denominator_kev : float
        Denominator temperature [keV].

    Returns
    -------
    float
        numerator_kev / denominator_kev.
    """
    return numerator_kev / denominator_kev


@jax.jit
def _scrape_off_density_ratio(
    nd_plasma_separatrix_electron: float, nd_plasma_electrons_vol_avg: float
) -> float:
    """Scrape-off density over volume-averaged density, floored at 0.01.

    Parameters
    ----------
    nd_plasma_separatrix_electron : float
        Electron density at the separatrix [m^-3].
    nd_plasma_electrons_vol_avg : float
        Volume-averaged electron density [m^-3].

    Returns
    -------
    float
        prn1, the floored density ratio [dimensionless].
    """
    return jnp.maximum(0.01, nd_plasma_separatrix_electron / nd_plasma_electrons_vol_avg)


@jax.jit
def _thermal_pressure_on_axis_pa(
    nd_plasma_electron_on_axis: float,
    temp_plasma_electron_on_axis_kev: float,
    nd_plasma_ions_on_axis: float,
    temp_plasma_ion_on_axis_kev: float,
) -> float:
    """Central thermal plasma pressure from the ideal gas law, p = nkT.

    Parameters
    ----------
    nd_plasma_electron_on_axis : float
        Central electron density [m^-3].
    temp_plasma_electron_on_axis_kev : float
        Central electron temperature [keV].
    nd_plasma_ions_on_axis : float
        Central total ion density [m^-3].
    temp_plasma_ion_on_axis_kev : float
        Central ion temperature [keV].

    Returns
    -------
    float
        Central thermal pressure [Pa].
    """
    return (
        nd_plasma_electron_on_axis * temp_plasma_electron_on_axis_kev
        + nd_plasma_ions_on_axis * temp_plasma_ion_on_axis_kev
    ) * constants.KILOELECTRON_VOLT


@jax.jit
def _electron_pressure_profile_pa(
    ne_profile_y: jnp.ndarray, te_profile_y: jnp.ndarray
) -> jnp.ndarray:
    """Electron pressure profile, p_e(rho) = n_e(rho) * T_e(rho).

    Parameters
    ----------
    ne_profile_y : jnp.ndarray
        Electron density profile [m^-3].
    te_profile_y : jnp.ndarray
        Electron temperature profile [keV].

    Returns
    -------
    jnp.ndarray
        Electron pressure profile [Pa].
    """
    return ne_profile_y * (te_profile_y * constants.KILOELECTRON_VOLT)


@jax.jit
def _ion_pressure_profile_pa(
    nd_ions_vol_avg: float,
    ne_profile_y: jnp.ndarray,
    nd_plasma_electrons_vol_avg: float,
    ti_profile_y: jnp.ndarray,
) -> jnp.ndarray:
    """Ion pressure profile for a given ion species, scaled by the electron profile.

    Parameters
    ----------
    nd_ions_vol_avg : float
        Volume-averaged density of the ion species [m^-3].
    ne_profile_y : jnp.ndarray
        Electron density profile [m^-3].
    nd_plasma_electrons_vol_avg : float
        Volume-averaged electron density [m^-3].
    ti_profile_y : jnp.ndarray
        Ion temperature profile [keV].

    Returns
    -------
    jnp.ndarray
        Ion pressure profile of the species [Pa].
    """
    return (nd_ions_vol_avg * (ne_profile_y / nd_plasma_electrons_vol_avg)) * (
        ti_profile_y * constants.KILOELECTRON_VOLT
    )


@jax.jit
def _total_thermal_pressure_profile_pa(
    pres_electron_profile_pa: jnp.ndarray, pres_ion_total_profile_pa: jnp.ndarray
) -> jnp.ndarray:
    """Total thermal pressure profile, electron plus total ion.

    Parameters
    ----------
    pres_electron_profile_pa : jnp.ndarray
        Electron pressure profile [Pa].
    pres_ion_total_profile_pa : jnp.ndarray
        Total ion pressure profile [Pa].

    Returns
    -------
    jnp.ndarray
        Total thermal pressure profile [Pa].
    """
    return pres_electron_profile_pa + pres_ion_total_profile_pa


@jax.jit
def _pedestal_and_separatrix_pressures_pa(
    rho: jnp.ndarray,
    pres_thermal_total_profile_pa: jnp.ndarray,
    radius_plasma_pedestal_temp_norm: float,
    radius_plasma_pedestal_density_norm: float,
) -> tuple[float, float]:
    """Pedestal and separatrix thermal pressures from the total pressure profile.

    The pedestal pressure is taken at the grid point nearest the lower of the
    temperature and density normalised pedestal radii; the separatrix pressure is
    the last grid point.

    Parameters
    ----------
    rho : jnp.ndarray
        Normalised radius grid [dimensionless].
    pres_thermal_total_profile_pa : jnp.ndarray
        Total thermal pressure profile [Pa].
    radius_plasma_pedestal_temp_norm : float
        Normalised pedestal radius for temperature [dimensionless].
    radius_plasma_pedestal_density_norm : float
        Normalised pedestal radius for density [dimensionless].

    Returns
    -------
    tuple[float, float]
        (pres_plasma_pedestal_thermal, pres_plasma_separatrix_thermal) [Pa].
    """
    pedestal_rho = jnp.minimum(
        radius_plasma_pedestal_temp_norm, radius_plasma_pedestal_density_norm
    )
    closest_idx = jnp.argmin(jnp.abs(rho - pedestal_rho))
    return (
        pres_thermal_total_profile_pa[closest_idx],
        pres_thermal_total_profile_pa[-1],
    )


@jax.jit
def _pressure_profile_index(alphan: float, alphat: float) -> float:
    """Pressure profile index, alphap = alphan + alphat.

    Parameters
    ----------
    alphan : float
        Density profile index [dimensionless].
    alphat : float
        Temperature profile index [dimensionless].

    Returns
    -------
    float
        Pressure profile index [dimensionless].
    """
    return alphan + alphat


@jax.jit
def _thermal_pressure_vol_avg_pa(
    nd_plasma_electrons_vol_avg: float,
    temp_plasma_electron_density_weighted_kev: float,
    nd_plasma_ions_total_vol_avg: float,
    temp_plasma_ion_density_weighted_kev: float,
) -> float:
    """Volume-averaged thermal pressure from density-weighted temperatures.

    Parameters
    ----------
    nd_plasma_electrons_vol_avg : float
        Volume-averaged electron density [m^-3].
    temp_plasma_electron_density_weighted_kev : float
        Density-weighted electron temperature [keV].
    nd_plasma_ions_total_vol_avg : float
        Volume-averaged total ion density [m^-3].
    temp_plasma_ion_density_weighted_kev : float
        Density-weighted ion temperature [keV].

    Returns
    -------
    float
        Volume-averaged thermal pressure [Pa].
    """
    return (
        nd_plasma_electrons_vol_avg * temp_plasma_electron_density_weighted_kev
        + nd_plasma_ions_total_vol_avg * temp_plasma_ion_density_weighted_kev
    ) * constants.KILOELECTRON_VOLT


@jax.jit
def _pressure_ratio(pres_on_axis_pa: float, pres_vol_avg_pa: float) -> float:
    """Ratio of central to volume-averaged thermal pressure (dimensionless).

    Parameters
    ----------
    pres_on_axis_pa : float
        Central thermal pressure [Pa].
    pres_vol_avg_pa : float
        Volume-averaged thermal pressure [Pa].

    Returns
    -------
    float
        pres_on_axis_pa / pres_vol_avg_pa.
    """
    return pres_on_axis_pa / pres_vol_avg_pa


@jax.jit
def _current_density_on_axis_am2(
    plasma_current: float, alphaj: float, a_plasma_poloidal: float
) -> float:
    """Central plasma current density for a parabolic current profile.

    Parameters
    ----------
    plasma_current : float
        Plasma current [A].
    alphaj : float
        Current density profile index [dimensionless].
    a_plasma_poloidal : float
        Poloidal cross-sectional area of the plasma [m^2].

    Returns
    -------
    float
        Central plasma current density [A/m^2].
    """
    return (plasma_current) * 2 / (jsp.special.beta(0.5, alphaj + 1) * a_plasma_poloidal)


@jax.jit
def _parabolic_density_weighted_temperature_factor(
    alphan: float, alphat: float
) -> float:
    """Ratio of density-weighted to volume-averaged temperature for a parabolic
    profile.

    Parameters
    ----------
    alphan : float
        Density profile index [dimensionless].
    alphat : float
        Temperature profile index [dimensionless].

    Returns
    -------
    float
        Profile factor f_temp_plasma_electron_density_vol_avg [dimensionless].
    """
    return (1.0 + alphan) * (1.0 + alphat) / (1.0 + alphan + alphat)


@jax.jit
def _parabolic_line_average(vol_avg: float, alpha: float) -> float:
    """Line average of a parabolic profile, integrated over rho from 0 to 1.

    Parameters
    ----------
    vol_avg : float
        Volume-averaged value of the quantity (units of the quantity).
    alpha : float
        Profile index [dimensionless].

    Returns
    -------
    float
        Line-averaged value (units of the quantity).
    """
    return (
        vol_avg
        * (1.0 + alpha)
        * (jsp.special.gamma(0.5) / 2.0)
        * jsp.special.gamma(alpha + 1.0)
        / jsp.special.gamma(alpha + 1.5)
    )


@jax.jit
def _parabolic_density_weighted_temperatures_kev(
    temp_plasma_electron_vol_avg_kev: float,
    temp_plasma_ion_vol_avg_kev: float,
    f_temp_plasma_electron_density_vol_avg: float,
) -> tuple[float, float]:
    """Density-weighted electron and ion temperatures for a parabolic profile.

    Parameters
    ----------
    temp_plasma_electron_vol_avg_kev : float
        Volume-averaged electron temperature [keV].
    temp_plasma_ion_vol_avg_kev : float
        Volume-averaged ion temperature [keV].
    f_temp_plasma_electron_density_vol_avg : float
        Ratio of density-weighted to volume-averaged electron temperature
        [dimensionless].

    Returns
    -------
    tuple[float, float]
        (temp_plasma_electron_density_weighted_kev,
        temp_plasma_ion_density_weighted_kev) [keV].
    """
    return (
        temp_plasma_electron_vol_avg_kev * f_temp_plasma_electron_density_vol_avg,
        temp_plasma_ion_vol_avg_kev * f_temp_plasma_electron_density_vol_avg,
    )


@jax.jit
def _parabolic_on_axis_temperatures_kev(
    temp_plasma_electron_vol_avg_kev: float,
    temp_plasma_ion_vol_avg_kev: float,
    alphat: float,
) -> tuple[float, float]:
    """Central electron and ion temperatures for a parabolic profile.

    Parameters
    ----------
    temp_plasma_electron_vol_avg_kev : float
        Volume-averaged electron temperature [keV].
    temp_plasma_ion_vol_avg_kev : float
        Volume-averaged ion temperature [keV].
    alphat : float
        Temperature profile index [dimensionless].

    Returns
    -------
    tuple[float, float]
        (temp_plasma_electron_on_axis_kev, temp_plasma_ion_on_axis_kev) [keV].
    """
    return (
        temp_plasma_electron_vol_avg_kev * (1.0 + alphat),
        temp_plasma_ion_vol_avg_kev * (1.0 + alphat),
    )


@jax.jit
def _parabolic_on_axis_densities_m3(
    nd_plasma_electrons_vol_avg: float,
    nd_plasma_ions_total_vol_avg: float,
    alphan: float,
) -> tuple[float, float]:
    """Central electron and total ion densities for a parabolic profile.

    Parameters
    ----------
    nd_plasma_electrons_vol_avg : float
        Volume-averaged electron density [m^-3].
    nd_plasma_ions_total_vol_avg : float
        Volume-averaged total ion density [m^-3].
    alphan : float
        Density profile index [dimensionless].

    Returns
    -------
    tuple[float, float]
        (nd_plasma_electron_on_axis, nd_plasma_ions_on_axis) [m^-3].
    """
    return (
        nd_plasma_electrons_vol_avg * (1.0 + alphan),
        nd_plasma_ions_total_vol_avg * (1.0 + alphan),
    )


def _negative_error(name: str, val: float):
    def _raise(name: str, val: float):
        raise ProcessValueError(f"{name} is negative: {val}")

    return jax.debig.callback(_raise, name, val)
