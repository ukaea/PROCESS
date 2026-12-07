"""Module containing neoclassics routines"""

import logging
from dataclasses import dataclass

import numpy as np
from numpy.polynomial.polynomial import polyval

from process.core import constants
from process.core.model import Model
from process.models.stellarator.stellarator import KEV

logger = logging.getLogger(__name__)


def _gauss_laguerre_roots() -> np.ndarray:
    """30-point Gauss-Laguerre quadrature roots (dimensionless).

    Returns a fresh array on each call.
    """
    return np.array([
        4.740718054080526184e-2,
        2.499239167531593919e-1,
        6.148334543927683749e-1,
        1.143195825666101451,
        1.836454554622572344,
        2.696521874557216147,
        3.725814507779509288,
        4.927293765849881879,
        6.304515590965073635,
        7.861693293370260349,
        9.603775985479263255,
        1.153654659795613924e1,
        1.366674469306423489e1,
        1.600222118898106771e1,
        1.855213484014315029e1,
        2.132720432178312819e1,
        2.434003576453269346e1,
        2.760555479678096091e1,
        3.114158670111123683e1,
        3.496965200824907072e1,
        3.911608494906788991e1,
        4.361365290848483056e1,
        4.850398616380419980e1,
        5.384138540650750571e1,
        5.969912185923549686e1,
        6.618061779443848991e1,
        7.344123859555988076e1,
        8.173681050672767867e1,
        9.155646652253683726e1,
        1.041575244310588886e2,
    ])


def _gauss_laguerre_weights() -> np.ndarray:
    """30-point Gauss-Laguerre quadrature weights (dimensionless).

    Returns a fresh array on each call.
    """
    return np.array([
        1.160440860204388913e-1,
        2.208511247506771413e-1,
        2.413998275878537214e-1,
        1.946367684464170855e-1,
        1.237284159668764899e-1,
        6.367878036898660943e-2,
        2.686047527337972682e-2,
        9.338070881603925677e-3,
        2.680696891336819664e-3,
        6.351291219408556439e-4,
        1.239074599068830081e-4,
        1.982878843895233056e-5,
        2.589350929131392509e-6,
        2.740942840536013206e-7,
        2.332831165025738197e-8,
        1.580745574778327984e-9,
        8.427479123056716393e-11,
        3.485161234907855443e-12,
        1.099018059753451500e-13,
        2.588312664959080167e-15,
        4.437838059840028968e-17,
        5.365918308212045344e-19,
        4.393946892291604451e-21,
        2.311409794388543236e-23,
        7.274588498292248063e-26,
        1.239149701448267877e-28,
        9.832375083105887477e-32,
        2.842323553402700938e-35,
        1.878608031749515392e-39,
        8.745980440465011553e-45,
    ])


def _profile_values_from_process(
    rho,
    alphat,
    alphan,
    rminor,
    nd_plasma_electron_on_axis,
    f_plasma_fuel_deuterium,
    nd_plasma_ions_on_axis,
    nd_plasma_alphas_thermal_vol_avg,
    temp_plasma_electron_on_axis_kev,
    temp_plasma_ion_on_axis_kev,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Parabolic density and temperature profiles from on-axis values.

    Parameters are PROCESS on-axis plasma values; rho is the normalised
    radius and rminor the minor radius [m].

    Returns
    -------
    dens : np.ndarray, shape (4,), float64
        Density of electron, deuterium, tritium and alpha [m⁻³].
    temp : np.ndarray, shape (4,), float64
        Temperature of electron, deuterium, tritium and alpha [J].
    dr_dens : np.ndarray, shape (4,), float64
        Radial derivative of the density [m⁻⁴].
    dr_temp : np.ndarray, shape (4,), float64
        Radial derivative of the temperature [J/m].

    For rho > 1 the fractional power of a negative base is a Python
    complex power, so the returned arrays are complex128; for rho == 1
    with alphan < 1 the call raises ZeroDivisionError.
    """
    t_suffix = (1 - rho**2) ** alphat * KEV

    dens_suffix = (1 - rho**2) ** alphan

    deriv_prefix = -2.0 * 1.0 / rminor * rho

    # array are set up as electron, deuterium, tritum, alpha
    density_array = np.array([
        nd_plasma_electron_on_axis,
        f_plasma_fuel_deuterium * nd_plasma_ions_on_axis,
        (1 - f_plasma_fuel_deuterium) * nd_plasma_ions_on_axis,
        nd_plasma_alphas_thermal_vol_avg * (1 + alphan),
    ])

    temperature_array = np.array([
        temp_plasma_electron_on_axis_kev,
        temp_plasma_ion_on_axis_kev,
        temp_plasma_ion_on_axis_kev,
        temp_plasma_ion_on_axis_kev,
    ])

    # Derivatives in real space
    dr_dens = deriv_prefix * density_array * (1.0 - rho**2) ** (alphan - 1.0) * alphan
    dr_temp = (
        deriv_prefix
        * temperature_array
        * (1.0 - rho**2) ** (alphat - 1.0)
        * alphat
        * KEV
    )

    dens = density_array * dens_suffix
    temp = temperature_array * t_suffix
    return dens, temp, dr_dens, dr_temp


def _calc_kt(roots: np.ndarray, temperatures: np.ndarray) -> np.ndarray:
    """Thermal energy on the Gauss-Laguerre grid [J].

    Parameters
    ----------
    roots : np.ndarray, shape (30,)
        Gauss-Laguerre roots [dimensionless].
    temperatures : np.ndarray, shape (4,)
        Species temperatures [J].

    Returns
    -------
    np.ndarray, shape (4, 30)
    """
    return (roots[None] / KEV) * temperatures[:, None]


def _nu_erf(xk, expxk):
    """Error-function tail factor from a rational approximation.

    Parameters
    ----------
    xk : np.ndarray
        Squared thermal-speed ratios [dimensionless].
    expxk : np.ndarray, same shape as xk
        exp(-xk), possibly clipped to zero.

    Returns
    -------
    np.ndarray, same shape as xk
    """
    # Rational approximation for erf
    # t term
    t = 1.0 / (1.0 + 0.3275911 * np.sqrt(xk))
    # Expand: t * (c0 + c1*t + c2*t^2 + ...)
    coeffs = np.array([
        0,
        0.254829592,
        -0.284496736,
        1.421413741,
        -1.453152027,
        1.061405429,
    ])
    return 1.0 - polyval(t, coeffs) * expxk


def _calc_nu(mass, densities, temperatures, roots) -> np.ndarray:
    """90-degree deflection (collision) frequency on the GL grid [s⁻¹].

    Parameters
    ----------
    mass : np.ndarray, shape (4,)
        Species masses [kg].
    densities : np.ndarray, shape (4,)
        Species densities [m⁻³].
    temperatures : np.ndarray, shape (4,)
        Species temperatures [J].
    roots : np.ndarray, shape (30,)
        Gauss-Laguerre roots [dimensionless].

    Returns
    -------
    np.ndarray, shape (4, 30)
    """
    z = np.array([-1.0, 1.0, 1.0, 2.0]) * constants.ELECTRON_CHARGE

    # transform the temperature back in eV
    # Formula from L. Spitzer.Physics of fully ionized gases.
    # Interscience, New York, 1962
    lnlambda = (
        32.2
        - 1.15 * np.log10(densities[0])
        + 2.3 * np.log10(temperatures[0] / constants.ELECTRON_CHARGE)
    )

    temp = temperatures

    inv_mass = 1 / mass
    xk = np.einsum("k,j,j,k,r->jkr", mass, inv_mass, temp, 1 / temp, roots)

    expxk = np.exp(-xk)

    erfn = _nu_erf(xk, expxk)

    phixmgx = (1.0 - 0.5 * 1 / xk) * erfn + expxk / np.sqrt(np.pi * xk)

    v = np.sqrt(2.0 * np.einsum("r,j,j->jr", roots, temp, inv_mass))
    denom = 1 / (4 * np.pi * constants.EPSILON0**2 * mass[:, None] ** 2 * v**3)

    return lnlambda * np.einsum(
        "k,jk,jkr,jr->jr", densities, np.einsum("i,j->ij", z, z) ** 2, phixmgx, denom
    )


def _calc_nu_star(roots, temperatures, mass, nu, rmajor, iota) -> np.ndarray:
    """Normalised 90-degree deflection frequency on the GL grid.

    Parameters
    ----------
    roots : np.ndarray, shape (30,)
        Gauss-Laguerre roots [dimensionless].
    temperatures : np.ndarray, shape (4,)
        Species temperatures [J].
    mass : np.ndarray, shape (4,)
        Species masses [kg].
    nu : np.ndarray, shape (4, 30)
        90-degree deflection frequency [s⁻¹].
    rmajor : float
        Major radius [m].
    iota : float
        Iota, i.e. 1/safety factor [dimensionless].

    Returns
    -------
    np.ndarray, shape (4, 30)
    """
    kk = roots[None] * temperatures[:, None]

    v = constants.SPEED_LIGHT * np.sqrt(
        1.0 - (kk / (mass[:, None] * constants.SPEED_LIGHT**2) + 1) ** -1
    )
    return rmajor * nu / (iota * v)


def _calc_nu_star_fromT(
    iota,
    mass,
    temp_plasma_electron_vol_avg_kev,
    temp_plasma_ion_vol_avg_kev,
    nd_plasma_electrons_vol_avg,
    nd_plasma_fuel_ions_vol_avg,
    f_plasma_fuel_deuterium,
    nd_plasma_alphas_thermal_vol_avg,
    rmajor,
) -> np.ndarray:
    """Maxwellian-averaged normalised deflection frequency per species.

    Parameters
    ----------
    iota : float
        Iota, i.e. 1/safety factor [dimensionless].
    mass : np.ndarray, shape (4,)
        Species masses [kg].
    temp_plasma_electron_vol_avg_kev : float
        Volume-averaged electron temperature [keV].
    temp_plasma_ion_vol_avg_kev : float
        Volume-averaged ion temperature [keV].
    nd_plasma_electrons_vol_avg : float
        Volume-averaged electron density [m⁻³].
    nd_plasma_fuel_ions_vol_avg : float
        Volume-averaged fuel ion density [m⁻³].
    f_plasma_fuel_deuterium : float
        Deuterium fraction of the fuel [dimensionless].
    nd_plasma_alphas_thermal_vol_avg : float
        Volume-averaged thermal alpha density [m⁻³].
    rmajor : float
        Major radius [m].

    Returns
    -------
    np.ndarray, shape (4,)
    """
    temp = KEV * np.array([
        temp_plasma_electron_vol_avg_kev,
        temp_plasma_ion_vol_avg_kev,
        temp_plasma_ion_vol_avg_kev,
        temp_plasma_ion_vol_avg_kev,
    ])

    density = np.array([
        nd_plasma_electrons_vol_avg,
        nd_plasma_fuel_ions_vol_avg * f_plasma_fuel_deuterium,
        nd_plasma_fuel_ions_vol_avg * (1 - f_plasma_fuel_deuterium),
        nd_plasma_alphas_thermal_vol_avg,
    ])

    z = np.array([-1.0, 1.0, 1.0, 2.0]) * constants.ELECTRON_CHARGE

    # transform the temperature back in eV
    # Formula from L. Spitzer.Physics of fully ionized gases.
    # Interscience, New York, 1962
    lnlambda = (
        32.2
        - 1.15 * np.log10(density[0])
        + 2.3 * np.log10(temp[0] / constants.ELECTRON_CHARGE)
    )

    inv_mass = 1 / mass
    v = np.sqrt(2.0 * temp * inv_mass)
    xk = np.einsum("k,j,j,k->jk", mass, inv_mass, temp, 1 / temp)

    # exp(-xk), clipped at xk >= 200
    mask_xk_lt_200 = xk < 200.0
    expxk = np.zeros_like(xk)
    expxk[mask_xk_lt_200] = np.exp(-xk[mask_xk_lt_200])

    erfn = _nu_erf(xk, expxk)

    phixmgx = (1.0 - 0.5 * 1 / xk) * erfn + expxk / np.sqrt(np.pi * xk)

    denom = 1 / (4 * np.pi * constants.EPSILON0**2 * mass**2 * v**4)

    # sum over k dimension
    return (
        lnlambda
        * rmajor
        / iota
        * np.einsum(
            "k,jk,jk,j->j", density, np.einsum("i,j->ij", z, z) ** 2, phixmgx, denom
        )
    )


def _calc_vd(roots, temperatures, rmajor, b_plasma_toroidal_on_axis) -> np.ndarray:
    """Drift velocity on the Gauss-Laguerre grid [m/s].

    Parameters
    ----------
    roots : np.ndarray, shape (30,)
        Gauss-Laguerre roots [dimensionless].
    temperatures : np.ndarray, shape (4,)
        Species temperatures [J].
    rmajor : float
        Major radius [m].
    b_plasma_toroidal_on_axis : float
        On-axis toroidal magnetic field [T].

    Returns
    -------
    np.ndarray, shape (4, 30)
    """
    # alpha denominator is 2*vd_suffix
    vd_suffix = (
        constants.ELECTRON_CHARGE
        * rmajor
        * b_plasma_toroidal_on_axis
        * np.array([1, 1, 1, 2])
    )
    return roots[None] * temperatures[:, None] / vd_suffix[:, None]


def _calc_d11_plateau(kt, mass, vd, rmajor, iota) -> np.ndarray:
    """Plateau transport coefficients (D11_star) on the GL grid.

    Parameters
    ----------
    kt : np.ndarray, shape (4, 30)
        Thermal energy on the GL grid [J].
    mass : np.ndarray, shape (4,)
        Species masses [kg].
    vd : np.ndarray, shape (4, 30)
        Drift velocity on the GL grid [m/s].
    rmajor : float
        Major radius [m].
    iota : float
        Iota, i.e. 1/safety factor [dimensionless].

    Returns
    -------
    np.ndarray, shape (1, 4, 30)
    """
    v = constants.SPEED_LIGHT * np.sqrt(
        1.0 - (kt[None] / (mass[:, None] * constants.SPEED_LIGHT**2) + 1) ** (-1)
    )

    return np.pi / 4.0 * vd**2 * rmajor / iota / v


def _calc_d11_mono(eps_eff, vd, nu) -> np.ndarray:
    """Monoenergetic radial transport coefficients on the GL grid.

    Parameters
    ----------
    eps_eff : float
        Effective ripple [dimensionless]; negative values give complex128
        results via the Python complex power.
    vd : np.ndarray, shape (4, 30)
        Drift velocity on the GL grid [m/s].
    nu : np.ndarray, shape (4, 30)
        90-degree deflection frequency [s⁻¹].

    Returns
    -------
    np.ndarray, shape (4, 30)
    """
    return 4.0 / (9.0 * np.pi) * (2.0 * eps_eff) ** (3.0 / 2.0) * vd**2 / nu


def _calc_integrated_radial_transport_coeffs(
    index, d11_mono, roots, weights
) -> np.ndarray:
    """Integrated radial transport coefficient for power index.

    It uses Gauss laguerre integration
    https://en.wikipedia.org/wiki/Gauss%E2%80%93Laguerre_quadrature

    Parameters
    ----------
    index : int
        Root power exponent (the coefficient d11`index`).
    d11_mono : np.ndarray, shape (4, 30)
        Monoenergetic transport coefficients on the GL grid.
    roots : np.ndarray, shape (30,)
        Gauss-Laguerre roots [dimensionless].
    weights : np.ndarray, shape (30,)
        Gauss-Laguerre weights [dimensionless].

    Returns
    -------
    np.ndarray, shape (4,)
    """
    return np.sum(
        2.0 / np.sqrt(np.pi) * d11_mono * roots ** (index - 0.5) * weights, axis=1
    )


def _calc_gamma_flux(
    densities, temperatures, dr_densities, dr_temperatures, d111, d112, er
) -> np.ndarray:
    """Particle flux by neoclassical particle transport per species.

    Parameters
    ----------
    densities : np.ndarray, shape (4,)
        Species densities [m⁻³].
    temperatures : np.ndarray, shape (4,)
        Species temperatures [J].
    dr_densities : np.ndarray, shape (4,)
        Radial density derivatives.
    dr_temperatures : np.ndarray, shape (4,)
        Radial temperature derivatives.
    d111 : np.ndarray, shape (4,)
        Integrated transport coefficient (n=1) per species.
    d112 : np.ndarray, shape (4,)
        Integrated transport coefficient (n=2) per species.
    er : float
        Radial electrical field [V/m].

    Returns
    -------
    np.ndarray, shape (4,)
    """
    z = np.array([-1.0, 1.0, 1.0, 2.0])

    return (
        -densities
        * d111
        * (
            (dr_densities / densities - z * er / temperatures)
            + (d112 / d111 - 3.0 / 2.0) * dr_temperatures / temperatures
        )
    )


def _calc_q_flux(
    densities, temperatures, dr_densities, dr_temperatures, d112, d113, er
) -> np.ndarray:
    """Energy flux by neoclassical energy transport per species.

    Parameters
    ----------
    densities : np.ndarray, shape (4,)
        Species densities [m⁻³].
    temperatures : np.ndarray, shape (4,)
        Species temperatures [J].
    dr_densities : np.ndarray, shape (4,)
        Radial density derivatives.
    dr_temperatures : np.ndarray, shape (4,)
        Radial temperature derivatives.
    d112 : np.ndarray, shape (4,)
        Integrated transport coefficient (n=2) per species.
    d113 : np.ndarray, shape (4,)
        Integrated transport coefficient (n=3) per species.
    er : float
        Radial electrical field [V/m].

    Returns
    -------
    np.ndarray, shape (4,)
    """
    z = np.array([-1.0, 1.0, 1.0, 2.0])

    return (
        -densities
        * temperatures
        * d112
        * (
            (dr_densities / densities - z * er / temperatures)
            + (d113 / d112 - 3.0 / 2.0) * dr_temperatures / temperatures
        )
    )


def _calc_neoclassics_components(
    f_p_alpha_plasma_deposited,
    pden_alpha_total_vol_avg_mw,
    pden_plasma_core_rad_reduced_vol_avg_mw,
    vol_plasma,
    a_plasma_surface,
    radius_plasma_core_norm,
    gamma_flux,
    q_flux,
    temperatures,
    m_fuel_amu,
    densities,
    dr_temperatures,
    dr_densities,
):
    """Neoclassical return components assembled by calc_neoclassics.

    Parameters
    ----------
    f_p_alpha_plasma_deposited : float
        Fraction of deposited alpha power [dimensionless].
    pden_alpha_total_vol_avg_mw : float
        Volume-averaged total alpha power density [MW/m³].
    pden_plasma_core_rad_reduced_vol_avg_mw : float
        Volume-averaged reduced core radiation power density [MW/m³].
    vol_plasma : float
        Plasma volume [m³].
    a_plasma_surface : float
        Plasma surface area [m²].
    radius_plasma_core_norm : float
        Normalised plasma core radius [dimensionless].
    gamma_flux : np.ndarray, shape (4,)
        Particle flux per species (index 0 is used).
    q_flux : np.ndarray, shape (4,)
        Energy flux per species [W/m²] (index 0 is used).
    temperatures : np.ndarray, shape (4,)
        Species temperatures [J] (index 0 is used).
    m_fuel_amu : float
        Fuel mass in atomic mass units [dimensionless].
    densities : np.ndarray, shape (4,)
        Species densities [m⁻³] (index 0 is used).
    dr_temperatures : np.ndarray, shape (4,)
        Radial temperature derivatives (index 0 is used).
    dr_densities : np.ndarray, shape (4,)
        Radial density derivatives (index 0 is used).

    Returns
    -------
    tuple
        (q_PROCESS, q_PROCESS_r1, total_q_neo_e, q_neo_e, g_neo_e,
        dndt_neo_e, dmdt_neo_fuel_from_e, chi_neo_e)
    """
    q_PROCESS_r1 = (
        (
            f_p_alpha_plasma_deposited * pden_alpha_total_vol_avg_mw
            - pden_plasma_core_rad_reduced_vol_avg_mw
        )
        * vol_plasma
        / a_plasma_surface
    )

    q_PROCESS = q_PROCESS_r1 * radius_plasma_core_norm

    dndt_neo_e = gamma_flux[0]
    q_neo_e = q_flux[0] * 1e-6
    g_neo_e = 1e-6 * dndt_neo_e * temperatures[0]
    total_q_neo_e = 4 * (q_neo_e + g_neo_e)

    dmdt_neo_fuel_from_e = (
        4e6
        * dndt_neo_e
        * a_plasma_surface
        * radius_plasma_core_norm
        * m_fuel_amu
        * constants.PROTON_MASS
    )  # kg

    chi_neo_e = -(q_flux[0] + dndt_neo_e * temperatures[0]) / (
        densities[0] * dr_temperatures[0] + temperatures[0] * dr_densities[0]
    )

    return (
        q_PROCESS,
        q_PROCESS_r1,
        total_q_neo_e,
        q_neo_e,
        g_neo_e,
        dndt_neo_e,
        dmdt_neo_fuel_from_e,
        chi_neo_e,
    )


def _st_calc_eff_chi(
    vol_plasma,
    f_st_rmajor,
    radius_plasma_core_norm,
    rminor,
    stella_config_rminor_ref,
    a_plasma_surface,
    f_p_alpha_plasma_deposited,
    pden_alpha_total_vol_avg_mw,
    pden_plasma_core_rad_reduced_vol_avg_mw,
    nd_plasma_electron_on_axis,
    temp_plasma_electron_on_axis_kev,
    alphan,
    alphat,
):
    """Effective thermal diffusivity from alpha heating in the core.

    Parameters
    ----------
    vol_plasma : float
        Plasma volume [m³].
    f_st_rmajor : float
        Stellarator major radius scaling factor [dimensionless].
    radius_plasma_core_norm : float
        Normalised plasma core radius [dimensionless].
    rminor : float
        Minor radius [m].
    stella_config_rminor_ref : float
        Reference minor radius from the stellarator config [m].
    a_plasma_surface : float
        Plasma surface area [m²].
    f_p_alpha_plasma_deposited : float
        Fraction of deposited alpha power [dimensionless].
    pden_alpha_total_vol_avg_mw : float
        Volume-averaged total alpha power density [MW/m³].
    pden_plasma_core_rad_reduced_vol_avg_mw : float
        Volume-averaged reduced core radiation power density [MW/m³].
    nd_plasma_electron_on_axis : float
        On-axis electron density [m⁻³].
    temp_plasma_electron_on_axis_kev : float
        On-axis electron temperature [keV].
    alphan : float
        Density profile exponent [dimensionless].
    alphat : float
        Temperature profile exponent [dimensionless].

    Returns
    -------
    float
        Effective thermal diffusivity (dimensionless in this context).
    """
    volscaling = (
        vol_plasma
        * f_st_rmajor
        * (radius_plasma_core_norm * rminor / stella_config_rminor_ref) ** 2
    )
    surfacescaling = (
        a_plasma_surface
        * f_st_rmajor
        * (radius_plasma_core_norm * rminor / stella_config_rminor_ref)
    )

    nominator = (
        f_p_alpha_plasma_deposited * pden_alpha_total_vol_avg_mw
        - pden_plasma_core_rad_reduced_vol_avg_mw
    ) * volscaling

    # in fortran there was a 0*alphan term which I have removed for obvious reasons
    # the following comment seems to describe this?
    # "include alphan if chi should be incorporate density gradients too"
    # but the history can be consulted if required (23/11/22 TN)
    denominator = (
        (
            3
            * nd_plasma_electron_on_axis
            * constants.ELECTRON_CHARGE
            * temp_plasma_electron_on_axis_kev
            * 1e3
            * alphat
            * radius_plasma_core_norm
            * (1 - radius_plasma_core_norm**2) ** (alphan + alphat - 1)
        )
        * surfacescaling
        * 1e-6
    )

    return nominator / denominator


def _component_masses() -> np.ndarray:
    """Component mass array for electron, deuterium, tritium and Helium [kg].

    Returns a fresh array on each call.
    """
    return np.array([
        constants.ELECTRON_MASS,
        constants.PROTON_MASS * 2.0,
        constants.PROTON_MASS * 3.0,
        constants.PROTON_MASS * 4.0,
    ])


@dataclass
class NormalisedCollisionality:
    """Storage for normalised collisionality"""

    e: float
    """electron"""
    D: float
    """Deuterium"""
    T: float
    """Tritium"""
    He: float
    """Helium"""


class Neoclassics(Model):
    """Module containing neoclassics routines"""

    @property
    def mass(self):
        """Component mass array for electron, deuterium, tritium and Helium"""
        return _component_masses()

    def output(self):
        """Neoclassics model doesn't have any output"""

    def run(self):
        """Neoclassics model doesn't need to be run"""

    def init_neoclassics(self, r_effin, eps_effin, iotain):
        """Constructor of the neoclassics object from the effective radius,
        epsilon effective and iota only.

        Parameters
        ----------
        r_effin :

        eps_effin :

        iotain :

        """
        (
            self.data.neoclassics.densities,
            self.data.neoclassics.temperatures,
            self.data.neoclassics.dr_densities,
            self.data.neoclassics.dr_temperatures,
        ) = self.init_profile_values_from_PROCESS(r_effin)
        self.data.neoclassics.roots = _gauss_laguerre_roots()
        self.data.neoclassics.weights = _gauss_laguerre_weights()

        self.data.neoclassics.kt = self.neoclassics_calc_KT()
        self.data.neoclassics.nu = self.neoclassics_calc_nu()
        self.data.neoclassics.nu_star = self.neoclassics_calc_nu_star()
        self.data.neoclassics.nu_star_averaged = self.neoclassics_calc_nu_star_fromT(
            iotain
        )
        self.data.neoclassics.vd = self.neoclassics_calc_vd()

        self.data.neoclassics.d11_plateau = self.neoclassics_calc_D11_plateau()

        self.data.neoclassics.d11_mono = self.neoclassics_calc_d11_mono(
            eps_effin
        )  # for using epseff

        self.data.neoclassics.d111 = self.calc_integrated_radial_transport_coeffs(
            index=1
        )
        self.data.neoclassics.d112 = self.calc_integrated_radial_transport_coeffs(
            index=2
        )
        self.data.neoclassics.d113 = self.calc_integrated_radial_transport_coeffs(
            index=3
        )

        self.data.neoclassics.gamma_flux = self.neoclassics_calc_gamma_flux(
            self.data.neoclassics.densities,
            self.data.neoclassics.temperatures,
            self.data.neoclassics.dr_densities,
            self.data.neoclassics.dr_temperatures,
        )
        self.data.neoclassics.q_flux = self.neoclassics_calc_q_flux()

    def init_profile_values_from_PROCESS(
        self, rho
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Initialises the profile_values object from PROCESS' parabolic profiles

        Parameters
        ----------
        rho :

        Returns
        -------
        dens :
            Density of electron, deuterium, tritum and alpha [m⁻³].
        temp :
            Temperature of electron, deuterium, tritum and alpha [J].
        dr_dens :
            Derivative density of electron, deuterium, tritum and alpha [m⁻³].
        dr_temp :
            Derivative temperature of electron, deuterium, tritum and alpha [J].
        """
        return _profile_values_from_process(
            rho,
            self.data.physics.alphat,
            self.data.physics.alphan,
            self.data.physics.rminor,
            self.data.physics.nd_plasma_electron_on_axis,
            self.data.physics.f_plasma_fuel_deuterium,
            self.data.physics.nd_plasma_ions_on_axis,
            self.data.physics.nd_plasma_alphas_thermal_vol_avg,
            self.data.physics.temp_plasma_electron_on_axis_kev,
            self.data.physics.temp_plasma_ion_on_axis_kev,
        )

    def calc_neoclassics(self):
        """Calculate neoclassics parameters"""
        if self.data.stellarator_config.stella_config_epseff < 0:
            logger.error(
                "epseff value lower than 0: "
                f"{self.data.stellarator_config.stella_config_epseff}"
            )
        self.init_neoclassics(
            0.6,
            self.data.stellarator_config.stella_config_epseff,
            self.data.stellarator.iotabar,
        )

        (
            q_PROCESS,
            q_PROCESS_r1,
            total_q_neo_e,
            q_neo_e,
            g_neo_e,
            dndt_neo_e,
            dmdt_neo_fuel_from_e,
            chi_neo_e,
        ) = _calc_neoclassics_components(
            self.data.physics.f_p_alpha_plasma_deposited,
            self.data.physics.pden_alpha_total_vol_avg_mw,
            self.data.physics.pden_plasma_core_rad_reduced_vol_avg_mw,
            self.data.physics.vol_plasma,
            self.data.physics.a_plasma_surface,
            self.data.impurity_radiation.radius_plasma_core_norm,
            self.data.neoclassics.gamma_flux,
            self.data.neoclassics.q_flux,
            self.data.neoclassics.temperatures,
            self.data.physics.m_fuel_amu,
            self.data.neoclassics.densities,
            self.data.neoclassics.dr_temperatures,
            self.data.neoclassics.dr_densities,
        )

        chi_PROCESS_e = self.st_calc_eff_chi()
        return (
            q_PROCESS,
            q_PROCESS_r1,
            total_q_neo_e,
            q_neo_e,
            g_neo_e,
            dndt_neo_e,
            dmdt_neo_fuel_from_e,
            chi_neo_e,
            chi_PROCESS_e,
            NormalisedCollisionality(
                e=self.data.neoclassics.nu_star_averaged[0],
                D=self.data.neoclassics.nu_star_averaged[1],
                T=self.data.neoclassics.nu_star_averaged[2],
                He=self.data.neoclassics.nu_star_averaged[3],
            ),
        )

    def neoclassics_calc_KT(self):
        """Calculates the energy on the given grid
        which is given by the gauss laguerre roots.
        """
        return _calc_kt(self.data.neoclassics.roots, self.data.neoclassics.temperatures)

    @staticmethod
    def _nu_erf(xk, expxk):
        """Error function (thin wrapper around the module-level kernel)"""
        return _nu_erf(xk, expxk)

    def neoclassics_calc_nu(self):
        """Calculates the collision frequency"""
        return _calc_nu(
            self.mass,
            self.data.neoclassics.densities,
            self.data.neoclassics.temperatures,
            self.data.neoclassics.roots,
        )

    def neoclassics_calc_nu_star(self):
        """Calculates the normalized collision frequency"""
        return _calc_nu_star(
            self.data.neoclassics.roots,
            self.data.neoclassics.temperatures,
            self.mass,
            self.data.neoclassics.nu,
            self.data.physics.rmajor,
            self.data.neoclassics.iota,
        )

    def neoclassics_calc_nu_star_fromT(self, iota):
        """Calculates the collision frequency

        Parameters
        ----------
        iota :


        """
        return _calc_nu_star_fromT(
            iota,
            self.mass,
            self.data.physics.temp_plasma_electron_vol_avg_kev,
            self.data.physics.temp_plasma_ion_vol_avg_kev,
            self.data.physics.nd_plasma_electrons_vol_avg,
            self.data.physics.nd_plasma_fuel_ions_vol_avg,
            self.data.physics.f_plasma_fuel_deuterium,
            self.data.physics.nd_plasma_alphas_thermal_vol_avg,
            self.data.physics.rmajor,
        )

    def neoclassics_calc_vd(self):
        """Calculates the drift velocity on GL roots"""
        return _calc_vd(
            self.data.neoclassics.roots,
            self.data.neoclassics.temperatures,
            self.data.physics.rmajor,
            self.data.physics.b_plasma_toroidal_on_axis,
        )

    def neoclassics_calc_D11_plateau(self):
        """Calculates the plateau transport coefficients (D11_star sometimes)"""
        return _calc_d11_plateau(
            self.data.neoclassics.kt,
            self.mass,
            self.data.neoclassics.vd,
            self.data.physics.rmajor,
            self.data.neoclassics.iota,
        )

    def neoclassics_calc_d11_mono(self, eps_eff):
        """Calculates the monoenergetic radial transport coefficients
        using epsilon effective

        Parameters
        ----------
        eps_eff :

        """
        return _calc_d11_mono(
            eps_eff, self.data.neoclassics.vd, self.data.neoclassics.nu
        )

    def calc_integrated_radial_transport_coeffs(self, index: int):
        """Calculates the integrated radial transport coefficients (index `index`)
        It uses Gauss laguerre integration
        https://en.wikipedia.org/wiki/Gauss%E2%80%93Laguerre_quadrature

        Parameters
        ----------
        index :

        """
        return _calc_integrated_radial_transport_coeffs(
            index,
            self.data.neoclassics.d11_mono,
            self.data.neoclassics.roots,
            self.data.neoclassics.weights,
        )

    def neoclassics_calc_gamma_flux(
        self, densities, temperatures, dr_densities, dr_temperatures
    ):
        """Calculates the Energy flux by neoclassical particle transport

        Parameters
        ----------
        densities :

        temperatures :

        dr_densities :

        dr_temperatures :

        """
        return _calc_gamma_flux(
            densities,
            temperatures,
            dr_densities,
            dr_temperatures,
            self.data.neoclassics.d111,
            self.data.neoclassics.d112,
            self.data.neoclassics.er,
        )

    def neoclassics_calc_q_flux(self):
        """Calculates the Energy flux by neoclassicsal energy transport"""
        return _calc_q_flux(
            self.data.neoclassics.densities,
            self.data.neoclassics.temperatures,
            self.data.neoclassics.dr_densities,
            self.data.neoclassics.dr_temperatures,
            self.data.neoclassics.d112,
            self.data.neoclassics.d113,
            self.data.neoclassics.er,
        )

    def st_calc_eff_chi(self):
        """Calculates the effective thermal diffusivity from the alpha
        heating in the core to the boundary
        """
        return _st_calc_eff_chi(
            self.data.physics.vol_plasma,
            self.data.stellarator.f_st_rmajor,
            self.data.impurity_radiation.radius_plasma_core_norm,
            self.data.physics.rminor,
            self.data.stellarator_config.stella_config_rminor_ref,
            self.data.physics.a_plasma_surface,
            self.data.physics.f_p_alpha_plasma_deposited,
            self.data.physics.pden_alpha_total_vol_avg_mw,
            self.data.physics.pden_plasma_core_rad_reduced_vol_avg_mw,
            self.data.physics.nd_plasma_electron_on_axis,
            self.data.physics.temp_plasma_electron_on_axis_kev,
            self.data.physics.alphan,
            self.data.physics.alphat,
        )
