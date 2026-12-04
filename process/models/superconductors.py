"""Module for superconductor types, materials, and models."""

import logging
from dataclasses import dataclass
from enum import IntEnum, unique
from types import DynamicClassAttribute

import numpy as np

from process.core.exceptions import ProcessValueError

logger = logging.getLogger(__name__)

N_CROCO_STRANDS_TURN = 6


@unique
class SuperconductorShape(IntEnum):
    """Enumeration of superconductor shapes."""

    CABLE = 1
    "The superconductor is in the form of a cylindrical cable"
    TAPE = 2
    "The superconductor is in the form of a flat tape with a rectangular cross-section"


@unique
class SuperconductorType(IntEnum):
    """Enumeration of superconductor types."""

    LOW_TEMPERATURE = (1, "LTS")
    HIGH_TEMPERATURE = (2, "HTS")

    def __new__(cls, value: int, abbreviation: str):
        """Create a new instance of SuperconductorType."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._abbreviation_ = abbreviation
        return obj

    @DynamicClassAttribute
    def abbreviation(self):
        """The abbreviation for this superconductor type."""
        return self._abbreviation_


@unique
class SuperconductorMaterial(IntEnum):
    """Enumeration of superconductor materials."""

    NB3SN = (1, SuperconductorType.LOW_TEMPERATURE, 6080.0, "Nb₃Sn")
    NBTI = (2, SuperconductorType.LOW_TEMPERATURE, 6070.0, "NbTi")
    BI2212 = (3, SuperconductorType.HIGH_TEMPERATURE, 6080.0, "Bi-2212")
    REBCO = (4, SuperconductorType.HIGH_TEMPERATURE, 8500.0, "REBCO")

    def __new__(
        cls, value: int, sc_type: SuperconductorType, density: float, material_name: str
    ):
        """Create a new instance of SuperconductorMaterial."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._sc_type_ = sc_type
        obj._density_ = density
        obj._material_name_ = material_name
        return obj

    @DynamicClassAttribute
    def sc_type(self):
        """The superconductor type (LTS or HTS) for this material."""
        return self._sc_type_.abbreviation

    @DynamicClassAttribute
    def density(self):
        """The density of the superconductor material. [kg/m³]"""
        return self._density_

    @DynamicClassAttribute
    def material_name(self):
        """The name of the superconductor material."""
        return self._material_name_


@unique
class SuperconductorModel(IntEnum):
    """Enumeration of superconductor models."""

    ITER_NB3SN = (
        1,
        SuperconductorMaterial.NB3SN,
        32.97e0,  # [T]
        16.06e0,  # [K]
        SuperconductorShape.CABLE,
        "ITER Nb₃Sn critical surface model",
    )
    BI2212 = (
        2,
        SuperconductorMaterial.BI2212,
        None,  # Model is fitted to experimental data, so no critical B or T is defined
        None,  # Model is fitted to experimental data, so no critical B or T is defined
        SuperconductorShape.CABLE,
        "Bi-2212",
    )
    OLD_LUBELL_NBTI = (
        3,
        SuperconductorMaterial.NBTI,
        15.0e0,  # [T]
        9.3e0,  # [K]
        SuperconductorShape.CABLE,
        "Old Lubell NbTi",
    )
    USER_DEFINED_NB3SN = (
        4,
        SuperconductorMaterial.NB3SN,
        None,  # User input via `bcritsc`
        None,  # User input via `tcritsc`
        SuperconductorShape.CABLE,
        "User-defined ITER Nb₃Sn",
    )
    WST_NB3SN = (
        5,
        SuperconductorMaterial.NB3SN,
        32.97e0,  # [T]
        16.06e0,  # [K]
        SuperconductorShape.CABLE,
        "Western Superconducting Nb₃Sn",
    )
    CROCO_REBCO = (
        6,
        SuperconductorMaterial.REBCO,
        132.5e0,  # [T]
        90.0e0,  # [K]
        SuperconductorShape.TAPE,
        "CROCO REBCO",
    )
    DURHAM_NBTI = (
        7,
        SuperconductorMaterial.NBTI,
        14.86e0,  # [T]
        9.2e0,  # [K]
        SuperconductorShape.CABLE,
        "Durham Ginzburg-Landau NbTi",
    )
    DURHAM_REBCO = (
        8,
        SuperconductorMaterial.REBCO,
        430.0e0,  # [T]
        185.0e0,  # [K]
        SuperconductorShape.TAPE,
        "Durham Ginzburg-Landau REBCO",
    )
    HAZELTON_ZHAI_REBCO = (
        9,
        SuperconductorMaterial.REBCO,
        138.0e0,  # [T]
        92.0e0,  # [K]
        SuperconductorShape.TAPE,
        "Hazelton-Zhai REBCO",
    )

    def __new__(
        cls,
        value: int,
        material: SuperconductorMaterial,
        b_crit_zero_temp_strain: float | None,
        temp_crit_zero_field_strain: float | None,
        shape: SuperconductorShape,
        full_name: str,
    ):
        """Create a new instance of SuperconductorModel."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._material_ = material
        obj._b_crit_zero_temp_strain = b_crit_zero_temp_strain
        obj._temp_crit_zero_field_strain = temp_crit_zero_field_strain
        obj._shape_ = shape
        obj._full_name_ = full_name
        return obj

    @DynamicClassAttribute
    def material(self):
        """The superconductor material associated with this model."""
        return self._material_

    @DynamicClassAttribute
    def material_name(self):
        """The name of the superconductor material associated with this model."""
        return self._material_.material_name

    @DynamicClassAttribute
    def sc_shape(self):
        """The superconductor shape associated with this model."""
        return self._shape_

    @DynamicClassAttribute
    def b_crit_zero_field_strain(self):
        """The upper critical field [T] for the superconductor at zero temperature and
        strain (ε = 0).
        """
        return self._b_crit_zero_temp_strain

    @DynamicClassAttribute
    def temp_crit_zero_field_strain(self):
        """The critical temperature [K] for the superconductor at zero field and strain
        (ε = 0).
        """
        return self._temp_crit_zero_field_strain

    @DynamicClassAttribute
    def sc_type(self):
        """The superconductor type (LTS or HTS) associated with this model."""
        return self._material_.sc_type

    @DynamicClassAttribute
    def full_name(self):
        """The full name of this superconductor model."""
        return self._full_name_


def _jcrit_rebco_validity(temp_conductor: float, b_conductor: float) -> bool:
    """Check whether REBCO inputs are within the validity range.

    Pure numerical predicate for :func:`jcrit_rebco`.

    Parameters
    ----------
    temp_conductor : float
        Superconductor temperature in Kelvin [K].
    b_conductor : float
        Magnetic field at the superconductor in Tesla [T].

    Returns
    -------
    bool
        True when 4.2 K ≤ T ≤ 72 K and 0 ≤ B ≤ 15 T (T < 65 K)
        or 0 ≤ B ≤ 11.5 T (T ≥ 65 K).

    """
    validity = True

    if (temp_conductor < 4.2) or (temp_conductor > 72.0):
        validity = False
    if temp_conductor < 65:
        if (b_conductor < 0.0) or (b_conductor > 15.0):
            validity = False
    elif (b_conductor < 0.0) or (b_conductor > 11.5):
        validity = False

    return validity


def _jcrit_rebco_kernel(
    temp_conductor: float, b_conductor: float, temp_c0_max: float, b_c20_max: float
) -> float:
    """Calculate the REBCO critical current density.

    Pure numerical kernel for :func:`jcrit_rebco`; performs no logging.

    Parameters
    ----------
    temp_conductor : float
        Superconductor temperature in Kelvin [K].
    b_conductor : float
        Magnetic field at the superconductor in Tesla [T].
    temp_c0_max : float
        Critical temperature [K] at zero field and strain.
    b_c20_max : float
        Upper critical field [T] for the superconductor at zero temperature and strain.

    Returns
    -------
    float
        Critical current density in the superconductor (A/m²); real and
        negative when the input is above the critical surface.

    Notes
    -----
    Raises ``ZeroDivisionError`` when ``b_conductor`` is zero.

    """
    C = 1.82962e8  # scaling constant
    p = 0.5875
    q = 1.7
    alpha = 1.54121
    beta = 1.96679
    oneoveralpha = 1 / alpha

    if temp_conductor < temp_c0_max:
        # Normal case
        birr = b_c20_max * (1 - temp_conductor / temp_c0_max) ** alpha
    else:
        # If temp is greater than critical temp, ensure result is real but negative.
        birr = b_c20_max * (1 - temp_conductor / temp_c0_max)

    if b_conductor < birr:
        # Normal case
        factor = (b_conductor / birr) ** p * (1 - b_conductor / birr) ** q
        j_critical = (C / b_conductor) * (birr**beta) * factor
    else:
        # Field is too high
        # Ensure result is real but negative, and varies with temperature.
        # tcb = critical temperature at field b
        tcb = temp_c0_max * (1 - (b_conductor / b_c20_max) ** oneoveralpha)
        j_critical = -(temp_conductor - tcb)

    return j_critical


def jcrit_rebco(
    temp_conductor: float, b_conductor: float, temp_c0_max: float, b_c20_max: float
) -> tuple[float, bool, float, float]:
    """Calculate the critical current density for a "REBCO" 2nd generation HTS
    superconductor.

    Thin adapter around :func:`_jcrit_rebco_kernel` that owns the
    out-of-range logging at its original point.

    Parameters
    ----------
    temp_conductor : float
        Superconductor temperature in Kelvin [K].
    b_conductor : float
        Magnetic field at the superconductor in Tesla [T].
    temp_c0_max : float
        Critical temperature [K] at zero field and strain.
    b_c20_max : float
        Upper critical field [T] for the superconductor at zero temperature and strain.

    Returns
    -------
    tuple[float, bool, float, float]
        A tuple containing:
        - j_critical:
            Critical current density in the superconductor (A/m²).
        - validity:
            A boolean indicating whether the input parameters are within the
            valid range.
        - b_c20max:
            Upper critical field (T) for the superconductor
            at zero temperature and strain.
        - temp_c0max:
            Critical temperature (K) at zero field and strain.

    Notes
    -----
    If the inputs are outside the validity range (4.2 K ≤ T ≤ 72 K;
    0 ≤ B ≤ 15 T for T < 65 K, 0 ≤ B ≤ 11.5 T for T ≥ 65 K) an ERROR is
    logged, but the calculation is still performed.

    """
    validity = _jcrit_rebco_validity(temp_conductor, b_conductor)
    if not validity:
        logger.error(
            """jcrit_rebco: input out of range
            temperature: %s
            Field: %s
            """,
            temp_conductor,
            b_conductor,
        )
    j_critical = _jcrit_rebco_kernel(temp_conductor, b_conductor, temp_c0_max, b_c20_max)
    return j_critical, validity, b_c20_max, temp_c0_max


def itersc(
    temp_conductor: float,
    b_conductor: float,
    strain: float,
    b_c20max: float,
    temp_c0max: float,
) -> tuple[float, float, float]:
    """Calculate the critical current density, critical field, and critical temperature
    for an ITER Nb₃Sn superconductor using the ITER Nb₃Sn critical surface model.

    Parameters
    ----------
    temp_conductor : float
        Superconductor temperature (K).
    b_conductor : float
        Magnetic field at the conductor (T).
    strain : float
        Strain in the superconductor.
    b_c20max : float
        Upper critical field (T) for the superconductor at zero temperature and strain.
    temp_c0max : float
        Critical temperature (K) at zero field and strain.

    Returns
    -------
    tuple[float, float, float]
        A tuple containing:
        - j_critical: Critical current density in the superconductor (A/m²).
        - b_critical: Critical field (T).
        - temp_critical: Critical temperature (K).

    Notes
    -----
    - This routine uses the ITER Nb₃Sn critical surface model.
    - The model assumes a strand size of 0.82 mm diameter.

    References
    ----------
    [1] ITER DDD 11-7: Magnets - conductors (2NBKXY) (2009),
    https://user.iter.org/?uid=2NBKXY&action=get_document
    """
    # Scaling constant C [AT/mm²]
    csc = 19922.0
    # Low field exponent
    p = 0.63
    # High field exponent
    q = 2.1
    # Strain fitting constant C_{a1}
    ca1 = 44.48
    # Strain fitting constant C_{a2}
    ca2 = 0.0
    # Residual strain component epsilon_{0,a}
    epsilon_0a = 0.00256

    # ITER strand diameter (mm)
    diter = 0.82

    # ITER strand copper fraction
    f_a_strand_copper = 0.5

    j_scaling, b_critical, temp_critical = bottura_scaling(
        csc=csc,
        p=p,
        q=q,
        c_a1=ca1,
        c_a2=ca2,
        epsilon_0a=epsilon_0a,
        temp_conductor=temp_conductor,
        b_conductor=b_conductor,
        epsilon=strain,
        b_c20max=b_c20max,
        temp_c0max=temp_c0max,
    )

    # Critical current density in superconductor (A/m²)
    # ITER parameters are for the current in a single strand,
    # not per unit area, so scalefac converts to current density.
    # Convert from mm² to m².
    scalefac = np.pi * (0.5 * diter) ** 2 * (1.0 - f_a_strand_copper) / 1.0e6

    j_critical = j_scaling / scalefac

    return j_critical, b_critical, temp_critical


def jcrit_nbti(
    temp_conductor: float,
    b_conductor: float,
    c0: float,
    b_c20max: float,
    temp_c0max: float,
) -> tuple[float, float]:
    """Calculate the critical current density and critical temperature for a NbTi
    superconductor strand using the old empirical Lubell scaling law.

    Parameters
    ----------
    temp_conductor : float
        Superconductor temperature (K).
    b_conductor : float
        Magnetic field at the conductor (T).
    c0 : float
        Scaling constant (A/m²).
    b_c20max : float
        Upper critical field (T) for the superconductor at zero temperature and strain.
    temp_c0max : float
        Critical temperature (K) at zero field and strain.

    Returns
    -------
    tuple[float, float]
        A tuple containing:
        - jcrit: Critical current density in the superconductor (A/m²).
        - tcrit: Critical temperature (K).

    Notes
    -----
    If the magnetic field exceeds the upper critical field (bmax > bc20max),
    the critical temperature is adjusted to ensure a real (negative) value.

    If the temperature exceeds the critical temperature, the critical surface is
    considered exceeded, and the reduced temperature (tbar) becomes negative.

    This model uses an antiquated scaling law for NbTi, which is not used in the
    superconductor field for nearly 30 years.

    It is simplistic and linear in J_c (B) (for a fixed temperature), lacking accuracy
    in both the high and low field regions.

    References
    ----------
    [1] M. Lubell, “Empirical scaling formulas for critical current and critical field
    for commercial NbTi,” IEEE Transactions on Magnetics, vol. 19, no. 3, pp. 754-757,
    May 1983, doi: https://doi.org/10.1109/tmag.1983.1062311.
    """
    bratio = b_conductor / b_c20max

    # Critical temperature (K) at field
    temp_critical = (
        (temp_c0max * (1.0 - bratio) ** 0.59)
        if bratio < 1
        else (temp_c0max * (1.0 - bratio))
    )

    # Reduced temperature
    tbar = 1.0 - temp_conductor / temp_critical

    # Critical current density (A/m²)
    j_critical = c0 * (1.0 - bratio) * tbar

    return j_critical, temp_critical


def bi2212(b_conductor, jstrand, temp_conductor, f_strain):
    """Fitted parameterization to Bi-2212 superconductor properties.

    This function calculates the critical current density and the temperature margin
    for Bi-2212 superconductor in the TF coils using a fit by M. Kovari to measurements
    described in the reference, specifically from the points shown in Figure 6.

    Bi-2212 (Bi₂Sr₂CaCu₂O₈₋ₓ) is a first-generation high-temperature superconductor.
    It needs to be operated below about 10K but remains superconducting at much higher
    fields at that temperature than Nb₃Sn, etc.

    Parameters
    ----------
    b_conductor : float
        Magnetic field at conductor (T).
    jstrand : float
        Current density in strand (A/m²).
    temp_conductor : float
        Superconductor temperature (K).
    f_strain : float
        Adjustment factor (≤ 1) to account for strain, radiation damage,
        fatigue, or AC losses.

    Returns
    -------
    tuple[float, float]
        A tuple containing:
        - j_critical: Critical current density in strand (A/m²).
        - temp_margin: Temperature margin (K).

    Raises
    ------
    ProcessValueError
        If the input parameters are outside the range of validity.

    Notes
    -----
    The model's range of validity is:
        T < 20K
        Adjusted field b < 104 T
        B > 6 T

    References
    ----------
    [1] D. C. Larbalestier, J. Jiang, U. P. Trociewitz, F. Kametani, and
    E. E. Hellstrom, “A transformative superconducting magnet technology for fields
    well above 30 T  using isotropic round wire multifilament Bi2Sr2CaCu2O8-x
    conductor,” May 06, 2013.
    https://www.researchgate.net/publication/236627864_A_transformative_superconducting_magnet_technology_for_fields_well_above_30_T_using_isotropic_round_wire_multifilament_Bi2Sr2CaCu2O8-x_conductor
    """
    b = b_conductor / np.exp(-0.168 * (temp_conductor - 4.2))

    #  Engineering (i.e. strand) critical current density (A/m2)

    j_critical = f_strain * (1.175e9 * np.exp(-0.02115 * b) - 1.288e8)

    #  Temperature margin (K)
    #  Simple inversion of above calculation, using actual current density
    #  in strand instead of jcrit

    temp_margin = (
        1.0
        / 0.168
        * np.log(
            np.log(1.175e9 / (jstrand / f_strain + 1.288e8)) / (0.02115 * b_conductor)
        )
        + 4.2
        - temp_conductor
    )

    #  Check if ranges of validity have been violated

    if (temp_conductor > 20.0) or (b_conductor < 6.0) or (b > 104.0):
        raise ProcessValueError(
            "Fit extrapolated outside of range of validity",
            temp_conductor=temp_conductor,
            b_conductor=b_conductor,
            b=b,
        )

    return j_critical, temp_margin


def gl_nbti(
    temp_conductor: float,
    b_conductor: float,
    strain: float,
    b_c20max: float,
    t_c0: float,
) -> tuple[float, float, float]:
    """Calculate the critical current density, critical field, and critical temperature
    of an ITER Nb-Ti strand based on the Ginzburg-Landau theory of superconductivity.

    Parameters
    ----------
    temp_conductor : float
        Superconductor temperature [K].
    b_conductor : float
        Magnetic field at the conductor [T].
    strain : float
        Intrinsic strain in the superconductor [%].
    b_c20max : float
        Strain-dependent upper critical field at zero temperature [T].
    t_c0 : float
        Strain-dependent critical temperature at zero strain [K].

    Returns
    -------
    tuple[float, float, float]
        A tuple containing:
        - j_critical : Critical current density in the superconductor [A/m²].
        - b_critical : Critical magnetic field [T].
        - t_critical : Critical temperature [K].

    References
    ----------
    [1] Model based on: S B L Chislett-Mcdonald, Y. Tsui, E. Surrey, M. Kovari, and
    D. P. Hampshire, “The magnetic field, temperature, strain and angular dependence
    of the critical current density for Nb-Ti,” Journal of Physics Conference Series,
    vol. 1559, no. 1, pp. 012063-012063, Jun. 2020,
    doi: https://doi.org/10.1088/1742-6596/1559/1/012063.
    """
    a_0 = 1102e6
    p = 0.49
    q = 0.56
    n = 1.83
    v = 1.42
    u = 0.0
    w = 2.2

    # Strain fitted parameters to a single filament
    c2 = -0.0025
    c3 = -0.0003
    c4 = -0.0001
    epsilon_m = -0.002e-2

    # ==========================================================

    epsilon_i = strain - epsilon_m

    strain_func = (
        1 + c2 * (epsilon_i) ** 2 + c3 * (epsilon_i) ** 3 + c4 * (epsilon_i) ** 4
    )

    t_e = t_c0 * strain_func ** (1 / w)

    t_reduced = temp_conductor / t_e

    a_e = a_0 * strain_func ** (u / w)

    # Critical Field
    b_critical = b_c20max * (1 - t_reduced**v) * strain_func

    b_reduced = b_conductor / b_critical

    # Critical temperature (K)
    t_critical = t_e

    # Critical current density (A/m2)
    if b_reduced <= 1.0:
        j_critical = (
            a_e
            * (t_e * (1 - t_reduced**2)) ** 2
            * b_critical ** (n - 3)
            * b_reduced ** (p - 1)
            * (1 - b_reduced) ** q
        )
    else:  # Fudge to yield negative single valued function of Jc for fields above Bc2
        j_critical = (
            a_e
            * (t_e * (1 - t_reduced**2)) ** 2
            * b_critical ** (n - 3)
            * b_reduced ** (p - 1)
            * (1 - b_reduced) ** 1.0
        )

    return j_critical, b_critical, t_critical


def gl_rebco(
    temp_conductor: float,
    b_conductor: float,
    strain: float,
    b_c20max: float,
    t_c0: float,
) -> tuple[float, float, float]:
    """Calculate the critical current density, critical field, and critical temperature
    for a SuperPower REBCO tape based on measurements by P. Branch at Durham University
    and the Ginzburg-Landau theory of superconductivity.

    Parameters
    ----------
    temp_conductor : float
        Coolant/superconductor temperature (K).
    b_conductor : float
        Magnetic field at conductor (T).
    strain : float
        Intrinsic strain in superconductor (%).
    b_c20max : float
        Strain-dependent upper critical field at zero temperature (T).
    t_c0 : float
        Strain-dependent critical temperature at zero strain (K).

    Returns
    -------
    tuple[float, float, float]
        Tuple containing:
        - j_critical: Critical current density in superconductor (A/m²).
        - b_critical: Critical magnetic field (T).
        - temp_critical: Critical temperature (K).

    References
    ----------
    [1] Model based on: S B L Chislett-Mcdonald, Y. Tsui, E. Surrey, M. Kovari, and
    D. P. Hampshire, “The magnetic field, temperature, strain and angular dependence
    of the critical current density for Nb-Ti,” Journal of Physics Conference Series,
    vol. 1559, no. 1, pp. 012063-012063, Jun. 2020,
    doi: https://doi.org/10.1088/1742-6596/1559/1/012063.

    [2] Fit to state-of-the-art measurements at 4.2 K:P. Branch, K. Osamura, and
    D. Hampshire, “Weak emergence in the angular dependence of the critical current
    density of the high temperature superconductor coated conductor REBCO,”
    Superconductor Science and Technology, vol. 33, no. 10, p. 104006, Sep. 2020,
    doi: 10.1088/1361-6668/abaebe.
    """
    # Critical current density pre-factor
    a_0 = 2.95e2

    # Flux pinning field scaling parameters
    p = 0.32
    q = 2.50
    n = 3.33
    # temperature scaling parameter
    s = 5.27

    # Strain scaling parameters
    c2 = -0.0191
    c3 = 0.0039
    c4 = 0.00103
    epsilon_m = 0.058

    # Strain conversion parameters
    u = 0.0
    w = 2.2

    # ==========================================================

    epsilon_i = strain - epsilon_m

    strain_func = (
        1 + c2 * (epsilon_i) ** 2 + c3 * (epsilon_i) ** 3 + c4 * (epsilon_i) ** 4
    )

    t_e = t_c0 * strain_func ** (1 / w)

    t_reduced = temp_conductor / t_e

    a_e = a_0 * strain_func ** (u / w)

    #  Critical Field
    b_critical = b_c20max * (1 - t_reduced) ** s * strain_func

    b_reduced = b_conductor / b_critical

    #  Critical temperature (K)
    temp_critical = t_e

    #  Critical current density (A/m2)
    j_critical = (
        a_e
        * (t_e * (1 - t_reduced**2)) ** 2
        * b_critical ** (n - 3)
        * b_reduced ** (p - 1)
        * (1 - b_reduced) ** q
    )

    return j_critical, b_critical, temp_critical


def hijc_rebco(
    temp_conductor: float,
    b_conductor: float,
    b_c20max: float,
    t_c0: float,
    dr_hts_tape: float,
    dx_hts_tape_rebco: float,
    dx_hts_tape_total: float,
) -> tuple[float, float, float]:
    """Calculates the critical current density, critical field, and critical temperature
    for a high current density REBCO tape based Wolf et al. parameterization with data
    from Hazelton and Zhai et al.

    Parameters
    ----------
    temp_conductor : float
        Superconductor temperature (K).
    b_conductor : float
        Magnetic field at conductor (T).
    b_c20max : float
        Upper critical field (T) for superconductor at zero temperature and strain.
    t_c0 : float
        Critical temperature (K) at zero field and strain.
    dr_hts_tape : float
        Width of the tape (m).
    dx_hts_tape_rebco : float
        Thickness of the REBCO layer (m).
    dx_hts_tape_total : float
        Total thickness of the tape (m).

    Returns
    -------
    tuple[float, float, float]
        Tuple containing:
        - j_critical: Critical current density in superconductor (A/m²).
        - b_critical: Critical field (T).
        - temp_critical: Critical temperature (K).

    Notes
    -----
    - The parameter A is transformed into a function A(T) based on a Newton polynomial
      fit considering A(4.2 K) = 2.2e8, A(20 K) = 2.3e8 and A(65 K) = 3.5e8.

    - A scaling factor of 0.4 was originally applied to j_critical for CORC cables, but
      is not used here.

    References
    ----------
    [1] Based in part on the parameterization described in:
    M. J. Wolf, Nadezda Bagrets, W. H. Fietz, C. Lange, and K.-P. Weiss,
    “Critical Current Densities of 482 A/mm2 in HTS CrossConductors at 4.2 K and
    12 T,” IEEE Transactions on Applied Superconductivity, vol. 28, no. 4, pp. 1-4,
    Jun. 2018, doi: https://doi.org/10.1109/tasc.2018.2815767.

    [2] Fit values based on:
    D. W. Hazelton, “4th Workshop on Accelerator Magnets in HTS (WAMHTS-4) | 2G HTS
    Wire Development at SuperPower,” Indico, 2017.
    https://indico.cern.ch/event/588810/contributions/2473740/
    (accessed May 20, 2025).

    [3] The high Ic parameterization is a result of modifications based on Ic values
    observed in: Y. Zhai, D. van der Laan, P. Connolly, and C. Kessel,
    “Conceptual design of HTS magnets for fusion nuclear science facility,”
    Fusion Engineering and Design, vol. 168, p. 112611, Jul. 2021,
    doi: https://doi.org/10.1016/j.fusengdes.2021.112611.
    """
    a = 1.4
    b = 2.005
    # critical current density prefactor
    a_0 = 2.2e8
    # flux pinning field scaling parameters
    p = 0.39
    q = 0.9
    # strain conversion parameters
    u = 33450.0
    v = -176577.0

    # Critical Field (T)
    # B_crit(T) calculated using temperature and critical temperature
    b_critical = b_c20max * (1.0 - temp_conductor / t_c0) ** a

    # Critical temperature (K)
    # scaled to match behaviour in GL_REBCO routine,
    # ONLY TO BE USED until a better suggestion is received
    temp_critical = 0.999965 * t_c0

    # finding A(T); constants based on a Newton polynomial fit to pubished data
    a_t = a_0 + (u * temp_conductor**2) + (v * temp_conductor)

    # Critical current
    # In the original formula bcrit must be > bmax to prevent NaNs.
    # However, negative jcrit is permissible (I think).
    # So when bcrit < bmax, I reverse the sign of the bracket,
    # giving a negative but real value of jcrit.

    if b_critical > b_conductor:
        cur_critical = (
            (a_t / b_conductor)
            * b_critical**b
            * (b_conductor / b_critical) ** p
            * (1 - b_conductor / b_critical) ** q
        )
    else:
        cur_critical = (
            (a_t / b_conductor)
            * b_critical**b
            * (b_conductor / b_critical) ** p
            * (b_conductor / b_critical - 1) ** q
        )

    # Critical current times HTS area: default area is width 4mm times HTS layer
    # thickness 1 um, divided by the tape area to provide engineering Jc per tape,!
    # A scaling factor of 0.4 used to be applied below to assume the difference
    # between tape stacks and CORC cable layouts.

    j_critical = (
        cur_critical
        * (dr_hts_tape * dx_hts_tape_rebco)
        / (dr_hts_tape * dx_hts_tape_total)
    )

    return j_critical, b_critical, temp_critical


def western_superconducting_nb3sn(
    temp_conductor: float,
    b_conductor: float,
    strain: float,
    b_c20max: float,
    temp_c0max: float,
) -> tuple[float, float, float]:
    """Calculate the critical current density, critical field, and critical temperature
    for a WST Nb₃Sn superconductor using the ITER Nb₃Sn critical surface model.

    Parameters
    ----------
    temp_conductor : float
        Superconductor temperature (K).
    b_conductor : float
        Magnetic field at the superconductor (T).
    strain : float
        Strain in the superconductor.
    b_c20max : float
        Upper critical field (T) for the superconductor at zero temperature and strain.
    temp_c0max : float
        Critical temperature (K) at zero field and strain.

    Returns
    -------
    tuple[float, float, float]
        A tuple containing:
        - j_critical: Critical current density in the superconductor (A/m²).
        - b_crititical: Critical field (T).
        - temp_critical: Critical temperature (K).

    Notes
    -----
    - This routine uses the WST Nb3Sn critical surface model.
    - The scaling constants and parameters are based on the reference below.
    - This assumes a strand size of 1.5mm.
    - Compared to the EUTF4 (OST) ( European qualification samples for TF conductor),
    the performance of the WST at low strain is superior by about 10%.

    References
    ----------
    [1] V. Corato, “EUROFUSION WPMAG-REP(16) 16565 Common operating values for DEMO
    magnets design for 2016 REPORT.” Accessed: May 12, 2025. [Online].
    Available: https://scipub.euro-fusion.org/wp-content/uploads/eurofusion/WPMAGREP16_16565_submitted.pdf

    [2] “Introduction of WST,” 2015. Accessed: May 12, 2025. [Online].
    Available: https://indico.cern.ch/event/340703/contributions/802232/attachments/668814/919331/WST_INTRO_2015-3_for_FCC_WEEK.pdf
    """
    # Scaling constant C [AT/mm²]
    csc = 83075.0
    # Low field exponent p
    p = 0.593
    # High field exponent q
    q = 2.156
    # Strain fitting constant C_{a1}
    c_a1 = 50.06
    # Strain fitting constant C_{a2}
    c_a2 = 0.0
    # Residual strain component epsilon_{0,a}
    epsilon_0a = 0.00312

    j_scaling, b_critical, t_critical = bottura_scaling(
        csc=csc,
        p=p,
        q=q,
        c_a1=c_a1,
        c_a2=c_a2,
        epsilon_0a=epsilon_0a,
        temp_conductor=temp_conductor,
        b_conductor=b_conductor,
        epsilon=strain,
        b_c20max=b_c20max,
        temp_c0max=temp_c0max,
    )

    # Scale from mm² to m²
    scalefac = 1.0e6
    j_critical = j_scaling * scalefac
    return j_critical, b_critical, t_critical


def _bottura_strain_scaling(
    c_a1: float,
    c_a2: float,
    epsilon_0a: float,
    epsilon: float,
    b_c20max: float,
    temp_c0max: float,
) -> tuple[float, float, float]:
    """Calculate the strain function and strain-adjusted critical limits.

    Pure numerical kernel for :func:`bottura_scaling` covering the part of
    the calculation that precedes the reduced-temperature / reduced-field
    logging in the adapter.

    Parameters
    ----------
    c_a1 : float
        Strain fitting constant C_{a1}.
    c_a2 : float
        Strain fitting constant C_{a2}.
    epsilon_0a : float
        Residual strain component
    epsilon : float
        Strain in superconductor.
    b_c20max : float
        Upper critical field (T) for superconductor at zero temperature and strain.
    temp_c0max : float
        Critical temperature (K) at zero field and strain.

    Returns
    -------
    tuple[float, float, float]
        A tuple containing:
        - strfun: Strain function (dimensionless).
        - b_c20_eps: Strain-adjusted critical field [T] at zero temperature.
        - temp_c0_eps: Strain-adjusted critical temperature [K] at zero field.

    """
    epsilon_sh = (c_a2 * epsilon_0a) / (np.sqrt(c_a1**2 - c_a2**2))

    # Strain function
    # 0.83 < s < 1.0, for -0.005 < strain < 0.005
    strfun = np.sqrt(epsilon_sh**2 + epsilon_0a**2) - np.sqrt(
        (epsilon - epsilon_sh) ** 2 + epsilon_0a**2
    )
    strfun = strfun * c_a1 - (c_a2 * epsilon)
    strfun = 1.0 + (1 / (1.0 - c_a1 * epsilon_0a)) * strfun

    # ======================================================================

    # Critical field at zero temperature and current, corrected for strain
    b_c20_eps = b_c20max * strfun

    # Critical temperature at zero field and current, corrected for strain
    temp_c0_eps = temp_c0max * strfun ** (1 / 3)

    return strfun, b_c20_eps, temp_c0_eps


def _bottura_scaling_kernel(
    csc: float,
    p: float,
    q: float,
    strfun: float,
    temp_conductor: float,
    b_conductor: float,
    b_c20_eps: float,
    temp_c0_eps: float,
) -> tuple[float, float, float]:
    """Calculate the Bottura (ITER-2008) Nb₃Sn critical surface scaling.

    Pure numerical kernel for :func:`bottura_scaling`; performs no logging.
    Takes the strain function and strain-adjusted limits returned by
    :func:`_bottura_strain_scaling`.

    Parameters
    ----------
    csc : float
        Scaling constant C [AT/mm²].
    p : float
        Low field exponent of the pinning force
    q : float
        High field exponent of the pinning force
    strfun : float
        Strain function (dimensionless).
    temp_conductor : float
        Superconductor temperature (K).
    b_conductor : float
        Magnetic field at conductor (T).
    b_c20_eps : float
        Strain-adjusted critical field [T] at zero temperature.
    temp_c0_eps : float
        Strain-adjusted critical temperature [K] at zero field.

    Returns
    -------
    tuple[float, float, float]
        A tuple containing:
        - jscaling: Critical current density scaling factor (A/m²).
        - bcrit: Critical field (T).
        - tcrit: Critical temperature (K).

    Notes
    -----
    - This is a generic scaling proposed for the characterization and production of
    ITER Nb₃Sn strands. This is also known as the "ITER-2008 parametrization."

    - Parameter ranges are strain (1.5% to 0.4%), temperature (2.35 to 16 K), and
      field (0.5 to 19 T).

    - The ITER-2008 parameterization achieves an average accuracy error of 3.8 Amps,
      with the best at 1.5 Amps and the worst at 7.5 Amps.

    - The strain function is suitable only in the moderate strain region, down to 0.8%.

    References
    ----------
    [1] L. Bottura and B. Bordini, “$J_{C}(B,T,\varepsilon)$ Parameterization for the
    ITER ${\rm Nb}_{3}{\rm Sn}$ Production,”
    IEEE Transactions on Applied Superconductivity, vol. 19, no. 3, pp. 1521-1524,
    Jun. 2009, doi: https://doi.org/10.1109/tasc.2009.2018278.
    """
    # Reduced temperature at zero field, corrected for strain
    # f_temp_conductor_critical > 1 is permitted, indicating the temperature is above
    # the critical value at zero field.
    f_temp_conductor_critical_no_field = temp_conductor / temp_c0_eps

    # Reduced field at zero temperature, taking account of strain
    f_b_conductor_critical_no_temp = b_conductor / b_c20_eps

    # Critical temperature at given strain and field
    # tcrit is not used in the calculation of jcrit.
    if (
        f_b_conductor_critical_no_temp < 1.0
    ):  # Normal case, field is within critical surface
        temp_critical = temp_c0_eps * (1.0 - f_b_conductor_critical_no_temp) ** (
            1 / 1.52
        )
    else:  # Abnormal case, field is too high.
        temp_critical = -temp_c0_eps * abs(1.0 - f_b_conductor_critical_no_temp) ** (
            1 / 1.52
        )  # Prevents NaNs. Sets tcrit negative

    # Critical field (T) at given strain and temperature
    b_critical = b_c20_eps * (1.0 - f_temp_conductor_critical_no_field**1.52)

    jc1 = (csc / b_conductor) * strfun

    # Check if we are inside the critical surface
    if (
        (f_temp_conductor_critical_no_field > 0)
        and (f_temp_conductor_critical_no_field < 1)
        and (b_conductor > 0)
        and (b_conductor < b_critical)
        and (b_critical > 0)
    ):
        # Reduced field at given strain and temperature
        b_reduced = b_conductor / b_critical

        jc2 = (1.0 - f_temp_conductor_critical_no_field**1.52) * (
            1.0 - f_temp_conductor_critical_no_field**2
        )
        jc3 = b_reduced**p * (1.0 - b_reduced) ** q
        j_scaling = jc1 * jc2 * jc3

    else:
        # Outside the critical surface.
        # We construct a simple function that is always negative and
        # becomes more negative as field and temperature increase.
        jc2 = f_temp_conductor_critical_no_field
        jc3 = b_conductor / max(b_critical, 1.0e-8)
        j_scaling = -abs(jc1 * jc2 * jc3)

    return j_scaling, b_critical, temp_critical


def bottura_scaling(
    csc: float,
    p: float,
    q: float,
    c_a1: float,
    c_a2: float,
    epsilon_0a: float,
    temp_conductor: float,
    b_conductor: float,
    epsilon: float,
    b_c20max: float,
    temp_c0max: float,
) -> tuple[float, float, float]:
    """Implements the scaling from:
    Jc(B,T,epsilon) Parameterization for the ITER Nb₃Sn Production.

    Thin adapter around :func:`_bottura_scaling_kernel` that owns the
    reduced-temperature / reduced-field logging at its original points.

    Parameters
    ----------
    csc : float
        Scaling constant C [AT/mm²].
    p : float
        Low field exponent of the pinning force
    q : float
        High field exponent of the pinning force
    c_a1 : float
        Strain fitting constant C_{a1}.
    c_a2 : float
        Strain fitting constant C_{a2}.
    epsilon_0a : float
        Residual strain component
    temp_conductor : float
        Superconductor temperature (K).
    b_conductor : float
        Magnetic field at conductor (T).
    epsilon : float
        Strain in superconductor.
    b_c20max : float
        Upper critical field (T) for superconductor at zero temperature and strain.
    temp_c0max : float
        Critical temperature (K) at zero field and strain.

    Returns
    -------
    tuple[float, float, float]
        A tuple containing:
        - jscaling: Critical current density scaling factor (A/m²).
        - bcrit: Critical field (T).
        - tcrit: Critical temperature (K).

    Notes
    -----
    - If the input temperature (field) exceeds the strain-adjusted critical
      temperature (field) an ERROR is logged, but the calculation is still
      performed.

    References
    ----------
    [1] L. Bottura and B. Bordini, "$J_{C}(B,T,\\varepsilon)$ Parameterization for the
    ITER ${\\rm Nb}_{3}{\\rm Sn}$ Production,"
    IEEE Transactions on Applied Superconductivity, vol. 19, no. 3, pp. 1521-1524,
    Jun. 2009, doi: https://doi.org/10.1109/tasc.2009.2018278.
    """
    strfun, b_c20_eps, temp_c0_eps = _bottura_strain_scaling(
        c_a1, c_a2, epsilon_0a, epsilon, b_c20max, temp_c0max
    )
    # If input temperature is over the strain adjusted critical temperature then
    # report error
    if temp_conductor / temp_c0_eps >= 1.0:
        logger.error(
            "Reduced temperature t artificially lowered, temp_conductor=%s, "
            "temp_c0_eps=%s",
            temp_conductor,
            temp_c0_eps,
        )
    # If input field is over the strain adjusted critical field then report error
    if b_conductor / b_c20_eps >= 1.0:
        logger.error(
            "Reduced field bzero artificially lowered b_conductor=%s b_c20_eps=%s",
            b_conductor,
            b_c20_eps,
        )
    return _bottura_scaling_kernel(
        csc, p, q, strfun, temp_conductor, b_conductor, b_c20_eps, temp_c0_eps
    )


@dataclass
class CroCoCableGeometry:
    """Dataclass holding CroCo cable geometry parameters"""

    dia_croco_strand_tape_region: float
    """Inner diameter of CroCo strand tape region (m)"""
    n_croco_strand_hts_tapes: float
    """Number of HTS tapes in CroCo strand"""
    a_croco_strand_copper_total: float
    """Total copper area in CroCo strand (m²)"""
    a_croco_strand_hastelloy: float
    """ Total Hastelloy area in CroCo strand (m²)"""
    a_croco_strand_solder: float
    """ Total solder area in CroCo strand (m²)"""
    a_croco_strand_rebco: float
    """Total REBCO area in CroCo strand (m²)"""
    a_croco_strand: float
    """Total area of CroCo strand (m²)"""
    dr_hts_tape: float
    """Width of the tape (m)"""
    dx_hts_tape_total: float
    """thickness of tape, inc. all layers (m)"""
    dx_croco_strand_tape_stack: float
    """Height of the tape stack in the CroCo strand (m)"""


def _croco_cable_geometry_kernel(
    dia_croco_strand: float,
    dx_croco_strand_copper: float,
    dx_hts_tape_rebco: float,
    dx_hts_tape_copper: float,
    dx_hts_tape_hastelloy: float,
) -> CroCoCableGeometry:
    """Calculate the geometry and areas for a CroCo cable strand.

    Pure numerical kernel for :func:`calculate_croco_cable_geometry`;
    performs no logging.

    Parameters
    ----------
    dia_croco_strand : float
        Diameter of CroCo strand (m)
    dx_croco_strand_copper : float
        Thickness of copper layer in CroCo strand (m)
    dx_hts_tape_rebco : float
        Thickness of REBCO layer in HTS tape (m)
    dx_hts_tape_copper : float
        Thickness of copper layer in HTS tape (m)
    dx_hts_tape_hastelloy : float
        Thickness of Hastelloy layer in HTS tape (m)

    Returns
    -------
    CroCoCableGeometry
        Dataclass holding CroCo cable geometry parameters
    """
    # Calculate the inner diameter of the CroCo strand tape region
    dia_croco_strand_tape_region = dia_croco_strand - 2.0 * dx_croco_strand_copper

    # Total thickness of HTS tape
    dx_hts_tape_total = dx_hts_tape_rebco + dx_hts_tape_copper + dx_hts_tape_hastelloy

    scaling = dia_croco_strand_tape_region / 5.4e-3
    dr_hts_tape = scaling * 3.75e-3

    # Calculate the height of HTS tapes in the CroCo strand
    dx_croco_strand_tape_stack = np.sqrt(
        dia_croco_strand_tape_region**2 - dr_hts_tape**2
    )
    # Number of HTS tapes in the CroCo strand
    n_croco_strand_hts_tapes = np.floor(
        dx_croco_strand_tape_stack / dx_hts_tape_total
    ).astype(int)

    # Area of copper in the CroCo strand (copper tube + copper in HTS tapes)
    a_croco_strand_copper_total = (
        np.pi * dx_croco_strand_copper * dia_croco_strand
        - np.pi * dx_croco_strand_copper**2
        + dx_hts_tape_copper * dr_hts_tape * n_croco_strand_hts_tapes
    )
    # Area of Hastelloy in the CroCo strand
    a_croco_strand_hastelloy = (
        dx_hts_tape_hastelloy * dr_hts_tape * n_croco_strand_hts_tapes
    )
    # Area of solder in the CroCo strand surrounding the HTS tapes
    a_croco_strand_solder = (
        np.pi / 4.0 * dia_croco_strand_tape_region**2
        - dx_croco_strand_tape_stack * dr_hts_tape
    )

    # Area of REBCO in the CroCo strand
    a_croco_strand_rebco = dx_hts_tape_rebco * dr_hts_tape * n_croco_strand_hts_tapes
    # Total area of the CroCo strand
    a_croco_strand = np.pi / 4.0 * dia_croco_strand**2

    return CroCoCableGeometry(
        dia_croco_strand_tape_region=dia_croco_strand_tape_region,
        n_croco_strand_hts_tapes=n_croco_strand_hts_tapes,
        a_croco_strand_copper_total=a_croco_strand_copper_total,
        a_croco_strand_hastelloy=a_croco_strand_hastelloy,
        a_croco_strand_solder=a_croco_strand_solder,
        a_croco_strand_rebco=a_croco_strand_rebco,
        a_croco_strand=a_croco_strand,
        dr_hts_tape=dr_hts_tape,
        dx_hts_tape_total=dx_hts_tape_total,
        dx_croco_strand_tape_stack=dx_croco_strand_tape_stack,
    )


def calculate_croco_cable_geometry(
    dia_croco_strand: float,
    dx_croco_strand_copper: float,
    dx_hts_tape_rebco: float,
    dx_hts_tape_copper: float,
    dx_hts_tape_hastelloy: float,
) -> CroCoCableGeometry:
    """Calculate geometry and areas for a CroCo cable strand.

    Thin adapter around :func:`_croco_cable_geometry_kernel` that owns the
    non-positive inner-diameter logging at its original point.

    Parameters
    ----------
    dia_croco_strand : float
        Diameter of CroCo strand (m)
    dx_croco_strand_copper : float
        Thickness of copper layer in CroCo strand (m)
    dx_hts_tape_rebco : float
        Thickness of REBCO layer in HTS tape (m)
    dx_hts_tape_copper : float
        Thickness of copper layer in HTS tape (m)
    dx_hts_tape_hastelloy : float
        Thickness of Hastelloy layer in HTS tape (m)

    Returns
    -------
    CroCoCableGeometry
        Dataclass holding CroCo cable geometry parameters

    Notes
    -----
    If the inner diameter of the CroCo strand tape region is not positive an
    ERROR is logged, but the calculation continues.

    """
    geometry = _croco_cable_geometry_kernel(
        dia_croco_strand,
        dx_croco_strand_copper,
        dx_hts_tape_rebco,
        dx_hts_tape_copper,
        dx_hts_tape_hastelloy,
    )
    if geometry.dia_croco_strand_tape_region <= 0.0:
        logger.error("Negative inner CroCo cable diameter")
    return geometry


def cable_critical_current_density(
    j_crit_sc: float, f_copper: float, f_void: float
) -> float:
    """Convert superconducting-area critical current density to a cable basis.

    Both current densities are in A/m². ``f_copper`` is the copper fraction of
    the conductor area; ``f_void`` is the non-conductor (e.g. helium) fraction
    of the cable area. Do not use this conversion for a material fit that
    already reports current density on a cable basis.
    """
    return j_crit_sc * (1.0 - f_copper) * (1.0 - f_void)


def _current_density_margin(
    j_superconductor_critical: float, j_superconductor: float
) -> float:
    """Calculate the current density margin.

    Pure numerical kernel for :func:`superconductor_current_density_margin`:
    the difference between the critical and the actual current density.

    Parameters
    ----------
    j_superconductor_critical : float
        Critical current density of the superconductor (A/m²).
    j_superconductor : float
        Superconductor actual current density (A/m²).

    Returns
    -------
    float
        Current density margin (A/m²); zero at the current-sharing temperature.

    """
    return j_superconductor_critical - j_superconductor


def superconductor_current_density_margin(
    temp_superconductor: float,
    i_superconductor_type: int,
    j_superconductor: float,
    b_superconductor: float,
    strain: float,
    bc20m: float,
    tc0m: float,
    dr_tf_hts_tape: float,
    dx_tf_hts_tape_rebco: float,
    dx_tf_hts_tape_total: float,
    c0: float = 0.0,
) -> float:
    """Calculate the current density margin for a superconductor.
    The current density margin is the difference between the operating current density
    and the critical current density of a superconductor at a given temperature and
    field.

    It is zero at the current-sharing temperature.

    Superconductor material codes:
        1: ITER Nb₃Sn
        3: NbTi (Lubell scaling)
        4: ITER Nb₃Sn (alternate)
        5: Western Superconducting Nb₃Sn
        7: Ginzburg-Landau NbTi
        8: Ginzburg-Landau REBCO
        9: High current density REBCO

    Parameters
    ----------
    temp_superconductor : float
        Superconductor Temperature (K)
    i_superconductor_type : int
        Switch for superconductor material
    j_superconductor : float
        Superconductor actual current density (A/m²)
    b_superconductor : float
        Magnetic field at the superconductor (T)
    strain : float
        Superconductor strain
    bc20m : float
        Upper critical field (T)
    tc0m : float
        Critical temperature (K)
    c0 : float, optional
        Scaling constant (A/m²), required for NbTi

    Returns
    -------
    float
        Current density margin (A/m²)

    Raises
    ------
    ValueError
        If an unknown superconductor material code is provided.

    """
    material_functions = {
        1: lambda: itersc(temp_superconductor, b_superconductor, strain, bc20m, tc0m)[0],
        3: lambda: jcrit_nbti(temp_superconductor, b_superconductor, c0, bc20m, tc0m)[0],
        4: lambda: itersc(temp_superconductor, b_superconductor, strain, bc20m, tc0m)[0],
        5: lambda: western_superconducting_nb3sn(
            temp_superconductor, b_superconductor, strain, bc20m, tc0m
        )[0],
        7: lambda: gl_nbti(temp_superconductor, b_superconductor, strain, bc20m, tc0m)[
            0
        ],
        8: lambda: gl_rebco(temp_superconductor, b_superconductor, strain, bc20m, tc0m)[
            0
        ],
        9: lambda: hijc_rebco(
            temp_superconductor,
            b_superconductor,
            bc20m,
            tc0m,
            dr_tf_hts_tape,
            dx_tf_hts_tape_rebco,
            dx_tf_hts_tape_total,
        )[0],
    }

    try:
        j_superconductor_critical = material_functions[i_superconductor_type]()
    except KeyError as err:
        raise ValueError(
            f"Unknown superconductor material code: {i_superconductor_type}"
        ) from err

    return _current_density_margin(j_superconductor_critical, j_superconductor)
