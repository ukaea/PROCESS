"""Module containing Inertial Fusion Energy device routines


This module contains routines for calculating the
parameters of an Inertial Fusion Energy power plant.

The numerical calculations are module-level kernels that receive explicit
numerical operands and return results. The ``IFE`` class is the calling
adapter: it owns model selection (``ifetyp``/``ifedrv``/``fbreed``/``ireactor``
dispatch and validation), state reads and writes, warnings/errors and output.
"""

import operator
from functools import reduce

import numpy as np

from process.core import constants, process_output
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.ife_variables import MAXMAT

MATERIALS = [
    "void",
    "steel",
    "carbon",
    "FLiBe",
    "Li2O",
    "concrete",
    "helium",
    "xenon",
    "lithium",
]


# ---------------------------------------------------------------------------
# Numerical kernels
#
# Stateless, module-level functions. They take only the numerical operands
# they need (scalars, tuples of scalars or float arrays) and never read or
# write model state, select on model switches, or perform I/O.
# ---------------------------------------------------------------------------


def radial_build_radii(chrad, fwdr, v1dr, bldr, v2dr, shdr, v3dr):
    """Outer radii of each radial build region.

    Parameters
    ----------
    chrad, fwdr, v1dr, bldr, v2dr, shdr, v3dr : float
        Chamber radius and radial thicknesses of the first wall, void 1,
        blanket, void 2, shield and void 3 (m).

    Returns
    -------
    tuple[float, ...]
        ``(r1, ..., r7)`` (m).
    """
    r1 = chrad
    r2 = r1 + fwdr
    r3 = r2 + v1dr
    r4 = r3 + bldr
    r5 = r4 + v2dr
    r6 = r5 + shdr
    r7 = r6 + v3dr
    return (r1, r2, r3, r4, r5, r6, r7)


def vertical_build_below(chdzl, fwdzl, v1dzl, bldzl, v2dzl, shdzl, v3dzl):
    """Lower vertical build boundaries below the midplane.

    Parameters
    ----------
    chdzl, fwdzl, v1dzl, bldzl, v2dzl, shdzl, v3dzl : float
        Vertical thicknesses below the midplane (m).

    Returns
    -------
    tuple[float, ...]
        ``(zl1, ..., zl7)`` (m).
    """
    zl1 = chdzl
    zl2 = zl1 + fwdzl
    zl3 = zl2 + v1dzl
    zl4 = zl3 + bldzl
    zl5 = zl4 + v2dzl
    zl6 = zl5 + shdzl
    zl7 = zl6 + v3dzl
    return (zl1, zl2, zl3, zl4, zl5, zl6, zl7)


def vertical_build_above_six(chdzu, fwdzu, v1dzu, bldzu, v2dzu, shdzu):
    """Upper vertical build boundaries ``zu1`` to ``zu6`` above the midplane.

    Parameters
    ----------
    chdzu, fwdzu, v1dzu, bldzu, v2dzu, shdzu : float
        Vertical thicknesses above the midplane (m).

    Returns
    -------
    tuple[float, ...]
        ``(zu1, ..., zu6)`` (m).
    """
    zu1 = chdzu
    zu2 = zu1 + fwdzu
    zu3 = zu2 + v1dzu
    zu4 = zu3 + bldzu
    zu5 = zu4 + v2dzu
    zu6 = zu5 + shdzu
    return (zu1, zu2, zu3, zu4, zu5, zu6)


def vertical_build_top(zu6, v3dzu):
    """Top of the device above the midplane, ``zu7`` (m)."""
    return zu6 + v3dzu


def generic_build_volumes(radii, zl, zu):
    """Component volumes of the generic (``ifetyp`` other than 1-4) build.

    Parameters
    ----------
    radii : tuple[float, ...]
        ``(r1, ..., r7)`` radial build (m).
    zl : tuple[float, ...]
        ``(zl1, ..., zl7)`` vertical build below the midplane (m).
    zu : tuple[float, ...]
        ``(zu1, ..., zu7)`` vertical build above the midplane (m).

    Returns
    -------
    tuple
        ``(chvol, fwvol, v1vol, blvol, v2vol, shvol, v3vol)`` where ``chvol``
        is a float and each other entry is a 3-tuple ``(side, top, bottom)``
        (m3).
    """
    r1, r2, r3, r4, r5, r6, r7 = radii
    zl1, zl2, zl3, zl4, zl5, zl6, zl7 = zl
    zu1, zu2, zu3, zu4, zu5, zu6, zu7 = zu

    chvol = np.pi * r1 * r1 * (zu1 + zl1)
    fwvol = (
        np.pi * (r2 * r2 - r1 * r1) * (zu1 + zl1),
        np.pi * r2 * r2 * (zu2 - zu1),
        np.pi * r2 * r2 * (zl2 - zl1),
    )
    v1vol = (
        np.pi * (r3 * r3 - r2 * r2) * (zu2 + zl2),
        np.pi * r3 * r3 * (zu3 - zu2),
        np.pi * r3 * r3 * (zl3 - zl2),
    )
    blvol = (
        np.pi * (r4 * r4 - r3 * r3) * (zu3 + zl3),
        np.pi * r4 * r4 * (zu4 - zu3),
        np.pi * r4 * r4 * (zl4 - zl3),
    )
    v2vol = (
        np.pi * (r5 * r5 - r4 * r4) * (zu4 + zl4),
        np.pi * r5 * r5 * (zu5 - zu4),
        np.pi * r5 * r5 * (zl5 - zl4),
    )
    shvol = (
        np.pi * (r6 * r6 - r5 * r5) * (zu5 + zl5),
        np.pi * r6 * r6 * (zu6 - zu5),
        np.pi * r6 * r6 * (zl6 - zl5),
    )
    v3vol = (
        np.pi * (r7 * r7 - r6 * r6) * (zu6 + zl6),
        np.pi * r7 * r7 * (zu7 - zu6),
        np.pi * r7 * r7 * (zl7 - zl6),
    )
    return chvol, fwvol, v1vol, blvol, v2vol, shvol, v3vol


def generic_first_wall_area(r1, zu1, zl1):
    """First wall area of the generic build (m2)."""
    return 2.0 * np.pi * r1 * ((zu1 + zl1) + r1)


def osiris_first_wall_area(r1, zu1, zl1):
    """First wall area of the OSIRIS build; no first wall at the chamber base (m2)."""
    return 2.0 * np.pi * r1 * (zu1 + zl1) + np.pi * r1 * r1


def sombrero_cylinder_height(chdzu, chdzl, chrad):
    """Height of the cylindrical part of the SOMBRERO chamber (m)."""
    return chdzu + chdzl - 2.0 * chrad


def sombrero_chamber_volume(r1, chcylh, chrad):
    """SOMBRERO chamber volume (m3)."""
    return np.pi * r1 * r1 * (chcylh + (2.0 / 3.0) * chrad)


def sombrero_first_wall_volumes(r1, r2, chcylh, chrad, fwdzu, fwdzl):
    """SOMBRERO first wall volumes ``(side, top, bottom)`` (m3)."""
    side = np.pi * (r2 * r2 - r1 * r1) * chcylh
    top = (1.0 / 3.0) * np.pi * (r2 * r2 * (chrad + fwdzu) - r1 * r1 * chrad)
    bottom = (1.0 / 3.0) * np.pi * (r2 * r2 * (chrad + fwdzl) - r1 * r1 * chrad)
    return side, top, bottom


def sombrero_first_void_volumes(r2, r3, chcylh, chrad, fwdz, v1dz):
    """SOMBRERO first void volumes ``(side, top, bottom)`` (m3).

    ``fwdz`` and ``v1dz`` are ``(upper, lower)`` vertical thicknesses.
    """
    fwdzu, fwdzl = fwdz
    v1dzu, v1dzl = v1dz
    side = np.pi * (r3 * r3 - r2 * r2) * chcylh
    top = (
        (1.0 / 3.0)
        * np.pi
        * (r3 * r3 * (chrad + fwdzu + v1dzu) - r2 * r2 * (chrad + fwdzu))
    )
    bottom = (
        (1.0 / 3.0)
        * np.pi
        * (r3 * r3 * (chrad + fwdzl + v1dzl) - r2 * r2 * (chrad + fwdzl))
    )
    return side, top, bottom


def sombrero_blanket_side_volume(r3, r4, chcylh):
    """SOMBRERO blanket side (cylindrical) volume (m3)."""
    return np.pi * (r4 * r4 - r3 * r3) * chcylh


def sombrero_blanket_top_base(r3, r4, chrad, fwdzu, v1dzu, bldzu):
    """SOMBRERO blanket top volume before the cap correction (m3)."""
    return (
        (1.0 / 3.0)
        * np.pi
        * (r4 * r4 * (chrad + fwdzu + v1dzu + bldzu) - r3 * r3 * (chrad + fwdzu + v1dzu))
    )


def sombrero_blanket_bottom_base(r3, r4, chrad, fwdzl, v1dzl, bldzl):
    """SOMBRERO blanket bottom volume before the cap correction (m3)."""
    return (
        (1.0 / 3.0)
        * np.pi
        * (r4 * r4 * (chrad + fwdzl + v1dzl + bldzl) - r3 * r3 * (chrad + fwdzl + v1dzl))
    )


def sombrero_cap_height(chrad, vertical, radial, cap_radius):
    """Height of a SOMBRERO blanket cap cylinder, by similar triangles (m).

    ``vertical`` is ``(fwdz, v1dz, bldz)`` and ``radial`` is ``(fwdr, v1dr, bldr)``.
    Raises ``ZeroDivisionError`` for a zero radial denominator, as the
    original expression does.
    """
    fwdz, v1dz, bldz = vertical
    fwdr, v1dr, bldr = radial
    return (chrad + fwdz + v1dz + bldz) / (chrad + fwdr + v1dr + bldr) * cap_radius


def sombrero_cap_volume(cap_radius, cap_height):
    """Volume of a SOMBRERO blanket cap correction (m3)."""
    return 2.0 * (1.0 / 3.0) * np.pi * cap_radius * cap_radius * cap_height


def sombrero_second_void_volumes(radii, zl, zu, chamber, fwvol, v1vol, blvol):
    """SOMBRERO second void volumes ``(side, top, bottom)`` (m3).

    ``chamber`` is ``(chdzu, chdzl, chrad, chcylh)``. ``fwvol``, ``v1vol`` and
    ``blvol`` are read-only ``(side, top, bottom)`` sequences; the blanket values
    must already include the cap corrections.
    """
    r1, _r2, _r3, r4, r5, _r6, _r7 = radii
    zu5 = zu[4]
    zl5 = zl[4]
    chdzu, chdzl, chrad, chcylh = chamber
    side = np.pi * (r5 * r5 - r4 * r4) * chcylh
    top = np.pi * r5 * r5 * (zu5 - chdzu + chrad) - (
        fwvol[1] + v1vol[1] + blvol[1] + ((1.0 / 3.0) * np.pi * r1 * r1 * chrad)
    )
    bottom = np.pi * r5 * r5 * (zl5 - chdzl + chrad) - (
        fwvol[2] + v1vol[2] + blvol[2] + ((1.0 / 3.0) * np.pi * r1 * r1 * chrad)
    )
    return side, top, bottom


def sombrero_shield_volumes(r5, r6, zu5, zu6, zl5, zl6):
    """SOMBRERO shield volumes ``(side, top, bottom)`` (m3)."""
    side = np.pi * (r6 * r6 - r5 * r5) * (zu6 + zl6)
    top = np.pi * r5 * r5 * (zu6 - zu5)
    bottom = np.pi * r5 * r5 * (zl6 - zl5)
    return side, top, bottom


def sombrero_third_void_volumes(r6, r7, zu6, zu7, zl6, zl7):
    """SOMBRERO third void volumes ``(side, top, bottom)`` (m3)."""
    side = np.pi * (r7 * r7 - r6 * r6) * (zu7 + zl7)
    top = np.pi * r6 * r6 * (zu7 - zu6)
    bottom = np.pi * r6 * r6 * (zl7 - zl6)
    return side, top, bottom


def sombrero_first_wall_area(r1, zu1, zl1):
    """SOMBRERO first wall area (m2)."""
    return 2.0 * np.pi * r1 * ((zu1 + zl1) + r1 * np.sqrt(2.0))


def hylife_build_volumes(radii, zl, zu, flirad):
    """Component volumes of the HYLIFE-II build.

    Returns
    -------
    tuple
        ``(chvol, fwvol, v1vol, blvol, v2vol, shvol, v3vol)``; see
        :func:`generic_build_volumes`.
    """
    r1, r2, r3, r4, r5, r6, r7 = radii
    zl1, zl2, zl3, zl4, zl5, zl6, zl7 = zl
    zu1, zu2, zu3, zu4, zu5, zu6, zu7 = zu

    chvol = np.pi * r1 * r1 * ((zu1 + zl5) - (1 / 3) * (zl5 - zl1))
    fwvol = (
        np.pi * (r2 * r2 - r1 * r1) * (zu2 + zl5),
        np.pi * (r1 * r1 - flirad * flirad) * (zu2 - zu1),
        (1 / 3) * np.pi * (r2 * r2 * (zl5 - zl1) - r1 * r1 * (zl5 - zl2)),
    )
    v1vol = (
        np.pi * (r3 * r3 - r2 * r2) * (zu2 + zl3),
        np.pi * (r4 * r4 - flirad * flirad) * (zu3 - zu2),
        (1 / 3) * np.pi * r1 * r1 * (zl3 - zl2),
    )
    blvol = (
        np.pi * (r4 * r4 - r3 * r3) * (zu2 + zl3),
        np.pi * (r4 * r4 - flirad * flirad) * (zu4 - zu3),
        np.pi * r4 * r4 * (zl4 - zl3),
    )
    v2vol = (
        np.pi * (r5 * r5 - r4 * r4) * (zu4 + zl4),
        np.pi * (r5 * r5 - flirad * flirad) * (zu5 - zu4),
        np.pi * r5 * r5 * (zl5 - zl4),
    )
    shvol = (
        np.pi * (r6 * r6 - r5 * r5) * (zu5 + zl5),
        np.pi * r6 * r6 * (zu6 - zu5),
        np.pi * r6 * r6 * (zl6 - zl5),
    )
    v3vol = (
        np.pi * (r7 * r7 - r6 * r6) * (zu6 + zl6),
        np.pi * r7 * r7 * (zu7 - zu6),
        np.pi * r7 * r7 * (zl7 - zl6),
    )
    return chvol, fwvol, v1vol, blvol, v2vol, shvol, v3vol


def hylife_first_wall_area(r1, zu1, zl5, zl1, zl3, flirad):
    """HYLIFE-II first wall area (m2)."""
    a_fw_total = 2.0 * np.pi * r1 * (zu1 + zl5)
    a_fw_total += np.pi * (r1 * r1 - flirad * flirad)
    a_fw_total += np.pi * r1 * np.sqrt(r1 * r1 + (zl3 - zl1) ** 2)
    return a_fw_total


def bld2019_pump_velocity(chdzu, bldzu):
    """Velocity of the lithium pool flow (m/s)."""
    return np.sqrt(2.0 * constants.ACCELERATION_GRAVITY * (chdzu + bldzu))


def bld2019_lithium_fraction(bldzu, chdzu):
    """Lithium volume fraction of the 2019 blanket (-)."""
    return 0.91 * np.sqrt(bldzu / (chdzu + bldzu))


def bld2019_blanket_radial_thickness(bldrc, lithium_fraction):
    """Radial blanket thickness of the 2019 build (m)."""
    return bldrc / lithium_fraction


def bld2019_pump_area(chrad, bldr):
    """Annular area of the lithium pump (m2)."""
    return np.pi * ((chrad + bldr) ** 2.0 - chrad**2.0)


def bld2019_mass_flow(vel, lithium_fraction, acurt):
    """Lithium mass flow (kg/s)."""
    return 512.0 * vel * lithium_fraction * acurt


def bld2019_pump_power_mw(mdot, chdzl, chdzu, bldzu, bldzl, etali):
    """Lithium pump power (MW)."""
    return (
        1e-6
        * mdot
        * constants.ACCELERATION_GRAVITY
        * (chdzl + chdzu + bldzu + bldzl)
        / etali
    )


def bld2019_fall_time(chdzl, chdzu, bldzu, vel):
    """Lithium fall time (s)."""
    return 2.0 * (chdzl + chdzu + bldzu) / vel


def bld2019_reactor_head_fraction(chrad, chdzu):
    """Fraction of the lithium blanket not removed by the reactor head (-)."""
    phi = np.arctan(chrad / chdzu)
    sang = 1.0 - np.cos(phi)
    return 1.0 - 0.5 * sang


def bld2019_tritium_breeding_ratio(bldrc, li_frac):
    """Tritium breeding ratio of the 2019 build (-)."""
    return 3.7418 * (1.0 / (1.0 + np.exp(-2.6366 * bldrc)) - 0.5) * li_frac


def bld2019_energy_multiplication(bldrc, li_frac):
    """Blanket energy multiplication of the 2019 build (-)."""
    return 2.2414 * (1.0 / (1.0 + np.exp(-3.0038 * bldrc)) - 0.5) * li_frac


def bld2019_third_void_height(zu6, zl6, trcl, stcl):
    """Height of the top void of the 2019 build (m)."""
    return (zu6 + zl6) + trcl + stcl + 5.1 + 9.41e-6 * 1.0e5


def bld2019_build_volumes(radii, zl, zu, flirad, chrad, chdz, shield_dims):
    """Component volumes of the 2019 build.

    ``chdz`` is ``(chdzl, chdzu)`` and ``shield_dims`` is
    ``(shdr, shdzu, bldzu)``. Returns
    ``(chvol, fwvol, v1vol, blvol, v2vol, shvol, v3vol)``; the 2019 build
    sets ``v2vol`` top and bottom to zero.
    """
    chdzl, chdzu = chdz
    shdr, shdzu, bldzu = shield_dims
    r1, r2, r3, r4, r5, r6, r7 = radii
    zl1, zl2, zl3, zl4, zl5, zl6, zl7 = zl
    zu1, zu2, zu3, _zu4, zu5, zu6, zu7 = zu

    chvol = np.pi * r1 * r1 * (zu1 + zl1)
    fwvol = (
        np.pi * (r2 * r2 - r1 * r1) * (zu1 + zl1),
        np.pi * r2 * r2 * (zu2 - zu1),
        np.pi * r2 * r2 * (zl2 - zl1),
    )
    v1vol = (
        np.pi * (r3 * r3 - r2 * r2) * (zu2 + zl2),
        np.pi * r3 * r3 * (zu3 - zu2),
        np.pi * r3 * r3 * (zl3 - zl2),
    )
    blvol = (
        np.pi * (r4 * r4 - r3 * r3) * (zu3 + zl3),
        np.pi * (r5 * r5 - r3 * r3) * bldzu,
        np.pi * r5 * r5 * (zl4 - zl3),
    )
    v2vol = (np.pi * (r5 * r5 - r4 * r4) * (chdzl + chdzu), 0.0, 0.0)
    shvol = (
        np.pi * (r6 * r6 - r5 * r5) * (zu5 + zl5),
        np.pi
        * (
            (r6 * r6 - (chrad - shdr) * (chrad - shdr)) * shdzu
            + (r1 * r1 - flirad * flirad) * shdzu
            + (r1 * r1 - (r1 - shdzu) * (r1 - shdzu)) * (bldzu - shdzu)
        ),
        np.pi * r6 * r6 * (zl6 - zl5),
    )
    v3vol = (
        np.pi * (r7 * r7 - r6 * r6) * (zu6 + zl6),
        np.pi * r7 * r7 * (zu7 - zu6)
        + np.pi * ((r1 - shdzu) * (r1 - shdzu) - flirad * flirad) * bldzu,
        np.pi * r7 * r7 * (zl7 - zl6),
    )
    return chvol, fwvol, v1vol, blvol, v2vol, shvol, v3vol


def bld2019_first_wall_area(r1, flirad):
    """2019 build first wall area, the chamber top less the injector tube (m2)."""
    return np.pi * (r1 * r1 - flirad * flirad)


def bld2019_fw_solid_angle(r1, zu1, flirad):
    """Solid angle subtended by the 2019 first wall, less the injector tube (sr)."""
    phi = np.arctan(r1 / zu1)
    sang = 1.0 - np.cos(phi)
    phi = np.arctan(flirad / zu1)
    sang -= 1.0 - np.cos(phi)
    return sang


def osiris_fw_solid_angle(zl1, r1):
    """Solid angle subtended by the OSIRIS first wall (sr)."""
    phi = 0.5 * np.pi + np.arctan(zl1 / r1)
    return 1.0 - np.cos(phi)


def sector_wall_load_mw(p_fusion_total_mw, sang, a_fw_total):
    """Neutron wall load for a first wall subtending solid angle ``sang`` (MW/m2)."""
    return p_fusion_total_mw * 0.5 * sang / a_fw_total


def total_wall_load_mw(p_fusion_total_mw, a_fw_total):
    """Neutron wall load assuming all fusion power reaches the first wall (MW/m2)."""
    return p_fusion_total_mw / a_fw_total


def _interpolate_gain_efficiency(edrive, gain_table, efficiency_table):
    """Linear interpolation/extrapolation of gain and driver efficiency.

    The tables hold data for ``edrive`` = 1 MJ, 2 MJ, ..., 10 MJ. Values are
    floored at 0.01.
    """
    e = 1.0e-6 * edrive
    ie = int(e)
    de = e - ie

    # Assume linear interpolations and extrapolations
    if ie <= 1:
        gain = gain_table[1] - 1.0e-6 * (edrive - 2.0e6) * (
            gain_table[0] - gain_table[1]
        )
        etadrv = efficiency_table[1] - 1.0e-6 * (edrive - 2.0e6) * (
            efficiency_table[0] - efficiency_table[1]
        )
    elif ie >= 9:
        gain = gain_table[8] + 1.0e-6 * (edrive - 9.0e6) * (
            gain_table[9] - gain_table[8]
        )
        etadrv = efficiency_table[8] + 1.0e-6 * (edrive - 9.0e6) * (
            efficiency_table[9] - efficiency_table[8]
        )
    else:
        gain = gain_table[ie - 1] + de * (gain_table[ie] - gain_table[ie - 1])
        etadrv = efficiency_table[ie - 1] + de * (
            efficiency_table[ie] - efficiency_table[ie - 1]
        )

    # Ensure sensible values
    gain = max(0.01, gain)
    etadrv = max(0.01, etadrv)

    return gain, etadrv


def driver_gain_efficiency(edrive, gainve, etave):
    """Target gain and driver efficiency from input driver data.

    Parameters
    ----------
    edrive : float
        Driver energy (J).
    gainve : array-like, shape (10,)
        Gain vs driver energy data at 1 MJ to 10 MJ.
    etave : array-like, shape (10,)
        Driver efficiency vs driver energy data at 1 MJ to 10 MJ.

    Returns
    -------
    tuple[float, float]
        ``(gain, etadrv)``.
    """
    return _interpolate_gain_efficiency(edrive, gainve, etave)


def laser_driver_gain_efficiency(edrive):
    """Target gain and driver efficiency of a laser driver (Meier and Rosenberg).

    Parameters
    ----------
    edrive : float
        Driver energy (J).

    Returns
    -------
    tuple[float, float]
        ``(gain, etadrv)``.
    """
    # GVE(K): target gain at EDRIVE = K MegaJoules
    gve = [63.0, 95.0, 112.0, 125.0, 136.0, 144.0, 151.0, 157.0, 162.0, 166.0]

    # EVE(K): driver efficiency at EDRIVE = K MegaJoules
    eve = [0.082, 0.079, 0.076, 0.072, 0.069, 0.064, 0.059, 0.054, 0.048, 0.042]

    return _interpolate_gain_efficiency(edrive, gve, eve)


def ion_driver_gain_efficiency(edrive):
    """Target gain and driver efficiency of a heavy-ion driver (OSIRIS design).

    Parameters
    ----------
    edrive : float
        Driver energy (J).

    Returns
    -------
    tuple[float, float]
        ``(gain, etadrv)``.
    """
    # NOTE: TN and SM agree that the "incomplete" IONDRV model should
    # be removed. It is impossible to use without modifications to the
    # source code indicating is probably should not be used.
    # It can be found in the Git history before commit
    # cc4dd5091b2967673d3b4c7047cd54dd5a016433
    # (30/10/2024)

    # gve(k): target gain at edrive = k MegaJoules
    gve = [25.0, 44.0, 62.0, 76.0, 87.0, 97.0, 107.0, 115.0, 125.0, 132.0]

    # eve(k): driver efficiency at edrive = k MegaJoules
    eve = [0.232, 0.256, 0.269, 0.276, 0.282, 0.286, 0.29, 0.292, 0.294, 0.296]

    return _interpolate_gain_efficiency(edrive, gve, eve)


def repetition_rate_hz(pdrive, edrive):
    """Driver repetition rate from driver power and energy (Hz)."""
    return pdrive / edrive


def fusion_power_from_gain_mw(pdrive, gain):
    """Total fusion power from driver power and target gain (MW)."""
    return 1.0e-6 * pdrive * gain


def driver_power_from_rate(reprat, edrive):
    """Driver power reaching the target from repetition rate and energy (W)."""
    return reprat * edrive


def gain_from_fusion_power(p_fusion_total_mw, pdrive):
    """Target gain from fusion power and driver power (-)."""
    return p_fusion_total_mw / (1.0e-6 * pdrive)


def plant_pulse_period(reprat):
    """Plant pulse period, taken as the inverse of the driver repetition rate (s)."""
    return 1 / reprat


def target_factory_power_mw(ptargf, reprat):
    """Target factory power, scaling with repetition rate (MWe)."""
    return ptargf * (reprat / 6.0) ** 0.7


def material_densities(den_steel):
    """Material densities (kg/m3) indexed by material number (see ``MATERIALS``).

    ``den_steel`` is the steel density read from the fwbs variables.
    """
    return np.array([0.0, den_steel, 2300.0, 2020.0, 2010.0, 2400.0, 1.517, 55.0, 512.0])


def material_masses(volumes, densities):
    """Material masses (kg) from material volumes and densities.

    ``volumes`` has shape ``(MAXMAT + 1,)`` or ``(3, MAXMAT + 1)``; the
    densities have shape ``(MAXMAT + 1,)`` and broadcast along materials.
    """
    return volumes * densities


def component_mass_totals(fwmatm, blmatm, shmatm):
    """Totals of first wall, blanket and shield masses over materials 0-4 (kg).

    Returns
    -------
    tuple[float, float, float]
        ``(m_fw_total, m_blkt_total, whtshld)``.
    """
    m_fw_total = 0.0
    m_blkt_total = 0.0
    whtshld = 0.0
    for i in range(5):
        for j in range(3):
            m_fw_total += fwmatm[j, i]
            m_blkt_total += blmatm[j, i]
            whtshld += shmatm[j, i]
    return m_fw_total, m_blkt_total, whtshld


def blanket_material_mass_totals(blmatm):
    """Steel, Li2O and lithium blanket masses (kg)."""
    m_blkt_steel_total = 0.0
    m_blkt_li2o = 0.0
    m_blkt_lithium = 0.0
    for j in range(3):
        m_blkt_steel_total += blmatm[j, 1]
        m_blkt_li2o += blmatm[j, 4]
        m_blkt_lithium += blmatm[j, 8]
    return m_blkt_steel_total, m_blkt_li2o, m_blkt_lithium


def flibe_inventory_mass(chmatm, fwmatm, v1matm, blmatm, v2matm, shmatm, v3matm):
    """Total FLiBe mass in the core, before the breeder fraction is applied (kg)."""
    mflibe = chmatm[3]
    for j in range(3):
        mflibe = (
            mflibe
            + fwmatm[j, 3]
            + v1matm[j, 3]
            + blmatm[j, 3]
            + v2matm[j, 3]
            + shmatm[j, 3]
            + v3matm[j, 3]
        )
    return mflibe


def core_breeder_fraction_scaling(mflibe, m_blkt_li2o, m_blkt_lithium, fbreed):
    """Scale breeder inventories by ``1 / (1 - fbreed)`` (kg).

    ``fbreed`` must already be validated by the caller.
    """
    return (
        mflibe / (1.0 - fbreed),
        m_blkt_li2o / (1.0 - fbreed),
        m_blkt_lithium / (1.0 - fbreed),
    )


def neutron_limited_lifetime_fpy(
    life_plant, abktflnc, pflux_fw_neutron_mw, f_t_plant_available
):
    """Blanket and first wall lifetime limited by neutron fluence (full power years)."""
    return min(life_plant, abktflnc / (pflux_fw_neutron_mw * f_t_plant_available))


def primary_driver_power_mw(pdrive):
    """Driver power reaching the target (MW)."""
    return 1.0e-6 * pdrive


def primary_heat_mw(f_p_blkt_multiplication, p_fusion_total_mw):
    """Primary nuclear heating (MW)."""
    return f_p_blkt_multiplication * p_fusion_total_mw


def useful_primary_heat_mw(priheat, fhole):
    """Useful (high-grade) thermal power (MW)."""
    return priheat * (1.0 - fhole)


def standard_first_wall_heat_mw(p_plant_primary_heat_mw):
    """First wall deposited heat for the standard build (MW)."""
    return 0.24 * p_plant_primary_heat_mw


def standard_blanket_heat_mw(p_plant_primary_heat_mw, p_fw_div_heat_deposited_mw):
    """Blanket nuclear heating for the standard build (MW)."""
    return p_plant_primary_heat_mw - p_fw_div_heat_deposited_mw


def lost_fusion_power_mw(priheat, p_plant_primary_heat_mw):
    """Fusion power lost via holes (MW); equal to ``priheat * fhole``."""
    return priheat - p_plant_primary_heat_mw


def primary_heat_exchanger_count(p_plant_primary_heat_mw):
    """Number of primary heat exchangers (1 per 1000 MW)."""
    return np.ceil(p_plant_primary_heat_mw / 1000.0)


def hcd_wall_plug_power_mw(pdrvmw, etadrv):
    """Driver wall plug power (MW)."""
    return pdrvmw / etadrv


def hcd_waste_power_mw(p_hcd_electric_total_mw, pdrvmw):
    """Waste driver power (MW)."""
    return p_hcd_electric_total_mw - pdrvmw


def cryogenic_helium_power(p_cryo_plant_electric_mw):
    """Helium refrigeration power at 4.5 K (W); cryogenic temperature assumed 4.5 K."""
    return 1.0e6 * p_cryo_plant_electric_mw * (0.13 * 4.5) / (constants.TEMP_ROOM - 4.5)


def pulsed_power_load_mw(terms):
    """Total pulsed power system load (MW).

    ``terms`` are summed left to right in the order: cryogenic plant, vacuum
    pumps, target delivery, target factory, heat transport pumps, tritium
    plant, driver wall plug, base load, floor load, lithium pump.
    """
    return reduce(operator.add, terms)


def heat_transport_pump_power_mw(htpmw_ife, reprat):
    """Heat transport system pump motor power (MW)."""
    return htpmw_ife * reprat / 6.0


def base_facility_power_mw(basemw, floor_load_mw):
    """Total baseline power to facility loads (MW)."""
    return basemw + floor_load_mw


def low_voltage_power_mw(
    p_plant_electric_base_total_mw,
    p_tritium_plant_electric_mw,
    pump_power_mw,
    vachtmw,
    p_cryo_plant_electric_mw,
    tfacmw,
):
    """Estimate of the total low voltage power (MW)."""
    return (
        p_plant_electric_base_total_mw
        + p_tritium_plant_electric_mw
        + pump_power_mw
        + vachtmw
        + 0.5 * p_cryo_plant_electric_mw
        + tfacmw
    )


def watts_to_megawatts(power_w):
    """Convert power in W to MW."""
    return power_w * 1e-6


def secondary_heat_mw(terms):
    """Total secondary heat removal (MW).

    ``terms`` are summed left to right in the order: driver heat loss, nuclear
    loss, facilities, vacuum pumps, tritium plant, delivery system, target
    factory, cryogenic plant, heat transport pumps.
    """
    return reduce(operator.add, terms)


def gross_electric_power_mw(p_plant_primary_heat_mw, eta_turbine):
    """Gross electric power (MW)."""
    return p_plant_primary_heat_mw * eta_turbine


def balance_of_plant_fraction(fauxbop, p_plant_electric_gross_mw):
    """Balance of plant recirculating power fraction (-)."""
    return min(0.5, (fauxbop / (p_plant_electric_gross_mw / 1000.0) ** 0.6))


def recirculating_power_mw(fgrosbop, p_plant_electric_gross_mw, pacpmw):
    """Total recirculating power (MW)."""
    return (fgrosbop * p_plant_electric_gross_mw) + pacpmw


def net_electric_power_mw(p_plant_electric_gross_mw, p_plant_electric_recirc_mw):
    """Net electric power (MW)."""
    return p_plant_electric_gross_mw - p_plant_electric_recirc_mw


def reactor_building_volumes(r7, zl7, zu7, rbwt, rbrt, fndt):
    """Reactor building internal and external volumes (m3).

    Returns
    -------
    tuple[float, float]
        ``(vrci, rbv)``: internal and external volumes.
    """
    hrbi = zl7 + zu7
    wrbi = r7
    vrci = (2.0 * wrbi) ** 2 * hrbi

    rbw = 2.0 * (r7 + rbwt)
    rbl = rbw
    rbh = hrbi + rbrt + fndt

    rbv = rbw * rbl * rbh
    return vrci, rbv


def maintenance_building_volumes(r6, zl6, zu6, dims, shield):
    """Maintenance building and warm shop volumes (m3).

    ``dims`` is ``(trcl, hccl, hcwt, stcl, fndt)`` and ``shield`` is
    ``(wgt2, whtshld)``. Returns ``(rmbv, wsv)``.
    """
    trcl, hccl, hcwt, stcl, fndt = dims
    wgt2, whtshld = shield
    shh = zl6 + zu6

    tcw = r6 + 4.0 * trcl
    tcl = 5.0 * tcw + 2.0 * hcwt

    dcw = 2.0 * tcw + 1.0

    hcw = r6 + 3.0 * hccl + 2.0
    hcl = 3.0 * r6 + 4.0 * hccl + tcw

    rmbw = hcw + dcw + 3.0 * hcwt
    rmbl = hcl + 2.0 * hcwt

    wgts = wgt2 if wgt2 > 1.0 else whtshld

    cran = 9.41e-6 * wgts + 5.1
    rmbh = 10.0 + (zl6 + zu6) + trcl + cran + 5.1 + stcl + fndt
    tch = shh + stcl + fndt

    fac2 = 2.8
    rmbv = fac2 * rmbw * rmbl * rmbh + tcw * tcl * tch

    wsa = (rmbw + 7.0) * 20.0 + rmbl * 7.0
    fac3 = 1.9
    wsv = fac3 * wsa * rmbh
    return rmbv, wsv


def cryogenic_building_volume(helpow):
    """Cryogenic building volume (m3)."""
    return 55.0 * np.sqrt(helpow)


def effective_floor_area(volumes):
    """Effective floor area for the AC power module (m2).

    ``volumes`` is ``(rbv, rmbv, wsv, triv, elev, conv, cryv, admv, shov)``
    (m3), summed left to right.
    """
    return reduce(operator.add, volumes) / 6.0


def total_nuclear_building_volume(vrci, rmbv, wsv, triv, cryv):
    """Total volume of nuclear buildings (m3)."""
    return vrci + rmbv + wsv + triv + cryv


def clipped_material_volume(volume, fractions):
    """Material volumes ``max(0, volume * fraction)`` for one region (m3).

    Parameters
    ----------
    volume : float
        Volume of the region (m3).
    fractions : array, shape (n_materials,)
        Material fractions of the region.

    Returns
    -------
    numpy.ndarray, shape (n_materials,)
        Non-negative material volumes (m3).
    """
    material_volumes = volume * np.asarray(fractions)
    # Match max(0.0, value), including NaN and negative zero.
    return np.where(material_volumes > 0.0, material_volumes, 0.0).astype(np.float64)


def clipped_region_material_volumes(volumes, fractions):
    """Material volumes for a region set, ``max(0, volume * fraction)`` (m3).

    Parameters
    ----------
    volumes : array, shape (3,)
        Volumes of the side, top and bottom parts of the region (m3).
    fractions : array, shape (3, n_materials)
        Material fractions of each part.

    Returns
    -------
    numpy.ndarray, shape (3, n_materials)
        Non-negative material volumes (m3).
    """
    material_volumes = np.asarray(volumes)[:, None] * fractions
    return np.where(material_volumes > 0.0, material_volumes, 0.0).astype(np.float64)


class IFE(Model):
    """Module containing Inertial Fusion Energy device routines

    N/A
    This module contains routines for calculating the
    parameters of an Inertial Fusion Energy power plant.
    """

    def __init__(self, availability, costs):
        """Initialises the IFE module's variables

        Parameters
        ----------
        availability :
            A pointer to the availability model, allowing use of availability's
            variables/methods
        costs :
            A pointer to the costs model, allowing the use of costs'
            variables/methods
        """
        self.outfile: int = constants.NOUT
        self.availability = availability
        self.costs = costs

    def output(self):
        """Outputs IFE information"""
        self.run(output=True)

    def run(self, output: bool = False):
        """Routine to output the physics and engineering information
        relevant to inertial fusion energy power plants


        This routine outputs the physics and engineering information
        relevant to inertial fusion energy power plants.
        F/MI/PJK/LOGBOOK12, p.66

        Parameters
        ----------
        output:
            indicate whether output should be written to the output file, or not

        """
        # Device build
        self.ifebld(output=output)

        # IFE physics
        self.ifephy(output=output)

        # Device structure
        self.ifestr()

        # Target data
        self.ifetgt()

        # First wall, blanket and shield
        self.ifefbs(output=output)

        # Primary thermal power
        self.ifepw1()

        # Vacuum system
        self.ifevac()

        # Buildings
        self.ifebdg(output=output)

        # AC power requirements
        self.ifeacp(output=output)

        # Secondary thermal power
        self.ifepw2(output=output)

        # Plant availability
        # TODO: should availability.run be called
        # rather than availability.avail?
        self.availability.avail(output=output)

        # Costs
        self.costs.run()

        if output:
            self.costs.output()

    # -- adapter helpers: store kernel results into state at the call site --

    def _store_radii(self, radii):
        """Store the radial build ``(r1, ..., r7)``."""
        ife = self.data.ife
        ife.r1, ife.r2, ife.r3, ife.r4, ife.r5, ife.r6, ife.r7 = radii

    def _store_vertical_below(self, zl):
        """Store the vertical build below the midplane ``(zl1, ..., zl7)``."""
        ife = self.data.ife
        ife.zl1, ife.zl2, ife.zl3, ife.zl4, ife.zl5, ife.zl6, ife.zl7 = zl

    def _store_vertical_above_six(self, zu):
        """Store the vertical build above the midplane ``(zu1, ..., zu6)``."""
        ife = self.data.ife
        ife.zu1, ife.zu2, ife.zu3, ife.zu4, ife.zu5, ife.zu6 = zu

    def _radii(self):
        """Current radial build as a tuple ``(r1, ..., r7)``."""
        ife = self.data.ife
        return (ife.r1, ife.r2, ife.r3, ife.r4, ife.r5, ife.r6, ife.r7)

    def _zl(self):
        """Current vertical build below the midplane as a tuple."""
        ife = self.data.ife
        return (ife.zl1, ife.zl2, ife.zl3, ife.zl4, ife.zl5, ife.zl6, ife.zl7)

    def _zu(self):
        """Current vertical build above the midplane as a tuple."""
        ife = self.data.ife
        return (ife.zu1, ife.zu2, ife.zu3, ife.zu4, ife.zu5, ife.zu6, ife.zu7)

    def _store_region_volumes(self, fwvol, v1vol, blvol, v2vol, shvol, v3vol):
        """Store the region volumes ``(side, top, bottom)`` of each component."""
        ife = self.data.ife
        ife.fwvol[:] = fwvol
        ife.v1vol[:] = v1vol
        ife.blvol[:] = blvol
        ife.v2vol[:] = v2vol
        ife.shvol[:] = shvol
        ife.v3vol[:] = v3vol

    def _store_material_volumes(self, chvol, n_materials):
        """Store clipped material volumes for the first ``n_materials`` materials.

        The chamber volume is passed explicitly because some builds keep it as
        a local value rather than storing it in the state.
        """
        ife = self.data.ife
        ife.chmatv[:n_materials] = clipped_material_volume(
            chvol, ife.chmatf[:n_materials]
        )
        ife.fwmatv[:, :n_materials] = clipped_region_material_volumes(
            ife.fwvol, ife.fwmatf[:, :n_materials]
        )
        ife.v1matv[:, :n_materials] = clipped_region_material_volumes(
            ife.v1vol, ife.v1matf[:, :n_materials]
        )
        ife.blmatv[:, :n_materials] = clipped_region_material_volumes(
            ife.blvol, ife.blmatf[:, :n_materials]
        )
        ife.v2matv[:, :n_materials] = clipped_region_material_volumes(
            ife.v2vol, ife.v2matf[:, :n_materials]
        )
        ife.shmatv[:, :n_materials] = clipped_region_material_volumes(
            ife.shvol, ife.shmatf[:, :n_materials]
        )
        ife.v3matv[:, :n_materials] = clipped_region_material_volumes(
            ife.v3vol, ife.v3matf[:, :n_materials]
        )

    # -- ifebld ------------------------------------------------------------

    def ifebld(self, output: bool = False):
        """Routine to create the build of an inertial fusion energy device
        and to calculate the material volumes for the device core


        This routine constructs the build of an inertial fusion energy device
        and calculates the material volumes for the device core.

        Parameters
        ----------
        output:
            boolean to control writing of output to outfile/mfile
        """
        match self.data.ife.ifetyp:
            case 1:
                self.osibld()
            case 2:
                self.sombld()
            case 3:
                self.hylbld()
            case 4:
                self.bld2019()
            case _:
                self.genbld()

        if not output:
            return

        self._output_radial_build()
        self._output_vertical_build()
        self._output_material_table()

    def _output_radial_build(self):
        """Write the radial build records."""
        radial_build_data = [
            ["Device centreline", None, 0.0, 0.0],
            ["Chamber", "chrad", self.data.ife.chrad, self.data.ife.r1],
            ["First Wall", "fwdr", self.data.ife.fwdr, self.data.ife.r2],
            ["Void 1", "v1dr", self.data.ife.v1dr, self.data.ife.r3],
            ["Blanket", "bldr", self.data.ife.bldr, self.data.ife.r4],
            ["Void 2", "v2dr", self.data.ife.v2dr, self.data.ife.r5],
            ["Shield", "shdr", self.data.ife.shdr, self.data.ife.r6],
            ["Void 3", "v3dr", self.data.ife.v3dr, self.data.ife.r7],
        ]

        process_output.oheadr(self.outfile, "Radial build")
        process_output.write(
            self.outfile, "\t" * 20 + "Thickness (m)" + "\t" * 2 + "Height (m)"
        )
        for title, _name, thickness, radius in radial_build_data:
            process_output.obuild(self.outfile, title, thickness, radius)

        for title, name, thickness, _radius in radial_build_data:
            if name is None:
                continue
            process_output.ovarre(self.outfile, f"{title} (m)", f"({name})", thickness)

    def _output_vertical_build(self):
        """Write the vertical build records (midplane layout for ``ifetyp == 4``)."""
        vertical_build_data = [
            ["Base of device", None, 0.0, -self.data.ife.zl7],
            ["Void 3 lower", "v3dzl", self.data.ife.v3dzl, -self.data.ife.zl6],
            ["Shield lower", "shdzl", self.data.ife.shdzl, -self.data.ife.zl5],
            ["Void 2 lower", "v2dzl", self.data.ife.v2dzl, -self.data.ife.zl4],
            ["Blanket lower", "bldzl", self.data.ife.bldzl, -self.data.ife.zl3],
            ["Void 1 lower", "v1dzl", self.data.ife.v1dzl, -self.data.ife.zl2],
            ["First wall lower", "fwdzl", self.data.ife.fwdzl, -self.data.ife.zl1],
            ["Chamber lower", "chdzl", self.data.ife.chdzl, 0.0],
            ["Chamber upper", "chdzu", self.data.ife.chdzu, self.data.ife.zu1],
            ["First wall upper", "fwdzu", self.data.ife.fwdzu, self.data.ife.zu2],
            ["Void 1 upper", "v1dzu", self.data.ife.v1dzu, self.data.ife.zu3],
            ["Blanket upper", "bldzu", self.data.ife.bldzu, self.data.ife.zu4],
            ["Void 2 upper", "v2dzu", self.data.ife.v2dzu, self.data.ife.zu5],
            ["Shield upper", "shdzu", self.data.ife.shdzu, self.data.ife.zu6],
            ["Void 3 upper", "v3dzu", self.data.ife.v3dzu, self.data.ife.zu7],
        ]

        if self.data.ife.ifetyp == 4:
            self._output_vertical_build_midplane(vertical_build_data)
        else:
            process_output.oheadr(self.outfile, "Vertical build")
            process_output.write(
                self.outfile, "\t" * 20 + "Thickness (m)" + "\t" * 3 + "Height (m)"
            )
            for title, _name, thickness, radius in vertical_build_data:
                process_output.obuild(self.outfile, title, thickness, radius)
            for title, name, thickness, _radius in vertical_build_data:
                if name is None:
                    continue
                process_output.ovarre(
                    self.outfile, f"{title} (m)", f"({name})", thickness
                )

    def _output_vertical_build_midplane(self, vertical_build_data):
        """Write the midplane and edge vertical build records (``ifetyp == 4``)."""
        process_output.oheadr(self.outfile, "Vertical build - Midplane")
        process_output.write(
            self.outfile, "\t" * 20 + "Thickness (m)" + "\t" * 3 + "Radius (m)"
        )

        for title, _name, thickness, radius in vertical_build_data[:11]:
            process_output.obuild(self.outfile, title, thickness, radius)

        process_output.obuild(
            self.outfile,
            "Blanket upper",
            self.data.ife.bldzu - self.data.ife.bldzu,
            self.data.ife.zu4 - self.data.ife.bldzu,
        )
        process_output.obuild(
            self.outfile,
            "Void 2 upper",
            self.data.ife.v2dzu,
            self.data.ife.zu5 - self.data.ife.bldzu,
        )
        process_output.obuild(
            self.outfile,
            "Shield upper",
            self.data.ife.shdzu,
            self.data.ife.zu6 - self.data.ife.bldzu,
        )
        process_output.obuild(
            self.outfile,
            "Void 3 upper",
            self.data.ife.v3dzu + self.data.ife.bldzu,
            self.data.ife.zu7,
        )

        process_output.oheadr(self.outfile, "Vertical build - Edge")
        process_output.write(
            self.outfile, "\t" * 20 + "Thickness (m)" + "\t" * 3 + "Height (m)"
        )
        for title, _name, thickness, radius in vertical_build_data:
            process_output.obuild(self.outfile, title, thickness, radius)

    def _output_material_table(self):
        """Write the material volume table."""
        process_output.write(
            self.outfile,
            "\t" * 6
            + "Chamber".ljust(10)
            + "1st wall".ljust(10)
            + "Void 1".ljust(10)
            + "Blanket".ljust(10)
            + "Void 2".ljust(10)
            + "Shield".ljust(10)
            + "Void 3".ljust(10),
        )
        material_row_gen = _material_string_generator(
            self.data.ife.chmatv,
            self.data.ife.fwmatv,
            self.data.ife.v1matv,
            self.data.ife.blmatv,
            self.data.ife.v2matv,
            self.data.ife.shmatv,
            self.data.ife.v3matv,
        )

        for i in range(len(MATERIALS)):
            process_output.write(self.outfile, material_row_gen(i))

    # -- osibld / sombld / hylbld / genbld ---------------------------------

    def osibld(self):
        """Routine to create the build of an inertial fusion energy
        device, based on the design of the OSIRIS study,
        and to calculate the material volumes for the device core
        This routine constructs the build of an inertial fusion energy
        device, based on the design of the OSIRIS study, and to calculate
        the material volumes for the device core.
        """
        # Careful choice of thicknesses, and assuming that the FLiBe
        # inlet radius is small, allows the generic build calculation
        # to be roughly applicable.
        self.genbld()

        # First wall area: no true first wall at bottom of chamber
        ife = self.data.ife
        self.data.first_wall.a_fw_total = osiris_first_wall_area(
            ife.r1, ife.zu1, ife.zl1
        )

    def sombld(self):
        """Routine to create the build of an inertial fusion energy
        device, based on the design of the SOMBRERO study,
        and to calculate the material volumes for the device core
        This routine constructs the build of an inertial fusion energy
        device, based on the design of the SOMBRERO study, and to calculate
        the material volumes for the device core.
        Sviatoslavsky et al, Fusion Technology vol.21 (1992) 1470
        """
        ife = self.data.ife

        # Radial build
        self._store_radii(
            radial_build_radii(
                ife.chrad, ife.fwdr, ife.v1dr, ife.bldr, ife.v2dr, ife.shdr, ife.v3dr
            )
        )

        # Vertical build (below midplane)
        self._store_vertical_below(
            vertical_build_below(
                ife.chdzl,
                ife.fwdzl,
                ife.v1dzl,
                ife.bldzl,
                ife.v2dzl,
                ife.shdzl,
                ife.v3dzl,
            )
        )

        # Vertical build (above midplane)
        self._store_vertical_above_six(
            vertical_build_above_six(
                ife.chdzu, ife.fwdzu, ife.v1dzu, ife.bldzu, ife.v2dzu, ife.shdzu
            )
        )
        ife.zu7 = vertical_build_top(ife.zu6, ife.v3dzu)

        # The SOMBRERO chamber is made up of a cylindrical first wall/
        # blanket, with conical regions above and below. Outside this is
        # a cylindrical shield.

        # Component volumes
        # The following notation applies below:
        # J=1 : side part
        # J=2 : top part
        # J=3 : bottom part

        # Chamber : CHCYLH is the height of the cylindrical part
        chcylh = sombrero_cylinder_height(ife.chdzu, ife.chdzl, ife.chrad)
        ife.chvol = sombrero_chamber_volume(ife.r1, chcylh, ife.chrad)

        self._sombrero_front_regions(chcylh)
        self._sombrero_back_regions(chcylh)

    def _sombrero_front_regions(self, chcylh):
        """SOMBRERO first wall, first void and blanket volumes (with cap corrections).

        Writes are ordered so that the blanket cap height, which can raise
        ``ZeroDivisionError``, sees the same partial state as the baseline.
        """
        ife = self.data.ife

        # First wall
        ife.fwvol[:] = sombrero_first_wall_volumes(
            ife.r1, ife.r2, chcylh, ife.chrad, ife.fwdzu, ife.fwdzl
        )

        # First void
        ife.v1vol[:] = sombrero_first_void_volumes(
            ife.r2,
            ife.r3,
            chcylh,
            ife.chrad,
            (ife.fwdzu, ife.fwdzl),
            (ife.v1dzu, ife.v1dzl),
        )

        # Blanket:  SOMTDR and SOMBDR are the radii of the cylindrical
        # sections at the top/bottom of the blanket
        # DDZ = Height of top cylindrical section (by similar triangles)
        # DVOL = Volume of top cylindrical section, less the internal cone
        ife.blvol[0] = sombrero_blanket_side_volume(ife.r3, ife.r4, chcylh)
        ife.blvol[1] = sombrero_blanket_top_base(
            ife.r3, ife.r4, ife.chrad, ife.fwdzu, ife.v1dzu, ife.bldzu
        )
        ddz = sombrero_cap_height(
            ife.chrad,
            (ife.fwdzu, ife.v1dzu, ife.bldzu),
            (ife.fwdr, ife.v1dr, ife.bldr),
            ife.somtdr,
        )
        ife.blvol[1] += sombrero_cap_volume(ife.somtdr, ddz)

        # Ditto for bottom region...
        ife.blvol[2] = sombrero_blanket_bottom_base(
            ife.r3, ife.r4, ife.chrad, ife.fwdzl, ife.v1dzl, ife.bldzl
        )
        ddz = sombrero_cap_height(
            ife.chrad,
            (ife.fwdzl, ife.v1dzl, ife.bldzl),
            (ife.fwdr, ife.v1dr, ife.bldr),
            ife.sombdr,
        )
        ife.blvol[2] += sombrero_cap_volume(ife.sombdr, ddz)

    def _sombrero_back_regions(self, chcylh):
        """SOMBRERO second void, shield, third void, materials and wall area."""
        ife = self.data.ife

        # Second void
        ife.v2vol[:] = sombrero_second_void_volumes(
            self._radii(),
            self._zl(),
            self._zu(),
            (ife.chdzu, ife.chdzl, ife.chrad, chcylh),
            ife.fwvol,
            ife.v1vol,
            ife.blvol,
        )

        # Shield
        ife.shvol[:] = sombrero_shield_volumes(
            ife.r5, ife.r6, ife.zu5, ife.zu6, ife.zl5, ife.zl6
        )

        # Third void
        ife.v3vol[:] = sombrero_third_void_volumes(
            ife.r6, ife.r7, ife.zu6, ife.zu7, ife.zl6, ife.zl7
        )

        # Material volumes
        self._store_material_volumes(ife.chvol, MAXMAT)

        # First wall area
        self.data.first_wall.a_fw_total = sombrero_first_wall_area(
            ife.r1, ife.zu1, ife.zl1
        )

    def hylbld(self):
        """Routine to create the build of an inertial fusion energy
        device, based on the design of the HYLIFE-II study,
        and to calculate the material volumes for the device core
        """
        ife = self.data.ife

        # Radial build
        self._store_radii(
            radial_build_radii(
                ife.chrad, ife.fwdr, ife.v1dr, ife.bldr, ife.v2dr, ife.shdr, ife.v3dr
            )
        )

        # Vertical build (below midplane)
        self._store_vertical_below(
            vertical_build_below(
                ife.chdzl,
                ife.fwdzl,
                ife.v1dzl,
                ife.bldzl,
                ife.v2dzl,
                ife.shdzl,
                ife.v3dzl,
            )
        )

        # Vertical build (above midplane)
        self._store_vertical_above_six(
            vertical_build_above_six(
                ife.chdzu, ife.fwdzu, ife.v1dzu, ife.bldzu, ife.v2dzu, ife.shdzu
            )
        )
        ife.zu7 = vertical_build_top(ife.zu6, ife.v3dzu)

        # The HYLIFE-II chamber is assumed to be mostly cylindrical, but
        # with a conical region below the midplane that causes the Flibe
        # to flow downwards and outwards towards the outlet.
        chvol, fwvol, v1vol, blvol, v2vol, shvol, v3vol = hylife_build_volumes(
            self._radii(), self._zl(), self._zu(), ife.flirad
        )
        ife.chvol = chvol
        self._store_region_volumes(fwvol, v1vol, blvol, v2vol, shvol, v3vol)

        # Material volumes
        self._store_material_volumes(ife.chvol, MAXMAT + 1)

        # First wall area
        self.data.first_wall.a_fw_total = hylife_first_wall_area(
            ife.r1, ife.zu1, ife.zl5, ife.zl1, ife.zl3, ife.flirad
        )

    def genbld(self):
        """Routine to create the build of a generic inertial fusion energy
        device, and to calculate the material volumes for the device core
        This routine constructs the build of a generic inertial fusion energy
        device, assumed to be cylindrically-symmetric, and to calculate
        the material volumes for the device core.
        F/MI/PJK/LOGBOOK12, p.52
        """
        ife = self.data.ife

        # Radial build
        self._store_radii(
            radial_build_radii(
                ife.chrad, ife.fwdr, ife.v1dr, ife.bldr, ife.v2dr, ife.shdr, ife.v3dr
            )
        )

        # Vertical build (below midplane)
        self._store_vertical_below(
            vertical_build_below(
                ife.chdzl,
                ife.fwdzl,
                ife.v1dzl,
                ife.bldzl,
                ife.v2dzl,
                ife.shdzl,
                ife.v3dzl,
            )
        )

        # Vertical build (above midplane)
        self._store_vertical_above_six(
            vertical_build_above_six(
                ife.chdzu, ife.fwdzu, ife.v1dzu, ife.bldzu, ife.v2dzu, ife.shdzu
            )
        )
        ife.zu7 = vertical_build_top(ife.zu6, ife.v3dzu)

        # Component volumes
        # The following notation applies below:
        # J=1 : side part
        # J=2 : top part
        # J=3 : bottom part
        chvol, fwvol, v1vol, blvol, v2vol, shvol, v3vol = generic_build_volumes(
            self._radii(), self._zl(), self._zu()
        )
        self._store_region_volumes(fwvol, v1vol, blvol, v2vol, shvol, v3vol)

        # Material volumes
        # The chamber volume is a local value in this build; it is not stored.
        self._store_material_volumes(chvol, MAXMAT + 1)

        # First wall area
        self.data.first_wall.a_fw_total = generic_first_wall_area(
            ife.r1, ife.zu1, ife.zl1
        )

    # -- bld2019 -----------------------------------------------------------

    def bld2019(self):
        """Routine to create the build of a 2019 inertial fusion energy
        device, and to calculate the material volumes for the device core
        This routine constructs the build of a modern inertial fusion energy
        device, assumed to be cylindrically-symmetric, with a pool at bottom
        and top corners and with a lower shield at the centre.  See diagram
        attached to Issue #907.
        Issue #907

        Raises
        ------
        ProcessValueError
            If inputs are not appropriate for 2019 IFE build
        """
        ife = self.data.ife

        # Check input
        if ife.fwdr > 0 or ife.v1dr > 0:
            raise ProcessValueError("fwdr and v1dr should be zero for 2019 IFE build")
        if ife.fwdzu > 0 or ife.v1dzu > 0 or ife.v2dzu > 0:
            raise ProcessValueError(
                "fwdzu, v1dzu and v2dzu should be zero for 2019 IFE build"
            )
        if ife.fwdzl > 0 or ife.v1dzl > 0 or ife.v2dzu > 0:
            raise ProcessValueError(
                "fwdzl, v1dzl and v2dzl should be zero for 2019 IFE build"
            )

        self._bld2019_lithium_pump_and_breeding()
        self._bld2019_radial_vertical()
        self._bld2019_volumes()

    def _bld2019_lithium_pump_and_breeding(self):
        """2019 lithium pump, fall time, reactor head fraction, TBR and multiplication.

        The lithium fraction is written before the blanket thickness, and the
        pump quantities before the reactor head fraction, which can raise
        ``ZeroDivisionError``; the order matches the baseline.
        """
        ife = self.data.ife

        # Lithium Pump
        # Velocity
        vel = bld2019_pump_velocity(ife.chdzu, ife.bldzu)

        # Lithium Fraction
        ife.blmatf[0, 8] = bld2019_lithium_fraction(ife.bldzu, ife.chdzu)
        ife.blmatf[0, 0] = 1.0 - ife.blmatf[0, 8]

        # Spatial Thickness
        ife.bldr = bld2019_blanket_radial_thickness(ife.bldrc, ife.blmatf[0, 8])

        # Area
        acurt = bld2019_pump_area(ife.chrad, ife.bldr)

        # Mass Flow
        mdot = bld2019_mass_flow(vel, ife.blmatf[0, 8], acurt)

        # Pump Power (MW)
        ife.lipmw = bld2019_pump_power_mw(
            mdot, ife.chdzl, ife.chdzu, ife.bldzu, ife.bldzl, ife.etali
        )

        # Fall Time
        ife.taufall = bld2019_fall_time(ife.chdzl, ife.chdzu, ife.bldzu, vel)

        ife.rrmax = 1.0 / ife.taufall

        # TBR and Emult model was for spherical lithium
        # Remove reactor head
        li_frac = bld2019_reactor_head_fraction(ife.chrad, ife.chdzu)

        # TBR
        self.data.fwbs.tbr = bld2019_tritium_breeding_ratio(ife.bldrc, li_frac)

        # Energy Multiplication
        self.data.fwbs.f_p_blkt_multiplication = bld2019_energy_multiplication(
            ife.bldrc, li_frac
        )

    def _bld2019_radial_vertical(self):
        """2019 radial build and vertical build (including the top void height)."""
        ife = self.data.ife
        buildings = self.data.buildings

        # Radial build
        self._store_radii(
            radial_build_radii(
                ife.chrad, ife.fwdr, ife.v1dr, ife.bldr, ife.v2dr, ife.shdr, ife.v3dr
            )
        )

        # Vertical build (below midplane)
        self._store_vertical_below(
            vertical_build_below(
                ife.chdzl,
                ife.fwdzl,
                ife.v1dzl,
                ife.bldzl,
                ife.v2dzl,
                ife.shdzl,
                ife.v3dzl,
            )
        )

        # Vertical build (above midplane)
        self._store_vertical_above_six(
            vertical_build_above_six(
                ife.chdzu, ife.fwdzu, ife.v1dzu, ife.bldzu, ife.v2dzu, ife.shdzu
            )
        )

        ife.v3dzu = bld2019_third_void_height(
            ife.zu6, ife.zl6, buildings.trcl, buildings.stcl
        )

        ife.zu7 = vertical_build_top(ife.zu6, ife.v3dzu)

    def _bld2019_volumes(self):
        """2019 component volumes, material volumes and first wall area."""
        ife = self.data.ife

        # Component volumes
        # The following notation applies below:
        # J=1 : side part
        # J=2 : top part
        # J=3 : bottom part

        chvol, fwvol, v1vol, blvol, v2vol, shvol, v3vol = bld2019_build_volumes(
            self._radii(),
            self._zl(),
            self._zu(),
            ife.flirad,
            ife.chrad,
            (ife.chdzl, ife.chdzu),
            (ife.shdr, ife.shdzu, ife.bldzu),
        )
        self._store_region_volumes(fwvol, v1vol, blvol, v2vol, shvol, v3vol)

        # Material volumes
        self._store_material_volumes(chvol, MAXMAT + 1)

        # First wall area
        # The chamber is surrounded by liquid on three sides
        # with only the top being solid.  This is considered part
        # of the shield. There is a target injector tube at the
        # centre of this area.
        self.data.first_wall.a_fw_total = bld2019_first_wall_area(ife.r1, ife.flirad)

    # -- ifephy ------------------------------------------------------------

    def ifephy(self, output: bool = False):
        """Routine to calculate the physics parameters of an Inertial Fusion
        Energy power plant


        This routine calculates the physics parameters of an Inertial Fusion
        Energy power plant.
        F/MI/PJK/LOGBOOK12, pp.68,85

        Parameters
        ----------
        output: bool
             (Default value = False)

        Raises
        ------
        ProcessValueError
            If selected ifedrv is an invalid option
        """
        ife = self.data.ife

        match ife.ifedrv:
            case -1:
                # Target gain and driver efficiency dependencies on
                # driver energy are input
                ife.gain, ife.etadrv = driver_gain_efficiency(
                    ife.edrive, ife.gainve, ife.etave
                )
            case 0:  # Target gain and driver efficiency are input
                ife.gain = ife.tgain
                ife.etadrv = ife.drveff
            case 1:  # Laser driver based on SOMBRERO design
                ife.gain, ife.etadrv = laser_driver_gain_efficiency(ife.edrive)
            case 2:  # Heavy-ion beam driver based on OSIRIS design
                ife.gain, ife.etadrv = ion_driver_gain_efficiency(ife.edrive)
            case 3:
                ife.etadrv = ife.drveff
            case _:
                raise ProcessValueError(f"ifedrv={ife.ifedrv} is an invalid option")

        self._store_power_balance()
        self._store_wall_load()

        if not output:
            return

        self._output_driver_physics()

    def _store_power_balance(self):
        """Store repetition rate, fusion power, driver power, gain and pulse period."""
        ife = self.data.ife
        physics = self.data.physics

        if ife.ifedrv != 3:
            # Repetition rate (Hz)
            ife.reprat = repetition_rate_hz(ife.pdrive, ife.edrive)
            # Fusion power (MW)
            physics.p_fusion_total_mw = fusion_power_from_gain_mw(ife.pdrive, ife.gain)
        else:
            # Driver Power
            ife.reprat = ife.rrin
            ife.pdrive = driver_power_from_rate(ife.reprat, ife.edrive)
            # Gain
            physics.p_fusion_total_mw = ife.pfusife
            ife.gain = gain_from_fusion_power(physics.p_fusion_total_mw, ife.pdrive)
        # add in approximation that power plant pulse cycle is same as driver
        # repetition rate. Required variable for availability to run
        self.data.times.t_plant_pulse_total = plant_pulse_period(ife.reprat)

    def _store_wall_load(self):
        """Store the neutron wall load (assumes total fusion power applies)."""
        ife = self.data.ife
        physics = self.data.physics

        if ife.ifetyp == 1:
            # OSIRIS-type build: First wall subtends a solid angle of 2 pi * SANG
            sang = osiris_fw_solid_angle(ife.zl1, ife.r1)
            physics.pflux_fw_neutron_mw = sector_wall_load_mw(
                physics.p_fusion_total_mw, sang, self.data.first_wall.a_fw_total
            )

        elif ife.ifetyp == 4:
            # 2019 build only has first wall at the top which has a tube at
            # its centre.  This calculates solid angle and removes tube.
            sang = bld2019_fw_solid_angle(ife.r1, ife.zu1, ife.flirad)
            physics.pflux_fw_neutron_mw = sector_wall_load_mw(
                physics.p_fusion_total_mw, sang, self.data.first_wall.a_fw_total
            )

        else:
            physics.pflux_fw_neutron_mw = total_wall_load_mw(
                physics.p_fusion_total_mw, self.data.first_wall.a_fw_total
            )

    def _output_driver_physics(self):
        """Write the physics and driver records (``ifephy(output=True)``)."""
        ife = self.data.ife
        physics = self.data.physics

        process_output.oheadr(self.outfile, "Physics / Driver Issues")

        match ife.ifedrv:
            case -1 | 0:
                process_output.ocmmnt(self.outfile, "Driver type : generic")
            case 1:
                process_output.ocmmnt(self.outfile, "Driver type : laser")
            case 2:
                process_output.ocmmnt(self.outfile, "Driver type : heavy ion beam")

        process_output.oblnkl(self.outfile)

        process_output.ovarre(self.outfile, "Driver energy (J)", "(edrive)", ife.edrive)
        process_output.ovarre(self.outfile, "Driver efficiency", "(etadrv)", ife.etadrv)
        process_output.ovarre(
            self.outfile, "Driver power reaching target (W)", "(pdrive)", ife.pdrive
        )
        process_output.ovarre(
            self.outfile, "Driver repetition rate (Hz)", "(reprat)", ife.reprat
        )
        process_output.ovarre(self.outfile, "Target gain", "(gain)", ife.gain)
        process_output.ovarre(
            self.outfile,
            "Fusion power (MW)",
            "(p_fusion_total_mw)",
            physics.p_fusion_total_mw,
        )
        process_output.ovarre(
            self.outfile,
            "Neutron wall load (MW/m2)",
            "(pflux_fw_neutron_mw)",
            physics.pflux_fw_neutron_mw,
        )

    @staticmethod
    def driver(edrive, gainve, etave):
        """Routine to calculate parameters of a generic driver
        suitable for inertial fusion energy

        Parameters
        ----------
        edrive:
            Driver energy (J)
        gainve(10):
            Gain vs energy data
        etave(10):
            Driver efficiency vs energy data

        Returns
        -------
        gain   :
            Target gain
        etadrv :
            Driver efficiency

        Notes
        -----
        This routine calculates the parameters of a generic driver
        suitable for inertial fusion energy.
        Gain and driver efficiency data are interpolated from input data.
        F/MI/PJK/LOGBOOK12, p.85
        """
        # Thin compatibility wrapper around the module-level kernel.
        return driver_gain_efficiency(edrive, gainve, etave)

    @staticmethod
    def lasdrv(edrive):
        """Routine to calculate parameters of a laser driver
        suitable for inertial fusion energy

        Parameters
        ----------
        edrive:
            Driver energy (J)

        Returns
        -------
        gain   : output
            Target gain
        etadrv : output
            Driver efficiency

        Notes
        -----
        This routine calculates the parameters of a laser driver
        suitable for inertial fusion energy.
        Gain and driver efficiency data are taken from Figures 1 and 2 of
        Meier and Rosenberg.
        Meier and Rosenberg, Fusion Technology vol.21 (1992) p.1552
        F/MI/PJK/LOGBOOK12, p.86
        """
        # Thin compatibility wrapper around the module-level kernel.
        return laser_driver_gain_efficiency(edrive)

    @staticmethod
    def iondrv(edrive):
        """Routine to calculate parameters of a heavy ion driver
        suitable for inertial fusion energy

        Parameters
        ----------
        edrive:
            Driver energy (J)

        Returns
        -------
        gain   : output
            Target gain
        etadrv : output
            Driver efficiency

        Notes
        -----
        This routine calculates the parameters of a heavy ion driver
        suitable for inertial fusion energy.

        Heavy-ion Driver Design and Scaling, R. Bieri et al.,
        Fusion Technology, vol.21 (1992) 1583
        Meier and Bieri, Fusion Technology, vol.21 (1992) 1547
        """
        # Thin compatibility wrapper around the module-level kernel.
        return ion_driver_gain_efficiency(edrive)

    def ifestr(self):
        """Routine to calculate the support structural masses for the core of
        an Inertial Fusion Energy power plant

        This routine calculates the support structural masses for the core of
        an Inertial Fusion Energy power plant.

        The outputs are all, trivially, 0 as they are magnetic fusion specific.
        """
        self.data.structure.aintmass = 0.0
        self.data.structure.clgsmass = 0.0
        self.data.structure.coldmass = 0.0
        self.data.structure.fncmass = 0.0
        self.data.structure.gsmass = 0.0

    def ifetgt(self):
        """Routine to calculate the power requirements of the target
        delivery system and the target factory

        This routine calculates the power requirements of the target
        delivery system and the target factory, for an Inertial
        Fusion Energy power plant.
        F/MI/PJK/LOGBOOK12, pp.87-88
        """
        # Target delivery system power (MWe) - effectively negligible

        # Target factory power (MWe)
        # Assumed to scale with repetition rate (not quite linearly)
        ife = self.data.ife
        ife.tfacmw = target_factory_power_mw(ife.ptargf, ife.reprat)

    # -- ifefbs ------------------------------------------------------------

    def ifefbs(self, output: bool = False):
        """Routine to calculate the first wall, blanket and shield volumes,
        masses and other parameters, for an Inertial Fusion Energy device

        This routine calculates the first wall, blanket and shield volumes,
        masses and other parameters, for an Inertial Fusion Energy device.
        F/MI/PJK/LOGBOOK12, p.86
        Moir et al., Fusion Technology, vol.25 (1994) p.5

        Parameters
        ----------
        output: bool
             (Default value = False)

        Raises
        ------
        ProcessValueError
            If illegal fbreed value used
        """
        ife = self.data.ife
        fwbs = self.data.fwbs

        self._store_mass_inventory()

        # A fraction FBREED of the total breeder inventory is outside the
        # core region, i.e. is in the rest of the heat transport system
        if (ife.fbreed < 0.0) or (ife.fbreed > 0.999):
            raise ProcessValueError("Illegal fbreed value", fbreed=ife.fbreed)

        #  Following assumes that use of FLiBe and Li2O are
        # mutually exclusive
        ife.mflibe, fwbs.m_blkt_li2o, fwbs.m_blkt_lithium = (
            core_breeder_fraction_scaling(
                ife.mflibe, fwbs.m_blkt_li2o, fwbs.m_blkt_lithium, ife.fbreed
            )
        )

        # Blanket and first wall lifetimes (HYLIFE-II: = plant life)
        if ife.ifetyp in {3, 4}:
            life = self.data.costs.life_plant
        else:
            life = neutron_limited_lifetime_fpy(
                self.data.costs.life_plant,
                self.data.costs.abktflnc,
                self.data.physics.pflux_fw_neutron_mw,
                self.data.costs.f_t_plant_available,
            )

        fwbs.life_blkt_fpy = life
        fwbs.life_fw_fpy = life

        if not output:
            return

        self._output_fw_blanket_shield()

    def _store_mass_inventory(self):
        """Store material masses, component totals, other masses and unscaled FLiBe."""
        ife = self.data.ife
        fwbs = self.data.fwbs

        # Material masses (densities: see material_densities)
        densities = material_densities(fwbs.den_steel)
        ife.chmatm[:] = material_masses(ife.chmatv, densities)
        ife.fwmatm[:, :] = material_masses(ife.fwmatv, densities)
        ife.v1matm[:, :] = material_masses(ife.v1matv, densities)
        ife.blmatm[:, :] = material_masses(ife.blmatv, densities)
        ife.v2matm[:, :] = material_masses(ife.v2matv, densities)
        ife.shmatm[:, :] = material_masses(ife.shmatv, densities)
        ife.v3matm[:, :] = material_masses(ife.v3matv, densities)

        # Total masses of components (excluding coolant)
        fwbs.m_fw_total, fwbs.m_blkt_total, fwbs.whtshld = component_mass_totals(
            ife.fwmatm, ife.blmatm, ife.shmatm
        )

        # Other masses
        fwbs.m_blkt_beryllium = 0.0
        fwbs.m_blkt_vanadium = 0.0
        fwbs.m_blkt_steel_total, fwbs.m_blkt_li2o, fwbs.m_blkt_lithium = (
            blanket_material_mass_totals(ife.blmatm)
        )

        # Total mass of FLiBe
        ife.mflibe = flibe_inventory_mass(
            ife.chmatm,
            ife.fwmatm,
            ife.v1matm,
            ife.blmatm,
            ife.v2matm,
            ife.shmatm,
            ife.v3matm,
        )

    def _output_fw_blanket_shield(self):
        """Write the first wall, blanket and shield records."""
        ife = self.data.ife
        fwbs = self.data.fwbs

        process_output.oheadr(self.outfile, "First Wall, Blanket, Shield")
        process_output.ovarre(
            self.outfile,
            "First wall area (m2)",
            "(a_fw_total)",
            self.data.first_wall.a_fw_total,
        )
        process_output.ovarre(
            self.outfile, "First wall mass (kg)", "(m_fw_total)", fwbs.m_fw_total
        )
        process_output.ovarre(
            self.outfile, "Blanket mass (kg)", "(m_blkt_total)", fwbs.m_blkt_total
        )
        process_output.ovarre(
            self.outfile,
            "Blanket lithium mass (kg)",
            "(m_blkt_lithium)",
            fwbs.m_blkt_lithium,
        )
        process_output.ovarre(
            self.outfile, "Total mass of FLiBe (kg)", "(mflibe)", ife.mflibe
        )
        process_output.ovarre(
            self.outfile, "Shield mass (kg)", "(whtshld)", fwbs.whtshld
        )

    # -- ifepw1 / ifepw2 ---------------------------------------------------

    def ifepw1(self):
        """Routine to calculate the first part of the heat transport
        and plant power balance constituents, for an IFE power plant
        This routine calculates the first part of the heat transport
        and plant power balance constituents, for an IFE power plant.
        F/MI/PJK/LOGBOOK12, pp.67,89
        Bourque et al., Fusion Technology vol.21 (1992) 1465
        """
        ife = self.data.ife
        fwbs = self.data.fwbs
        heat = self.data.heat_transport

        # Driver power reaching target (MW)
        pdrvmw = primary_driver_power_mw(ife.pdrive)

        # Primary nuclear heating (MW)
        # Total thermal power removed from fusion core
        heat.priheat = primary_heat_mw(
            fwbs.f_p_blkt_multiplication, self.data.physics.p_fusion_total_mw
        )

        # Useful (high-grade) thermal power (MW)
        heat.p_plant_primary_heat_mw = useful_primary_heat_mw(heat.priheat, fwbs.fhole)

        self._store_fw_blanket_heat()

        fwbs.p_shld_nuclear_heat_mw = 0.0

        # Lost fusion power (MW)
        fwbs.pnucloss = lost_fusion_power_mw(
            heat.priheat, heat.p_plant_primary_heat_mw
        )  # = priheat*fhole

        # Number of primary heat exchangers
        heat.n_primary_heat_exchangers = primary_heat_exchanger_count(
            heat.p_plant_primary_heat_mw
        )

        # Secondary heat (some of it... rest calculated in IFEPW2)

        # Wall plug driver power (MW)
        heat.p_hcd_electric_total_mw = hcd_wall_plug_power_mw(pdrvmw, ife.etadrv)

        # Waste driver power (MW)
        heat.p_hcd_electric_loss_mw = hcd_waste_power_mw(
            heat.p_hcd_electric_total_mw, pdrvmw
        )

        # Cryogenic power (MW)
        # Cryogenic temperature is assumed to be 4.5K
        heat.p_cryo_plant_electric_mw = ife.pifecr
        heat.helpow = cryogenic_helium_power(heat.p_cryo_plant_electric_mw)

    def _store_fw_blanket_heat(self):
        """Split primary heat between the first wall and blanket (build-dependent)."""
        ife = self.data.ife
        fwbs = self.data.fwbs
        heat = self.data.heat_transport

        # Assume 0.24 of thermal power is intercepted by the first wall
        # (Bourque et al)
        # HYLIFE-II case: Assume FLiBe flows intercept all fusion power
        # and provide the energy multiplication as though it were a
        # conventional blanket

        if ife.ifetyp not in {3, 4}:
            heat.p_fw_div_heat_deposited_mw = standard_first_wall_heat_mw(
                heat.p_plant_primary_heat_mw
            )
            fwbs.p_blkt_nuclear_heat_total_mw = standard_blanket_heat_mw(
                heat.p_plant_primary_heat_mw, heat.p_fw_div_heat_deposited_mw
            )
        else:
            heat.p_fw_div_heat_deposited_mw = 0.0
            fwbs.p_blkt_nuclear_heat_total_mw = heat.p_plant_primary_heat_mw

    def ifepw2(self, output: bool = False):
        """Routine to calculate the rest of the IFE heat transport
        and plant power balance constituents, not already calculated in
        IFEPW1 or IFEACP

        This routine calculates the rest of the IFE heat transport
        and plant power balance constituents, not already calculated in
        routines <A HREF="ifepw1.html">IFEPW1</A> or
        <A HREF="ifeacp.html">IFEACP</A>.
        F/MI/PJK/LOGBOOK12, p.67

        Parameters
        ----------
        output: bool
             (Default value = False)
        """
        ife = self.data.ife
        fwbs = self.data.fwbs
        heat = self.data.heat_transport

        # Facility heat removal (p_plant_electric_base_total_mw calculated in IFEACP)
        heat.fachtmw = heat.p_plant_electric_base_total_mw

        # Total secondary heat
        heat.p_plant_secondary_heat_mw = secondary_heat_mw((
            heat.p_hcd_electric_loss_mw,
            fwbs.pnucloss,
            heat.fachtmw,
            heat.vachtmw,
            heat.p_tritium_plant_electric_mw,
            ife.tdspmw,
            ife.tfacmw,
            heat.p_cryo_plant_electric_mw,
            ife.htpmw_ife,
        ))

        # Calculate powers relevant to a power-producing plant
        if self.data.costs.ireactor == 1:
            self._store_net_electric_power()

            if not output:
                return

            self._output_heat_flows()
            self._output_heat_removal()
            self._output_reactor_powers()

    def _store_net_electric_power(self):
        """Store gross, recirculating and net electric power (``ireactor == 1``)."""
        ife = self.data.ife
        heat = self.data.heat_transport

        # Gross electric power
        heat.p_plant_electric_gross_mw = gross_electric_power_mw(
            heat.p_plant_primary_heat_mw, heat.eta_turbine
        )

        # Balance of plant recirculating power fraction
        heat.fgrosbop = balance_of_plant_fraction(
            ife.fauxbop, heat.p_plant_electric_gross_mw
        )

        # Total recirculating power
        heat.p_plant_electric_recirc_mw = recirculating_power_mw(
            heat.fgrosbop, heat.p_plant_electric_gross_mw, heat.pacpmw
        )

        # Net electric power
        heat.p_plant_electric_net_mw = net_electric_power_mw(
            heat.p_plant_electric_gross_mw, heat.p_plant_electric_recirc_mw
        )

    def _output_heat_flows(self):
        """Write the primary and secondary heat records (``ireactor == 1``)."""
        ife = self.data.ife
        fwbs = self.data.fwbs
        heat = self.data.heat_transport

        process_output.oheadr(self.outfile, "Power / Heat Transport")
        process_output.ovarre(
            self.outfile,
            "Fusion power escaping via holes (MW)",
            "(pnucloss)",
            fwbs.pnucloss,
        )
        process_output.ovarre(
            self.outfile,
            "Power multiplication factor",
            "(f_p_blkt_multiplication)",
            fwbs.f_p_blkt_multiplication,
        )
        if ife.ifetyp == 4:
            process_output.ovarre(
                self.outfile, "Tritium Breeding Ratio", "(tbr)", fwbs.tbr
            )
            process_output.ovarre(
                self.outfile, "Lithium Fall Time (s)", "(taufall)", ife.taufall
            )

        process_output.ovarre(
            self.outfile,
            "Driver wall plug power (MW)",
            "(p_hcd_electric_total_mw)",
            heat.p_hcd_electric_total_mw,
        )
        process_output.ovarre(
            self.outfile,
            "First wall nuclear heating (MW)",
            "(p_fw_div_heat_deposited_mw)",
            heat.p_fw_div_heat_deposited_mw,
        )
        process_output.ovarre(
            self.outfile,
            "Blanket nuclear heating (MW)",
            "(p_blkt_nuclear_heat_total_mw)",
            fwbs.p_blkt_nuclear_heat_total_mw,
        )
        process_output.ovarre(
            self.outfile,
            "Primary heat (MW)",
            "(p_plant_primary_heat_mw)",
            heat.p_plant_primary_heat_mw,
        )
        process_output.ovarre(
            self.outfile,
            "Secondary heat (MW)",
            "(p_plant_secondary_heat_mw)",
            heat.p_plant_secondary_heat_mw,
        )
        process_output.oblnkl(self.outfile)

    def _output_heat_removal(self):
        """Write the heat removal records (``ireactor == 1``)."""
        ife = self.data.ife
        heat = self.data.heat_transport

        process_output.ovarre(
            self.outfile,
            "Heat removal from driver power (MW)",
            "(p_hcd_electric_loss_mw)",
            heat.p_hcd_electric_loss_mw,
        )
        process_output.ovarre(
            self.outfile,
            "Heat removal from cryogenic plant (MW)",
            "(p_cryo_plant_electric_mw)",
            heat.p_cryo_plant_electric_mw,
        )
        process_output.ovarre(
            self.outfile,
            "Heat removal from vacuum pumps (MW)",
            "(vachtmw)",
            heat.vachtmw,
        )
        process_output.ovarre(
            self.outfile, "Heat removal from target factory (MW)", "(tfacmw)", ife.tfacmw
        )
        process_output.ovarre(
            self.outfile,
            "Heat removal from delivery system (MW)",
            "(tdspmw)",
            ife.tdspmw,
        )
        process_output.ovarre(
            self.outfile,
            "Heat removal from tritium plant (MW)",
            "(p_tritium_plant_electric_mw)",
            heat.p_tritium_plant_electric_mw,
        )
        process_output.ovarre(
            self.outfile, "Heat removal from facilities (MW)", "(fachtmw)", heat.fachtmw
        )
        process_output.ovarre(
            self.outfile,
            "Number of primary heat exchangers",
            "(n_primary_heat_exchangers)",
            heat.n_primary_heat_exchangers,
        )

    def _output_reactor_powers(self):
        """Write the reactor power summary records (``ireactor == 1``)."""
        heat = self.data.heat_transport

        if self.data.costs.ireactor == 1:
            process_output.osubhd(self.outfile, "Reactor powers :")
            process_output.ovarre(
                self.outfile,
                "Gross electric power (MW)",
                "(p_plant_electric_gross_mw)",
                heat.p_plant_electric_gross_mw,
            )
            process_output.ovarre(
                self.outfile,
                "Net electric power (MW)",
                "(p_plant_electric_net_mw)",
                heat.p_plant_electric_net_mw,
            )
            process_output.ovarre(
                self.outfile,
                "Balance of plant aux. power fraction",
                "(fgrosbop)",
                heat.fgrosbop,
            )

    # -- ifeacp ------------------------------------------------------------

    def ifeacp(self, output: bool = False):
        """Routine to calculate AC power requirements for an IFE power plant

        This routine calculates the AC power requirements for an IFE power plant.
        F/MI/PJK/LOGBOOK12, p.68

        Parameters
        ----------
        output: bool
             (Default value = False)
        """
        ife = self.data.ife
        buildings = self.data.buildings
        heat = self.data.heat_transport

        # Facility base load, MW (loads not dependent on floor area)
        basemw = watts_to_megawatts(heat.p_plant_electric_base)

        # Power needed per floor area, MW/m2
        pmwpm2 = watts_to_megawatts(heat.pflux_plant_floor_electric)

        floor_load_mw = buildings.a_plant_floor_effective * pmwpm2
        pump_power_mw = heat_transport_pump_power_mw(ife.htpmw_ife, ife.reprat)

        # Total pulsed power system load, MW
        heat.pacpmw = pulsed_power_load_mw((
            heat.p_cryo_plant_electric_mw,
            heat.vachtmw,
            ife.tdspmw,
            ife.tfacmw,
            pump_power_mw,
            heat.p_tritium_plant_electric_mw,
            heat.p_hcd_electric_total_mw,
            basemw,
            floor_load_mw,
            ife.lipmw,
        ))

        # Total baseline power to facility loads, MW
        heat.p_plant_electric_base_total_mw = base_facility_power_mw(
            basemw, floor_load_mw
        )

        # Estimate of the total low voltage power, MW
        heat.tlvpmw = low_voltage_power_mw(
            heat.p_plant_electric_base_total_mw,
            heat.p_tritium_plant_electric_mw,
            pump_power_mw,
            heat.vachtmw,
            heat.p_cryo_plant_electric_mw,
            ife.tfacmw,
        )

        if not output:
            return

        self._output_ac_power(basemw, pmwpm2, pump_power_mw)
        self._output_ac_totals()

    def _output_ac_power(self, basemw, pmwpm2, pump_power_mw):
        """Write the AC load records (``ifeacp(output=True)``)."""
        ife = self.data.ife
        buildings = self.data.buildings
        heat = self.data.heat_transport

        process_output.oheadr(self.outfile, "AC Power")

        process_output.ovarre(
            self.outfile, "Facility base load (MW)", "(basemw)", basemw
        )
        process_output.ovarre(
            self.outfile,
            "Total floor space (m2)",
            "(a_plant_floor_effective)",
            buildings.a_plant_floor_effective,
        )
        process_output.ovarre(
            self.outfile, "Power/floor area (MW/m2)", "(pmwpm2)", pmwpm2
        )
        process_output.ovarre(
            self.outfile,
            "Driver power supplies (MW)",
            "(p_hcd_electric_total_mw)",
            heat.p_hcd_electric_total_mw,
        )
        process_output.ovarre(
            self.outfile, "Target delivery system (MW)", "(tdspmw)", ife.tdspmw
        )
        process_output.ovarre(
            self.outfile, "Target factory (MW)", "(tfacmw)", ife.tfacmw
        )
        process_output.ovarre(
            self.outfile,
            "Tritium processing plant (MW)",
            "(p_tritium_plant_electric_mw)",
            heat.p_tritium_plant_electric_mw,
        )
        process_output.ovarre(
            self.outfile, "Vacuum pump motors (MW)", "(vachtmw)", heat.vachtmw
        )
        process_output.ovarre(
            self.outfile,
            "Cryogenic comp motors (MW)",
            "(p_cryo_plant_electric_mw)",
            heat.p_cryo_plant_electric_mw,
        )
        process_output.ovarre(
            self.outfile,
            "Heat transport system pump motors (MW)",
            "(htpmw_ife*reprat/6)",
            pump_power_mw,
        )
        if ife.ifetyp == 4:
            process_output.ovarre(
                self.outfile, "Lithium Pump Power (MW)", "(lipmw)", ife.lipmw
            )

    def _output_ac_totals(self):
        """Write the total AC power records (``ifeacp(output=True)``)."""
        heat = self.data.heat_transport

        process_output.oblnkl(self.outfile)
        process_output.ovarre(
            self.outfile, "Total pulsed power (MW)", "(pacpmw)", heat.pacpmw
        )
        process_output.ovarre(
            self.outfile,
            "Total base power reqd at all times (MW)",
            "(p_plant_electric_base_total_mw)",
            heat.p_plant_electric_base_total_mw,
        )
        process_output.ovarre(
            self.outfile, "Total low voltage power (MW)", "(tlvpmw)", heat.tlvpmw
        )

    # -- ifebdg ------------------------------------------------------------

    def ifebdg(self, output: bool = False):
        """Routine to calculate the volumes of the buildings required for
        an Inertial Fusion Energy power plant

        This routine calculates the volumes of the buildings required for
        an Inertial Fusion Energy power plant. The method is based
        closely on that for tokamaks etc. in routine

        Parameters
        ----------
        output: bool
             (Default value = False)
        """
        buildings = self.data.buildings

        vrci, rbv, rmbv, wsv, cryv, elev = self._store_building_volumes()
        self._store_building_globals(vrci, rbv, rmbv, wsv, elev)

        # Total volume of nuclear buildings

        buildings.volnucb = total_nuclear_building_volume(
            vrci, rmbv, wsv, buildings.triv, cryv
        )

        if not output:
            return

        self._output_reactor_buildings(vrci, rbv, rmbv, wsv, cryv, elev)
        self._output_nuclear_buildings()

    def _store_building_volumes(self):
        """Store the reactor, maintenance, cryogenic and electrical building volumes.

        Returns
        -------
        tuple[float, float, float, float, float, float]
            ``(vrci, rbv, rmbv, wsv, cryv, elev)`` for the output records.
        """
        ife = self.data.ife
        buildings = self.data.buildings

        # Reactor building
        # ================

        # Distance from centre of device to wall
        buildings.wrbi = ife.r7

        # Internal volume and external volume
        # (RBWT = wall thickness, RBRT = roof thickness, FNDT = foundation thickness)
        vrci, rbv = reactor_building_volumes(
            ife.r7, ife.zl7, ife.zu7, buildings.rbwt, buildings.rbrt, buildings.fndt
        )

        rmbv, wsv = self._store_maintenance_volumes()

        # Cryogenic building volume
        cryv = cryogenic_building_volume(self.data.heat_transport.helpow)

        # Electrical building volume
        # (set equal to power injection (i.e. driver) building volume)
        elev = buildings.pibv

        # Calculate effective floor area for ac power module
        buildings.a_plant_floor_effective = effective_floor_area((
            rbv,
            rmbv,
            wsv,
            buildings.triv,
            elev,
            buildings.conv,
            cryv,
            buildings.admv,
            buildings.shov,
        ))

        return vrci, rbv, rmbv, wsv, cryv, elev

    def _store_maintenance_volumes(self):
        """Store the maintenance building and warm shop volumes.

        Returns
        -------
        tuple[float, float]
            ``(rmbv, wsv)`` for the building volume records.
        """
        ife = self.data.ife
        buildings = self.data.buildings

        # Maintenance building
        # ====================

        # The reactor maintenance building includes the hot cells, the
        # decontamination chamber, the transfer corridors, and the waste
        # treatment building.  The dimensions of these areas are scaled
        # from a reference (tokamak) design based on the shield sector size.
        rmbv, wsv = maintenance_building_volumes(
            ife.r6,
            ife.zl6,
            ife.zu6,
            (
                buildings.trcl,
                buildings.hccl,
                buildings.hcwt,
                buildings.stcl,
                buildings.fndt,
            ),
            (buildings.wgt2, self.data.fwbs.whtshld),
        )

        return rmbv, wsv

    def _store_building_globals(self, vrci, rbv, rmbv, wsv, elev):
        """Convert local building volumes into the global building variables."""
        buildings = self.data.buildings

        buildings.admvol = buildings.admv
        buildings.convol = buildings.conv
        buildings.elevol = elev
        buildings.rbvol = rbv
        buildings.rmbvol = rmbv
        buildings.shovol = buildings.shov
        buildings.volrci = vrci
        buildings.wsvol = wsv

    def _output_reactor_buildings(self, vrci, rbv, rmbv, wsv, cryv, elev):
        """Write the reactor, maintenance and auxiliary building records."""
        buildings = self.data.buildings

        process_output.oheadr(self.outfile, "Plant Buildings System")
        process_output.ovarre(
            self.outfile, "Internal volume of reactor building (m3)", "(vrci)", vrci
        )
        process_output.ovarre(
            self.outfile,
            "Dist from device centre to bldg wall (m)",
            "(wrbi)",
            buildings.wrbi,
        )
        process_output.ovarre(
            self.outfile,
            "Effective floor area (m2)",
            "(a_plant_floor_effective)",
            buildings.a_plant_floor_effective,
        )
        process_output.ovarre(self.outfile, "Reactor building volume (m3)", "(rbv)", rbv)
        process_output.ovarre(
            self.outfile, "Reactor maintenance building volume (m3)", "(rmbv)", rmbv
        )
        process_output.ovarre(self.outfile, "Warmshop volume (m3)", "(wsv)", wsv)
        process_output.ovarre(
            self.outfile, "Tritium building volume (m3)", "(triv)", buildings.triv
        )
        process_output.ovarre(
            self.outfile, "Electrical building volume (m3)", "(elev)", elev
        )
        process_output.ovarre(
            self.outfile, "Control building volume (m3)", "(conv)", buildings.conv
        )
        process_output.ovarre(
            self.outfile, "Cryogenics building volume (m3)", "(cryv)", cryv
        )

    def _output_nuclear_buildings(self):
        """Write the administration, shops and nuclear building total records."""
        buildings = self.data.buildings

        process_output.ovarre(
            self.outfile, "Administration building volume (m3)", "(admv)", buildings.admv
        )
        process_output.ovarre(
            self.outfile, "Shops volume (m3)", "(shov)", buildings.shov
        )
        process_output.ovarre(
            self.outfile,
            "Total volume of nuclear buildings (m3)",
            "(volnucb)",
            buildings.volnucb,
        )

    def ifevac(self):
        """Routine to calculate parameters of the vacuum system for an
        Inertial Fusion Energy power plant

        This routine calculates the parameters of the vacuum system for an
        Inertial Fusion Energy power plant.
        <P>The calculated values are hard-wired; they are based loosely
        on those for a tokamak of 6m major radius. F/MI/PJK/LOGBOOK12, p.87
        """
        self.data.vacuum.dlscal = 2.0
        self.data.vacuum.n_vv_vacuum_ducts = 16
        self.data.vacuum.m_vv_vacuum_duct_shield = 0.0
        self.data.vacuum.dia_vv_vacuum_ducts = 0.3
        self.data.vacuum.n_vac_pumps_high = 32


def _material_string_generator(chmatv, fwmatv, v1matv, blmatv, v2matv, shmatv, v3matv):
    """Return a function that generates the table rows for the volumes of
    each material in each section of the IFE device.

    `chmatv` provides the volume of each MATERIAL in the chamber.

    All other variables (`fwmatv`, `v1matv`, `blmatv`, `v2matv`, shmatv`, `v3matv`) are
    shaped [3, MATERIAL] and provide the volume of each MATERIAL in the three sections.
    """

    def _material_string(material_index: int):
        fwmatv_sum = fwmatv[:, material_index].sum()
        v1matv_sum = v1matv[:, material_index].sum()
        blmatv_sum = blmatv[:, material_index].sum()
        v2matv_sum = v2matv[:, material_index].sum()
        shmatv_sum = shmatv[:, material_index].sum()
        v3matv_sum = v3matv[:, material_index].sum()

        return (
            MATERIALS[material_index].ljust(11)
            + f"{chmatv[material_index]:.2E}".ljust(10)
            + f"{fwmatv_sum:.2E}".ljust(10)
            + f"{v1matv_sum:.2E}".ljust(10)
            + f"{blmatv_sum:.2E}".ljust(10)
            + f"{v2matv_sum:.2E}".ljust(10)
            + f"{shmatv_sum:.2E}".ljust(10)
            + f"{v3matv_sum:.2E}".ljust(10)
        )

    return _material_string
