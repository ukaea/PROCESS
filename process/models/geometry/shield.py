"""
Calculate radial and vertical coordinates for the geometry of the shield
"""

import numpy as np

from process.models.geometry.parameterisations import ArbitraryGeometry
from process.models.geometry.utils import (
    assemble_four_arc_outline,
    dh_vertices,
    reflect_lower_two_arc_outline,
)


def _shield_section_vertices(
    dz: float, radx: float, rminx: float, triang: float
) -> tuple[np.ndarray, np.ndarray]:
    """Radial and vertical vertices of one shield side

    Computes the elongation scale of one radial side of the shield from its
    cumulative vertical thickness dz and inboard radius rminx, then
    returns the half thin D-section vertices of that side via dh_vertices.

    Parameters
    ----------
    dz :
        Cumulative vertical thickness of the side [m].
    radx :
        Outboard radius of the side [m].
    rminx :
        Inboard radius of the side [m].
    triang :
        Plasma triangularity.

    Returns
    -------
    :
        (
            radial coordinates (50,) float64 [m],
            vertical coordinates (50,) float64 [m]
        )
    """
    kapx = dz / rminx
    return dh_vertices(radx, rminx, triang, kapx)


def _shield_single_null_geometry(
    rs_lower_inboard: np.ndarray,
    zs_lower_inboard: np.ndarray,
    rs_lower_outboard: np.ndarray,
    zs_lower_outboard: np.ndarray,
    rs_upper_outboard: np.ndarray,
    zs_upper_outboard: np.ndarray,
    rs_upper_inboard: np.ndarray,
    zs_upper_inboard: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Concatenated single-null shield outline

    Joins the four single-null shield sections, lower inboard, reversed lower
    outboard, upper outboard and reversed upper inboard, into the full closed
    radial and vertical outlines.

    Parameters
    ----------
    rs_lower_inboard, zs_lower_inboard :
        Lower inboard section (50,) float64 [m].
    rs_lower_outboard, zs_lower_outboard :
        Lower outboard section (50,) float64 [m].
    rs_upper_outboard, zs_upper_outboard :
        Upper outboard section (50,) float64 [m].
    rs_upper_inboard, zs_upper_inboard :
        Upper inboard section (50,) float64 [m].

    Returns
    -------
    : (
        Radial outline (200,) float64 [m],
        vertical outline (200,) float64 [m].
    )
    """
    return assemble_four_arc_outline(
        (rs_lower_inboard, rs_lower_outboard, rs_upper_outboard, rs_upper_inboard),
        (zs_lower_inboard, zs_lower_outboard, zs_upper_outboard, zs_upper_inboard),
    )


def _shield_double_null_geometry(
    rs_lower_outboard: np.ndarray,
    zs_lower_outboard: np.ndarray,
    rs_lower_inboard: np.ndarray,
    zs_lower_inboard: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Concatenated double-null shield outline

    Mirrors the lower double-null shield sections across the midplane to form
    the upper sections, then joins the reversed lower and upper sections into
    the full closed radial and vertical outlines.

    Parameters
    ----------
    rs_lower_outboard, zs_lower_outboard :
        Lower outboard section (50,) float64 [m].
    rs_lower_inboard, zs_lower_inboard :
        Lower inboard section (50,) float64 [m].

    Returns
    -------
    :
        (
            radial outline (200,) float64 [m],
            vertical outline (200,) float64 [m]
            )
    """
    return reflect_lower_two_arc_outline(
        rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard
    )


def shield_geometry_single_null(
    cumulative_upper: dict,
    radx_far: float,
    rminx_far: float,
    radx_near: float,
    rminx_near: float,
    triang: float,
    cumulative_lower: dict,
) -> ArbitraryGeometry:
    """Calculates radial and vertical distances for the geometry of shield in a single
    null configuration

    Parameters
    ----------
    cumulative_upper :
        Cumulative vertical thicknesses of components above the midplane.
    radx_far :
        Outboard radius of outer surface of shield.
    rminx_far :
        Inboard radius of outer surface of shield.
    radx_near :
        Outboard radius of inner surface of shield.
    rminx_near :
        Inboard radius of inner surface of shield.
    triang :
        Plasma triangularity.

    Returns
    -------
    :
        Dataclass returning radial and vertical coordinates.
    """
    # Upper shield
    # Side furthest from plasma
    rs_upper_outboard, zs_upper_outboard = _shield_section_vertices(
        cumulative_upper["dz_shld_upper"], radx_far, rminx_far, triang
    )

    # Side nearest to plasma
    rs_upper_inboard, zs_upper_inboard = _shield_section_vertices(
        cumulative_upper["dr_shld_blkt_gap"], radx_near, rminx_near, triang
    )

    # Lower shield
    (rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard) = (
        shield_geometry_lower(
            cumulative_lower=cumulative_lower,
            radx_far=radx_far,
            radx_near=radx_near,
            rminx_far=rminx_far,
            rminx_near=rminx_near,
            triang=triang,
        )
    )

    rs, zs = _shield_single_null_geometry(
        rs_lower_inboard,
        zs_lower_inboard,
        rs_lower_outboard,
        zs_lower_outboard,
        rs_upper_outboard,
        zs_upper_outboard,
        rs_upper_inboard,
        zs_upper_inboard,
    )
    return ArbitraryGeometry(rs=rs, zs=zs)


def shield_geometry_lower(
    cumulative_lower: dict,
    radx_far: float,
    rminx_far: float,
    radx_near: float,
    rminx_near: float,
    triang: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Calculates radial and vertical distances for the geometry of section of shield
    below the midplane

    Parameters
    ----------
    cumulative_lower :
        Cumulative vertical thicknesses of components below the midplane.
    radx_far :
        Outboard radius of outer surface of shield.
    rminx_far :
        Inboard radius of outer surface of shield.
    radx_near :
        Outboard radius of inner surface of shield.
    rminx_near :
        Inboard radius of inner surface of shield.
    triang :
        Plasma triangularity.

    Returns
    -------
    :
        Tuple containing the R coordinates for the outboard,
        Z coordinates for the outboard,
        R coordinates for the inboard,
        Z coordinates for the inboard of the shield geometry below the midplane.
    """
    # Side furthest from plasma
    rs_lower_outboard, zs_lower_outboard = _shield_section_vertices(
        cumulative_lower["dz_shld_lower"], radx_far, rminx_far, triang
    )

    # Side nearest to plasma
    rs_lower_inboard, zs_lower_inboard = _shield_section_vertices(
        cumulative_lower["dz_divertor"], radx_near, rminx_near, triang
    )

    return rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard


def shield_geometry_double_null(
    cumulative_lower: dict,
    radx_far: float,
    rminx_far: float,
    radx_near: float,
    rminx_near: float,
    triang: float,
) -> ArbitraryGeometry:
    """Calculates radial and vertical distances for the geometry of shield in a double
    null configuration
    In a double null configuration, the geometry of the lower shield is reflected across
    the midplane to create the section of shield above the midplane

    Parameters
    ----------
    cumulative_lower :
        Cumulative vertical thicknesses of components below the midplane.
    radx_far :
        Outboard radius of outer surface of shield.
    rminx_far :
        Inboard radius of outer surface of shield.
    radx_near :
        Outboard radius of inner surface of shield.
    rminx_near :
        Inboard radius of inner surface of shield.
    triang :
        Plasma triangularity.

    Returns
    -------
    :
        Dataclass returning radial and vertical coordinates.
    """
    # Lower shield
    (rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard) = (
        shield_geometry_lower(
            cumulative_lower=cumulative_lower,
            radx_far=radx_far,
            radx_near=radx_near,
            rminx_far=rminx_far,
            rminx_near=rminx_near,
            triang=triang,
        )
    )

    # Upper shield
    rs, zs = _shield_double_null_geometry(
        rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard
    )

    return ArbitraryGeometry(rs=rs, zs=zs)
