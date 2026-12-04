"""
Calculate radial and vertical coordinates for the geometry of the vacuum vessel
"""

import numpy as np

from process.models.geometry.parameterisations import ArbitraryGeometry
from process.models.geometry.utils import dh_vertices


def _vv_outboard_geometry(
    radx_outer: float, rminx_outer: float, triang: float, cumulative: float
) -> tuple[np.ndarray, np.ndarray]:
    """Radial and vertical coordinates of an outboard half D-section of the vacuum
    vessel

    The outboard section (side furthest from the plasma), above or below the
    midplane, from the cumulative vertical thickness of the components on that
    side.

    Parameters
    ----------
    radx_outer:
        outboard radius of outer surface of vacuum vessel
    rminx_outer:
        inboard radius of outer surface of vacuum vessel
    triang:
        plasma triangularity
    cumulative:
        cumulative vertical thickness build value for the section
        (``dz_vv_upper`` or ``dz_vv_lower``)

    Returns
    -------
    :
        tuple containing the radial and vertical coordinates (50 points each,
        float64) of the half D-section
    """
    kapx = cumulative / rminx_outer
    return dh_vertices(radx_outer, rminx_outer, triang, kapx)


def _vv_upper_inboard_geometry(
    radx_inner: float,
    rminx_inner: float,
    triang: float,
    cumulative_upper: float,
    upper: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Radial and vertical coordinates of the inboard upper half D-section of the
    vacuum vessel

    The inboard section (side nearest to the plasma) above the midplane, from the
    cumulative vertical thickness minus the vacuum vessel thickness.

    Parameters
    ----------
    radx_inner:
        outboard radius of inner surface of vacuum vessel
    rminx_inner:
        inboard radius of inner surface of vacuum vessel
    triang:
        plasma triangularity
    cumulative_upper:
        cumulative vertical thickness above the midplane (``dz_vv_upper``)
    upper:
        vertical thickness of the vacuum vessel above the midplane

    Returns
    -------
    :
        tuple containing the radial and vertical coordinates (50 points each,
        float64) of the half D-section
    """
    kapx = (float(cumulative_upper) - float(upper)) / rminx_inner
    return dh_vertices(radx_inner, rminx_inner, triang, kapx)


def _vv_lower_inboard_geometry(
    radx_inner: float,
    rminx_inner: float,
    triang: float,
    cumulative_lower: float,
    lower: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Radial and vertical coordinates of the inboard lower half D-section of the
    vacuum vessel

    The inboard section (side nearest to the plasma) below the midplane, from the
    cumulative vertical thickness plus the vacuum vessel thickness.

    Parameters
    ----------
    radx_inner:
        outboard radius of inner surface of vacuum vessel
    rminx_inner:
        inboard radius of inner surface of vacuum vessel
    triang:
        plasma triangularity
    cumulative_lower:
        cumulative vertical thickness below the midplane (``dz_vv_lower``)
    lower:
        vertical thickness of the vacuum vessel below the midplane

    Returns
    -------
    :
        tuple containing the radial and vertical coordinates (50 points each,
        float64) of the half D-section
    """
    kapx = (float(cumulative_lower) + float(lower)) / rminx_inner
    return dh_vertices(radx_inner, rminx_inner, triang, kapx)


def _vv_single_null_assembly(
    rs_blocks: tuple[np.ndarray, ...], zs_blocks: tuple[np.ndarray, ...]
) -> tuple[np.ndarray, np.ndarray]:
    """Assemble the single-null vacuum vessel cross-section

    Concatenates the four half D-sections (lower inboard, reversed lower outboard,
    upper outboard, reversed upper inboard) into the full closed boundary.

    Parameters
    ----------
    rs_blocks:
        radial coordinates (50 points each, float64) of the four half D-sections,
        in the order (lower inboard, lower outboard, upper outboard,
        upper inboard)
    zs_blocks:
        vertical coordinates (50 points each, float64) of the four half D-sections,
        in the same order

    Returns
    -------
    :
        tuple containing the radial and vertical coordinates (200 points each,
        float64) of the single-null vacuum vessel geometry
    """
    (rs_lower_inboard, rs_lower_outboard, rs_upper_outboard, rs_upper_inboard) = (
        rs_blocks
    )
    (zs_lower_inboard, zs_lower_outboard, zs_upper_outboard, zs_upper_inboard) = (
        zs_blocks
    )
    rs = np.concatenate([
        rs_lower_inboard,
        rs_lower_outboard[::-1],
        rs_upper_outboard,
        rs_upper_inboard[::-1],
    ])
    zs = np.concatenate([
        zs_lower_inboard,
        zs_lower_outboard[::-1],
        zs_upper_outboard,
        zs_upper_inboard[::-1],
    ])
    return rs, zs


def _vv_double_null_assembly(
    rs_lower_outboard: np.ndarray,
    rs_lower_inboard: np.ndarray,
    zs_lower_outboard: np.ndarray,
    zs_lower_inboard: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Assemble the double-null vacuum vessel cross-section

    In a double null configuration, the geometry of the lower vacuum vessel is
    reflected across the midplane to create the section of vacuum vessel above
    the midplane.

    Parameters
    ----------
    rs_lower_outboard:
        radial coordinates of the lower outboard half D-section (50 points, float64)
    rs_lower_inboard:
        radial coordinates of the lower inboard half D-section (50 points, float64)
    zs_lower_outboard:
        vertical coordinates of the lower outboard half D-section (50 points, float64)
    zs_lower_inboard:
        vertical coordinates of the lower inboard half D-section (50 points, float64)

    Returns
    -------
    :
        tuple containing the radial and vertical coordinates (200 points each,
        float64) of the double-null vacuum vessel geometry
    """
    rs_lower = np.concatenate([rs_lower_outboard, rs_lower_inboard[::-1]])
    zs_lower = np.concatenate([zs_lower_outboard, zs_lower_inboard[::-1]])

    # Upper vacuum vessel
    rs_upper = rs_lower
    zs_upper = -1 * zs_lower

    rs = np.concatenate([rs_lower[::-1], rs_upper])
    zs = np.concatenate([zs_lower[::-1], zs_upper])
    return rs, zs


def vacuum_vessel_geometry_single_null(
    cumulative_upper: dict,
    upper: dict,
    triang: float,
    radx_outer: float,
    rminx_outer: float,
    radx_inner: float,
    rminx_inner: float,
    cumulative_lower: dict,
    lower: dict,
) -> ArbitraryGeometry:
    """Calculates radial and vertical distances for the geometry of the vacuum vessel in
    a single null configuration

    Parameters
    ----------
    cumulative_upper:
        cumulative vertical thicknesses of components above the midplane
    upper:
        vertical thicknesses of components above the midplane
    triang:
        plasma triangularity
    radx_outer:
        outboard radius of outer surface of vacuum vessel
    rminx_outer:
        inboard radius of outer surface of vacuum vessel
    radx_inner:
        outboard radius of inner surface of vacuum vessel
    rminx_inner:
        inboard radius of inner surface of vacuum vessel
    cumulative_lower:
        cumulative vertical thicknesses of components below the midplane
    lower:
        vertical thicknesses of components below the midplane

    Returns
    -------
    ArbitraryGeometry
        dataclass returning radial and vertical coordinates
    """
    # Upper vacuum vessel
    rs_upper_outboard, zs_upper_outboard = _vv_outboard_geometry(
        radx_outer, rminx_outer, triang, cumulative_upper["dz_vv_upper"]
    )

    rs_upper_inboard, zs_upper_inboard = _vv_upper_inboard_geometry(
        radx_inner,
        rminx_inner,
        triang,
        cumulative_upper["dz_vv_upper"],
        upper["dz_vv_upper"],
    )

    # Lower vacuum vessel
    (rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard) = (
        vacuum_vessel_geometry_lower(
            cumulative_lower=cumulative_lower,
            lower=lower,
            radx_inner=radx_inner,
            radx_outer=radx_outer,
            rminx_inner=rminx_inner,
            rminx_outer=rminx_outer,
            triang=triang,
        )
    )

    rs_blocks = (
        rs_lower_inboard,
        rs_lower_outboard,
        rs_upper_outboard,
        rs_upper_inboard,
    )
    zs_blocks = (
        zs_lower_inboard,
        zs_lower_outboard,
        zs_upper_outboard,
        zs_upper_inboard,
    )
    rs, zs = _vv_single_null_assembly(rs_blocks, zs_blocks)
    return ArbitraryGeometry(rs=rs, zs=zs)


def vacuum_vessel_geometry_lower(
    cumulative_lower: dict,
    lower: dict,
    triang: float,
    radx_outer: float,
    rminx_outer: float,
    radx_inner: float,
    rminx_inner: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Calculates radial and vertical distances for the geometry of section of
    vacuum vessel below the midplane

    Parameters
    ----------
    cumulative_lower:
        cumulative vertical thicknesses of components below the midplane
    lower:
        vertical thicknesses of components below the midplane
    triang:
        plasma triangularity
    radx_outer:
        outboard radius of outer surface of vacuum vessel
    rminx_outer:
        inboard radius of outer surface of vacuum vessel
    radx_inner:
        outboard radius of inner surface of vacuum vessel
    rminx_inner:
        inboard radius of inner surface of vacuum vessel

    Returns
    -------
    :
        tuple containing the R coordinates for the outboard,
        Z coordinates for the outboard,
        R coordinates for the inboard,
        Z coordinates for the inboard of the vacuum vessel geometry below the midplane
    """
    rs_lower_outboard, zs_lower_outboard = _vv_outboard_geometry(
        radx_outer, rminx_outer, triang, cumulative_lower["dz_vv_lower"]
    )

    rs_lower_inboard, zs_lower_inboard = _vv_lower_inboard_geometry(
        radx_inner,
        rminx_inner,
        triang,
        cumulative_lower["dz_vv_lower"],
        lower["dz_vv_lower"],
    )

    return rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard


def vacuum_vessel_geometry_double_null(
    cumulative_lower: dict,
    lower: dict,
    triang: float,
    radx_outer: float,
    rminx_outer: float,
    radx_inner: float,
    rminx_inner: float,
) -> ArbitraryGeometry:
    """Calculates radial and vertical distances for the geometry of vacuum vessel in a
    double null configuration
    In a double null configuration, the geometry of the lower vacuum vessel is reflected
    across the midplane to create the section of vacuum vessel above the midplane

    Parameters
    ----------
    cumulative_lower:
        cumulative vertical thicknesses of components below the midplane
    lower:
        vertical thicknesses of components below the midplane
    triang:
        plasma triangularity
    radx_outer:
        outboard radius of outer surface of vacuum vessel
    rminx_outer:
        inboard radius of outer surface of vacuum vessel
    radx_inner:
        outboard radius of inner surface of vacuum vessel
    rminx_inner:
        inboard radius of inner surface of vacuum vessel

    Returns
    -------
    ArbitraryGeometry
        dataclass returning radial and vertical coordinates
    """
    # Lower vacuum vessel
    (rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard) = (
        vacuum_vessel_geometry_lower(
            cumulative_lower=cumulative_lower,
            lower=lower,
            radx_inner=radx_inner,
            radx_outer=radx_outer,
            rminx_inner=rminx_inner,
            rminx_outer=rminx_outer,
            triang=triang,
        )
    )
    rs, zs = _vv_double_null_assembly(
        rs_lower_outboard, rs_lower_inboard, zs_lower_outboard, zs_lower_inboard
    )
    return ArbitraryGeometry(rs=rs, zs=zs)
