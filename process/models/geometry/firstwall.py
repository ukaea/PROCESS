"""
Calculate radial and vertical coordinates for the geometry of the first wall
"""

import numpy as np

from process.models.geometry.parameterisations import ArbitraryGeometry
from process.models.geometry.utils import dh_vertices, dhgap_vertices


def _first_wall_upper_surfaces(
    radx_outer: float,
    rminx_outer: float,
    radx_inner: float,
    rminx_inner: float,
    triang: float,
    dz_fw_upper: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Calculates radial and vertical distances for the geometry of the upper first
    wall outer and inner surfaces

    Parameters
    ----------
    radx_outer:
        outboard radius of outer surface of first wall (m)
    rminx_outer:
        inboard radius of outer surface of first wall (m)
    radx_inner:
        outboard radius of inner surface of first wall (m)
    rminx_inner:
        inboard radius of inner surface of first wall (m)
    triang:
        plasma triangularity (dimensionless)
    dz_fw_upper:
        top first wall vertical thickness (m)

    Returns
    -------
    tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]
        ``(rs_upper_outboard, zs_upper_outboard, rs_upper_inboard,
        zs_upper_inboard)``: radial and vertical coordinates of the half thin
        D-sections of the upper first wall outer and inner surfaces, each a
        50-point ``float64`` array (m)
    """
    # Upper first wall: outer surface
    kapx = dz_fw_upper / rminx_outer
    rs_upper_outboard, zs_upper_outboard = dh_vertices(
        radx_outer, rminx_outer, triang, kapx
    )

    # Upper first wall: inner surface
    rs_upper_inboard, zs_upper_inboard = dh_vertices(
        radx_inner, rminx_inner, triang, kapx
    )

    return (rs_upper_outboard, zs_upper_outboard, rs_upper_inboard, zs_upper_inboard)


def _first_wall_single_null(
    rs_upper_outboard: np.ndarray,
    zs_upper_outboard: np.ndarray,
    rs_upper_inboard: np.ndarray,
    zs_upper_inboard: np.ndarray,
    triang: float,
    dz_divertor: float,
    dz_blkt_upper: float,
    c_blnkith: float,
    c_fwoth: float,
    dr_fw_inboard: float,
    dr_fw_outboard: float,
    tfwvt: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Calculates the closed radial and vertical coordinates of the single null
    first wall geometry

    Parameters
    ----------
    rs_upper_outboard:
        radial coordinates of the upper first wall outer surface (m)
    zs_upper_outboard:
        vertical coordinates of the upper first wall outer surface (m)
    rs_upper_inboard:
        radial coordinates of the upper first wall inner surface (m)
    zs_upper_inboard:
        vertical coordinates of the upper first wall inner surface (m)
    triang:
        plasma triangularity (dimensionless)
    dz_divertor:
        vertical gap of the lower divertor (m)
    dz_blkt_upper:
        top blanket vertical thickness (m)
    c_blnkith:
        inboard blanket vertical thickness (m)
    c_fwoth:
        outboard first wall vertical thickness (m)
    dr_fw_inboard:
        inboard first wall radial thickness (m)
    dr_fw_outboard:
        outboard first wall radial thickness (m)
    tfwvt:
        top first wall vertical thickness (m)

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        ``(rs, zs)``: radial and vertical coordinates of the closed single null
        first wall contour, each a 300-point ``float64`` array (m)
    """
    # Lower first wall
    top_point = dz_divertor + dz_blkt_upper
    (rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard) = (
        first_wall_geometry_lower(
            triang=triang,
            c_blnkith=c_blnkith,
            c_fwoth=c_fwoth,
            dr_fw_inboard=dr_fw_inboard,
            dr_fw_outboard=dr_fw_outboard,
            tfwvt=tfwvt,
            top_point=top_point,
        )
    )

    rs = np.concatenate([
        rs_upper_outboard,
        rs_lower_inboard,
        rs_upper_inboard[::-1],
        rs_lower_outboard[::-1],
    ])
    zs = np.concatenate([
        zs_upper_outboard,
        zs_lower_inboard,
        zs_upper_inboard[::-1],
        zs_lower_outboard[::-1],
    ])

    return rs, zs


def first_wall_geometry_lower(
    triang: float,
    c_blnkith: float,
    c_fwoth: float,
    dr_fw_inboard: float,
    dr_fw_outboard: float,
    tfwvt: float,
    top_point: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Calculates radial and vertical distances for the geometry of section of first wall
    below the midplane

    Parameters
    ----------
    triang:
        plasma triangularity
    c_blnkith:
        inboard blanket vertical thickness
    c_fwoth:
        outboard first wall vertical thickness
    dr_fw_inboard:
        inboard first wall radial thickness
    dr_fw_outboard:
        outboard first wall radial thickness
    tfwvt:
        top first wall vertical thickness
    top_point:
        top point for plotdhgap, equal to

    Returns
    -------
    :
        tuple containing the R coordinates for the outboard,
        Z coordinates for the outboard,
        R coordinates for the inboard,
        Z coordinates for the inboard of the first wall geometry below the midplane
    """
    # Lower first wall
    rs1, rs2, rs3, rs4, zs1, zs2, zs3, zs4 = dhgap_vertices(
        c_blnkith, c_fwoth, dr_fw_inboard, dr_fw_outboard, top_point, -tfwvt, triang
    )
    # outboard radial and vertical coordinates
    rs_lower_outboard = np.concatenate([rs1, rs2[::-1]])
    zs_lower_outboard = np.concatenate([zs1, zs2[::-1]])
    # inboard radial and vertical coordinates
    rs_lower_inboard = np.concatenate([rs3, rs4[::-1]])
    zs_lower_inboard = -np.concatenate([zs3, zs4[::-1]])

    return rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard


def _first_wall_double_null(
    dz_divertor: float,
    triang: float,
    dz_blkt_upper: float,
    c_blnkith: float,
    c_fwoth: float,
    dr_fw_inboard: float,
    dr_fw_outboard: float,
    tfwvt: float,
) -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Calculates radial and vertical distances for the geometry of first wall in a
    double null configuration

    In a double null configuration, the geometry of the lower first wall is
    reflected across the midplane to create the section of first wall above the
    midplane

    Parameters
    ----------
    dz_divertor:
        vertical gap of the lower divertor (m)
    triang:
        plasma triangularity (dimensionless)
    dz_blkt_upper:
        top blanket vertical thickness (m)
    c_blnkith:
        inboard blanket vertical thickness (m)
    c_fwoth:
        outboard first wall vertical thickness (m)
    dr_fw_inboard:
        inboard first wall radial thickness (m)
    dr_fw_outboard:
        outboard first wall radial thickness (m)
    tfwvt:
        top first wall vertical thickness (m)

    Returns
    -------
    tuple[list[np.ndarray], list[np.ndarray]]
        ``(rs, zs)``: each a list of two 200-point ``float64`` arrays (m),
        outboard then inboard radial and vertical coordinates
    """
    # Lower first wall
    top_point = dz_divertor + dz_blkt_upper
    (rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard) = (
        first_wall_geometry_lower(
            triang=triang,
            c_blnkith=c_blnkith,
            c_fwoth=c_fwoth,
            dr_fw_inboard=dr_fw_inboard,
            dr_fw_outboard=dr_fw_outboard,
            tfwvt=tfwvt,
            top_point=top_point,
        )
    )

    # Upper first wall
    top_point *= -1
    (rs_upper_outboard, zs_upper_outboard, rs_upper_inboard, zs_upper_inboard) = (
        first_wall_geometry_lower(
            triang=triang,
            c_blnkith=c_blnkith,
            c_fwoth=c_fwoth,
            dr_fw_inboard=dr_fw_inboard,
            dr_fw_outboard=dr_fw_outboard,
            tfwvt=tfwvt,
            top_point=top_point,
        )
    )

    rs_1 = np.concatenate([rs_upper_outboard, rs_lower_outboard[::-1]])
    rs_2 = np.concatenate([rs_upper_inboard, rs_lower_inboard[::-1]])
    zs_1 = np.concatenate([zs_upper_outboard, zs_lower_outboard[::-1]])
    zs_2 = np.concatenate([zs_upper_inboard, zs_lower_inboard[::-1]])
    rs = [rs_1, rs_2]
    zs = [zs_1, zs_2]

    return rs, zs


def first_wall_geometry_single_null(
    radx_outer: float,
    rminx_outer: float,
    radx_inner: float,
    rminx_inner: float,
    cumulative_upper: dict,
    triang: float,
    cumulative_lower: dict,
    dz_blkt_upper: float,
    c_blnkith: float,
    c_fwoth: float,
    dr_fw_inboard: float,
    dr_fw_outboard: float,
    tfwvt: float,
) -> ArbitraryGeometry:
    """Calculates radial and vertical distances for the geometry of first wall in a
    single null configuration

    Parameters
    ----------
    radx_outer:
        outboard radius of outer surface of first wall
    rminx_outer:
        inboard radius of outer surface of first wall
    radx_inner:
        outboard radius of inner surface of first wall
    rminx_inner:
        inboard radius of inner surface of first wall
    cumulative_upper:
        cumulative vertical thicknesses of components above the midplane
    triang:
        plasma triangularity
    cumulative_lower:
        cumulative vertical thicknesses of components below the midplane
    dz_blkt_upper:
        top blanket vertical thickness
    c_blnkith:
        inboard blanket vertical thickness
    c_fwoth:
        outboard first wall vertical thickness
    dr_fw_inboard:
        inboard first wall radial thickness
    dr_fw_outboard:
        outboard first wall radial thickness
    tfwvt:
        top first wall vertical thickness

    Returns
    -------
    ArbitraryGeometry
        dataclass returning radial and vertical coordinates
    """
    (rs_upper_outboard, zs_upper_outboard, rs_upper_inboard, zs_upper_inboard) = (
        _first_wall_upper_surfaces(
            radx_outer=radx_outer,
            rminx_outer=rminx_outer,
            radx_inner=radx_inner,
            rminx_inner=rminx_inner,
            triang=triang,
            dz_fw_upper=cumulative_upper["dz_fw_upper"],
        )
    )
    rs, zs = _first_wall_single_null(
        rs_upper_outboard=rs_upper_outboard,
        zs_upper_outboard=zs_upper_outboard,
        rs_upper_inboard=rs_upper_inboard,
        zs_upper_inboard=zs_upper_inboard,
        triang=triang,
        dz_divertor=cumulative_lower["dz_divertor"],
        dz_blkt_upper=dz_blkt_upper,
        c_blnkith=c_blnkith,
        c_fwoth=c_fwoth,
        dr_fw_inboard=dr_fw_inboard,
        dr_fw_outboard=dr_fw_outboard,
        tfwvt=tfwvt,
    )

    return ArbitraryGeometry(rs=rs, zs=zs)


def first_wall_geometry_double_null(
    cumulative_lower: dict,
    triang: float,
    dz_blkt_upper: float,
    c_blnkith: float,
    c_fwoth: float,
    dr_fw_inboard: float,
    dr_fw_outboard: float,
    tfwvt: float,
) -> ArbitraryGeometry:
    """Calculates radial and vertical distances for the geometry of first wall in a
    double null configuration
    In a double null configuration, the geometry of the lower first wall is reflected
    across the midplane to create the section of first wall above the midplane

    Parameters
    ----------
    cumulative_lower:
        cumulative vertical thicknesses of components below the midplane
    triang:
        plasma triangularity
    dz_blkt_upper:
        top blanket vertical thickness
    c_blnkith:
        inboard blanket vertical thickness
    c_fwoth:
        outboard first wall vertical thickness
    dr_fw_inboard:
        inboard first wall radial thickness
    dr_fw_outboard:
        outboard first wall radial thickness
    tfwvt:
        top first wall vertical thickness

    Returns
    -------
    ArbitraryGeometry
        dataclass returning radial and vertical coordinates
    """
    rs, zs = _first_wall_double_null(
        dz_divertor=cumulative_lower["dz_divertor"],
        triang=triang,
        dz_blkt_upper=dz_blkt_upper,
        c_blnkith=c_blnkith,
        c_fwoth=c_fwoth,
        dr_fw_inboard=dr_fw_inboard,
        dr_fw_outboard=dr_fw_outboard,
        tfwvt=tfwvt,
    )

    return ArbitraryGeometry(rs=rs, zs=zs)
