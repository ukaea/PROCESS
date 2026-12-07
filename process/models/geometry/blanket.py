"""
Calculate radial and vertical coordinates for the geometry of the blanket
"""

import numpy as np

from process.models.geometry.parameterisations import ArbitraryGeometry
from process.models.geometry.utils import (
    assemble_gapped_double_null_outlines,
    assemble_gapped_single_null_outline,
    dh_vertices,
    gapped_half_sections,
)


def blanket_geometry_single_null(
    radx_outer: float,
    rminx_outer: float,
    radx_inner: float,
    rminx_inner: float,
    cumulative_upper: dict,
    triang: float,
    cumulative_lower: dict,
    dz_blkt_upper: float,
    c_shldith: float,
    c_blnkoth: float,
    dr_blkt_inboard: float,
    dr_blkt_outboard: float,
) -> ArbitraryGeometry:
    """Calculates radial and vertical distances for the geometry of the blanket in a
    single null configuration

    Parameters
    ----------
    radx_outer :
        Outboard radius of outer surface of blanket.
    rminx_outer :
        Inboard radius of outer surface of blanket.
    radx_inner :
        Outboard radius of inner surface of blanket.
    rminx_inner :
        Inboard radius of inner surface of blanket.
    cumulative_upper :
        Cumulative vertical thicknesses of components above the midplane.
    triang :
        Plasma triangularity.
    cumulative_lower :
        Cumulative vertical thicknesses of components below the midplane.
    dz_blkt_upper :
        Top blanket vertical thickness.
    c_shldith :
        Inboard shield thickness.
    c_blnkoth :
        Outboard blanket radial thickness.
    dr_blkt_inboard :
        Inboard blanket radial thickness.
    dr_blkt_outboard :
        Outboard blanket radial thickness.

    Returns
    -------
    ArbitraryGeometry
        Dataclass returning radial and vertical coordinates.
    """
    # Upper blanket outer surface
    kapx = cumulative_upper["dz_blkt_upper"] / rminx_outer
    rs_upper_outboard, zs_upper_outboard = dh_vertices(
        radx_outer, rminx_outer, triang, kapx
    )

    # Upper blanket inner surface
    kapx = cumulative_upper["dz_fw_upper"] / rminx_inner
    rs_upper_inboard, zs_upper_inboard = dh_vertices(
        radx_inner, rminx_inner, triang, kapx
    )

    # Lower blanket
    divgap = cumulative_lower["dz_divertor"]

    (rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard) = (
        blanket_geometry_lower(
            triang=triang,
            dz_blkt_upper=dz_blkt_upper,
            c_shldith=c_shldith,
            c_blnkoth=c_blnkoth,
            dr_blkt_inboard=dr_blkt_inboard,
            dr_blkt_outboard=dr_blkt_outboard,
            divgap=divgap,
        )
    )

    rs, zs = assemble_gapped_single_null_outline(
        (rs_upper_outboard, rs_lower_inboard, rs_upper_inboard, rs_lower_outboard),
        (zs_upper_outboard, zs_lower_inboard, zs_upper_inboard, zs_lower_outboard),
    )

    return ArbitraryGeometry(rs=rs, zs=zs)


def blanket_geometry_lower(
    triang: float,
    dz_blkt_upper: float,
    c_shldith: float,
    c_blnkoth: float,
    dr_blkt_inboard: float,
    dr_blkt_outboard: float,
    divgap: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Calculates radial and vertical distances for the geometry of section of blanket
    below the midplane

    Parameters
    ----------
    triang :
        Plasma triangularity.
    dz_blkt_upper :
        Top blanket vertical thickness.
    c_shldith :
        Inboard shield thickness.
    c_blnkoth :
        Outboard blanket radial thickness.
    dr_blkt_inboard :
        Inboard blanket radial thickness.
    dr_blkt_outboard :
        Outboard blanket radial thickness.
    divgap :
        Divertor structure vertical thickness.

    Returns
    -------
    :
        Tuple containing the R coordinates for the outboard,
        Z coordinates for the outboard,
        R coordinates for the inboard,
        Z coordinates for the inboard of the blanket geometry below the midplane.
    """
    # Lower blanket
    return gapped_half_sections(
        c_shldith,
        c_blnkoth,
        dr_blkt_inboard,
        dr_blkt_outboard,
        divgap,
        -dz_blkt_upper,
        triang,
    )


def blanket_geometry_double_null(
    cumulative_lower: dict,
    triang: float,
    dz_blkt_upper: float,
    c_shldith: float,
    c_blnkoth: float,
    dr_blkt_inboard: float,
    dr_blkt_outboard: float,
) -> ArbitraryGeometry:
    """Calculates radial and vertical distances for the geometry of blanket in a double
    null configuration
    In a double null configuration, the geometry of the lower blanket is reflected across
    the midplane to create the section of blanket above the midplane

    Parameters
    ----------
    cumulative_lower :
        Cumulative vertical thicknesses of components below the midplane.
    triang :
        Plasma triangularity.
    dz_blkt_upper :
        Top blanket vertical thickness.
    c_shldith :
        Inboard shield thickness.
    c_blnkoth :
        Outboard blanket radial thickness.
    dr_blkt_inboard :
        Inboard blanket radial thickness.
    dr_blkt_outboard :
        Outboard blanket radial thickness.

    Returns
    -------
    ArbitraryGeometry
        Dataclass returning radial and vertical coordinates.
    """
    # Lower blanket
    divgap = cumulative_lower["dz_divertor"]

    (rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard) = (
        blanket_geometry_lower(
            triang=triang,
            dz_blkt_upper=dz_blkt_upper,
            c_shldith=c_shldith,
            c_blnkoth=c_blnkoth,
            dr_blkt_inboard=dr_blkt_inboard,
            dr_blkt_outboard=dr_blkt_outboard,
            divgap=divgap,
        )
    )

    # Upper blanket
    divgap *= -1

    (rs_upper_outboard, zs_upper_outboard, rs_upper_inboard, zs_upper_inboard) = (
        blanket_geometry_lower(
            triang=triang,
            dz_blkt_upper=dz_blkt_upper,
            c_shldith=c_shldith,
            c_blnkoth=c_blnkoth,
            dr_blkt_inboard=dr_blkt_inboard,
            dr_blkt_outboard=dr_blkt_outboard,
            divgap=divgap,
        )
    )
    rs, zs = assemble_gapped_double_null_outlines(
        (rs_upper_outboard, zs_upper_outboard, rs_upper_inboard, zs_upper_inboard),
        (rs_lower_outboard, zs_lower_outboard, rs_lower_inboard, zs_lower_inboard),
    )

    return ArbitraryGeometry(rs=rs, zs=zs)
