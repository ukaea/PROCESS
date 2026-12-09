"""
Module to hold plotting functions, used in plot_summary, which are common to multiple
reactor components
"""

import numpy as np


def assemble_four_arc_outline(
    rs_blocks: tuple[np.ndarray, ...], zs_blocks: tuple[np.ndarray, ...]
) -> tuple[np.ndarray, np.ndarray]:
    """Join four poloidal arcs into fresh radial and vertical outlines [m].

    Each tuple contains one-dimensional arrays in lower inboard, lower outboard,
    upper outboard, upper inboard order. Reverse the second and fourth arcs so
    the vertices follow the boundary. Keep both endpoints of each arc.
    """
    rs_li, rs_lo, rs_uo, rs_ui = rs_blocks
    zs_li, zs_lo, zs_uo, zs_ui = zs_blocks
    rs = np.concatenate([rs_li, rs_lo[::-1], rs_uo, rs_ui[::-1]])
    zs = np.concatenate([zs_li, zs_lo[::-1], zs_uo, zs_ui[::-1]])
    return rs, zs


def reflect_lower_two_arc_outline(
    rs_lower_outboard: np.ndarray,
    zs_lower_outboard: np.ndarray,
    rs_lower_inboard: np.ndarray,
    zs_lower_inboard: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Assemble a closed poloidal outline from two lower arcs [m].

    Join the one-dimensional outboard arc to the reversed inboard arc. Return
    fresh arrays traversing that lower outline in reverse, followed by its
    reflection across the midplane in forward order.
    """
    rs_lower = np.concatenate([rs_lower_outboard, rs_lower_inboard[::-1]])
    zs_lower = np.concatenate([zs_lower_outboard, zs_lower_inboard[::-1]])
    zs_upper = -1 * zs_lower
    rs = np.concatenate([rs_lower[::-1], rs_lower])
    zs = np.concatenate([zs_lower[::-1], zs_upper])
    return rs, zs


def dh_vertices(
    r0: float, a: float, triang: float, kap: float
) -> tuple[np.ndarray, np.ndarray]:
    """Returns the radial and vertical coordinates which, when plotted, plots half a
    thin D-section, centred on z = 0

    Parameters
    ----------
    r0 :
        Major radius of centre.
    a :
        Horizontal radius.
    triang :
        Plasma triangularity.
    kap :
        Plasma elongation.

    Returns
    -------
    :
        Tuple containing radial and vertical coordinates which, when plotted,
        plots a half thin D-section with a gap.
    """
    angs = np.linspace(0, np.pi, 50, endpoint=True)
    rs = r0 + a * np.cos(angs + triang * np.sin(1.0 * angs))
    zs = kap * a * np.sin(angs)
    return rs, zs


def dhgap_vertices(
    inpt: float,
    outpt: float,
    inthk: float,
    outthk: float,
    toppt: float,
    topthk: float,
    triang: float,
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
]:
    """Returns the radial and vertical coordinates which, when plotted,
    plots a half thick D-section with a gap

    Parameters
    ----------
    inpt :
        Inner point.
    outpt :
        Outer point.
    inthk :
        Inner thickness.
    outthk :
        Outer thickness.
    toppt :
        Top point.
    topthk :
        Top thickness.
    triang :
        Plasma triangularity.

    Returns
    -------
    :
        Tuple containing radial and vertical coordinates which, when plotted,
        plots a half thick D-section with a gap.
    """
    arc = np.pi / 4.0
    r01 = (inpt + outpt) / 2.0
    r02 = (inpt + inthk + outpt - outthk) / 2.0
    a1 = r01 - inpt
    a2 = r02 - inpt - inthk
    kap1 = toppt / a1
    kap2 = (toppt - topthk) / a2
    angs = np.linspace(0.0, (np.pi / 2.0) - arc / 2.0, 50, endpoint=True)
    rs1 = r01 + a1 * np.cos(angs + triang * np.sin(angs))
    zs1 = kap1 * a1 * np.sin(angs)
    rs2 = r02 + a2 * np.cos(angs + triang * np.sin(angs))
    zs2 = kap2 * a2 * np.sin(angs)
    angs = np.linspace(np.pi, np.pi + ((np.pi / 2.0) - arc), 50, endpoint=True)
    rs3 = r01 + a1 * np.cos(angs + triang * np.sin(angs))
    zs3 = kap1 * a1 * np.sin(angs)
    rs4 = r02 + a2 * np.cos(angs + triang * np.sin(angs))
    zs4 = kap2 * a2 * np.sin(angs)

    return rs1, rs2, rs3, rs4, zs1, zs2, zs3, zs4


def gapped_half_sections(
    inpt: float,
    outpt: float,
    inthk: float,
    outthk: float,
    toppt: float,
    topthk: float,
    triang: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Join the gapped D-section arcs; return R and Z outboard, then inboard.

    Use the same dimensions as dhgap_vertices. Reverse each inner arc to
    join it to its outer arc, then flip the joined inboard Z coordinates.
    """
    rs1, rs2, rs3, rs4, zs1, zs2, zs3, zs4 = dhgap_vertices(
        inpt, outpt, inthk, outthk, toppt, topthk, triang
    )
    return (
        np.concatenate([rs1, rs2[::-1]]),
        np.concatenate([zs1, zs2[::-1]]),
        np.concatenate([rs3, rs4[::-1]]),
        -np.concatenate([zs3, zs4[::-1]]),
    )


def assemble_gapped_single_null_outline(
    rs_blocks: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    zs_blocks: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    """Join upper outboard, lower inboard, upper inboard, and lower outboard.

    Pass the arc blocks in that order for R and Z, in metres. Reverse the
    final two blocks, unlike the ungapped four-arc outline.
    """
    rs_uo, rs_li, rs_ui, rs_lo = rs_blocks
    zs_uo, zs_li, zs_ui, zs_lo = zs_blocks
    return (
        np.concatenate([rs_uo, rs_li, rs_ui[::-1], rs_lo[::-1]]),
        np.concatenate([zs_uo, zs_li, zs_ui[::-1], zs_lo[::-1]]),
    )


def assemble_gapped_double_null_outlines(
    upper: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    lower: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
) -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Join each upper section to its reversed lower section.

    Each argument contains R and Z outboard, then R and Z inboard, in metres.
    Return the R and Z lists, each with outboard then inboard outlines.
    """
    rs_uo, zs_uo, rs_ui, zs_ui = upper
    rs_lo, zs_lo, rs_li, zs_li = lower
    rs_outboard = np.concatenate([rs_uo, rs_lo[::-1]])
    rs_inboard = np.concatenate([rs_ui, rs_li[::-1]])
    zs_outboard = np.concatenate([zs_uo, zs_lo[::-1]])
    zs_inboard = np.concatenate([zs_ui, zs_li[::-1]])
    return [rs_outboard, rs_inboard], [zs_outboard, zs_inboard]


def ellips_fill_vertices(
    a1: float = 0,
    a2: float = 0,
    b1: float = 0,
    b2: float = 0,
    x0: float = 0,
    y0: float = 0,
    ang1: float = 0,
    ang2: float = np.pi / 2,
) -> list[tuple[float, float]]:
    """Returns the vertices of a shape which, when filled, fills the space between
    two concentric ellipse sectors

    Parameters
    ----------
    a1 :
        Horizontal radius to be filled, defaults to 0.
    a2 :
        Horizontal radius to be filled, defaults to 0.
    b1 :
        Vertical radius to be filled, defaults to 0.
    b2 :
        Vertical radius to be filled, defaults to 0.
    x0 :
        x coordinate of centre of ellipses, defaults to 0.
    y0 :
        y coordinate of centre of ellipses, defaults to 0.
    ang1 :
        Polar angle at start, defaults to 0.
    ang2 :
        Polar angle at end, defaults to np.pi/2.

    Returns
    -------
    :
        List containing (R,Z) coordinates which, when plotted,
        fill space between ellipses.
    """
    angs = np.linspace(ang1, ang2, endpoint=True)
    r1 = ((np.cos(angs) / a1) ** 2 + (np.sin(angs) / b1) ** 2) ** (-0.5)
    xs1 = r1 * np.cos(angs) + x0
    ys1 = r1 * np.sin(angs) + y0
    angs = np.linspace(ang2, ang1, endpoint=True)
    r2 = ((np.cos(angs) / a2) ** 2 + (np.sin(angs) / b2) ** 2) ** (-0.5)
    xs2 = r2 * np.cos(angs) + x0
    ys2 = r2 * np.sin(angs) + y0
    verts = list(zip(xs1, ys1, strict=False))
    verts.extend(list(zip(xs2, ys2, strict=False)))
    endpoint = verts[-1:]
    verts.extend(endpoint)

    return verts
