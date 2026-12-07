"""
Calculate radial and vertical coordinates for the geometry of the tf coils
"""

from process.models.geometry.parameterisations import RectangleGeometry
from process.models.geometry.utils import ellips_fill_vertices


def _rect_inboard_leg(
    x5: float, y5: float, y1: float, dr_tf_inboard: float, offset_in: float
) -> RectangleGeometry:
    """Build the inboard leg rectangle of a picture-frame tf coil.

    Parameters
    ----------
    x5 :
        Radial location of arc point 5 [m].
    y5 :
        Vertical location of arc point 5 [m].
    y1 :
        Vertical location of arc point 1 [m].
    dr_tf_inboard :
        Inboard tf coil thickness [m].
    offset_in :
        Increase of the geometry thickness on the inside [m].

    Returns
    -------
    :
        RectangleGeometry for the inboard part of the tf coil;
        offset_in is added to anchor_x
    """
    return RectangleGeometry(
        anchor_x=x5 - dr_tf_inboard + offset_in,
        anchor_z=y5 - dr_tf_inboard,
        width=dr_tf_inboard,
        height=(y1 - y5 + 2.0 * dr_tf_inboard),
    )


def _rect_outboard_leg(
    x4: float,
    y4: float,
    y2: float,
    dr_tf_inboard: float,
    dr_tf_outboard: float,
    offset_in: float,
) -> RectangleGeometry:
    """Build the outboard leg rectangle of a picture-frame tf coil.

    Parameters
    ----------
    x4 :
        Radial location of arc point 4 [m].
    y4 :
        Vertical location of arc point 4 [m].
    y2 :
        Vertical location of arc point 2 [m].
    dr_tf_inboard :
        Inboard tf coil thickness [m]; used for anchor_z and height
    dr_tf_outboard :
        Outboard tf coil thickness [m]; used for the width only.
    offset_in :
        Increase of the geometry thickness on the inside [m].

    Returns
    -------
    :
        RectangleGeometry for the outboard part of the tf coil;
        offset_in is subtracted from anchor_x. anchor_z and
        height use dr_tf_inboard, not dr_tf_outboard
        (baseline behaviour).
    """
    return RectangleGeometry(
        anchor_x=x4 - offset_in,
        anchor_z=y4 - dr_tf_inboard,
        width=dr_tf_outboard,
        height=(y2 - y4 + 2.0 * dr_tf_inboard),
    )


def _rect_lower_horizontal_leg(
    x5: float, x4: float, y5: float, dr_tf_inboard: float, offset_in: float
) -> RectangleGeometry:
    """Build the lower horizontal rectangle of a picture-frame tf coil.

    Parameters
    ----------
    x5 :
        Radial location of arc point 5 [m].
    x4 :
        Radial location of arc point 4 [m].
    y5 :
        Vertical location of arc point 5 [m].
    dr_tf_inboard :
        Inboard tf coil thickness [m].
    offset_in :
        Increase of the geometry thickness on the inside [m].

    Returns
    -------
    :
        RectangleGeometry for the lower horizontal part of the tf
        coil; offset_in is added to anchor_z
    """
    return RectangleGeometry(
        anchor_x=x5,
        anchor_z=y5 - dr_tf_inboard + offset_in,
        width=x4 - x5,
        height=dr_tf_inboard,
    )


def _rect_upper_horizontal_leg(
    x1: float, x2: float, y1: float, dr_tf_inboard: float, offset_in: float
) -> RectangleGeometry:
    """Build the upper horizontal rectangle of a picture-frame tf coil.

    Parameters
    ----------
    x1 :
        Radial location of arc point 1 [m].
    x2 :
        Radial location of arc point 2 [m].
    y1 :
        Vertical location of arc point 1 [m].
    dr_tf_inboard :
        Inboard tf coil thickness [m].
    offset_in :
        Increase of the geometry thickness on the inside [m].

    Returns
    -------
    :
        RectangleGeometry for the upper horizontal part of the tf
        coil; offset_in is subtracted from anchor_z
    """
    return RectangleGeometry(
        anchor_x=x1, anchor_z=y1 - offset_in, width=(x2 - x1), height=dr_tf_inboard
    )


def tfcoil_geometry_rectangular_shape(
    x1: float,
    x2: float,
    x4: float,
    x5: float,
    y1: float,
    y2: float,
    y4: float,
    y5: float,
    dr_tf_inboard: float,
    dr_tf_outboard: float,
    *,
    offset_in: float = 0.0,
) -> list[RectangleGeometry]:
    """Calculates rectangular geometries for tf coils in a picture frame/rectangular
    shape parametrization

    Parameters
    ----------
    x1 :
        Radial location of arc point 1.
    x2 :
        Radial location of arc point 2.
    x4 :
        Radial location of arc point 4.
    x5 :
        Radial location of arc point 5.
    y1 :
        Vertical location of arc point 1.
    y2 :
        Vertical location of arc point 2.
    y4 :
        Vertical location of arc point 4.
    y5 :
        Vertical location of arc point 5.
    dr_tf_inboard :
        Inboard tf coil thickness.
    offset_in :
        An increase in the thickness of the geometry on the inside.

    Returns
    -------
    :
        List of RectangleGeometry - dataclass returning rectangular geometry parameters.
    """
    # In this geometry, the tf coil is represented by 4 rectangular sections as follows:
    return [
        # rectangle representing the inboard part of the tf coil
        _rect_inboard_leg(x5, y5, y1, dr_tf_inboard, offset_in),
        # rectangle representing the outboard part of the tf coil
        _rect_outboard_leg(x4, y4, y2, dr_tf_inboard, dr_tf_outboard, offset_in),
        # rectangle representing the lower horizontal part of the tf coil
        _rect_lower_horizontal_leg(x5, x4, y5, dr_tf_inboard, offset_in),
        # rectangle representing the upper horizontal part of the tf coil
        _rect_upper_horizontal_leg(x1, x2, y1, dr_tf_inboard, offset_in),
    ]


def _d_shape_arc(
    a1: float,
    b1: float,
    dr_tf_inboard: float,
    x0: float,
    y0: float,
    ang1: float,
    ang2: float,
) -> list[tuple[float, float]]:
    """Fill one thickened elliptical arc of a D-shaped tf coil.

    Parameters
    ----------
    a1 :
        Inner horizontal semi-axis [m].
    b1 :
        Inner vertical semi-axis [m].
    dr_tf_inboard :
        Inboard tf coil thickness [m]; added to both semi-axes to form
        the outer ellipse.
    x0 :
        Radial location of the ellipse centre [m].
    y0 :
        Vertical location of the ellipse centre [m].
    ang1 :
        Polar angle at the start of the arc [rad].
    ang2 :
        Polar angle at the end of the arc [rad].

    Returns
    -------
    :
        101 (x, y) vertex pairs of np.float64 tuples from
        ellips_fill_vertices. A zero semi-axis propagates the numpy
        divide-by-zero RuntimeWarning from that helper.
    """
    a2 = a1 + dr_tf_inboard
    b2 = b1 + dr_tf_inboard
    return ellips_fill_vertices(
        a1=a1, a2=a2, b1=b1, b2=b2, x0=x0, y0=y0, ang1=ang1, ang2=ang2
    )


def _d_shape_vertical_leg(
    x5: float, y5: float, y1: float, dr_tf_inboard: float, offset_in: float
) -> RectangleGeometry:
    """Build the vertical leg rectangle of a D-shaped tf coil.

    Parameters
    ----------
    x5 :
        Radial location of arc point 5 [m].
    y5 :
        Vertical location of arc point 5 [m].
    y1 :
        Vertical location of arc point 1 [m].
    dr_tf_inboard :
        Inboard tf coil thickness [m].
    offset_in :
        Increase of the geometry thickness on the inside [m].

    Returns
    -------
    :
        RectangleGeometry for the inboard vertical leg; anchor_x
        ignores offset_in (baseline behaviour), which is added to the
        width only.
    """
    return RectangleGeometry(
        anchor_x=x5 - dr_tf_inboard,
        anchor_z=y5,
        width=dr_tf_inboard + offset_in,
        height=(y1 - y5),
    )


def tfcoil_geometry_d_shape(
    x1: float,
    x2: float,
    x3: float,
    x4: float,
    x5: float,
    y1: float,
    y2: float,
    y4: float,
    y5: float,
    dr_tf_inboard: float,
    rtangle: float,
    rtangle2: float,
    *,
    offset_in: float = 0.0,
) -> tuple[list[RectangleGeometry], list[list[tuple[float, float]]]]:
    """Calculates radial and vertical distances for the geometry of the tf coils in a
    D-shape parametrization

    Parameters
    ----------
    x1 :
        Radial location of arc point 1.
    x2 :
        Radial location of arc point 2.
    x3 :
        Radial location of arc point 3.
    x4 :
        Radial location of arc point 4.
    x5 :
        Radial location of arc point 5.
    y1 :
        Vertical location of arc point 1.
    y2 :
        Vertical location of arc point 2.
    y4 :
        Vertical location of arc point 4.
    y5 :
        Vertical location of arc point 5.
    dr_tf_inboard :
        Inboard tf coil thickness.
    rtangle :
        Angle used in tf coil parametrization.
    rtangle2 :
        Angle used in tf coil parametrization.
    offset_in :
        An increase in the thickness of the geometry on the inside.

    Returns
    -------
    :
        Radial and vertical coordinates for tf coils.
    """
    return_rects = []
    return_verts = []
    # Inboard upper arc
    x0 = x2
    y0 = y1
    a1 = x2 - x1 - offset_in
    b1 = y2 - y1 - offset_in
    verts1 = _d_shape_arc(a1, b1, dr_tf_inboard, x0, y0, rtangle, rtangle2)
    # Outboard upper arc
    x0 = x2
    y0 = 0
    a1 = x3 - x2 - offset_in
    b1 = y2 - offset_in
    verts2 = _d_shape_arc(a1, b1, dr_tf_inboard, x0, y0, 0, rtangle)
    # Inboard lower arc
    x0 = x4
    y0 = y5
    a1 = x4 - x5 - offset_in
    b1 = y5 - y4 - offset_in
    verts3 = _d_shape_arc(a1, b1, dr_tf_inboard, x0, y0, -rtangle, -1 * rtangle2)
    # Outboard lower arc
    x0 = x4
    y0 = 0
    a1 = x3 - x2 - offset_in
    b1 = -y4 - offset_in
    verts4 = _d_shape_arc(a1, b1, dr_tf_inboard, x0, y0, 0, -rtangle)
    # Vertical leg
    return_rects.append(_d_shape_vertical_leg(x5, y5, y1, dr_tf_inboard, offset_in))
    return_verts = [verts1, verts2, verts3, verts4]

    return return_rects, return_verts
