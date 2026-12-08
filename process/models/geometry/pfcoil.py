"""
Calculate radial and vertical coordinates for the geometry of the pf coils and
central coil
"""

import numpy as np

from process.models.geometry.parameterisations import RectangleGeometry


def _pf_coil_outline(
    r: float, z: float, dr: float, dz: float
) -> tuple[list[float], list[float]]:
    """Calculate the closed rectangular outline of one PF coil.

    Parameters
    ----------
    r :
        Radius of the pf coil [m].
    z :
        Vertical position of the pf coil [m].
    dr :
        Radial thickness of the pf coil [m].
    dz :
        Vertical thickness of the pf coil [m].

    Returns
    -------
    :
        Tuple (r_row, z_row) of the five outline points in order
        ([r_1, r_1, r_2, r_2, r_1], [z_1, z_2, z_2, z_1, z_1]),
        each a fresh list of Python floats. Negative thicknesses are
        neither sorted nor absolute-valued, so the outline may be
        reversed.
    """
    r_1 = float(r) - 0.5 * float(dr)
    z_1 = float(z) - 0.5 * float(dz)
    z_2 = float(z) + 0.5 * float(dz)
    r_2 = float(r) + 0.5 * float(dr)
    return [r_1, r_1, r_2, r_2, r_1], [z_1, z_2, z_2, z_1, z_1]


def _central_coil_geometry(
    dr_cs_bore: float, dr_cs: float, ohdz: float
) -> RectangleGeometry:
    """Build the central solenoid's rectangular cross-section centred at z = 0.

    Parameters
    ----------
    dr_cs_bore :
        Central solenoid inboard radius [m]; passed through unchanged.
    dr_cs :
        Central solenoid thickness [m]; passed through unchanged.
    ohdz :
        Central solenoid vertical thickness [m]; passed through
        unchanged and only divided by 2, not float()-coerced.

    Returns
    -------
    :
        RectangleGeometry anchored at (dr_cs_bore, -ohdz / 2)
    """
    return RectangleGeometry(
        anchor_x=dr_cs_bore, anchor_z=(-ohdz / 2), width=dr_cs, height=ohdz
    )


def pfcoil_geometry(
    coils_r: list[float],
    coils_z: list[float],
    coils_dr: list[float],
    coils_dz: list[float],
    dr_cs_bore: float,
    dr_cs: float,
    ohdz: float,
) -> tuple[np.ndarray, np.ndarray, RectangleGeometry]:
    """Calculates radial and vertical distances for the geometry of the pf coils and
    central coil

    Parameters
    ----------
    coils_r :
        List of pf coil radii.
    coils_z :
        List of pf coil vertical positions.
    coils_dr :
        List of pf coil radial thicknesses.
    coils_dz :
        List of pf coil vertical thicknesses.
    dr_cs_bore :
        Central solenoid inboard radius.
    dr_cs :
        Central solenoid thickness.
    ohdz :
        Central solenoid vertical thickness.

    Returns
    -------
    :
        Tuple containing radial and vertical coordinates for pf coils, and dataclass
        returning coordinates representing a rectangular geometry
        used to plot the central coil.
    """
    r_points = []
    z_points = []
    for i in range(len(coils_r)):
        # Resolve the coil operands in the baseline's evaluation order so a
        # short list or non-coercible value fails at the same point.
        r_i = coils_r[i]
        dr_i = coils_dr[i]
        z_i = coils_z[i]
        dz_i = coils_dz[i]
        r_row, z_row = _pf_coil_outline(r_i, z_i, dr_i, dz_i)
        r_points.append(r_row)
        z_points.append(z_row)

    central_coil = _central_coil_geometry(dr_cs_bore, dr_cs, ohdz)

    return r_points, z_points, central_coil
