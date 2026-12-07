"""Module to call the stellarator divertor model."""

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.data_structure.base import DataStructure


def sound_speed(t_scrape: float, m_fuel_amu: float) -> float:
    """Sound speed of the scrape-off particles.

    Parameters
    ----------
    t_scrape :
        Divertor plasma temperature [eV].
    m_fuel_amu :
        Fuel particle mass [amu].

    Returns
    -------
    c_s :
        Sound speed of particles [m/s].
    """
    # Scrape-off temperature in Joules

    e = t_scrape * constants.ELECTRON_CHARGE

    # Sound speed of particles (m/s)

    return np.sqrt(e / (m_fuel_amu * constants.UMASS))


def island_width(bmn: float, r: float, shear: float, n_res: float) -> float:
    """Island size.

    Parameters
    ----------
    bmn :
        Relative radial field perturbation.
    r :
        Major radius [m].
    shear :
        Magnetic shear [/m].
    n_res :
        Toroidal resonance number.

    Returns
    -------
    w_r :
        Island size [m].
    """
    # Island size (m)

    return 4.0e0 * np.sqrt(bmn * r / (shear * n_res))


def x_point_to_plate_distance(f_w: float, w_r: float) -> float:
    """Perpendicular (to plate) distance from X-point to divertor plate.

    Parameters
    ----------
    f_w :
        Island size fraction factor.
    w_r :
        Island size [m].

    Returns
    -------
    delta :
        Perpendicular (to plate) distance from X-point to divertor plate [m].
    """
    # Perpendicular (to plate) distance from X-point to divertor plate (m)

    return f_w * w_r


def plate_length_along_plasma(r: float, m_res: float, n_res: float) -> float:
    """Length 'along' plasma.

    Parameters
    ----------
    r :
        Major radius [m].
    m_res :
        Poloidal resonance number.
    n_res :
        Toroidal resonance number.

    Returns
    -------
    l_p :
        Length 'along' plasma [m].
    """
    # Length 'along' plasma (m)

    return 2 * np.pi * r * (m_res) / n_res


def connection_length(delta: float, theta: float) -> float:
    """Connection length from X-point to divertor plate.

    Parameters
    ----------
    delta :
        Perpendicular (to plate) distance from X-point to divertor plate [m].
    theta :
        Field line pitch [rad].

    Returns
    -------
    l_x_t :
        Connection length from X-point to divertor plate [m].
    """
    # Connection length from X-point to divertor plate (m)

    return delta / theta


def power_decay_length(xi_p: float, l_x_t: float, c_s: float) -> float:
    """Power decay length.

    Parameters
    ----------
    xi_p :
        Perp. heat transport coefficient [m2/s].
    l_x_t :
        Connection length from X-point to divertor plate [m].
    c_s :
        Sound speed of particles [m/s].

    Returns
    -------
    l_q :
        Power decay length [m].
    """
    # Power decay length (m)

    return np.sqrt(xi_p * (l_x_t / c_s))


def channel_broadening_factor(
    xi_p: float, l_p: float, c_s: float, theta: float
) -> float:
    """Flux channel broadening factor.

    Parameters
    ----------
    xi_p :
        Perp. heat transport coefficient [m2/s].
    l_p :
        Length 'along' plasma [m].
    c_s :
        Sound speed of particles [m/s].
    theta :
        Field line pitch [rad].

    Returns
    -------
    f_x :
        Channel broadening factor.
    """
    # Channel broadening length (m)

    l_b = np.sqrt(xi_p * l_p / (c_s))

    # Channel broadening factor

    return 1.0e0 + (l_b / (l_p * theta))


def divertor_plate_length(f_x: float, l_p: float, theta: float, alpha: float) -> float:
    """Length of a single divertor plate.

    Parameters
    ----------
    f_x :
        Channel broadening factor.
    l_p :
        Length 'along' plasma [m].
    theta :
        Field line pitch [rad].
    alpha :
        Angle of incidence [rad].

    Returns
    -------
    l_d :
        Length of a single divertor plate [m].
    """
    # Length of a single divertor plate (m)

    return f_x * l_p * (theta / alpha)


def divertor_plate_area_and_heat_load(
    n_res: float, l_d: float, l_q: float, fdivwet: float, f_asym: float, p_div: float
):
    """Divertor plate area, plate width and heat load.

    Parameters
    ----------
    n_res :
        Toroidal resonance number.
    l_d :
        Length of a single divertor plate [m].
    l_q :
        Power decay length [m].
    fdivwet :
        Wetted area fraction of total plate area.
    f_asym :
        Heat load peaking factor.
    p_div :
        Power to divertor [MW].

    Returns
    -------
    q_div :
        Divertor heat load [MW/m2].
    darea :
        Total area of the divertor plates [m2].
    l_w :
        Divertor plate width [m].
    a_eff :
        Wetted area [m2].
    """
    # Total length of divertor plates (m)

    l_t = 2.0e0 * n_res * l_d

    # Wetted area (m2)

    a_eff = l_t * l_q

    # Divertor plate width (m): assume total area is
    # wetted area/data.stellarator.fdivwet

    darea = a_eff / fdivwet
    l_w = darea / l_t

    # Divertor heat load (MW/m2)

    q_div = f_asym * (p_div / a_eff)

    return q_div, darea, l_w, a_eff


def first_wall_area_fraction(darea: float, a_fw_total: float) -> float:
    """Fraction of the total first-wall area covered by the divertor plates.

    Parameters
    ----------
    darea :
        Total area of the divertor plates [m2].
    a_fw_total :
        Total first-wall area [m2].

    Returns
    -------
    fraction :
        Divertor plate area fraction of the total first-wall area.
    """
    return darea / a_fw_total


def st_div(stellarator, f_output: bool, data: DataStructure):
    """Routine to call the stellarator divertor model

    This routine calls the divertor model for a stellarator

    Parameters
    ----------
    stellarator :
        An object containing stellarator configuration and output handle.
    f_output :

    data : DataStructure
        data structure object to provide model data.

    References
    ----------
    Stellarator Divertor Model for the Systems Code PROCESS, F. Warmer, 21/06/2013
    """
    Theta = data.stellarator.flpitch  # ~bmn [rad] field line pitch
    r = data.physics.rmajor
    p_div = data.physics.p_plasma_separatrix_mw
    alpha = data.divertor.anginc
    xi_p = data.divertor.xpertin
    T_scrape = data.divertor.tdiv

    c_s = sound_speed(T_scrape, data.physics.m_fuel_amu)
    w_r = island_width(
        data.stellarator.bmn, r, data.stellarator.shear, data.stellarator.n_res
    )
    Delta = x_point_to_plate_distance(data.stellarator.f_w, w_r)
    l_p = plate_length_along_plasma(r, data.stellarator.m_res, data.stellarator.n_res)
    l_x_t = connection_length(Delta, Theta)
    l_q = power_decay_length(xi_p, l_x_t, c_s)
    f_x = channel_broadening_factor(xi_p, l_p, c_s, Theta)
    l_d = divertor_plate_length(f_x, l_p, Theta, alpha)

    q_div, darea, l_w, a_eff = divertor_plate_area_and_heat_load(
        data.stellarator.n_res,
        l_d,
        l_q,
        data.stellarator.fdivwet,
        data.stellarator.f_asym,
        p_div,
    )

    # Transfer to global variables

    data.divertor.pflux_div_heat_load_mw = q_div
    data.divertor.a_div_surface_total = darea

    data.fwbs.f_ster_div_single = first_wall_area_fraction(
        darea, data.first_wall.a_fw_total
    )

    if f_output:
        output(stellarator, (a_eff, l_d, l_w, f_x, l_q, w_r, Delta), data)


def _divertor_output_records(plate_geometry, data: DataStructure):
    """Build the ordered divertor output records.

    Parameters
    ----------
    plate_geometry :
        Divertor geometry values as
        (a_eff, l_d, l_w, f_x, l_q, w_r, Delta)
    data : DataStructure
        data structure object.

    Returns
    -------
    records :
        Ordered (description, varname, value) records for po.ovarre
    """
    a_eff, l_d, l_w, f_x, l_q, w_r, Delta = plate_geometry
    p_div = data.physics.p_plasma_separatrix_mw
    anginc = data.divertor.anginc
    xpertin = data.divertor.xpertin
    tdiv = data.divertor.tdiv
    f_rad = data.stellarator.f_rad
    f_asym = data.stellarator.f_asym
    m_res = data.stellarator.m_res
    n_res = data.stellarator.n_res
    bmn = data.stellarator.bmn
    flpitch = data.stellarator.flpitch
    f_w = data.stellarator.f_w
    shear = data.stellarator.shear
    fdivwet = data.stellarator.fdivwet
    pflux_div_heat_load_mw = data.divertor.pflux_div_heat_load_mw
    return [
        ("Power to divertor (MW)", "(p_plasma_separatrix_mw.)", p_div),
        ("Angle of incidence (deg)", "(anginc)", anginc * 180.0e0 / np.pi),
        ("Perp. heat transport coefficient (m2/s)", "(xpertin)", xpertin),
        ("Divertor plasma temperature (eV)", "(tdiv)", tdiv),
        ("Radiated power fraction in SOL", "(f_rad)", f_rad),
        ("Heat load peaking factor", "(f_asym)", f_asym),
        ("Poloidal resonance number", "(m_res)", m_res),
        ("Toroidal resonance number", "(n_res)", n_res),
        ("Relative radial field perturbation", "(bmn)", bmn),
        ("Field line pitch (rad)", "(flpitch)", flpitch),
        ("Island size fraction factor", "(f_w)", f_w),
        ("Magnetic data.stellarator.shear (/m)", "(shear)", shear),
        ("Divertor wetted area (m2)", "(A_eff)", a_eff),
        ("Wetted area fraction of total plate area", "(fdivwet)", fdivwet),
        ("Divertor plate length (m)", "(L_d)", l_d),
        ("Divertor plate width (m)", "(L_w)", l_w),
        ("Flux channel broadening factor", "(F_x)", f_x),
        ("Power decay width (cm)", "(100*l_q)", 100.0e0 * l_q),
        ("Island width (m)", "(w_r)", w_r),
        ("Perp. distance from X-point to plate (m)", "(Delta)", Delta),
        ("Peak heat load (MW/m2)", "(pflux_div_heat_load_mw)", pflux_div_heat_load_mw),
    ]


def output(stellarator, plate_geometry, data: DataStructure):
    """Outputs a summary of divertor-related stellarator parameters and results

    The function writes various physical and geometric parameters related to
    the divertor, including power, angles, heat transport coefficients,
    resonance numbers, field perturbations, and other relevant quantities,
    to the output file associated with the stellarator object.

    Parameters
    ----------
    stellarator :
        An object containing stellarator configuration and output handle.
    plate_geometry :
        Divertor geometry values as
        (a_eff, l_d, l_w, f_x, l_q, w_r, Delta)
    data : DataStructure
        data structure object.

    """
    po.oheadr(stellarator.outfile, "Divertor")

    for descr, varnam, value in _divertor_output_records(plate_geometry, data):
        po.ovarre(stellarator.outfile, descr, varnam, value)
