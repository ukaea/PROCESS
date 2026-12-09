"""Module containing stellarator build routines"""

from process.core import process_output as po
from process.core.data_structure.base import DataStructure


def _left_associative_sum(terms: tuple[float, ...]) -> float:
    """Add the terms left-to-right in the baseline expression order.

    The explicit loop (not sum) preserves the baseline floating-point
    association bit-for-bit: CPython 3.12+ uses compensated (Neumaier)
    summation inside sum for floats, which changes the last bits for
    some inputs.

    Parameters
    ----------
    terms :
        fixed-order numeric terms (same units), added left-to-right.

    Returns
    -------
    left-associative sum of the terms
    """
    total = terms[0]
    for term in terms[1:]:
        total += term
    return total


def _inboard_outboard_blanket_thicknesses(
    blbuith: float,
    blbmith: float,
    blbpith: float,
    blbuoth: float,
    blbmoth: float,
    blbpoth: float,
) -> tuple[float, float]:
    """Calculate inboard and outboard blanket thicknesses from sub-assembly
    thicknesses (m).

    Each thickness is the sum of the upper, middle and lower sub-assembly
    thicknesses for that side.

    Parameters
    ----------
    blbuith, blbmith, blbpith :
        Inboard upper, middle and lower sub-assembly thicknesses [m].
    blbuoth, blbmoth, blbpoth :
        Outboard upper, middle and lower sub-assembly thicknesses [m].

    Returns
    -------
    tuple of (inboard, outboard) blanket thicknesses [m]
    """
    return (blbuith + blbmith + blbpith, blbuoth + blbmoth + blbpoth)


def _upper_shield_thickness(dr_shld_inboard: float, dr_shld_outboard: float) -> float:
    """Calculate the upper (vertical) shield thickness (m).

    Half the sum of the inboard and outboard shield radial thicknesses.

    Parameters
    ----------
    dr_shld_inboard, dr_shld_outboard :
        Inboard and outboard shield radial thicknesses [m].

    Returns
    -------
    upper shield thickness [m]
    """
    return 0.5e0 * (dr_shld_inboard + dr_shld_outboard)


def _top_bottom_blanket_thickness(
    dr_blkt_inboard: float, dr_blkt_outboard: float
) -> float:
    """Calculate the top/bottom blanket thickness (m).

    Half the sum of the inboard and outboard blanket radial thicknesses.

    Parameters
    ----------
    dr_blkt_inboard, dr_blkt_outboard :
        Inboard and outboard blanket radial thicknesses [m].

    Returns
    -------
    top/bottom blanket thickness [m]
    """
    return 0.5e0 * (dr_blkt_inboard + dr_blkt_outboard)


def _first_wall_radial_thickness(radius_fw_channel: float, dr_fw_wall: float) -> float:
    """Calculate the radial first wall thickness (m).

    Both coolant channel widths plus both wall thicknesses.

    Parameters
    ----------
    radius_fw_channel :
        First wall coolant channel width [m].
    dr_fw_wall :
        First wall material thickness [m].

    Returns
    -------
    radial first wall thickness [m]
    """
    return 2.0e0 * radius_fw_channel + 2.0e0 * dr_fw_wall


def _dr_bore(rmajor: float, inboard_terms: tuple[float, ...]) -> float:
    """Calculate the radius of the machine bore (m).

    Major radius minus the inboard build from bore to plasma edge.

    Parameters
    ----------
    rmajor :
        Major radius [m].
    inboard_terms :
        Inboard radial build thicknesses in fixed order [m]: dr_cs,
        dr_cs_tf_gap, dr_tf_inboard, dr_shld_vv_gap_inboard, dr_vv_inboard,
        dr_shld_inboard, dr_blkt_inboard, dr_fw_inboard,
        dr_fw_plasma_gap_inboard, rminor.

    Returns
    -------
    machine bore radius [m]
    """
    return rmajor - _left_associative_sum(inboard_terms)


def _radial_build_to_plasma_centre(
    dr_bore: float, inboard_terms: tuple[float, ...]
) -> float:
    """Calculate the radial build to centre of plasma (m).

    The committed machine bore radius plus the same inboard build terms, in
    the baseline left-associative order, so the result equals the major
    radius in exact arithmetic while carrying the bore calculation's
    floating-point rounding.

    Parameters
    ----------
    dr_bore :
        Committed machine bore radius [m].
    inboard_terms :
        Inboard radial build thicknesses in fixed order [m]: dr_cs,
        dr_cs_tf_gap, dr_tf_inboard, dr_shld_vv_gap_inboard, dr_vv_inboard,
        dr_shld_inboard, dr_blkt_inboard, dr_fw_inboard,
        dr_fw_plasma_gap_inboard, rminor.

    Returns
    -------
    radial build to plasma centre [m]
    """
    return _left_associative_sum((dr_bore, *inboard_terms))


def _required_radial_space(
    dr_tf_inboard: float,
    dr_shld_vv_gap_inboard: float,
    dr_vv_inboard: float,
    dr_shld_inboard: float,
    dr_blkt_inboard: float,
    dr_fw_inboard: float,
    dr_fw_plasma_gap_inboard: float,
) -> float:
    """Calculate the required radial space between inboard coils and plasma (m).

    Bc stellarators cannot scale the minor radius reasonably well
    an additional constraint equation is required,
    that ensures that there is enough space between coils and plasma.

    Parameters
    ----------
    dr_tf_inboard, dr_shld_vv_gap_inboard, dr_vv_inboard, dr_shld_inboard,
    dr_blkt_inboard, dr_fw_inboard, dr_fw_plasma_gap_inboard :
        Inboard radial build thicknesses [m].

    Returns
    -------
    required radial space [m]
    """
    return (
        dr_tf_inboard / 2.0e0
        + dr_shld_vv_gap_inboard
        + dr_vv_inboard
        + dr_shld_inboard
        + dr_blkt_inboard
        + dr_fw_inboard
        + dr_fw_plasma_gap_inboard
    )


def _available_radial_space(
    r_coil_minor: float,
    f_coil_shape: float,
    rminor: float,
    stella_config_derivative_min_lcfs_coils_dist: float,
    f_st_rmajor: float,
    stella_config_rminor_ref: float,
) -> float:
    """Calculate the available radial space between coils and plasma (m).

    Parameters
    ----------
    r_coil_minor :
        Stellarator coil minor radius [m].
    f_coil_shape :
        Stellarator coil shape factor [-].
    rminor :
        Minor radius [m].
    stella_config_derivative_min_lcfs_coils_dist :
        derivative_min_LCFS_coils_dist for how strong the stellarator shape
        changes wrt to aspect ratio.
    f_st_rmajor :
        Stellarator major radius fraction [-].
    stella_config_rminor_ref :
        Reference minor radius [m].

    Returns
    -------
    available radial space [m]
    """
    return (
        r_coil_minor * f_coil_shape - rminor
    ) + stella_config_derivative_min_lcfs_coils_dist * (
        rminor - f_st_rmajor * stella_config_rminor_ref
    )


def _inboard_shield_inner_radius(
    rmajor: float,
    rminor: float,
    dr_fw_plasma_gap_inboard: float,
    dr_fw_inboard: float,
    dr_blkt_inboard: float,
    dr_shld_inboard: float,
) -> float:
    """Calculate the radius to inner edge of inboard shield (m).

    Parameters
    ----------
    rmajor, rminor :
        Major and minor radii [m].
    dr_fw_plasma_gap_inboard, dr_fw_inboard, dr_blkt_inboard, dr_shld_inboard :
        Inboard radial build thicknesses [m].

    Returns
    -------
    radius to inner edge of inboard shield [m]
    """
    return (
        rmajor
        - rminor
        - dr_fw_plasma_gap_inboard
        - dr_fw_inboard
        - dr_blkt_inboard
        - dr_shld_inboard
    )


def _outboard_shield_outer_radius(
    rmajor: float,
    rminor: float,
    dr_fw_plasma_gap_outboard: float,
    dr_fw_outboard: float,
    dr_blkt_outboard: float,
    dr_shld_outboard: float,
) -> float:
    """Calculate the radius to outer edge of outboard shield (m).

    Parameters
    ----------
    rmajor, rminor :
        Major and minor radii [m].
    dr_fw_plasma_gap_outboard, dr_fw_outboard, dr_blkt_outboard,
    dr_shld_outboard :
        Outboard radial build thicknesses [m].

    Returns
    -------
    radius to outer edge of outboard shield [m]
    """
    return (
        rmajor
        + rminor
        + dr_fw_plasma_gap_outboard
        + dr_fw_outboard
        + dr_blkt_outboard
        + dr_shld_outboard
    )


def _outboard_tf_leg_mid_radius(
    r_shld_outboard_outer: float,
    dr_vv_outboard: float,
    dr_shld_vv_gap_outboard: float,
    dr_tf_outboard: float,
) -> float:
    """Calculate the radius to centre of outboard TF coil legs (m).

    Parameters
    ----------
    r_shld_outboard_outer :
        Radius to outer edge of outboard shield [m].
    dr_vv_outboard :
        Outboard vacuum vessel thickness [m].
    dr_shld_vv_gap_outboard :
        Outboard shield/vacuum vessel gap [m].
    dr_tf_outboard :
        Outboard TF coil leg thickness [m].

    Returns
    -------
    radius to centre of outboard TF coil legs [m]
    """
    return (
        r_shld_outboard_outer
        + dr_vv_outboard
        + dr_shld_vv_gap_outboard
        + 0.5e0 * dr_tf_outboard
    )


def _tf_inside_half_height(
    inboard_terms: tuple[float, ...], outboard_terms: tuple[float, ...]
) -> float:
    """Calculate the height to inside edge of TF coil (m).

    Roughly equal to average of (inboard build from TF coil to plasma
    centre) and (outboard build from plasma centre to TF coil).

    Parameters
    ----------
    inboard_terms :
        Inboard build terms in fixed order [m]: dr_shld_vv_gap_inboard,
        dr_vv_inboard, dr_shld_inboard, dr_blkt_inboard, dr_fw_inboard,
        dr_fw_plasma_gap_inboard, rminor.
    outboard_terms :
        Outboard build terms in fixed order [m]: rminor,
        dr_fw_plasma_gap_outboard, dr_fw_outboard, dr_blkt_outboard,
        dr_shld_outboard, dr_vv_outboard, dr_shld_vv_gap_outboard.

    Returns
    -------
    height to inside edge of TF coil [m]
    """
    return 0.5e0 * (
        _left_associative_sum(inboard_terms) + _left_associative_sum(outboard_terms)
    )


def _first_wall_gross_area(
    a_plasma_surface: float,
    rminor: float,
    dr_fw_plasma_gap_inboard: float,
    dr_fw_plasma_gap_outboard: float,
) -> float:
    """Calculate the gross first wall area (m^2).

    First wall area scales with minor radius.

    Parameters
    ----------
    a_plasma_surface :
        Plasma surface area [m^2].
    rminor :
        Minor radius [m].
    dr_fw_plasma_gap_inboard, dr_fw_plasma_gap_outboard :
        Inboard and outboard first wall plasma gaps [m].

    Returns
    -------
    gross first wall area [m^2]
    """
    # Average minor radius of the first wall
    awall = rminor + 0.5e0 * (dr_fw_plasma_gap_inboard + dr_fw_plasma_gap_outboard)
    return a_plasma_surface * awall / rminor


def _first_wall_area_fhole_only(a_fw_total: float, fhole: float) -> float:
    """Calculate the first wall area reduced by the hole fraction only (m^2).

    Parameters
    ----------
    a_fw_total :
        Gross first wall area [m^2].
    fhole :
        Fractional first wall area lost to the central hole [-].

    Returns
    -------
    reduced first wall area [m^2]
    """
    return (1.0e0 - fhole) * a_fw_total


def _first_wall_area_fhole_divertor_hcd(
    a_fw_total: float, fhole: float, f_ster_div_single: float, f_a_fw_outboard_hcd: float
) -> float:
    """Calculate the first wall area reduced by the hole, divertor and HCD
    fractions (m^2).

    Parameters
    ----------
    a_fw_total :
        Gross first wall area [m^2].
    fhole :
        Fractional first wall area lost to the central hole [-].
    f_ster_div_single :
        Fractional first wall area lost to the single null divertor [-].
    f_a_fw_outboard_hcd :
        Fractional first wall area lost to outboard HCD [-].

    Returns
    -------
    reduced first wall area [m^2]
    """
    return (1.0e0 - fhole - f_ster_div_single - f_a_fw_outboard_hcd) * a_fw_total


def st_build(stellarator, f_output: bool, data: DataStructure):
    """Routine to determine the build of a stellarator machine

    This routine determines the build of the stellarator machine.
    The values calculated are based on the mean minor radius, etc.,
    as the actual radial and vertical build thicknesses vary with
    toroidal angle.

    Parameters
    ----------
    stellarator :

    f_output :

    data : DataStructure
        data structure object to provide model data.

    """
    if data.fwbs.blktmodel > 0:
        (data.build.dr_blkt_inboard, data.build.dr_blkt_outboard) = (
            _inboard_outboard_blanket_thicknesses(
                data.build.blbuith,
                data.build.blbmith,
                data.build.blbpith,
                data.build.blbuoth,
                data.build.blbmoth,
                data.build.blbpoth,
            )
        )
        data.build.dz_shld_upper = _upper_shield_thickness(
            data.build.dr_shld_inboard, data.build.dr_shld_outboard
        )

    #  Top/bottom blanket thickness

    data.build.dz_blkt_upper = _top_bottom_blanket_thickness(
        data.build.dr_blkt_inboard, data.build.dr_blkt_outboard
    )

    # First Wall
    data.build.dr_fw_inboard = _first_wall_radial_thickness(
        data.fwbs.radius_fw_channel, data.fwbs.dr_fw_wall
    )
    data.build.dr_fw_outboard = data.build.dr_fw_inboard

    inboard_terms = (
        data.build.dr_cs,
        data.build.dr_cs_tf_gap,
        data.build.dr_tf_inboard,
        data.build.dr_shld_vv_gap_inboard,
        data.build.dr_vv_inboard,
        data.build.dr_shld_inboard,
        data.build.dr_blkt_inboard,
        data.build.dr_fw_inboard,
        data.build.dr_fw_plasma_gap_inboard,
        data.physics.rminor,
    )
    data.build.dr_bore = _dr_bore(data.physics.rmajor, inboard_terms)

    #  Radial build to centre of plasma (should be equal to data.physics.rmajor)
    data.build.rbld = _radial_build_to_plasma_centre(data.build.dr_bore, inboard_terms)

    data.build.required_radial_space = _required_radial_space(
        data.build.dr_tf_inboard,
        data.build.dr_shld_vv_gap_inboard,
        data.build.dr_vv_inboard,
        data.build.dr_shld_inboard,
        data.build.dr_blkt_inboard,
        data.build.dr_fw_inboard,
        data.build.dr_fw_plasma_gap_inboard,
    )

    data.build.available_radial_space = _available_radial_space(
        data.stellarator.r_coil_minor,
        data.stellarator.f_coil_shape,
        data.physics.rminor,
        data.stellarator_config.stella_config_derivative_min_lcfs_coils_dist,
        data.stellarator.f_st_rmajor,
        data.stellarator_config.stella_config_rminor_ref,
    )

    #  Radius to inner edge of inboard shield
    data.build.r_shld_inboard_inner = _inboard_shield_inner_radius(
        data.physics.rmajor,
        data.physics.rminor,
        data.build.dr_fw_plasma_gap_inboard,
        data.build.dr_fw_inboard,
        data.build.dr_blkt_inboard,
        data.build.dr_shld_inboard,
    )

    #  Radius to outer edge of outboard shield
    data.build.r_shld_outboard_outer = _outboard_shield_outer_radius(
        data.physics.rmajor,
        data.physics.rminor,
        data.build.dr_fw_plasma_gap_outboard,
        data.build.dr_fw_outboard,
        data.build.dr_blkt_outboard,
        data.build.dr_shld_outboard,
    )

    #  Thickness of outboard TF coil legs
    data.build.dr_tf_outboard = data.build.dr_tf_inboard

    #  Radius to centre of outboard TF coil legs

    data.build.dr_shld_vv_gap_outboard = data.build.gapomin
    data.build.r_tf_outboard_mid = _outboard_tf_leg_mid_radius(
        data.build.r_shld_outboard_outer,
        data.build.dr_vv_outboard,
        data.build.dr_shld_vv_gap_outboard,
        data.build.dr_tf_outboard,
    )

    #  Height to inside edge of TF coil

    data.build.z_tf_inside_half = _tf_inside_half_height(
        (
            data.build.dr_shld_vv_gap_inboard,
            data.build.dr_vv_inboard,
            data.build.dr_shld_inboard,
            data.build.dr_blkt_inboard,
            data.build.dr_fw_inboard,
            data.build.dr_fw_plasma_gap_inboard,
            data.physics.rminor,
        ),
        (
            data.physics.rminor,
            data.build.dr_fw_plasma_gap_outboard,
            data.build.dr_fw_outboard,
            data.build.dr_blkt_outboard,
            data.build.dr_shld_outboard,
            data.build.dr_vv_outboard,
            data.build.dr_shld_vv_gap_outboard,
        ),
    )

    #  Outer divertor strike point radius, set equal to major radius

    data.build.rspo = data.physics.rmajor

    #  First wall area: scales with minor radius

    data.first_wall.a_fw_total = _first_wall_gross_area(
        data.physics.a_plasma_surface,
        data.physics.rminor,
        data.build.dr_fw_plasma_gap_inboard,
        data.build.dr_fw_plasma_gap_outboard,
    )

    if data.heat_transport.ipowerflow == 0:
        data.first_wall.a_fw_total = _first_wall_area_fhole_only(
            data.first_wall.a_fw_total, data.fwbs.fhole
        )
    else:
        data.first_wall.a_fw_total = _first_wall_area_fhole_divertor_hcd(
            data.first_wall.a_fw_total,
            data.fwbs.fhole,
            data.fwbs.f_ster_div_single,
            data.fwbs.f_a_fw_outboard_hcd,
        )

    if f_output:
        #  Print out device build
        output(stellarator, data)


def output(stellarator, data):
    """Output stellarator information"""
    po.oheadr(stellarator.outfile, "Radial Build")

    po.ovarre(
        stellarator.outfile,
        "Avail. Space (m)",
        "(available_radial_space)",
        data.build.available_radial_space,
    )
    po.ovarre(
        stellarator.outfile,
        "Req. Space (m)",
        "(required_radial_space)",
        data.build.required_radial_space,
    )
    po.ovarre(
        stellarator.outfile,
        "Normalized plasma-coil distance",
        "(f_dr_plasma_coil_normalized)",
        data.build.available_radial_space / data.physics.rminor,
    )

    radius = 0.0e0
    po.obuild(stellarator.outfile, "Device centreline", 0.0e0, radius)

    drbild = data.build.dr_bore + data.build.dr_cs + data.build.dr_cs_tf_gap
    radius += drbild
    po.obuild(stellarator.outfile, "Machine dr_bore", drbild, radius, "(dr_bore)")
    po.ovarre(stellarator.outfile, "Machine data.build.dr_bore (m)", "(dr_bore)", drbild)

    radius += data.build.dr_tf_inboard
    po.obuild(
        stellarator.outfile,
        "Coil inboard leg",
        data.build.dr_tf_inboard,
        radius,
        "(dr_tf_inboard)",
    )
    po.ovarre(
        stellarator.outfile, "Coil inboard leg (m)", "(deltf)", data.build.dr_tf_inboard
    )

    radius += data.build.dr_shld_vv_gap_inboard
    po.obuild(
        stellarator.outfile,
        "Gap",
        data.build.dr_shld_vv_gap_inboard,
        radius,
        "(dr_shld_vv_gap_inboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Gap (m)",
        "(dr_shld_vv_gap_inboard)",
        data.build.dr_shld_vv_gap_inboard,
    )

    radius += data.build.dr_vv_inboard
    po.obuild(
        stellarator.outfile,
        "Vacuum vessel",
        data.build.dr_vv_inboard,
        radius,
        "(dr_vv_inboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Vacuum vessel radial thickness (m)",
        "(dr_vv_inboard)",
        data.build.dr_vv_inboard,
    )

    radius += data.build.dr_shld_inboard
    po.obuild(
        stellarator.outfile,
        "Inboard shield",
        data.build.dr_shld_inboard,
        radius,
        "(dr_shld_inboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Inner radiation shield radial thickness (m)",
        "(dr_shld_inboard)",
        data.build.dr_shld_inboard,
    )

    radius += data.build.dr_blkt_inboard
    po.obuild(
        stellarator.outfile,
        "Inboard blanket",
        data.build.dr_blkt_inboard,
        radius,
        "(dr_blkt_inboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Inboard blanket radial thickness (m)",
        "(dr_blkt_inboard)",
        data.build.dr_blkt_inboard,
    )

    radius += data.build.dr_fw_inboard
    po.obuild(
        stellarator.outfile,
        "Inboard first wall",
        data.build.dr_fw_inboard,
        radius,
        "(dr_fw_inboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Inboard first wall radial thickness (m)",
        "(dr_fw_inboard)",
        data.build.dr_fw_inboard,
    )

    radius += data.build.dr_fw_plasma_gap_inboard
    po.obuild(
        stellarator.outfile,
        "Inboard scrape-off",
        data.build.dr_fw_plasma_gap_inboard,
        radius,
        "(dr_fw_plasma_gap_inboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Inboard scrape-off radial thickness (m)",
        "(dr_fw_plasma_gap_inboard)",
        data.build.dr_fw_plasma_gap_inboard,
    )

    radius += data.physics.rminor
    po.obuild(
        stellarator.outfile,
        "Plasma geometric centre",
        data.physics.rminor,
        radius,
        "(rminor)",
    )

    radius += data.physics.rminor
    po.obuild(
        stellarator.outfile,
        "Plasma outboard edge",
        data.physics.rminor,
        radius,
        "(rminor)",
    )

    radius += data.build.dr_fw_plasma_gap_outboard
    po.obuild(
        stellarator.outfile,
        "Outboard scrape-off",
        data.build.dr_fw_plasma_gap_outboard,
        radius,
        "(dr_fw_plasma_gap_outboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Outboard scrape-off radial thickness (m)",
        "(dr_fw_plasma_gap_outboard)",
        data.build.dr_fw_plasma_gap_outboard,
    )

    radius += data.build.dr_fw_outboard
    po.obuild(
        stellarator.outfile,
        "Outboard first wall",
        data.build.dr_fw_outboard,
        radius,
        "(dr_fw_outboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Outboard first wall radial thickness (m)",
        "(dr_fw_outboard)",
        data.build.dr_fw_outboard,
    )

    radius += data.build.dr_blkt_outboard
    po.obuild(
        stellarator.outfile,
        "Outboard blanket",
        data.build.dr_blkt_outboard,
        radius,
        "(dr_blkt_outboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Outboard blanket radial thickness (m)",
        "(dr_blkt_outboard)",
        data.build.dr_blkt_outboard,
    )

    radius += data.build.dr_shld_outboard
    po.obuild(
        stellarator.outfile,
        "Outboard shield",
        data.build.dr_shld_outboard,
        radius,
        "(dr_shld_outboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Outer radiation shield radial thickness (m)",
        "(dr_shld_outboard)",
        data.build.dr_shld_outboard,
    )

    radius += data.build.dr_vv_outboard
    po.obuild(
        stellarator.outfile,
        "Vacuum vessel",
        data.build.dr_vv_outboard,
        radius,
        "(dr_vv_outboard)",
    )

    radius += data.build.dr_shld_vv_gap_outboard
    po.obuild(
        stellarator.outfile,
        "Gap",
        data.build.dr_shld_vv_gap_outboard,
        radius,
        "(dr_shld_vv_gap_outboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Gap (m)",
        "(dr_shld_vv_gap_outboard)",
        data.build.dr_shld_vv_gap_outboard,
    )

    radius += data.build.dr_tf_outboard
    po.obuild(
        stellarator.outfile,
        "Coil outboard leg",
        data.build.dr_tf_outboard,
        radius,
        "(dr_tf_outboard)",
    )
    po.ovarre(
        stellarator.outfile,
        "Coil outboard leg radial thickness (m)",
        "(dr_tf_outboard)",
        data.build.dr_tf_outboard,
    )
