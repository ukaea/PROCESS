"""Module containing routines for buildings calculations"""

import logging

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.model import Model
from process.data_structure.buildings_variables import BuildingsModel
from process.models.physics.current_drive import (
    CurrentDriveMethodType,
    CurrentDriveModel,
)

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Pure numerical kernels (module level, no state, no I/O)
# ---------------------------------------------------------------------------


def _tf_coil_geometry(
    r_tf_outboard_mid: float,
    dr_tf_outboard: float,
    r_tf_inboard_mid: float,
    dr_tf_inboard: float,
    z_tf_inside_half: float,
) -> tuple[float, float, float, float]:
    """Return TF coil radial and vertical extents [m].

    Parameters
    ----------
    r_tf_outboard_mid : float
        Outboard mid-leg radial position (m).
    dr_tf_outboard : float
        Outboard leg thickness (m).
    r_tf_inboard_mid : float
        Inboard mid-leg radial position (m).
    dr_tf_inboard : float
        Inboard leg thickness (m).
    z_tf_inside_half : float
        Mid-plane to TF coil inside edge (m).

    Returns
    -------
    tuple[float, float, float, float]
        (tfro, tfri, tf_radial_dim, tf_vertical_dim): outboard edge, inboard
        edge, radial width, and full height of the TF coil (m).
    """
    # outboard edge: outboard mid-leg radial position + half-thickness
    # of outboard leg
    tfro = r_tf_outboard_mid + (dr_tf_outboard * 0.5e0)
    # inboard edge: inboard mid-leg radial position - half-thickness of inboard leg
    tfri = r_tf_inboard_mid - (dr_tf_inboard * 0.5e0)
    # Find width, in radial dimension, of TF coil (m)
    tf_radial_dim = tfro - tfri
    # Find full height of TF coil (m)
    #  = 2 * (mid-plane to TF coil inside edge + thickness of coil)
    tf_vertical_dim = 2.0e0 * (z_tf_inside_half + dr_tf_outboard)
    return tfro, tfri, tf_radial_dim, tf_vertical_dim


def _tf_mass_per_coil(m_tf_coils_total: float, n_tf_coils: float) -> float:
    """Return the mass of one TF coil (tonnes).

    Parameters
    ----------
    m_tf_coils_total : float
        Total mass of all TF coils (kg).
    n_tf_coils : float
        Number of TF coils.

    Returns
    -------
    float
        Mass of each TF coil (tonnes).
    """
    return 1.0e-3 * m_tf_coils_total / n_tf_coils


def _iter_shield_height(
    z_tf_inside_half: float,
    dz_shld_vv_gap: float,
    dz_vv_upper: float,
    dz_vv_lower: float,
) -> float:
    """Return the attached shield height (m) for the ITER 1992 model.

    Parameters
    ----------
    z_tf_inside_half : float
        Mid-plane to TF coil inside edge (m).
    dz_shld_vv_gap : float
        Shield to vacuum vessel gap (m).
    dz_vv_upper : float
        Upper vacuum vessel height (m).
    dz_vv_lower : float
        Lower vacuum vessel height (m).

    Returns
    -------
    float
        Height of attached shield (m).
    """
    return 2.0e0 * (z_tf_inside_half - dz_shld_vv_gap) - dz_vv_upper - dz_vv_lower


def _iter_reactor_building_geometry(
    crr: float, pfr: float, tfro: float, tfri: float, shro: float, shri: float
) -> tuple[float, float, float]:
    """Return the ITER reactor building machine geometry.

    Parameters
    ----------
    crr : float
        Outer radius of common cryostat (m).
    pfr : float
        Largest PF coil outer radius (m).
    tfro : float
        Outer radius of TF coil (m).
    tfri : float
        Inner radius of TF coil (m).
    shro : float
        Outer radius of attached shield (m).
    shri : float
        Inner radius of attached shield (m).

    Returns
    -------
    tuple[float, float, float]
        (bmr, sectl, layl): basic machine radius (m), largest transported
        piece (m) and laydown length (m).
    """
    # Determine basic machine radius (m)
    # crr  :  cryostat radius (m)
    # pfr  :  radius of largest PF coil (m)
    # tfro :  outer radius of TF coil (m)
    bmr = max(crr, pfr, tfro)

    # Determine largest transported piece
    sectl = shro - shri  # Shield thickness (m)
    coill = tfro - tfri  # TF coil thickness (m)
    sectl = max(coill, sectl)

    # Laydown length (m)
    layl = max(crr, pfr)
    return bmr, sectl, layl


def _iter_reactor_building_wall_radius(
    bmr: float, sectl: float, rxcl: float, trcl: float, row: float
) -> float:
    """Return the distance from torus centre to reactor building wall (m).

    Parameters
    ----------
    bmr : float
        Basic machine radius (m).
    sectl : float
        Largest transported piece (m).
    rxcl : float
        Clearance around reactor (m).
    trcl : float
        Transportation clearance between components (m).
    row : float
        Clearance to building wall for crane operation (m).

    Returns
    -------
    float
        Distance from centre of torus to building wall (m).
    """
    # Calculate half width of building (m)
    # rxcl : clearance around reactor, m
    # trcl : transportation clearance between components, m
    # row  : clearance to building wall for crane operation, m
    # 19.48258241468535 + 4 + max(13.764874193548387 - 4.7423258064516141,
    #                             17.123405859443331 - 2.9939411851091102) + 1 + 4
    # = 42.61204708901957
    return bmr + rxcl + sectl + trcl + row


def _iter_reactor_building_internal(
    wrbi: float,
    bmr: float,
    sectl: float,
    layl: float,
    rxcl: float,
    trcl: float,
    wgt: float,
    shmf: float,
    shm: float,
    n_tf_coils: float,
    pfm: float,
    tfm: float,
    clh2: float,
    tfh: float,
    dz_tf_cryostat: float,
    stcl: float,
    rbvfac: float,
) -> tuple[float, float, float]:
    """Return the ITER reactor building laydown length, height and internal
    volume.

    Parameters
    ----------
    wrbi : float
        Distance from centre of torus to building wall (m).
    bmr : float
        Basic machine radius (m).
    sectl : float
        Largest transported piece (m).
    layl : float
        Laydown length (m).
    rxcl : float
        Clearance around reactor (m).
    trcl : float
        Transportation clearance between components (m).
    wgt : float
        Reactor building crane capacity (kg); calculated if <= 1.
    shmf : float
        Fraction of shield mass per TF coil moved in the maximum shield lift.
    shm : float
        Total mass of attached shield (kg).
    n_tf_coils : float
        Number of TF coils.
    pfm : float
        Largest PF coil mass (tonnes).
    tfm : float
        Mass of one TF coil (tonnes).
    clh2 : float
        Clearance beneath TF coil to foundation, including basement (m).
    tfh : float
        Full height of TF coil (m).
    dz_tf_cryostat : float
        Clearance from TF coil to cryostat top (m).
    stcl : float
        Clearance above crane to roof (m).
    rbvfac : float
        Reactor building volume factor.

    Returns
    -------
    tuple[float, float, float]
        (drbi, hrbi, vrci): length to allow laydown (m), building height (m),
        and internal volume (m3).
    """
    # Calculate length to allow PF or cryostat laydown (m)

    # Diagonal length (m)
    hy = bmr + rxcl + sectl + trcl + layl

    # Angle between diagonal length and floor (m)
    ang = (wrbi - trcl - layl) / hy

    # Cap angle at 1
    if abs(ang) > 1.0e0:
        ang = abs(ang) / ang

    # Length to allow laydown (m)
    drbi = trcl + layl + hy * np.sin(np.arccos(ang)) + wrbi

    # Crane height based on maximum lift (m)
    # wgt : reactor building crane capacity (kg)
    #       Calculated if 0 is input
    # shmf : fraction of shield mass per TF coil to be moved in
    #        the maximum shield lift
    if wgt > 1.0e0:
        wt = wgt
    else:
        wt = shmf * shm / n_tf_coils
        wt = max(wt, 1.0e3 * pfm, 1.0e3 * tfm)

    # Crane height (m)
    crcl = 9.41e-6 * wt + 5.1e0

    # Building height (m)
    # dz_tf_cryostat : clearance from TF coil to cryostat top, m
    # clh2 : clearance beneath TF coil to foundation, including basement, m
    # stcl : clearance above crane to roof, m
    # Additional tfh allows TF coil to be lifted right out
    hrbi = clh2 + 2.0e0 * tfh + dz_tf_cryostat + trcl + crcl + stcl

    # Internal volume (m3)
    vrci = rbvfac * 2.0e0 * wrbi * drbi * hrbi
    return drbi, hrbi, vrci


def _iter_reactor_building_external_volume(
    wrbi: float,
    drbi: float,
    hrbi: float,
    rbwt: float,
    rbrt: float,
    fndt: float,
    rbvfac: float,
) -> float:
    """Return the ITER reactor building external volume (m3).

    Parameters
    ----------
    wrbi : float
        Distance from centre of torus to building wall (m).
    drbi : float
        Length to allow laydown (m).
    hrbi : float
        Building height (m).
    rbwt : float
        Reactor building wall thickness (m).
    rbrt : float
        Reactor building roof thickness (m).
    fndt : float
        Foundation thickness (m).
    rbvfac : float
        Reactor building volume factor.

    Returns
    -------
    float
        External volume of the reactor building (m3).
    """
    # External dimensions of reactor building (m)
    # rbwt : reactor building wall thickness, m
    # rbrt : reactor building roof thickness, m
    # fndt : foundation thickness, m
    rbw = 2.0e0 * wrbi + 2.0e0 * rbwt
    rbl = drbi + 2.0e0 * rbwt
    rbh = hrbi + rbrt + fndt
    return rbvfac * rbw * rbl * rbh


def _iter_maintenance_building_volumes(
    shro: float,
    shri: float,
    trcl: float,
    hcwt: float,
    hccl: float,
    wgt2: float,
    shmf: float,
    shm: float,
    n_tf_coils: float,
    shh: float,
    stcl: float,
    fndt: float,
    mbvfac: float,
    wsvfac: float,
) -> tuple[float, float]:
    """Return the ITER maintenance building and warm shop volumes (m3).

    Parameters
    ----------
    shro : float
        Outer radius of attached shield (m).
    shri : float
        Inner radius of attached shield (m).
    trcl : float
        Transportation clearance between components (m).
    hcwt : float
        Hot cell wall thickness (m).
    hccl : float
        Clearance around components in hot cell (m).
    wgt2 : float
        Hot cell crane capacity (kg); calculated if <= 1.
    shmf : float
        Fraction of shield mass per TF coil moved in the maximum shield lift.
    shm : float
        Total mass of attached shield (kg).
    n_tf_coils : float
        Number of TF coils.
    shh : float
        Height of attached shield (m).
    stcl : float
        Clearance above crane to roof (m).
    fndt : float
        Foundation thickness (m).
    mbvfac : float
        Maintenance building volume factor.
    wsvfac : float
        Warm shop volume factor.

    Returns
    -------
    tuple[float, float]
        (rmbv, wsv): volume of the reactor maintenance building and of the
        warm shop (m3).
    """
    # The reactor maintenance building includes the hot cells, the
    # decontamination chamber, the transfer corridors, and the waste
    # treatment building.  The dimensions of these areas are scaled
    # from a reference design based on the shield sector size.

    # Transport corridor size
    # hcwt : hot cell wall thickness, m
    tcw = shro - shri + 4.0e0 * trcl
    tcl = 5.0e0 * tcw + 2.0e0 * hcwt

    # Decontamination cell size
    dcw = 2.0e0 * tcw + 1.0e0

    # Hot cell size
    # hccl : clearance around components in hot cell, m
    hcw = shro - shri + 3.0e0 * hccl + 2.0e0
    hcl = 3.0e0 * (shro - shri) + 4.0e0 * hccl + tcw

    # Maintenance building dimensions
    rmbw = hcw + dcw + 3.0e0 * hcwt
    rmbl = hcl + 2.0e0 * hcwt

    # Height
    # wgt2 : hot cell crane capacity (kg)
    #        Calculated if 0 is input
    wgts = wgt2 if wgt2 > 1.0e0 else shmf * shm / n_tf_coils

    cran = 9.41e-6 * wgts + 5.1e0
    rmbh = 10.0e0 + shh + trcl + cran + stcl + fndt
    tch = shh + stcl + fndt

    # Volume
    rmbv = mbvfac * rmbw * rmbl * rmbh + tcw * tcl * tch

    # Warm shop and hot cell gallery
    wsa = (rmbw + 7.0e0) * 20.0e0 + rmbl * 7.0e0
    wsv = wsvfac * wsa * rmbh
    return rmbv, wsv


def _iter_cryogenic_building_volume(helpow: float) -> float:
    """Return the ITER cryogenic building volume (m3).

    Parameters
    ----------
    helpow : float
        Total cryogenic load (W).

    Returns
    -------
    float
        Volume of the cryogenic building (m3), scaled with the load.
    """
    return 55.0e0 * helpow**0.5


def _iter_electrical_building_volume(
    tfcbv: float, pfbldgm3: float, esbldgm3: float, pibv: float
) -> float:
    """Return the ITER electrical buildings volume (m3).

    Parameters
    ----------
    tfcbv : float
        TF coil building volume (m3).
    pfbldgm3 : float
        PF coil building volume (m3).
    esbldgm3 : float
        Energy storage building volume (m3); forced to zero if no energy
        storage is required (i_pulsed_plant=0).
    pibv : float
        Power injection building volume (m3).

    Returns
    -------
    float
        Total electrical buildings volume (m3).
    """
    return tfcbv + pfbldgm3 + esbldgm3 + pibv


def _iter_effective_floor_area(
    rbv: float,
    rmbv: float,
    wsv: float,
    triv: float,
    elev: float,
    conv: float,
    cryv: float,
    admv: float,
    shov: float,
) -> float:
    """Return the ITER effective floor area for the ac power module (m2).

    Parameters
    ----------
    rbv : float
        Reactor building volume (m3).
    rmbv : float
        Reactor maintenance building volume (m3).
    wsv : float
        Warm shop volume (m3).
    triv : float
        Tritium building volume (m3).
    elev : float
        Electrical building volume (m3).
    conv : float
        Control building volume (m3).
    cryv : float
        Cryogenics building volume (m3).
    admv : float
        Administration building volume (m3).
    shov : float
        Shops volume (m3).

    Returns
    -------
    float
        Effective floor area (m2), assuming a 6 m average storey height.
    """
    return (rbv + rmbv + wsv + triv + elev + conv + cryv + admv + shov) / 6.0e0


def _iter_nuclear_building_volume(
    vrci: float, rmbv: float, wsv: float, triv: float, cryv: float
) -> float:
    """Return the total volume of the ITER nuclear buildings (m3).

    Parameters
    ----------
    vrci : float
        Internal volume of reactor building (m3).
    rmbv : float
        Reactor maintenance building volume (m3).
    wsv : float
        Warm shop volume (m3).
    triv : float
        Tritium building volume (m3).
    cryv : float
        Cryogenics building volume (m3).

    Returns
    -------
    float
        Total volume of nuclear buildings (m3).
    """
    return vrci + rmbv + wsv + triv + cryv


def _chapman_reactor_hall_base(
    r_pf_coil_outer_max: float,
    r_cryostat_inboard: float,
    tf_radial_dim: float,
    bioshld_thk: float,
    reactor_clrnc: float,
    transp_clrnc: float,
    crane_clrnc_h: float,
    tf_vertical_dim: float,
    cryostat_clrnc: float,
    ground_clrnc: float,
    crane_arm_h: float,
) -> tuple[float, float, float]:
    """Return the Chapman reactor hall base width, length and height (m).

    Parameters
    ----------
    r_pf_coil_outer_max : float
        Largest PF coil outer radius (m).
    r_cryostat_inboard : float
        Cryostat radius (m).
    tf_radial_dim : float
        Radial width of the TF coil (m).
    bioshld_thk : float
        Biological shielding thickness around the reactor (m).
    reactor_clrnc : float
        Clearance around reactor (m).
    transp_clrnc : float
        Transportation clearance between components (m).
    crane_clrnc_h : float
        Clearance to ceiling for crane operation (m).
    tf_vertical_dim : float
        Full height of the TF coil (m).
    cryostat_clrnc : float
        Clearance from TF coil to cryostat (m).
    ground_clrnc : float
        Clearance beneath TF coil (m).
    crane_arm_h : float
        Crane arm height (m).

    Returns
    -------
    tuple[float, float, float]
        (reactor_hall_w, reactor_hall_l, reactor_hall_h): the base internal
        hall width, length and height (m) before HCD and fuel-cycle
        extensions.
    """
    # Lateral size driven by radial width of largest component, from:
    #  PF coil max radius, cryostat radius, TF coil outer radius
    width_reactor_piece = max(r_pf_coil_outer_max, r_cryostat_inboard, tf_radial_dim)
    # Allow for biological shielding around reactor
    width_reactor_piece += bioshld_thk

    # Calculate key-width of building (m)
    # include radial width of largest component *twice*, to allow for construction;
    # include clearance around reactor, transportation clearance between components,
    # clearance to building wall for crane operation
    key_width = (
        (2.0e0 * width_reactor_piece) + reactor_clrnc + transp_clrnc + crane_clrnc_h
    )

    # Width of reactor building
    # allows for laydown of large components during construction
    reactor_hall_w = 3.0e0 * key_width

    # Length of reactor building
    reactor_hall_l = 3.0e0 * key_width

    # Calculate vertical clearance required (above and below reactor):
    # include clearance around reactor, transportation clearance between components,
    # clearance from TF coil to cryostat, clearance beneath TF coil,
    # clearance to ceiling for crane operation, crane arm height
    height_clrnc = (
        reactor_clrnc
        + transp_clrnc
        + cryostat_clrnc
        + ground_clrnc
        + crane_clrnc_h
        + crane_arm_h
    )

    # Height of reactor building
    # include height of TF coil *twice*, to allow for construction/maintenance
    reactor_hall_h = (2.0e0 * tf_vertical_dim) + height_clrnc
    return reactor_hall_w, reactor_hall_l, reactor_hall_h


def _chapman_nbi_hall_length(
    reactor_hall_l: float, nbi_sys_l: float, reactor_clrnc: float, transp_clrnc: float
) -> float:
    """Return the Chapman reactor hall length extended for an in-hall NBI
    HCD system (m).

    Parameters
    ----------
    reactor_hall_l : float
        Current reactor hall length (m).
    nbi_sys_l : float
        NBI system length (m).
    reactor_clrnc : float
        Clearance around reactor (m).
    transp_clrnc : float
        Transportation clearance between components (m).

    Returns
    -------
    float
        Extended reactor hall length (m).
    """
    return reactor_hall_l + nbi_sys_l + reactor_clrnc + transp_clrnc


def _chapman_nbi_hall_width(
    reactor_hall_w: float, nbi_sys_w: float, reactor_clrnc: float, transp_clrnc: float
) -> float:
    """Return the Chapman reactor hall width extended for an in-hall NBI
    HCD system (m).

    Parameters
    ----------
    reactor_hall_w : float
        Current reactor hall width (m).
    nbi_sys_w : float
        NBI system width (m).
    reactor_clrnc : float
        Clearance around reactor (m).
    transp_clrnc : float
        Transportation clearance between components (m).

    Returns
    -------
    float
        Extended reactor hall width (m).
    """
    return reactor_hall_w + nbi_sys_w + reactor_clrnc + transp_clrnc


def _chapman_hcd_building(
    hcd_building_l: float, hcd_building_w: float, hcd_building_h: float
) -> tuple[float, float]:
    """Return the Chapman external HCD (EC/EBW) building footprint and
    volume.

    Parameters
    ----------
    hcd_building_l : float
        External HCD building length (m).
    hcd_building_w : float
        External HCD building width (m).
    hcd_building_h : float
        External HCD building height (m).

    Returns
    -------
    tuple[float, float]
        (hcd_building_area, hcd_building_vol): footprint (m2) and volume
        (m3) of the external HCD building.
    """
    # Assume external building designed for EC or EBW is appropriate
    hcd_building_area = hcd_building_l * hcd_building_w
    hcd_building_vol = hcd_building_area * hcd_building_h
    return hcd_building_area, hcd_building_vol


def _chapman_fuel_cycle_hall_length(
    reactor_hall_l: float, fc_building_l: float
) -> float:
    """Return the Chapman reactor hall length extended for fuel cycle
    facilities (m).

    Parameters
    ----------
    reactor_hall_l : float
        Current reactor hall length (m).
    fc_building_l : float
        Fuel cycle facility length (m).

    Returns
    -------
    float
        Extended reactor hall length (m).
    """
    return reactor_hall_l + fc_building_l


def _chapman_fuel_cycle_hall_width(reactor_hall_w: float, fc_building_w: float) -> float:
    """Return the Chapman reactor hall width extended for fuel cycle
    facilities (m).

    Parameters
    ----------
    reactor_hall_w : float
        Current reactor hall width (m).
    fc_building_w : float
        Fuel cycle facility width (m).

    Returns
    -------
    float
        Extended reactor hall width (m).
    """
    return reactor_hall_w + fc_building_w


def _chapman_reactor_hall_volumes(
    reactor_hall_l: float, reactor_hall_w: float, reactor_hall_h: float
) -> tuple[float, float]:
    """Return the Chapman reactor hall internal footprint and volume.

    Parameters
    ----------
    reactor_hall_l : float
        Reactor hall length (m).
    reactor_hall_w : float
        Reactor hall width (m).
    reactor_hall_h : float
        Reactor hall height (m).

    Returns
    -------
    tuple[float, float]
        (reactor_hall_area, reactor_hall_vol): internal footprint (m2) and
        volume (m3).
    """
    reactor_hall_area = reactor_hall_l * reactor_hall_w
    reactor_hall_vol = reactor_hall_area * reactor_hall_h
    return reactor_hall_area, reactor_hall_vol


def _chapman_reactor_building_external(
    reactor_hall_l: float,
    reactor_hall_w: float,
    reactor_hall_h: float,
    reactor_wall_thk: float,
    reactor_roof_thk: float,
    reactor_fndtn_thk: float,
) -> tuple[float, float, float, float, float]:
    """Return the Chapman reactor building external dimensions, footprint
    and volume.

    Parameters
    ----------
    reactor_hall_l : float
        Reactor hall length (m).
    reactor_hall_w : float
        Reactor hall width (m).
    reactor_hall_h : float
        Reactor hall height (m).
    reactor_wall_thk : float
        Reactor building wall thickness (m).
    reactor_roof_thk : float
        Reactor building roof thickness (m).
    reactor_fndtn_thk : float
        Reactor building foundation thickness (m).

    Returns
    -------
    tuple[float, float, float, float, float]
        (reactor_building_l, reactor_building_w, reactor_building_h,
        reactor_building_area, reactor_building_vol): external length, width
        and height (m), footprint (m2) and volume (m3).
    """
    reactor_building_l = reactor_hall_l + 2.0e0 * reactor_wall_thk
    reactor_building_w = reactor_hall_w + 2.0e0 * reactor_wall_thk
    reactor_building_h = reactor_hall_h + reactor_roof_thk + reactor_fndtn_thk

    reactor_building_area = reactor_building_l * reactor_building_w

    reactor_building_vol = reactor_building_area * reactor_building_h
    return (
        reactor_building_l,
        reactor_building_w,
        reactor_building_h,
        reactor_building_area,
        reactor_building_vol,
    )


def _chapman_reactor_basement(
    reactor_hall_w: float,
    tf_vertical_dim: float,
    transp_clrnc: float,
    crane_clrnc_h: float,
    crane_arm_h: float,
) -> tuple[float, float]:
    """Return the Chapman reactor maintenance basement footprint and
    volume.

    The basement sits directly beneath the reactor enabling the downwards
    extraction of hot components; the footprint is oversized to include a
    tunnel to the hot cell storage/maintenance building.

    Parameters
    ----------
    reactor_hall_w : float
        Reactor hall width (m); the basement is square on this width.
    tf_vertical_dim : float
        Full height of the TF coil (m).
    transp_clrnc : float
        Transportation clearance between components (m).
    crane_clrnc_h : float
        Clearance to ceiling for crane operation (m).
    crane_arm_h : float
        Crane arm height (m).

    Returns
    -------
    tuple[float, float]
        (reactor_basement_area, reactor_basement_vol): footprint (m2) and
        volume (m3).
    """
    reactor_basement_l = reactor_hall_w
    reactor_basement_w = reactor_hall_w
    reactor_basement_area = reactor_basement_l * reactor_basement_w

    # basement height still includes some clearances
    reactor_basement_h = tf_vertical_dim + transp_clrnc + crane_clrnc_h + crane_arm_h

    reactor_basement_vol = reactor_basement_area * reactor_basement_h
    return reactor_basement_area, reactor_basement_vol


def _chapman_reactor_building_total(
    reactor_building_vol: float, reactor_basement_vol: float
) -> float:
    """Return the Chapman reactor building plus basement volume (m3).

    Parameters
    ----------
    reactor_building_vol : float
        Reactor building external volume (m3).
    reactor_basement_vol : float
        Reactor basement volume (m3).

    Returns
    -------
    float
        Combined reactor building and basement volume (m3).
    """
    return reactor_building_vol + reactor_basement_vol


def _chapman_inboard_hotcell_volume(
    z_tf_inside_half: float,
    dr_tf_inboard: float,
    dr_tf_shld_gap: float,
    dz_shld_thermal: float,
    dz_shld_vv_gap: float,
    dr_shld_inboard: float,
    dr_blkt_inboard: float,
    dr_fw_inboard: float,
    rmajor: float,
    rminor: float,
    dr_fw_plasma_gap_inboard: float,
    n_tf_coils: float,
    life_plant: float,
    qnty_sfty_fac: float,
    hot_sepdist: float,
) -> float:
    """Return the Chapman hot cell storage volume for the inboard shield-
    blanket-first wall component (m3).

    Parameters
    ----------
    z_tf_inside_half : float
        Mid-plane to TF coil inside edge (m).
    dr_tf_inboard : float
        Inboard TF leg thickness (m).
    dr_tf_shld_gap : float
        TF coil to shield gap (m).
    dz_shld_thermal : float
        Thermal shield thickness (m).
    dz_shld_vv_gap : float
        Shield to vacuum vessel gap (m).
    dr_shld_inboard : float
        Inboard shield thickness (m).
    dr_blkt_inboard : float
        Inboard blanket thickness (m).
    dr_fw_inboard : float
        Inboard first wall thickness (m).
    rmajor : float
        Major radius (m).
    rminor : float
        Minor radius (m).
    dr_fw_plasma_gap_inboard : float
        Plasma to inboard first wall gap (m).
    n_tf_coils : float
        Number of TF coils (toroidal segmentation).
    life_plant : float
        Plant lifetime (years).
    qnty_sfty_fac : float
        Quantity safety factor on component numbers.
    hot_sepdist : float
        Hot separation distance for stored components (m).

    Returns
    -------
    float
        Total storage volume for the required supply of inboard components
        (m3).
    """
    # Inboard 'component': shield, blanket, first wall:
    # find height, maximum radial dimension, maximum toroidal dimension
    hcomp_height = 2 * (
        z_tf_inside_half
        - (dr_tf_inboard + dr_tf_shld_gap + dz_shld_thermal + dz_shld_vv_gap)
    )
    hcomp_rad_thk = dr_shld_inboard + dr_blkt_inboard + dr_fw_inboard
    hcomp_tor_thk = (
        2
        * np.pi
        * (
            rmajor
            - (
                rminor
                + dr_fw_plasma_gap_inboard
                + dr_fw_inboard
                + dr_blkt_inboard
                + dr_shld_inboard
            )
        )
    ) / n_tf_coils
    # find footprint and volume for storing component
    hcomp_footprint = (hcomp_height + hot_sepdist) * (
        max(hcomp_rad_thk, hcomp_tor_thk) + hot_sepdist
    )
    hcomp_vol = hcomp_footprint * (min(hcomp_rad_thk, hcomp_tor_thk) + hot_sepdist)
    # required lifetime supply of components =
    #   ( number in build * (plant lifetime / component lifetime) )
    #    * quantity safety factor
    hcomp_req_supply = (n_tf_coils * (life_plant / life_plant)) * qnty_sfty_fac
    # total storage space for required supply of inboard shield-blanket-wall
    return hcomp_req_supply * hcomp_vol


def _chapman_outboard_hotcell_volume(
    z_tf_inside_half: float,
    dr_tf_inboard: float,
    dr_tf_shld_gap: float,
    dz_shld_thermal: float,
    dz_shld_vv_gap: float,
    dr_fw_outboard: float,
    dr_blkt_outboard: float,
    dr_shld_outboard: float,
    rmajor: float,
    rminor: float,
    dr_fw_plasma_gap_outboard: float,
    n_tf_coils: float,
    life_plant: float,
    qnty_sfty_fac: float,
    hot_sepdist: float,
) -> float:
    """Return the Chapman hot cell storage volume for the outboard wall-
    blanket-shield component (m3).

    Parameters
    ----------
    z_tf_inside_half : float
        Mid-plane to TF coil inside edge (m).
    dr_tf_inboard : float
        Inboard TF leg thickness (m).
    dr_tf_shld_gap : float
        TF coil to shield gap (m).
    dz_shld_thermal : float
        Thermal shield thickness (m).
    dz_shld_vv_gap : float
        Shield to vacuum vessel gap (m).
    dr_fw_outboard : float
        Outboard first wall thickness (m).
    dr_blkt_outboard : float
        Outboard blanket thickness (m).
    dr_shld_outboard : float
        Outboard shield thickness (m).
    rmajor : float
        Major radius (m).
    rminor : float
        Minor radius (m).
    dr_fw_plasma_gap_outboard : float
        Plasma to outboard first wall gap (m).
    n_tf_coils : float
        Number of TF coils (toroidal segmentation).
    life_plant : float
        Plant lifetime (years).
    qnty_sfty_fac : float
        Quantity safety factor on component numbers.
    hot_sepdist : float
        Hot separation distance for stored components (m).

    Returns
    -------
    float
        Total storage volume for the required supply of outboard components
        (m3).
    """
    # Outboard 'component': first wall, blanket, shield
    hcomp_height = 2 * (
        z_tf_inside_half
        - (dr_tf_inboard + dr_tf_shld_gap + dz_shld_thermal + dz_shld_vv_gap)
    )
    hcomp_rad_thk = dr_fw_outboard + dr_blkt_outboard + dr_shld_outboard
    hcomp_tor_thk = (
        2
        * np.pi
        * (
            rmajor
            + rminor
            + dr_fw_plasma_gap_outboard
            + dr_fw_outboard
            + dr_blkt_outboard
            + dr_shld_outboard
        )
    ) / n_tf_coils
    hcomp_footprint = (hcomp_height + hot_sepdist) * (
        max(hcomp_rad_thk, hcomp_tor_thk) + hot_sepdist
    )
    hcomp_vol = hcomp_footprint * (min(hcomp_rad_thk, hcomp_tor_thk) + hot_sepdist)
    hcomp_req_supply = (n_tf_coils * (life_plant / life_plant)) * qnty_sfty_fac
    # total storage space for required supply of outboard wall-blanket-shield
    return hcomp_req_supply * hcomp_vol


def _chapman_divertor_hotcell_volume(
    dz_divertor: float,
    rminor: float,
    rmajor: float,
    n_tf_coils: float,
    life_plant: float,
    life_div_fpy: float,
    qnty_sfty_fac: float,
    hot_sepdist: float,
) -> float:
    """Return the Chapman hot cell storage volume for divertor segments
    (m3).

    Parameters
    ----------
    dz_divertor : float
        Divertor height (m).
    rminor : float
        Minor radius (m).
    rmajor : float
        Major radius (m).
    n_tf_coils : float
        Number of TF coils (toroidal segmentation).
    life_plant : float
        Plant lifetime (years).
    life_div_fpy : float
        Divertor first pass lifetime (years).
    qnty_sfty_fac : float
        Quantity safety factor on component numbers.
    hot_sepdist : float
        Hot separation distance for stored components (m).

    Returns
    -------
    float
        Total storage volume for the required supply of divertor segments
        (m3).
    """
    # Note: this estimation developed before the divertor design has been finalised
    hcomp_height = dz_divertor
    hcomp_rad_thk = 2 * rminor
    hcomp_tor_thk = rmajor + rminor
    hcomp_footprint = (hcomp_height + hot_sepdist) * (
        max(hcomp_rad_thk, hcomp_tor_thk) + hot_sepdist
    )
    hcomp_vol = hcomp_footprint * (min(hcomp_rad_thk, hcomp_tor_thk) + hot_sepdist)
    hcomp_req_supply = (n_tf_coils * (life_plant / life_div_fpy)) * qnty_sfty_fac
    # total storage space for required supply of divertor segments
    return hcomp_req_supply * hcomp_vol


def _chapman_centre_post_hotcell_volume(
    z_tf_inside_half: float,
    centre_post_thickness: float,
    life_plant: float,
    cplife: float,
    qnty_sfty_fac: float,
    hot_sepdist: float,
) -> float:
    """Return the Chapman hot cell storage volume for the centre post
    (m3).

    Parameters
    ----------
    z_tf_inside_half : float
        Mid-plane to TF coil inside edge (m).
    centre_post_thickness : float
        Centre post radial thickness (m); selected by the caller from the
        centre post top radius or the inboard TF leg thickness.
    life_plant : float
        Plant lifetime (years).
    cplife : float
        Centre post lifetime (years).
    qnty_sfty_fac : float
        Quantity safety factor on component numbers.
    hot_sepdist : float
        Hot separation distance for stored components (m).

    Returns
    -------
    float
        Total storage volume for the required supply of centre posts (m3).
    """
    hcomp_height = 2 * z_tf_inside_half

    hcomp_footprint = (hcomp_height + hot_sepdist) * (
        centre_post_thickness + hot_sepdist
    )
    hcomp_vol = hcomp_footprint * (centre_post_thickness + hot_sepdist)
    hcomp_req_supply = (life_plant / cplife) * qnty_sfty_fac
    # total storage space for required supply of centre posts
    return hcomp_req_supply * hcomp_vol


def _chapman_hotcell_volume(
    ib_hotcell_vol: float,
    ob_hotcell_vol: float,
    div_hotcell_vol: float,
    cp_hotcell_vol: float,
) -> float:
    """Return the total Chapman hot cell internal volume (m3).

    Parameters
    ----------
    ib_hotcell_vol : float
        Inboard component storage volume (m3).
    ob_hotcell_vol : float
        Outboard component storage volume (m3).
    div_hotcell_vol : float
        Divertor segment storage volume (m3).
    cp_hotcell_vol : float
        Centre post storage volume (m3).

    Returns
    -------
    float
        Building required internal hot cell volume (m3).
    """
    return ib_hotcell_vol + ob_hotcell_vol + div_hotcell_vol + cp_hotcell_vol


def _chapman_hotcell_envelope(
    hotcell_vol: float,
    hotcell_h: float,
    reactor_wall_thk: float,
    reactor_roof_thk: float,
    reactor_fndtn_thk: float,
) -> tuple[float, float, float]:
    """Return the Chapman hot cell facility footprints and external volume.

    Parameters
    ----------
    hotcell_vol : float
        Building required internal hot cell volume (m3).
    hotcell_h : float
        Assumed hot cell building height (m).
    reactor_wall_thk : float
        Reactor building wall thickness (m); used for the hot cell too.
    reactor_roof_thk : float
        Reactor building roof thickness (m); used for the hot cell too.
    reactor_fndtn_thk : float
        Reactor building foundation thickness (m); used for the hot cell
        too.

    Returns
    -------
    tuple[float, float, float]
        (hotcell_area, hotcell_area_ext, hotcell_vol_ext): internal
        footprint (m2), external footprint (m2) and external volume (m3).
        Raises ZeroDivisionError when hotcell_h is zero with a nonzero
        volume, as in the baseline.
    """
    # building required internal volume and footprint
    # assumed building height based on R Gowland's estimates
    hotcell_area = hotcell_vol / hotcell_h

    # derive estimates for length and width by assuming a square building
    hotcell_l = hotcell_area**0.5
    hotcell_w = hotcell_l

    # external dimensions include same wall and roof thicknesses as reactor building
    hotcell_area_ext = (hotcell_l + 2.0e0 * reactor_wall_thk) * (
        hotcell_w + 2.0e0 * reactor_wall_thk
    )
    hotcell_vol_ext = hotcell_area_ext * (
        hotcell_h + reactor_roof_thk + reactor_fndtn_thk
    )
    return hotcell_area, hotcell_area_ext, hotcell_vol_ext


def _chapman_reactor_auxiliary_facilities(
    chemlab_l: float,
    chemlab_w: float,
    chemlab_h: float,
    heat_sink_l: float,
    heat_sink_w: float,
    heat_sink_h: float,
    aux_build_l: float,
    aux_build_w: float,
    aux_build_h: float,
) -> tuple[float, float, float, float, float, float, float, float]:
    """Return the Chapman reactor auxiliary facility footprints and volumes.

    Derived from W. Smith's estimates of necessary facilities and their
    sizes; these values amalgamate multiple individual buildings.

    Parameters
    ----------
    chemlab_l, chemlab_w, chemlab_h : float
        Chemistry labs (RA, non-RA and environmental labs, and chemical
        treatment facilities for coolant circuits) length, width, height (m).
    heat_sink_l, heat_sink_w, heat_sink_h : float
        Heat sink facilities (aux heat sink at heat energy island, low temp
        and emergency heat sink facilities, ultimate heat sink facility to
        sea/river/cooling towers, including pumping, chemical dosing and heat
        exchangers) length, width, height (m).
    aux_build_l, aux_build_w, aux_build_h : float
        Auxiliary buildings supporting tokamak processes & systems, including
        non-RA interfacing services such as hydraulics, compressed air, chilled
        water; length, width, height (m).

    Returns
    -------
    tuple of 8 float
        (chemlab_area, chemlab_vol, heat_sink_area, heat_sink_vol,
        aux_build_area, aux_build_vol, reactor_aux_area, reactor_aux_vol):
        footprints (m2) and volumes (m3) of each facility and of the group.
    """
    chemlab_area = chemlab_l * chemlab_w
    chemlab_vol = chemlab_area * chemlab_h

    heat_sink_area = heat_sink_l * heat_sink_w
    heat_sink_vol = heat_sink_area * heat_sink_h

    aux_build_area = aux_build_l * aux_build_w
    aux_build_vol = aux_build_area * aux_build_h

    # Total auxiliary buildings supporting reactor processes & systems
    reactor_aux_area = chemlab_area + heat_sink_area + aux_build_area
    reactor_aux_vol = chemlab_vol + heat_sink_vol + aux_build_vol
    return (
        chemlab_area,
        chemlab_vol,
        heat_sink_area,
        heat_sink_vol,
        aux_build_area,
        aux_build_vol,
        reactor_aux_area,
        reactor_aux_vol,
    )


def _chapman_magnet_power_facilities(
    hcd_building_area: float,
    hcd_building_vol: float,
    magnet_trains_l: float,
    magnet_trains_w: float,
    magnet_trains_h: float,
    magnet_pulse_l: float,
    magnet_pulse_w: float,
    magnet_pulse_h: float,
) -> tuple[float, float, float, float, float, float]:
    """Return the Chapman magnet power facility footprints and volumes.

    Providing specific electrical supplies for reactor magnets; based upon
    dimensions of comparable equipment at ITER site.

    Parameters
    ----------
    hcd_building_area : float
        HCD building footprint (m2); zero for in-hall NBI.
    hcd_building_vol : float
        HCD building volume (m3); zero for in-hall NBI.
    magnet_trains_l, magnet_trains_w, magnet_trains_h : float
        Steady state power trains length, width, height (m).
    magnet_pulse_l, magnet_pulse_w, magnet_pulse_h : float
        Pulsed power for central solenoid length, width, height (m).

    Returns
    -------
    tuple of 6 float
        (magnet_trains_area, magnet_trains_vol, magnet_pulse_area,
        magnet_pulse_vol, power_buildings_area, power_buildings_vol):
        footprints (m2) and volumes (m3) of each facility and of the group.
    """
    magnet_trains_area = magnet_trains_l * magnet_trains_w
    magnet_trains_vol = magnet_trains_area * magnet_trains_h
    magnet_pulse_area = magnet_pulse_l * magnet_pulse_w
    magnet_pulse_vol = magnet_pulse_area * magnet_pulse_h

    # Total power buildings areas and volumes
    power_buildings_area = hcd_building_area + magnet_trains_area + magnet_pulse_area
    power_buildings_vol = hcd_building_vol + magnet_trains_vol + magnet_pulse_vol
    return (
        magnet_trains_area,
        magnet_trains_vol,
        magnet_pulse_area,
        magnet_pulse_vol,
        power_buildings_area,
        power_buildings_vol,
    )


def _chapman_control_facility(
    control_buildings_l: float, control_buildings_w: float, control_buildings_h: float
) -> tuple[float, float]:
    """Return the Chapman control building footprint and volume.

    Derived from W. Smith's estimates of necessary facilities and their
    sizes: includes Main Control Room, Back-up Control Room, Signal
    Processing and Distribution Centres [Safety Train A, Safety Train B],
    HP offices & Data Logging centre, Data Storage centre; these values
    amalgamate multiple individual buildings.

    Parameters
    ----------
    control_buildings_l, control_buildings_w, control_buildings_h : float
        Control buildings length, width, height (m).

    Returns
    -------
    tuple[float, float]
        (control_buildings_area, control_buildings_vol): footprint (m2) and
        volume (m3).
    """
    control_buildings_area = control_buildings_l * control_buildings_w
    control_buildings_vol = control_buildings_area * control_buildings_h
    return control_buildings_area, control_buildings_vol


def _chapman_warm_shop(
    warm_shop_l: float, warm_shop_w: float, warm_shop_h: float
) -> tuple[float, float]:
    """Return the Chapman warm shop footprint and volume.

    Values taken from W. Smith's estimates of necessary facility size:
    'hands on maintenance workshops for low RA dose equipment'.

    Parameters
    ----------
    warm_shop_l, warm_shop_w, warm_shop_h : float
        Warm shop length, width, height (m).

    Returns
    -------
    tuple[float, float]
        (warm_shop_area, warm_shop_vol): footprint (m2) and volume (m3).
    """
    warm_shop_area = warm_shop_l * warm_shop_w
    warm_shop_vol = warm_shop_area * warm_shop_h
    return warm_shop_area, warm_shop_vol


def _chapman_maintenance_facilities(
    workshop_l: float,
    workshop_w: float,
    workshop_h: float,
    robotics_l: float,
    robotics_w: float,
    robotics_h: float,
    maint_cont_l: float,
    maint_cont_w: float,
    maint_cont_h: float,
) -> tuple[float, float, float, float, float, float, float, float]:
    """Return the Chapman maintenance facility footprints and volumes.

    Derived from W. Smith's estimates of necessary facilities and their
    sizes; these values amalgamate multiple individual buildings.

    Parameters
    ----------
    workshop_l, workshop_w, workshop_h : float
        Maintenance workshops and clean rooms for components with *no*
        radiation inventory; allowance for overhead gantry and crane access;
        length, width, height (m).
    robotics_l, robotics_w, robotics_h : float
        Robot construction, testing, mock-up facilities; height allows for
        mock-up of central column, building also houses offices and
        classrooms; length, width, height (m).
    maint_cont_l, maint_cont_w, maint_cont_h : float
        Maintenance control and inspection facilities: operations centre,
        inbound inspection and QA storage facilities; length, width, height
        (m).

    Returns
    -------
    tuple of 8 float
        (workshop_area, workshop_vol, robotics_area, robotics_vol,
        maint_cont_area, maint_cont_vol, maintenance_area, maintenance_vol):
        footprints (m2) and volumes (m3) of each facility and of the group.
    """
    workshop_area = workshop_l * workshop_w
    workshop_vol = workshop_area * workshop_h

    robotics_area = robotics_l * robotics_w
    robotics_vol = robotics_area * robotics_h

    maint_cont_area = maint_cont_l * maint_cont_w
    maint_cont_vol = maint_cont_area * maint_cont_h

    maintenance_area = workshop_area + robotics_area + maint_cont_area
    maintenance_vol = workshop_vol + robotics_vol + maint_cont_vol
    return (
        workshop_area,
        workshop_vol,
        robotics_area,
        robotics_vol,
        maint_cont_area,
        maint_cont_vol,
        maintenance_area,
        maintenance_vol,
    )


def _chapman_cryogenic_cooling_facilities(
    cryomag_l: float,
    cryomag_w: float,
    cryomag_h: float,
    cryostore_l: float,
    cryostore_w: float,
    cryostore_h: float,
    auxcool_l: float,
    auxcool_w: float,
    auxcool_h: float,
) -> tuple[float, float, float, float, float, float, float, float]:
    """Return the Chapman cryogenic & cooling facility footprints and
    volumes.

    Derived from W. Smith's estimates of necessary facilities and their
    sizes.

    Parameters
    ----------
    cryomag_l, cryomag_w, cryomag_h : float
        Cryogenic buildings for magnet and fuel cycle length, width, height
        (m).
    cryostore_l, cryostore_w, cryostore_h : float
        Magnet cryo storage tanks length, width, height (m).
    auxcool_l, auxcool_w, auxcool_h : float
        Site-wide auxiliary cooling water facility, including pumping,
        chemical dosing, filtration and heat exchangers; length, width,
        height (m).

    Returns
    -------
    tuple of 8 float
        (cryomag_area, cryomag_vol, cryostore_area, cryostore_vol,
        auxcool_area, auxcool_vol, cryocool_area, cryocool_vol): footprints
        (m2) and volumes (m3) of each facility and of the group.
    """
    cryomag_area = cryomag_l * cryomag_w
    cryomag_vol = cryomag_area * cryomag_h

    cryostore_area = cryostore_l * cryostore_w
    cryostore_vol = cryostore_area * cryostore_h

    auxcool_area = auxcool_l * auxcool_w
    auxcool_vol = auxcool_area * auxcool_h

    cryocool_area = cryomag_area + cryostore_area + auxcool_area
    cryocool_vol = cryomag_vol + cryostore_vol + auxcool_vol
    return (
        cryomag_area,
        cryomag_vol,
        cryostore_area,
        cryostore_vol,
        auxcool_area,
        auxcool_vol,
        cryocool_area,
        cryocool_vol,
    )


def _chapman_electrical_facilities(
    elecdist_l: float,
    elecdist_w: float,
    elecdist_h: float,
    elecload_l: float,
    elecload_w: float,
    elecload_h: float,
    elecstore_l: float,
    elecstore_w: float,
    elecstore_h: float,
) -> tuple[float, float, float, float, float, float, float, float]:
    """Return the Chapman electrical facility footprints and volumes.

    Derived from W. Smith's estimates of necessary facilities and their
    sizes; these values amalgamate multiple individual buildings.

    Parameters
    ----------
    elecdist_l, elecdist_w, elecdist_h : float
        Transformers and electrical distribution facilities; includes main
        step down & step up transformers and substation, reactive power
        buildings; length, width, height (m).
    elecload_l, elecload_w, elecload_h : float
        Load centres (essential and non-essential supplies); length, width,
        height (m).
    elecstore_l, elecstore_w, elecstore_h : float
        Energy storage systems (batteries & flywheels) and back-up
        generators; length, width, height (m).

    Returns
    -------
    tuple of 8 float
        (elecdist_area, elecdist_vol, elecload_area, elecload_vol,
        elecstore_area, elecstore_vol, elec_buildings_area,
        elec_buildings_vol): footprints (m2) and volumes (m3) of each
        facility and of the group.
    """
    elecdist_area = elecdist_l * elecdist_w
    elecdist_vol = elecdist_area * elecdist_h

    elecload_area = elecload_l * elecload_w
    elecload_vol = elecload_area * elecload_h

    elecstore_area = elecstore_l * elecstore_w
    elecstore_vol = elecstore_area * elecstore_h

    elec_buildings_area = elecdist_area + elecload_area + elecstore_area
    elec_buildings_vol = elecdist_vol + elecload_vol + elecstore_vol
    return (
        elecdist_area,
        elecdist_vol,
        elecload_area,
        elecload_vol,
        elecstore_area,
        elecstore_vol,
        elec_buildings_area,
        elec_buildings_vol,
    )


def _chapman_turbine_hall(
    turbine_hall_l: float, turbine_hall_w: float, turbine_hall_h: float
) -> tuple[float, float]:
    """Return the Chapman turbine hall footprint and volume.

    As proposed by R. Gowland, based on assessment of 18 existing fission
    power plants: turbine hall size is largely independent of plant output
    power. The default footprint used here represents a weighted mean of
    those plants and the design of a Steam Rankine cycle turbine building,
    produced by Morsons as part of the Year 1 work.

    Parameters
    ----------
    turbine_hall_l, turbine_hall_w, turbine_hall_h : float
        Turbine hall length, width, height (m).

    Returns
    -------
    tuple[float, float]
        (turbine_hall_area, turbine_hall_vol): footprint (m2) and volume
        (m3).
    """
    turbine_hall_area = turbine_hall_l * turbine_hall_w
    turbine_hall_vol = turbine_hall_area * turbine_hall_h
    return turbine_hall_area, turbine_hall_vol


def _chapman_waste_facilities(
    ilw_smelter_l: float,
    ilw_smelter_w: float,
    ilw_smelter_h: float,
    ilw_storage_l: float,
    ilw_storage_w: float,
    ilw_storage_h: float,
    llw_storage_l: float,
    llw_storage_w: float,
    llw_storage_h: float,
    hw_storage_l: float,
    hw_storage_w: float,
    hw_storage_h: float,
    tw_storage_l: float,
    tw_storage_w: float,
    tw_storage_h: float,
) -> tuple[
    float, float, float, float, float, float, float, float, float, float, float, float
]:
    """Return the Chapman waste facility footprints and volumes.

    Derived from W. Smith's estimates of necessary facilities and their
    sizes.

    Parameters
    ----------
    ilw_smelter_l, ilw_smelter_w, ilw_smelter_h : float
        Intermediate level waste: radioactive waste melt, separation and
        size reduction facility; length, width, height (m).
    ilw_storage_l, ilw_storage_w, ilw_storage_h : float
        ILW process and storage, amalgamated buildings; length, width,
        height (m).
    llw_storage_l, llw_storage_w, llw_storage_h : float
        Low level waste process and storage, amalgamated buildings; length,
        width, height (m).
    hw_storage_l, hw_storage_w, hw_storage_h : float
        Hazardous waste process and storage, amalgamated buildings; length,
        width, height (m).
    tw_storage_l, tw_storage_w, tw_storage_h : float
        Tritiated waste store; length, width, height (m).

    Returns
    -------
    tuple of 12 float
        (ilw_smelter_area, ilw_smelter_vol, ilw_storage_area, ilw_storage_vol,
        llw_storage_area, llw_storage_vol, hw_storage_area, hw_storage_vol,
        tw_storage_area, tw_storage_vol, waste_buildings_area,
        waste_buildings_vol): footprints (m2) and volumes (m3) of each
        facility and of the group.
    """
    ilw_smelter_area = ilw_smelter_l * ilw_smelter_w
    ilw_smelter_vol = ilw_smelter_area * ilw_smelter_h
    ilw_storage_area = ilw_storage_l * ilw_storage_w
    ilw_storage_vol = ilw_storage_area * ilw_storage_h
    llw_storage_area = llw_storage_l * llw_storage_w
    llw_storage_vol = llw_storage_area * llw_storage_h
    hw_storage_area = hw_storage_l * hw_storage_w
    hw_storage_vol = hw_storage_area * hw_storage_h
    tw_storage_area = tw_storage_l * tw_storage_w
    tw_storage_vol = tw_storage_area * tw_storage_h

    # Total waste buildings areas and volumes
    waste_buildings_area = (
        ilw_smelter_area
        + ilw_storage_area
        + llw_storage_area
        + hw_storage_area
        + tw_storage_area
    )
    waste_buildings_vol = (
        ilw_smelter_vol
        + ilw_storage_vol
        + llw_storage_vol
        + hw_storage_vol
        + tw_storage_vol
    )
    return (
        ilw_smelter_area,
        ilw_smelter_vol,
        ilw_storage_area,
        ilw_storage_vol,
        llw_storage_area,
        llw_storage_vol,
        hw_storage_area,
        hw_storage_vol,
        tw_storage_area,
        tw_storage_vol,
        waste_buildings_area,
        waste_buildings_vol,
    )


def _chapman_site_services(
    gas_buildings_l: float,
    gas_buildings_w: float,
    gas_buildings_h: float,
    water_buildings_l: float,
    water_buildings_w: float,
    water_buildings_h: float,
    sec_buildings_l: float,
    sec_buildings_w: float,
    sec_buildings_h: float,
) -> tuple[float, float, float, float, float, float]:
    """Return the Chapman site services facility footprints and volumes.

    Derived from W. Smith's estimates of necessary facilities and their
    sizes; buildings grouped by function.

    Parameters
    ----------
    gas_buildings_l, gas_buildings_w, gas_buildings_h : float
        Air & gas supplies: compressed air facility, common gas systems
        facility, bottled gas storage compounds; length, width, height (m).
    water_buildings_l, water_buildings_w, water_buildings_h : float
        Water, laundry & drainage: potable water, firewater, chilled water;
        PPE laundry & respiratory protective equipment cleaning; industrial
        drains & sewage process and discharge; length, width, height (m).
    sec_buildings_l, sec_buildings_w, sec_buildings_h : float
        Site security & safety: security control centre and fire and
        ambulance garages; length, width, height (m).

    Returns
    -------
    tuple of 6 float
        (gas_buildings_area, gas_buildings_vol, water_buildings_area,
        water_buildings_vol, sec_buildings_area, sec_buildings_vol):
        footprints (m2) and volumes (m3) of each facility.
    """
    gas_buildings_area = gas_buildings_l * gas_buildings_w
    gas_buildings_vol = gas_buildings_area * gas_buildings_h

    water_buildings_area = water_buildings_l * water_buildings_w
    water_buildings_vol = water_buildings_area * water_buildings_h

    sec_buildings_area = sec_buildings_l * sec_buildings_w
    sec_buildings_vol = sec_buildings_area * sec_buildings_h
    return (
        gas_buildings_area,
        gas_buildings_vol,
        water_buildings_area,
        water_buildings_vol,
        sec_buildings_area,
        sec_buildings_vol,
    )


def _chapman_staff_facility(
    staff_buildings_area: float, staff_buildings_h: float
) -> float:
    """Return the Chapman staff services building volume (m3).

    Derived from W. Smith's estimates of necessary facilities and their
    sizes; includes main office buildings, contractor offices, staff
    restaurant and cafe, staff induction and training facilities, main gate
    and reception, access control and site pass office, occupational health
    centre. Amalgamates estimates of floor area for all individual
    buildings, uses average height.

    Parameters
    ----------
    staff_buildings_area : float
        Total staff buildings floor area (m2).
    staff_buildings_h : float
        Average staff buildings height (m).

    Returns
    -------
    float
        Staff buildings volume (m3).
    """
    return staff_buildings_area * staff_buildings_h


def _chapman_buildings_total_volume(
    reactor_hall_vol: float,
    reactor_basement_vol: float,
    hotcell_vol: float,
    reactor_aux_vol: float,
    power_buildings_vol: float,
    control_buildings_vol: float,
    warm_shop_vol: float,
    maintenance_vol: float,
    cryocool_vol: float,
    elec_buildings_vol: float,
    turbine_hall_vol: float,
    waste_buildings_vol: float,
    gas_buildings_vol: float,
    water_buildings_vol: float,
    sec_buildings_vol: float,
    staff_buildings_vol: float,
) -> float:
    """Return the total Chapman buildings volume (m3).

    Parameters
    ----------
    reactor_hall_vol : float
        Reactor hall internal volume (m3).
    reactor_basement_vol : float
        Reactor basement volume (m3).
    hotcell_vol : float
        Hot cell facility internal volume (m3).
    reactor_aux_vol : float
        Reactor auxiliary buildings volume (m3).
    power_buildings_vol : float
        Power buildings volume (m3).
    control_buildings_vol : float
        Control buildings volume (m3).
    warm_shop_vol : float
        Warm shop volume (m3).
    maintenance_vol : float
        Maintenance buildings volume (m3).
    cryocool_vol : float
        Cryogenic & cooling volume (m3).
    elec_buildings_vol : float
        Electrical buildings volume (m3).
    turbine_hall_vol : float
        Turbine hall volume (m3).
    waste_buildings_vol : float
        Waste buildings volume (m3).
    gas_buildings_vol : float
        Air & gas supplies volume (m3).
    water_buildings_vol : float
        Water, laundry & drainage volume (m3).
    sec_buildings_vol : float
        Security & safety buildings volume (m3).
    staff_buildings_vol : float
        Staff services buildings volume (m3).

    Returns
    -------
    float
        Total volume of all Chapman buildings (m3).
    """
    buildings_total_vol = 0.0e0
    buildings_total_vol = reactor_hall_vol + reactor_basement_vol
    buildings_total_vol += hotcell_vol
    buildings_total_vol += reactor_aux_vol
    buildings_total_vol += power_buildings_vol
    buildings_total_vol += control_buildings_vol
    buildings_total_vol += warm_shop_vol
    buildings_total_vol += maintenance_vol
    buildings_total_vol += cryocool_vol
    buildings_total_vol += elec_buildings_vol
    buildings_total_vol += turbine_hall_vol
    buildings_total_vol += waste_buildings_vol
    buildings_total_vol = (
        buildings_total_vol + gas_buildings_vol + water_buildings_vol + sec_buildings_vol
    )
    buildings_total_vol += staff_buildings_vol
    return buildings_total_vol


def _chapman_effective_floor_area(buildings_total_vol: float) -> float:
    """Return the Chapman effective floor area for the ac power module (m2).

    This is the total floor area (m2) across the site, allowing for multiple
    floors within buildings by assuming an average storey height of 6 m.

    Parameters
    ----------
    buildings_total_vol : float
        Total volume of all buildings (m3).

    Returns
    -------
    float
        Effective floor area (m2).
    """
    return buildings_total_vol / 6.0e0


def _chapman_nuclear_building_volume(
    reactor_build_totvol: float, hotcell_vol_ext: float
) -> float:
    """Return the total volume of the Chapman nuclear buildings (m3).

    Parameters
    ----------
    reactor_build_totvol : float
        Reactor building plus basement volume (m3).
    hotcell_vol_ext : float
        Hot cell facility external volume (m3).

    Returns
    -------
    float
        Total volume of nuclear buildings (m3).
    """
    return reactor_build_totvol + hotcell_vol_ext


class Buildings(Model):
    """

    Module containing routines for buildings calculations
    """

    def __init__(self):
        """

        Routine calling the buildings calculations.
        """
        self.outfile = constants.NOUT  # output file unit

    def output(self):
        """Output buildings information"""
        self.run(output=True)

    def run(self, output: bool = False):
        """Run the buildings models"""
        # Find TF coil radial positions:
        # outboard edge: outboard mid-leg radial position + half-thickness
        # of outboard leg; inboard edge: inboard mid-leg radial position -
        # half-thickness of inboard leg
        # Find TF coil width in radial dimension (m) and full height (m)
        #  = 2 * (mid-plane to TF coil inside edge + thickness of coil)
        tfro, tfri, tf_radial_dim, tf_vertical_dim = _tf_coil_geometry(
            self.data.build.r_tf_outboard_mid,
            self.data.build.dr_tf_outboard,
            self.data.build.r_tf_inboard_mid,
            self.data.build.dr_tf_inboard,
            self.data.build.z_tf_inside_half,
        )

        # Find mass of each TF coil, in tonnes
        tfmtn = _tf_mass_per_coil(
            self.data.tfcoil.m_tf_coils_total, self.data.tfcoil.n_tf_coils
        )

        # Calculate building areas and volumes

        if (
            BuildingsModel(self.data.buildings.i_bldgs_size)
            == BuildingsModel.CHAPMAN_2024
        ):
            # Updated building estimates
            self.bldgs_sizes(output, tf_radial_dim, tf_vertical_dim)

        else:
            # Previous estimation work
            (
                self.data.buildings.cryvol,
                self.data.buildings.volrci,
                self.data.buildings.rbvol,
                self.data.buildings.rmbvol,
                self.data.buildings.wsvol,
                self.data.buildings.elevol,
            ) = self.bldgs(
                output,
                self.data.pf_coil.r_pf_coil_outer_max,
                self.data.pf_coil.m_pf_coil_max,
                tfro,
                tfri,
                tf_vertical_dim,
                tfmtn,
                self.data.tfcoil.n_tf_coils,
                self.data.build.r_shld_outboard_outer,
                self.data.build.r_shld_inboard_inner,
                _iter_shield_height(
                    self.data.build.z_tf_inside_half,
                    self.data.build.dz_shld_vv_gap,
                    self.data.build.dz_vv_upper,
                    self.data.build.dz_vv_lower,
                ),
                self.data.fwbs.whtshld,
                self.data.fwbs.r_cryostat_inboard,
                self.data.heat_transport.helpow,
            )

    def bldgs(
        self,
        output: bool,
        pfr,
        pfm,
        tfro,
        tfri,
        tfh,
        tfm,
        n_tf_coils,
        shro,
        shri,
        shh,
        shm,
        crr,
        helpow,
    ):
        """Determines the sizes of the plant buildings



        This routine determines the size of the plant buildings.
        The reactor building and maintenance building are sized
        based on the tokamak dimensions. The cryogenic building volume is
        scaled based on the total cryogenic load. The other building
        sizes are input from other modules or by the user.
        This routine was modified to include fudge factors (fac1,2,...)
        to fit the ITER design, September 1990 (J. Galambos).

        Parameters
        ----------
        output:

        pfr :
             largest PF coil outer radius, m
        pfm :
            largest PF coil mass, tonne
        tfro :
            outer radius of TF coil, m
        tfri :
            inner radius of TF coil, m
        tfh :
            full height of TF coil, m
        tfm :
            mass of one TF coil, tonne
        n_tf_coils :
            number of tf coils
        shro :
            outer radius of attached shield, m
        shri :
            inner radius of attached shield, m
        shh :
            height of attached shield, m
        shm :
            total mass of attached shield, kg
        crr :
            outer radius of common cryostat, m
        helpow :
            total cryogenic load, W

        Returns
        -------
        cryv:
            volume of cryogenic building, m3
        vrci:
            inner volume of reactor building, m3
        rbv:
            outer volume of reactor building, m3
        rmbv:
            volume of reactor maintenance building, m3
        wsv:
            volume of warm shop, m3
        elev:
            volume of electrical buildings, m3
        """
        # Reactor building
        bmr, sectl, layl = _iter_reactor_building_geometry(
            crr, pfr, tfro, tfri, shro, shri
        )
        wrbi = _iter_reactor_building_wall_radius(
            bmr,
            sectl,
            self.data.buildings.rxcl,
            self.data.buildings.trcl,
            self.data.buildings.row,
        )
        self.data.buildings.wrbi = wrbi

        # Laydown, crane height and internal/external reactor building
        # dimensions and volume
        drbi, hrbi, vrci = _iter_reactor_building_internal(
            wrbi,
            bmr,
            sectl,
            layl,
            self.data.buildings.rxcl,
            self.data.buildings.trcl,
            self.data.buildings.wgt,
            self.data.buildings.shmf,
            shm,
            n_tf_coils,
            pfm,
            tfm,
            self.data.buildings.clh2,
            tfh,
            self.data.buildings.dz_tf_cryostat,
            self.data.buildings.stcl,
            self.data.buildings.rbvfac,
        )
        if np.isinf(vrci):
            logger.error("vrci is inf. Kludging to 1e10.")
            vrci = 1e10

        rbv = _iter_reactor_building_external_volume(
            wrbi,
            drbi,
            hrbi,
            self.data.buildings.rbwt,
            self.data.buildings.rbrt,
            self.data.buildings.fndt,
            self.data.buildings.rbvfac,
        )

        # Maintenance building and warm shop
        rmbv, wsv = _iter_maintenance_building_volumes(
            shro,
            shri,
            self.data.buildings.trcl,
            self.data.buildings.hcwt,
            self.data.buildings.hccl,
            self.data.buildings.wgt2,
            self.data.buildings.shmf,
            shm,
            n_tf_coils,
            shh,
            self.data.buildings.stcl,
            self.data.buildings.fndt,
            self.data.buildings.mbvfac,
            self.data.buildings.wsvfac,
        )

        # Cryogenic building volume
        cryv = _iter_cryogenic_building_volume(helpow)
        # Other building volumes
        # pibv : power injection building volume, m3
        # esbldgm3 is forced to be zero if no energy storage is required
        # (i_pulsed_plant=0)
        elev = _iter_electrical_building_volume(
            self.data.buildings.tfcbv,
            self.data.buildings.pfbldgm3,
            self.data.buildings.esbldgm3,
            self.data.buildings.pibv,
        )

        # Calculate effective floor area for ac power module
        self.data.buildings.a_plant_floor_effective = _iter_effective_floor_area(
            rbv,
            rmbv,
            wsv,
            self.data.buildings.triv,
            elev,
            self.data.buildings.conv,
            cryv,
            self.data.buildings.admv,
            self.data.buildings.shov,
        )
        self.data.buildings.admvol = self.data.buildings.admv
        self.data.buildings.shovol = self.data.buildings.shov
        self.data.buildings.convol = self.data.buildings.conv

        # Total volume of nuclear buildings
        self.data.buildings.volnucb = _iter_nuclear_building_volume(
            vrci, rmbv, wsv, self.data.buildings.triv, cryv
        )

        # Output !
        # !!!!!!!!!

        if output:
            po.oheadr(self.outfile, "Plant Buildings System")
            po.ovarre(
                self.outfile, "Internal volume of reactor building (m3)", "(vrci)", vrci
            )
            po.ovarre(
                self.outfile,
                "Dist from centre of torus to bldg wall (m)",
                "(wrbi)",
                self.data.buildings.wrbi,
            )
            po.ovarre(
                self.outfile,
                "Effective floor area (m2)",
                "(a_plant_floor_effective)",
                self.data.buildings.a_plant_floor_effective,
            )
            po.ovarre(self.outfile, "Reactor building volume (m3)", "(rbv)", rbv)
            po.ovarre(
                self.outfile, "Reactor maintenance building volume (m3)", "(rmbv)", rmbv
            )
            po.ovarre(self.outfile, "Warmshop volume (m3)", "(wsv)", wsv)
            po.ovarre(
                self.outfile,
                "Tritium building volume (m3)",
                "(triv)",
                self.data.buildings.triv,
            )
            po.ovarre(self.outfile, "Electrical building volume (m3)", "(elev)", elev)
            po.ovarre(
                self.outfile,
                "Control building volume (m3)",
                "(conv)",
                self.data.buildings.conv,
            )
            po.ovarre(self.outfile, "Cryogenics building volume (m3)", "(cryv)", cryv)
            po.ovarre(
                self.outfile,
                "Administration building volume (m3)",
                "(admv)",
                self.data.buildings.admv,
            )
            po.ovarre(
                self.outfile, "Shops volume (m3)", "(shov)", self.data.buildings.shov
            )
            po.ovarre(
                self.outfile,
                "Total volume of nuclear buildings (m3)",
                "(volnucb)",
                self.data.buildings.volnucb,
            )

        return cryv, vrci, rbv, rmbv, wsv, elev

    def bldgs_sizes(self, output, tf_radial_dim, tf_vertical_dim):
        """Subroutine that estimates the sizes (footprints and volumes) of
        buildings within a fusion power plant.
        Some estimates are scaled with parameters of the fusion plant,
        some are based on engineering/specialist assumptions,
        some are derived from footprints/volumes based on
        assessment of other power plants and/or similar facilities.
        !!


        Parameters
        ----------
        output :

        tf_radial_dim :

        tf_vertical_dim :

        """
        # Reactor building
        reactor_hall_w, reactor_hall_l, reactor_hall_h = _chapman_reactor_hall_base(
            self.data.pf_coil.r_pf_coil_outer_max,
            self.data.fwbs.r_cryostat_inboard,
            tf_radial_dim,
            self.data.buildings.bioshld_thk,
            self.data.buildings.reactor_clrnc,
            self.data.buildings.transp_clrnc,
            self.data.buildings.crane_clrnc_h,
            tf_vertical_dim,
            self.data.buildings.cryostat_clrnc,
            self.data.buildings.ground_clrnc,
            self.data.buildings.crane_arm_h,
        )
        self.data.buildings.reactor_hall_w = reactor_hall_w
        self.data.buildings.reactor_hall_l = reactor_hall_l
        self.data.buildings.reactor_hall_h = reactor_hall_h

        # Heating and Current Drive facility
        # Dimensions based upon estimates from M. Henderson, HCD Development Group
        # self.data.current_drive.i_hcd_primary = switch for current drive model
        if (
            CurrentDriveModel(self.data.current_drive.i_hcd_primary).method
            == CurrentDriveMethodType.NEUTRAL_BEAM
        ):
            # NBI technology will be situated within the reactor building
            self.data.buildings.reactor_hall_l = _chapman_nbi_hall_length(
                self.data.buildings.reactor_hall_l,
                self.data.buildings.nbi_sys_l,
                self.data.buildings.reactor_clrnc,
                self.data.buildings.transp_clrnc,
            )
            self.data.buildings.reactor_hall_w = _chapman_nbi_hall_width(
                self.data.buildings.reactor_hall_w,
                self.data.buildings.nbi_sys_w,
                self.data.buildings.reactor_clrnc,
                self.data.buildings.transp_clrnc,
            )
            hcd_building_area = 0.0e0
            hcd_building_vol = 0.0e0
        else:
            hcd_building_area, hcd_building_vol = _chapman_hcd_building(
                self.data.buildings.hcd_building_l,
                self.data.buildings.hcd_building_w,
                self.data.buildings.hcd_building_h,
            )

        # Fuel Cycle facilities: include within reactor building
        # Dimensions based upon estimates from W. Smith
        self.data.buildings.reactor_hall_l = _chapman_fuel_cycle_hall_length(
            self.data.buildings.reactor_hall_l, self.data.buildings.fc_building_l
        )
        self.data.buildings.reactor_hall_w = _chapman_fuel_cycle_hall_width(
            self.data.buildings.reactor_hall_w, self.data.buildings.fc_building_w
        )

        # Reactor hall internal footprint and volume
        reactor_hall_area, reactor_hall_vol = _chapman_reactor_hall_volumes(
            self.data.buildings.reactor_hall_l,
            self.data.buildings.reactor_hall_w,
            self.data.buildings.reactor_hall_h,
        )

        # Reactor building external footprint and volume
        (
            reactor_building_l,
            reactor_building_w,
            reactor_building_h,
            reactor_building_area,
            reactor_building_vol,
        ) = _chapman_reactor_building_external(
            self.data.buildings.reactor_hall_l,
            self.data.buildings.reactor_hall_w,
            self.data.buildings.reactor_hall_h,
            self.data.buildings.reactor_wall_thk,
            self.data.buildings.reactor_roof_thk,
            self.data.buildings.reactor_fndtn_thk,
        )

        # Reactor maintenance basement and tunnel
        # Architecture proposed here is a basement directly beneath the reactor enabling
        # the downwards extraction of hot components.
        # The footprint estimated here is oversized to
        # include allowance for a tunnel to the hot cell storage/maintenance building.
        reactor_basement_area, reactor_basement_vol = _chapman_reactor_basement(
            self.data.buildings.reactor_hall_w,
            tf_vertical_dim,
            self.data.buildings.transp_clrnc,
            self.data.buildings.crane_clrnc_h,
            self.data.buildings.crane_arm_h,
        )

        reactor_build_totvol = _chapman_reactor_building_total(
            reactor_building_vol, reactor_basement_vol
        )

        # Hot Cell Facility
        # Provides hot cell facilities to maintain or dismantle highly radioactive
        # components.
        # These are simplifications of R. Gowland's estimates of
        # Operational Active Waste Storage,
        # which assumes all in-vessel components used through the life of the plant
        #  will need storage.
        # The storage area required is derived from the sizes and number of components,
        # allowing for a margin in component numbers as set by the quantity safety factor
        # (self.data.buildings.qnty_sfty_fac).
        # Footprints and volumes required for storage include hot separation distance
        # (self.data.buildings.hot_sepdist).

        # Assumptions:
        # tokomak is toroidally segmented based on number of TF coils
        # (self.data.tfcoil.n_tf_coils);
        # component will be stored with the largest dimension oriented horizontally;
        # height is the largest dimension;
        # if a component lifetime == 0,
        # that component is not in the current machine build.

        # Inboard 'component': shield, blanket, first wall:
        # find height, maximum radial dimension, maximum toroidal dimension
        if self.data.costs.life_plant != 0.0e0:  # noqa: RUF069
            ib_hotcell_vol = _chapman_inboard_hotcell_volume(
                self.data.build.z_tf_inside_half,
                self.data.build.dr_tf_inboard,
                self.data.build.dr_tf_shld_gap,
                self.data.build.dz_shld_thermal,
                self.data.build.dz_shld_vv_gap,
                self.data.build.dr_shld_inboard,
                self.data.build.dr_blkt_inboard,
                self.data.build.dr_fw_inboard,
                self.data.physics.rmajor,
                self.data.physics.rminor,
                self.data.build.dr_fw_plasma_gap_inboard,
                self.data.tfcoil.n_tf_coils,
                self.data.costs.life_plant,
                self.data.buildings.qnty_sfty_fac,
                self.data.buildings.hot_sepdist,
            )

            # Outboard 'component': first wall, blanket, shield
            ob_hotcell_vol = _chapman_outboard_hotcell_volume(
                self.data.build.z_tf_inside_half,
                self.data.build.dr_tf_inboard,
                self.data.build.dr_tf_shld_gap,
                self.data.build.dz_shld_thermal,
                self.data.build.dz_shld_vv_gap,
                self.data.build.dr_fw_outboard,
                self.data.build.dr_blkt_outboard,
                self.data.build.dr_shld_outboard,
                self.data.physics.rmajor,
                self.data.physics.rminor,
                self.data.build.dr_fw_plasma_gap_outboard,
                self.data.tfcoil.n_tf_coils,
                self.data.costs.life_plant,
                self.data.buildings.qnty_sfty_fac,
                self.data.buildings.hot_sepdist,
            )
        else:
            ib_hotcell_vol = 0.0e0
            ob_hotcell_vol = 0.0e0

        # Divertor
        # Note: this estimation developed before the divertor design has been finalised
        if self.data.costs.life_div_fpy != 0.0e0:  # noqa: RUF069
            div_hotcell_vol = _chapman_divertor_hotcell_volume(
                self.data.divertor.dz_divertor,
                self.data.physics.rminor,
                self.data.physics.rmajor,
                self.data.tfcoil.n_tf_coils,
                self.data.costs.life_plant,
                self.data.costs.life_div_fpy,
                self.data.buildings.qnty_sfty_fac,
                self.data.buildings.hot_sepdist,
            )
        else:
            div_hotcell_vol = 0.0e0

        # Centre post
        if self.data.costs.cplife != 0.0e0:  # noqa: RUF069
            if self.data.tfcoil.i_tf_sup != 1:
                centre_post_thickness = self.data.build.r_cp_top
            else:
                centre_post_thickness = self.data.build.dr_tf_inboard

            cp_hotcell_vol = _chapman_centre_post_hotcell_volume(
                self.data.build.z_tf_inside_half,
                centre_post_thickness,
                self.data.costs.life_plant,
                self.data.costs.cplife,
                self.data.buildings.qnty_sfty_fac,
                self.data.buildings.hot_sepdist,
            )
        else:
            cp_hotcell_vol = 0.0e0

        # building required internal volume and footprint
        hotcell_vol = _chapman_hotcell_volume(
            ib_hotcell_vol, ob_hotcell_vol, div_hotcell_vol, cp_hotcell_vol
        )
        (hotcell_area, hotcell_area_ext, hotcell_vol_ext) = _chapman_hotcell_envelope(
            hotcell_vol,
            self.data.buildings.hotcell_h,
            self.data.buildings.reactor_wall_thk,
            self.data.buildings.reactor_roof_thk,
            self.data.buildings.reactor_fndtn_thk,
        )

        # Reactor Auxiliary Buildings
        # Derived from W. Smith's estimates of necessary facilities and their sizes;
        # these values amalgamate multiple individual buildings.
        (
            chemlab_area,
            chemlab_vol,
            heat_sink_area,
            heat_sink_vol,
            aux_build_area,
            aux_build_vol,
            reactor_aux_area,
            reactor_aux_vol,
        ) = _chapman_reactor_auxiliary_facilities(
            self.data.buildings.chemlab_l,
            self.data.buildings.chemlab_w,
            self.data.buildings.chemlab_h,
            self.data.buildings.heat_sink_l,
            self.data.buildings.heat_sink_w,
            self.data.buildings.heat_sink_h,
            self.data.buildings.aux_build_l,
            self.data.buildings.aux_build_w,
            self.data.buildings.aux_build_h,
        )

        # Magnet power facilities
        # Providing specific electrical supplies for reactor magnets;
        # based upon dimensions of comparable equipment at ITER site.
        (
            magnet_trains_area,
            magnet_trains_vol,
            magnet_pulse_area,
            magnet_pulse_vol,
            power_buildings_area,
            power_buildings_vol,
        ) = _chapman_magnet_power_facilities(
            hcd_building_area,
            hcd_building_vol,
            self.data.buildings.magnet_trains_l,
            self.data.buildings.magnet_trains_w,
            self.data.buildings.magnet_trains_h,
            self.data.buildings.magnet_pulse_l,
            self.data.buildings.magnet_pulse_w,
            self.data.buildings.magnet_pulse_h,
        )

        # Control
        # Derived from W. Smith's estimates of necessary facilities and their sizes:
        # includes Main Control Room, Back-up Control Room,
        # Signal Processing and Distribution Centres [Safety Train A, Safety Train B],
        # HP offices & Data Logging centre, Data Storage centre;
        # these values amalgamate multiple individual buildings.
        control_buildings_area, control_buildings_vol = _chapman_control_facility(
            self.data.buildings.control_buildings_l,
            self.data.buildings.control_buildings_w,
            self.data.buildings.control_buildings_h,
        )

        # Warm Shop
        # Values taken from W. Smith's estimates of necessary facility size:
        # 'hands on maintenance workshops for low RA dose equipment'
        warm_shop_area, warm_shop_vol = _chapman_warm_shop(
            self.data.buildings.warm_shop_l,
            self.data.buildings.warm_shop_w,
            self.data.buildings.warm_shop_h,
        )

        # Maintenance
        # Derived from W. Smith's estimates of necessary facilities and their sizes;
        # these values amalgamate multiple individual buildings.
        (
            workshop_area,
            workshop_vol,
            robotics_area,
            robotics_vol,
            maint_cont_area,
            maint_cont_vol,
            maintenance_area,
            maintenance_vol,
        ) = _chapman_maintenance_facilities(
            self.data.buildings.workshop_l,
            self.data.buildings.workshop_w,
            self.data.buildings.workshop_h,
            self.data.buildings.robotics_l,
            self.data.buildings.robotics_w,
            self.data.buildings.robotics_h,
            self.data.buildings.maint_cont_l,
            self.data.buildings.maint_cont_w,
            self.data.buildings.maint_cont_h,
        )

        # Cryogenic & cooling facilities
        # Derived from W. Smith's estimates of necessary facilities and their sizes.
        (
            cryomag_area,
            cryomag_vol,
            cryostore_area,
            cryostore_vol,
            auxcool_area,
            auxcool_vol,
            cryocool_area,
            cryocool_vol,
        ) = _chapman_cryogenic_cooling_facilities(
            self.data.buildings.cryomag_l,
            self.data.buildings.cryomag_w,
            self.data.buildings.cryomag_h,
            self.data.buildings.cryostore_l,
            self.data.buildings.cryostore_w,
            self.data.buildings.cryostore_h,
            self.data.buildings.auxcool_l,
            self.data.buildings.auxcool_w,
            self.data.buildings.auxcool_h,
        )

        # Electrical
        # Derived from W. Smith's estimates of necessary facilities and their sizes;
        # these values amalgamate multiple individual buildings.
        (
            elecdist_area,
            elecdist_vol,
            elecload_area,
            elecload_vol,
            elecstore_area,
            elecstore_vol,
            elec_buildings_area,
            elec_buildings_vol,
        ) = _chapman_electrical_facilities(
            self.data.buildings.elecdist_l,
            self.data.buildings.elecdist_w,
            self.data.buildings.elecdist_h,
            self.data.buildings.elecload_l,
            self.data.buildings.elecload_w,
            self.data.buildings.elecload_h,
            self.data.buildings.elecstore_l,
            self.data.buildings.elecstore_w,
            self.data.buildings.elecstore_h,
        )

        # Turbine Hall
        # As proposed by R. Gowland, based on assessment of 18 existing
        # fission power plants:
        # turbine hall size is largely independent of plant output power.
        # The default footprint used here represents a weighted mean of those plants
        # and the design of a Steam Rankine cycle turbine building,
        # produced by Morsons as part of the Year 1 work.
        turbine_hall_area, turbine_hall_vol = _chapman_turbine_hall(
            self.data.buildings.turbine_hall_l,
            self.data.buildings.turbine_hall_w,
            self.data.buildings.turbine_hall_h,
        )

        # Waste
        # Derived from W. Smith's estimates of necessary facilities and their sizes.
        # The per-building footprints/volumes are consumed inside the kernel;
        # the adapter only needs the aggregate area and volume.
        (
            _ilw_smelter_area,
            _ilw_smelter_vol,
            _ilw_storage_area,
            _ilw_storage_vol,
            _llw_storage_area,
            _llw_storage_vol,
            _hw_storage_area,
            _hw_storage_vol,
            _tw_storage_area,
            _tw_storage_vol,
            waste_buildings_area,
            waste_buildings_vol,
        ) = _chapman_waste_facilities(
            self.data.buildings.ilw_smelter_l,
            self.data.buildings.ilw_smelter_w,
            self.data.buildings.ilw_smelter_h,
            self.data.buildings.ilw_storage_l,
            self.data.buildings.ilw_storage_w,
            self.data.buildings.ilw_storage_h,
            self.data.buildings.llw_storage_l,
            self.data.buildings.llw_storage_w,
            self.data.buildings.llw_storage_h,
            self.data.buildings.hw_storage_l,
            self.data.buildings.hw_storage_w,
            self.data.buildings.hw_storage_h,
            self.data.buildings.tw_storage_l,
            self.data.buildings.tw_storage_w,
            self.data.buildings.tw_storage_h,
        )

        # Site Services
        # Derived from W. Smith's estimates of necessary facilities and their sizes;
        # buildings grouped by function.
        (
            gas_buildings_area,
            gas_buildings_vol,
            water_buildings_area,
            water_buildings_vol,
            sec_buildings_area,
            sec_buildings_vol,
        ) = _chapman_site_services(
            self.data.buildings.gas_buildings_l,
            self.data.buildings.gas_buildings_w,
            self.data.buildings.gas_buildings_h,
            self.data.buildings.water_buildings_l,
            self.data.buildings.water_buildings_w,
            self.data.buildings.water_buildings_h,
            self.data.buildings.sec_buildings_l,
            self.data.buildings.sec_buildings_w,
            self.data.buildings.sec_buildings_h,
        )

        # Staff Services
        # Derived from W. Smith's estimates of necessary facilities and their sizes;
        # includes main office buildings, contractor offices, staff restaurant and cafe,
        # staff induction and training facilities, main gate and reception,
        # access control
        # and site pass office, occupational health centre.
        staff_buildings_vol = _chapman_staff_facility(
            self.data.buildings.staff_buildings_area,
            self.data.buildings.staff_buildings_h,
        )

        # Total volume of all buildings
        buildings_total_vol = _chapman_buildings_total_volume(
            reactor_hall_vol,
            reactor_basement_vol,
            hotcell_vol,
            reactor_aux_vol,
            power_buildings_vol,
            control_buildings_vol,
            warm_shop_vol,
            maintenance_vol,
            cryocool_vol,
            elec_buildings_vol,
            turbine_hall_vol,
            waste_buildings_vol,
            gas_buildings_vol,
            water_buildings_vol,
            sec_buildings_vol,
            staff_buildings_vol,
        )

        # Calculate 'effective floor area for AC power module'
        # This is the total floor area (m2) across the site, allowing for multiple floors
        # within buildings by assuming an average storey height of 6m:
        self.data.buildings.a_plant_floor_effective = _chapman_effective_floor_area(
            buildings_total_vol
        )

        # Total volume of nuclear buildings
        self.data.buildings.volnucb = _chapman_nuclear_building_volume(
            reactor_build_totvol, hotcell_vol_ext
        )

        # Output
        if output:
            po.oheadr(self.outfile, "Power Plant Buildings")
            po.ovarre(
                self.outfile,
                "Reactor hall (internal) footprint (m2)",
                "(reactor_hall_area)",
                reactor_hall_area,
            )
            po.ovarre(
                self.outfile,
                "Reactor hall (internal) volume (m3)",
                "(reactor_hall_vol)",
                reactor_hall_vol,
            )
            po.ovarre(
                self.outfile,
                "   Reactor hall length (m)",
                "(reactor_hall_l)",
                self.data.buildings.reactor_hall_l,
            )
            po.ovarre(
                self.outfile,
                "   Reactor hall width (m)",
                "(reactor_hall_w)",
                self.data.buildings.reactor_hall_w,
            )
            po.ovarre(
                self.outfile,
                "   Reactor hall height (m)",
                "(reactor_hall_h)",
                self.data.buildings.reactor_hall_h,
            )
            if (
                CurrentDriveModel(self.data.current_drive.i_hcd_primary).method
                == CurrentDriveMethodType.NEUTRAL_BEAM
            ):
                po.ocmmnt(
                    self.outfile, "   NBI HCD facility included within reactor building:"
                )
                po.ovarre(
                    self.outfile,
                    "      NBI system length (m)",
                    "(nbi_sys_l)",
                    self.data.buildings.nbi_sys_l,
                )
                po.ovarre(
                    self.outfile,
                    "      NBI system width (m)",
                    "(nbi_sys_w)",
                    self.data.buildings.nbi_sys_w,
                )

            po.ovarre(
                self.outfile,
                "Reactor building external footprint (m2)",
                "(reactor_building_area)",
                reactor_building_area,
            )
            po.ovarre(
                self.outfile,
                "Reactor building external volume (m3)",
                "(reactor_building_vol)",
                reactor_building_vol,
            )
            po.ovarre(
                self.outfile,
                "   Reactor building length (m)",
                "(reactor_building_l)",
                reactor_building_l,
            )
            po.ovarre(
                self.outfile,
                "   Reactor building width (m)",
                "(reactor_building_w)",
                reactor_building_w,
            )
            po.ovarre(
                self.outfile,
                "   Reactor building height (m)",
                "(reactor_building_h)",
                reactor_building_h,
            )
            po.ovarre(
                self.outfile,
                "Reactor basement footprint (m2)",
                "(reactor_basement_area)",
                reactor_basement_area,
            )
            po.ovarre(
                self.outfile,
                "Reactor basement volume (m3)",
                "(reactor_basement_vol)",
                reactor_basement_vol,
            )
            po.ovarre(
                self.outfile,
                "Reactor building + basement volume (m3)",
                "(reactor_build_totvol)",
                reactor_build_totvol,
            )
            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Hot cell facility internal footprint (m2)",
                "(hotcell_area)",
                hotcell_area,
            )
            po.ovarre(
                self.outfile,
                "Hot cell facility internal volume (m3)",
                "(hotcell_vol)",
                hotcell_vol,
            )
            po.ovarre(
                self.outfile,
                "Hot cell facility external footprint (m2)",
                "(hotcell_area_ext)",
                hotcell_area_ext,
            )
            po.ovarre(
                self.outfile,
                "Hot cell facility external volume (m3)",
                "(hotcell_vol_ext)",
                hotcell_vol_ext,
            )
            po.oblnkl(self.outfile)
            if self.data.current_drive.i_hcd_primary not in {5, 8}:
                po.ovarre(
                    self.outfile,
                    "HCD (EC/EBW) building footprint (m2)",
                    "(hcd_building_area)",
                    hcd_building_area,
                )
                po.ovarre(
                    self.outfile,
                    "HCD (EC/EBW) building volume (m3)",
                    "(hcd_building_vol)",
                    hcd_building_vol,
                )
                if self.data.buildings.i_bldgs_v == 1:
                    po.ovarre(
                        self.outfile,
                        "   HCD (EC/EBW) building length (m)",
                        "(hcd_building_l)",
                        self.data.buildings.hcd_building_l,
                    )
                    po.ovarre(
                        self.outfile,
                        "   HCD (EC/EBW) building width (m)",
                        "(hcd_building_w)",
                        self.data.buildings.hcd_building_w,
                    )
                    po.ovarre(
                        self.outfile,
                        "   HCD (EC/EBW) building height (m)",
                        "(hcd_building_h)",
                        self.data.buildings.hcd_building_h,
                    )
                po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Turbine hall footprint (m2)",
                "(turbine_hall_area)",
                turbine_hall_area,
            )
            po.ovarre(
                self.outfile,
                "Turbine hall volume (m3)",
                "(turbine_hall_vol)",
                turbine_hall_vol,
            )
            if self.data.buildings.i_bldgs_v == 1:
                po.ovarre(
                    self.outfile,
                    "   Turbine hall length (m)",
                    "(turbine_hall_l)",
                    self.data.buildings.turbine_hall_l,
                )
                po.ovarre(
                    self.outfile,
                    "   Turbine hall width (m)",
                    "(turbine_hall_w)",
                    self.data.buildings.turbine_hall_w,
                )
                po.ovarre(
                    self.outfile,
                    "   Turbine hall height (m)",
                    "(turbine_hall_h)",
                    self.data.buildings.turbine_hall_h,
                )

            po.oblnkl(self.outfile)
            po.ovarre(
                self.outfile,
                "Effective floor area (m2)",
                "(a_plant_floor_effective)",
                self.data.buildings.a_plant_floor_effective,
            )
            po.ovarre(
                self.outfile,
                "Total volume of nuclear buildings (m3)",
                "(volnucb)",
                self.data.buildings.volnucb,
            )

            if self.data.buildings.i_bldgs_v == 1:
                po.oblnkl(self.outfile)
                # verbose output of building sizes, areas and volumes
                po.ovarre(
                    self.outfile,
                    "Chemistry labs and facilities footprint (m2)",
                    "(chemlab_area)",
                    chemlab_area,
                )
                po.ovarre(
                    self.outfile,
                    "Chemistry labs and facilities volume (m3)",
                    "(chemlab_vol)",
                    chemlab_vol,
                )

                po.ovarre(
                    self.outfile,
                    "Reactor support buildings footprint (m2)",
                    "(aux_build_area)",
                    aux_build_area,
                )
                po.ovarre(
                    self.outfile,
                    "Reactor support buildings volume (m3)",
                    "(aux_build_vol)",
                    aux_build_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Heat sinks footprint (m2)",
                    "(heat_sink_area)",
                    heat_sink_area,
                )
                po.ovarre(
                    self.outfile,
                    "Heat sinks volume (m3)",
                    "(heat_sink_vol)",
                    heat_sink_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Reactor auxiliary buildings footprint (m2)",
                    "(reactor_aux_area)",
                    reactor_aux_area,
                )
                po.ovarre(
                    self.outfile,
                    "Reactor auxiliary buildings volume (m3)",
                    "(reactor_aux_vol)",
                    reactor_aux_vol,
                )

                po.ovarre(
                    self.outfile,
                    "Magnet trains footprint (m2)",
                    "(magnet_trains_area)",
                    magnet_trains_area,
                )
                po.ovarre(
                    self.outfile,
                    "Magnet trains volume (m3)",
                    "(magnet_trains_vol)",
                    magnet_trains_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Magnet pulse footprint (m2)",
                    "(magnet_pulse_area)",
                    magnet_pulse_area,
                )
                po.ovarre(
                    self.outfile,
                    "Magnet pulse volume (m3)",
                    "(magnet_pulse_vol)",
                    magnet_pulse_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Power buildings footprint (m2)",
                    "(power_buildings_area)",
                    power_buildings_area,
                )
                po.ovarre(
                    self.outfile,
                    "Power buildings volume (m3)",
                    "(power_buildings_vol)",
                    power_buildings_vol,
                )

                po.ovarre(
                    self.outfile,
                    "Control buildings area (m2)",
                    "(control_buildings_area)",
                    control_buildings_area,
                )
                po.ovarre(
                    self.outfile,
                    "Control buildings volume (m3)",
                    "(control_buildings_vol)",
                    control_buildings_vol,
                )

                po.ovarre(
                    self.outfile,
                    "Warm shop footprint (m2)",
                    "(warm_shop_area)",
                    warm_shop_area,
                )
                po.ovarre(
                    self.outfile,
                    "Warm shop volume (m3)",
                    "(warm_shop_vol)",
                    warm_shop_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Workshop footprint (m2)",
                    "(workshop_area)",
                    workshop_area,
                )
                po.ovarre(
                    self.outfile, "Workshop volume (m3)", "(workshop_vol)", workshop_vol
                )
                po.ovarre(
                    self.outfile,
                    "Robotics building footprint (m2)",
                    "(robotics_area)",
                    robotics_area,
                )
                po.ovarre(
                    self.outfile,
                    "Robotics building volume (m3)",
                    "(robotics_vol)",
                    robotics_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Maintenance control footprint (m2)",
                    "(maint_cont_area)",
                    maint_cont_area,
                )
                po.ovarre(
                    self.outfile,
                    "Maintenance control volume (m3)",
                    "(maint_cont_vol)",
                    maint_cont_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Maintenance buildings footprint (m2)",
                    "(maintenance_area)",
                    maintenance_area,
                )
                po.ovarre(
                    self.outfile,
                    "Maintenance buildings volume (m3)",
                    "(maintenance_vol)",
                    maintenance_vol,
                )

                po.ovarre(
                    self.outfile,
                    "Cryogenic buildings footprint (m2)",
                    "(cryomag_area)",
                    cryomag_area,
                )
                po.ovarre(
                    self.outfile,
                    "Cryogenic buildings volume (m3)",
                    "(cryomag_vol)",
                    cryomag_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Magnet cryo storage tanks footprint (m2)",
                    "(cryostore_area)",
                    cryostore_area,
                )
                po.ovarre(
                    self.outfile,
                    "Magnet cryo storage tanks volume (m3)",
                    "(cryostore_vol)",
                    cryostore_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Auxiliary cooling footprint (m2)",
                    "(auxcool_area)",
                    auxcool_area,
                )
                po.ovarre(
                    self.outfile,
                    "Auxiliary cooling volume (m3)",
                    "(auxcool_vol)",
                    auxcool_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Cryogenic & cooling total footprint (m2)",
                    "(cryocool_area)",
                    cryocool_area,
                )
                po.ovarre(
                    self.outfile,
                    "Cryogenic & cooling total volume (m3)",
                    "(cryocool_vol)",
                    cryocool_vol,
                )

                po.ovarre(
                    self.outfile,
                    "Electrical transformers footprint (m2)",
                    "(elecdist_area)",
                    elecdist_area,
                )
                po.ovarre(
                    self.outfile,
                    "Electrical transformers volume (m3)",
                    "(elecdist_vol)",
                    elecdist_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Electrical load centres footprint (m2)",
                    "(elecload_area)",
                    elecload_area,
                )
                po.ovarre(
                    self.outfile,
                    "Electrical load centres volume (m3)",
                    "(elecload_vol)",
                    elecload_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Energy storage systems footprint (m2)",
                    "(elecstore_area)",
                    elecstore_area,
                )
                po.ovarre(
                    self.outfile,
                    "Energy storage systems volume (m3)",
                    "(elecstore_vol)",
                    elecstore_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Electrical buildings total footprint (m2)",
                    "(elec_buildings_area)",
                    elec_buildings_area,
                )
                po.ovarre(
                    self.outfile,
                    "Electrical buildings total volume (m3)",
                    "(elec_buildings_vol)",
                    elec_buildings_vol,
                )

                po.ovarre(
                    self.outfile,
                    "Waste buildings footprint (m2)",
                    "(waste_buildings_area)",
                    waste_buildings_area,
                )
                po.ovarre(
                    self.outfile,
                    "Waste buildings volume (m3)",
                    "(waste_buildings_vol)",
                    waste_buildings_vol,
                )

                po.ovarre(
                    self.outfile,
                    "Air & gas supplies footprint (m2)",
                    "(gas_buildings_area)",
                    gas_buildings_area,
                )
                po.ovarre(
                    self.outfile,
                    "Air & gas supplies volume (m3)",
                    "(gas_buildings_vol)",
                    gas_buildings_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Water supplies footprint (m2)",
                    "(water_buildings_area)",
                    water_buildings_area,
                )
                po.ovarre(
                    self.outfile,
                    "Water supplies volume (m3)",
                    "(water_buildings_vol)",
                    water_buildings_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Security & Safety buildings footprint (m2)",
                    "(sec_buildings_area)",
                    sec_buildings_area,
                )
                po.ovarre(
                    self.outfile,
                    "Security & Safety buildings volume (m3)",
                    "(sec_buildings_vol)",
                    sec_buildings_vol,
                )
                po.ovarre(
                    self.outfile,
                    "Staff buildings footprint (m2)",
                    "(staff_buildings_area)",
                    self.data.buildings.staff_buildings_area,
                )
                po.ovarre(
                    self.outfile,
                    "Staff buildings volume (m3)",
                    "(staff_buildings_vol)",
                    staff_buildings_vol,
                )
