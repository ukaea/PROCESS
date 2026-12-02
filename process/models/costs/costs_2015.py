"""Module containing cost 2015 routines"""

import logging

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.model import Model

logger = logging.getLogger(__name__)


def _zeros(n: int) -> list[float]:
    """Return a fresh list of ``n`` zeros (local scratch storage)."""
    return [0.0] * n


def _value_function(x: float) -> float:
    """Separative-work value function for enrichment cost.

    V(x) = (1 - 2x) ln((1 - x) / x).
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    return (1.0e0 - 2.0e0 * x) * np.log((1.0e0 - x) / x)


def _buildings(
    cost_factor: float,
    light_build_cost_per_vol: float,
    tok_build_cost_per_vol: float,
    r_cryostat_inboard: float,
    z_cryostat_half_inside: float,
    pwpnb: float,
    helpow: float,
    r_pf_coil_outer_max: float,
    c_tf_total: float,
    n_tf_coils: float,
    e_tf_magnetic_stored_total_gj: float,
    p_plant_primary_heat_mw: float,
    p_plant_secondary_heat_mw: float,
) -> tuple[tuple[str, ...], list[float], list[float], list[float], list[float]]:
    """Building costs for rows 0-8 (labels, kref, k, cref, cost).

    Buildings use a unit cost per volume with exponent 1.
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    s_cref = _zeros(9)
    s_k = _zeros(9)
    s_kref = _zeros(9)
    s_cost = _zeros(9)

    # Power plant admin buildings cost ($)
    s_cref[0] = 129000.0e0 * light_build_cost_per_vol
    s_cost[0] = cost_factor * s_cref[0]

    # Tokamak complex excluding hot cell cost ($)
    s_cref[1] = 1100000.0e0 * tok_build_cost_per_vol
    # ITER cryostat volume (m^3)
    s_k[1] = (np.pi * r_cryostat_inboard**2) * 2.0e0 * z_cryostat_half_inside
    s_kref[1] = 18712.0e0
    s_cost[1] = cost_factor * s_cref[1] * (s_k[1] / s_kref[1])

    # Neutral beam buildings cost ($)
    s_cref[2] = 28000.0e0 * light_build_cost_per_vol
    # Scale with neutral beam wall plug power (MW)
    s_k[2] = pwpnb
    s_kref[2] = 120.0e0
    s_cost[2] = cost_factor * s_cref[2] * (s_k[2] / s_kref[2])

    # Cryoplant buildings cost ($)
    s_cref[3] = 130000.0e0 * light_build_cost_per_vol
    # Scale with the total heat load on the cryoplant at ~4.5K (kW)
    s_k[3] = helpow / 1.0e3
    s_kref[3] = 61.0e0
    s_cost[3] = cost_factor * s_cref[3] * (s_k[3] / s_kref[3])

    # PF Coil winding building cost ($)
    s_cref[4] = 190000.0e0 * light_build_cost_per_vol
    # Scale with the radius of the largest PF coil squared (m^2)
    s_k[4] = r_pf_coil_outer_max**2
    s_kref[4] = 12.4e0**2
    s_cost[4] = cost_factor * s_cref[4] * (s_k[4] / s_kref[4])

    # Magnet power supplies and related buildings cost ($)
    s_cref[5] = 110000.0e0 * light_build_cost_per_vol
    # Scale with TF current per coil (MA)
    s_k[5] = (c_tf_total / n_tf_coils) / 1.0e6
    s_kref[5] = 9.1e0
    s_cost[5] = cost_factor * s_cref[5] * (s_k[5] / s_kref[5])

    # Magnet discharge buildings cost ($)
    s_cref[6] = 35000.0e0 * light_build_cost_per_vol
    # Scale with total stored energy in TF coils (GJ)
    s_k[6] = e_tf_magnetic_stored_total_gj
    s_kref[6] = 41.0e0
    s_cost[6] = cost_factor * s_cref[6] * (s_k[6] / s_kref[6])

    # Heat removal system buildings cost ($)
    s_cref[7] = 51000.0e0 * light_build_cost_per_vol
    # Scale with total thermal power removed from the core (MW)
    s_k[7] = p_plant_primary_heat_mw + p_plant_secondary_heat_mw
    s_kref[7] = 880.0e0
    s_cost[7] = cost_factor * s_cref[7] * (s_k[7] / s_kref[7])

    # Total cost of buildings ($)
    s_cost[8] = 0.0e0
    for j in range(8):
        s_cost[8] += s_cost[j]

    labels = (
        "Admin Buildings",
        "Tokamak Complex (excluding hot cell)",
        "Neutral beam buildings",
        "Cryoplant buildings",
        "PF Coil winding building",
        "Magnet power supplies and related buildings",
        "Magnet discharge buildings",
        "Heat removal system buildings",
        "Total cost of buildings",
    )
    return labels, s_kref, s_k, s_cref, s_cost


def _land(
    cost_factor: float,
    costexp: float,
    r_cryostat_inboard: float,
    dh_tf_inner_bore: float,
    dr_tf_inner_bore: float,
    dr_tf_inboard: float,
) -> tuple[tuple[str, ...], list[float], list[float], list[float], list[float]]:
    """Land costs for rows 9-12 (labels, kref, k, cref, cost).

    Land also uses a unit cost, but area is scaled.
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    s_cref = _zeros(4)
    s_k = _zeros(4)
    s_kref = _zeros(4)
    s_cost = _zeros(4)

    # ITER Land area (hectares)
    ITER_total_land_area = 180.0e0
    # ITER Land area for key buildings (hectares)
    ITER_key_buildings_land_area = 42.0e0
    # ITER buffer land (hectares)
    ITER_buffer_land_area = ITER_total_land_area - ITER_key_buildings_land_area

    # Scale with area of cryostat (m)
    s_k[0] = np.pi * r_cryostat_inboard**2
    s_kref[0] = 638.0e0
    # Cost of land per hectare (2014 $ / ha)
    s_cref[0] = 318000.0e0
    # Cost of power plant land (2014 $)
    s_cost[0] = (
        cost_factor
        * s_cref[0]
        * (
            ITER_key_buildings_land_area * (s_k[0] / s_kref[0]) ** costexp
            + ITER_buffer_land_area
        )
    )

    # Land improvement costs ($)
    # Cost of clearing ITER land
    s_cref[1] = 214.0e6
    # Scale with area of cryostat (m)
    s_k[1] = np.pi * r_cryostat_inboard**2
    s_kref[1] = 638.0e0
    s_cost[1] = cost_factor * (s_k[1] / s_kref[1]) ** costexp * s_cref[1]

    # Road improvements cost ($)
    # Cost of ITER road improvements
    s_cref[2] = 150.0e6
    # Scale with TF coil longest dimension
    s_k[2] = max(dh_tf_inner_bore, dr_tf_inner_bore) + 2.0e0 * dr_tf_inboard
    s_kref[2] = 14.0e0
    s_cost[2] = cost_factor * s_cref[2] * (s_k[2] / s_kref[2]) ** costexp

    # Total land costs ($)
    s_cost[3] = 0.0e0
    for j in range(3):
        s_cost[3] += s_cost[j]

    labels = (
        "Land purchasing",
        "Land improvement",
        "Road improvements",
        "Total land costs",
    )
    return labels, s_kref, s_k, s_cref, s_cost


def _tf_coils(
    cost_factor: float,
    costexp: float,
    n_tf_coils: float,
    len_tf_coil: float,
    n_tf_coil_turns: float,
    m_tf_coil_copper: float,
    m_tf_coil_superconductor: float,
) -> tuple[tuple[str, ...], list[float], list[float], list[float], list[float]]:
    """TF coil costs for rows 13-20 (labels, kref, k, cref, cost).

    Row 15 (label "not used" / k=0) keeps its zero k/cref/cost in the baseline.
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    s_cref = _zeros(8)
    s_k = _zeros(8)
    s_kref = _zeros(8)
    s_cost = _zeros(8)

    # TF coil insertion and welding costs ($)
    # ITER coil insertion and welding cost (2014 $)
    s_cref[0] = 258.0e6
    # Scale with total TF coil length (m)
    s_k[0] = n_tf_coils * len_tf_coil
    s_kref[0] = 18.0e0 * 34.1e0
    s_cost[0] = cost_factor * s_cref[0] * (s_k[0] / s_kref[0]) ** costexp

    # TF coil winding costs ($)
    # ITER winding cost (2014 $)
    s_cref[2] = 414.0e6
    # Scale with the total turn length (m)
    s_k[2] = n_tf_coils * len_tf_coil * n_tf_coil_turns
    s_kref[2] = 82249.0e0
    s_cost[2] = cost_factor * s_cref[2] * (s_k[2] / s_kref[2]) ** costexp

    # Copper stand cost for TF coil ($)
    # ITER Chromium plated Cu strand for TF SC cost (2014 $)
    s_cref[3] = 21.0e6
    # Scale with total copper mass (kg)
    s_k[3] = m_tf_coil_copper * n_tf_coils
    s_kref[3] = 244.0e3
    s_cost[3] = cost_factor * s_cref[3] * (s_k[3] / s_kref[3]) ** costexp

    # superconductor strand cost ($)
    # ITER Nb3Sn SC strands cost (2014 $)
    s_cref[4] = 526.0e6
    # Scale with the total mass of Nb3Sn (kg)
    s_k[4] = m_tf_coil_superconductor * n_tf_coils
    s_kref[4] = 210.0e3
    s_cost[4] = cost_factor * s_cref[4] * (s_k[4] / s_kref[4]) ** costexp

    # Superconductor testing cost ($)
    # ITER Nb3Sn strand test costs (2014 $)
    s_cref[5] = 4.0e6
    s_cost[5] = cost_factor * s_cref[5]

    # Superconductor cabling and jacketing cost ($)
    # ITER cabling and jacketing costs (2014 $)
    s_cref[6] = 81.0e6
    # Scale with total turn length.
    s_k[6] = n_tf_coils * len_tf_coil * n_tf_coil_turns
    s_kref[6] = 82249.0e0
    s_cost[6] = cost_factor * s_cref[6] * (s_k[6] / s_kref[6]) ** costexp

    # Total TF coil costs ($)
    s_cost[7] = 0.0e0
    for j in range(7):
        s_cost[7] += s_cost[j]

    labels = (
        "TF Coil insertion and welding",
        "not used",
        "TF coil winding",
        "Copper strand for TF coil",
        "Strands with Nb3Sn superconductor and copper stabiliser",
        "Testing of superconducting strands",
        "Cabling and jacketing",
        "Total TF coil costs",
    )
    return labels, s_kref, s_k, s_cref, s_cost


def _fwbs(
    cost_factor: float,
    costexp: float,
    costexp_pebbles: float,
    f_blkt_li6_enrichment: float,
    m_blkt_li2o: float,
    m_blkt_beryllium: float,
    a_fw_total: float,
    fw_armour_thickness: float,
    m_blkt_steel_total: float,
    whtshld: float,
) -> tuple[
    tuple[str, ...],
    list[float],
    list[float],
    list[float],
    list[float],
    float,
    float,
    float,
    float,
    float,
]:
    """First wall, blanket and shield costs for rows 21-26.

    Returns (labels, kref, k, cref, cost) for the five line items plus the
    enrichment row-21 scalars (cref21, k21, kref21, cost21) and the row-26
    subtotal. The enrichment scalars are returned separately so the adapter can
    commit them in the baseline's original order (and so that, on the
    zero-enrichment path, only ``cost21`` is written while the reference
    scalars are left for the adapter to preserve).
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    # Enrichment
    # Costs based on the number of separative work units (SWU) required
    #
    # SWU = P V(x_p) + T V(x_t) - F V(x_f)
    #
    # where V(x) is the value function
    #
    # V(x) = (1 - 2x)ln((1-x)/x)

    # Percentage of lithium 6 in the feed (natural abundance)
    feed_li6 = 0.0742e0
    # Percentage of lithium 6 in the tail (waste) (75% natural abundance)
    tail_li6 = feed_li6 * 0.75e0

    # Lithium 6 enrichment cost ($)
    # Zero cost for natural enrichment
    if f_blkt_li6_enrichment <= 7.42e0:
        cost21 = 0.0e0
        k21 = 0.0e0
        kref21 = 0.0e0
        cref21 = 0.0e0
    else:
        # Percentage of lithium 6 in the product
        product_li6 = min(f_blkt_li6_enrichment, 99.99e0) / 100.0e0
        # SWU will be calculated for a unit mass of product (P=1)

        # Feed to product mass ratio
        feed_to_product_mass_ratio = (product_li6 - tail_li6) / (feed_li6 - tail_li6)

        # Tail to product mass ratio
        tail_to_product_mass_ratio = (product_li6 - feed_li6) / (feed_li6 - tail_li6)

        # Calculate value functions
        p_v = _value_function(product_li6)
        t_v = _value_function(tail_li6)
        f_v = _value_function(feed_li6)

        # Calculate separative work units per kg
        swu = p_v + tail_to_product_mass_ratio * t_v - feed_to_product_mass_ratio * f_v

        # Mass of lithium (kg).  Lithium orthosilicate is 22% lithium by mass.
        mass_li = m_blkt_li2o * 0.22

        # Total swu for lithium in blanket
        total_swu = swu * mass_li

        # Reference cost for lithium enrichment (2014 $)
        cref21 = 0.1e6
        # Reference case of lithium SWU
        k21 = total_swu
        kref21 = 64.7e0
        cost21 = cost_factor * cref21 * (k21 / kref21) ** costexp

    labels = _zeros(5)
    kref = _zeros(5)
    k = _zeros(5)
    cref = _zeros(5)
    cost = _zeros(5)

    # Row 21 (index 0): lithium enrichment
    cost[0] = cost21
    kref[0] = kref21
    k[0] = k21
    cref[0] = cref21

    # Row 22: Lithium orthosilicate pebble manufacturing
    # Reference cost of lithium pebble manufacture (2014 $)
    cref[1] = 6.5e4
    # Scale with mass of pebbles (kg)
    k[1] = m_blkt_li2o
    kref[1] = 10.0e0
    cost[1] = cost_factor * cref[1] * (k[1] / kref[1]) ** costexp_pebbles

    # Row 23: Titanium beryllide pebble manufacturing
    #  Reference cost of titanium beryllide pebble manufacture (2014 $)
    cref[2] = 450.0e6
    #  Scale with mass of titanium beryllide pebbles (kg)
    k[2] = m_blkt_beryllium
    kref[2] = 1.0e5
    cost[2] = cost_factor * cref[2] * (k[2] / kref[2]) ** costexp_pebbles

    # Row 24: First wall W coating manufacturing
    #  Reference (PPCS A) first wall W coating cost (2014 $)
    cref[3] = 25.0e6
    #  First wall W coating mass (kg)
    k[3] = a_fw_total * fw_armour_thickness * constants.DEN_TUNGSTEN
    kref[3] = 29000.0e0
    cost[3] = cost_factor * cref[3] * (k[3] / kref[3]) ** costexp

    # Row 25: Blanket and shield materials and manufacturing
    # The cost of making the blanket was estimated for PPCS A.
    # This cost includes only manufacturing - not R&D, transport,
    # or assembly in the reactor.
    # It includes the first wall, blanket and shield, but excludes the breeder
    # and multiplier materials.
    cref[4] = 317.0e6
    #  Scale with steel mass in blanket + shield mass
    k[4] = m_blkt_steel_total + whtshld
    kref[4] = 4.07e6
    cost[4] = cost_factor * cref[4] * (k[4] / kref[4]) ** costexp

    # Row 26: Total first wall and blanket cost
    subtotal = 0.0e0
    for j in range(5):
        subtotal += cost[j]

    labels = (
        "Lithium enrichment",
        "Lithium orthosilicate pebble manufacturing",
        "Titanium beryllide pebble manufacturing",
        "First wall W coating manufacturing",
        "Blanket and shield materials and manufacturing",
    )
    return (labels, kref, k, cref, cost, cost21, k21, kref21, cref21, subtotal)


def _remote_handling(
    cost_factor: float, costexp: float, num_rh_systems: float, armour_fw_bl_mass: float
) -> tuple[tuple[str, ...], list[float], list[float], list[float], list[float]]:
    """Remote handling costs for rows 27-30 (labels, kref, k, cref, cost).

    Row 30 is "not in use" for k/cref and equals the sum of rows 27 and 28.
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    s_cref = _zeros(4)
    s_k = _zeros(4)
    s_kref = _zeros(4)
    s_cost = _zeros(4)

    # K:\\Power Plant Physics and Technology\\Costs\\Remote handling
    # From Sam Ha.

    # Moveable equipment
    s_cref[0] = 1.0e6 * (139.0e0 * num_rh_systems + 410.0e0)
    #  Scale with total mass of armour, first wall and blanket (kg)
    s_kref[0] = 4.35e6
    s_k[0] = armour_fw_bl_mass
    s_cost[0] = cost_factor * s_cref[0] * (s_k[0] / s_kref[0]) ** costexp

    # Active maintenance facility with fixed equipment
    s_cref[1] = 1.0e6 * (95.0e0 * num_rh_systems + 2562.0e0)
    #  Scale with total mass of armour, first wall and blanket (kg)
    s_kref[1] = 4.35e6
    s_k[1] = armour_fw_bl_mass
    s_cost[1] = cost_factor * s_cref[1] * (s_k[1] / s_kref[1]) ** costexp

    # s(30) is not in use

    # Total remote handling costs
    s_cost[3] = s_cost[0] + s_cost[1]

    labels = (
        "Moveable equipment",
        "Active maintenance facility with fixed equipment",
        "not used",
        "Total remote handling costs",
    )
    return labels, s_kref, s_k, s_cref, s_cost


def _n_plant_and_vv(
    cost_factor: float,
    costexp: float,
    r_shld_outboard_outer: float,
    dr_vv_outboard: float,
    helpow: float,
) -> tuple[tuple[str, ...], list[float], list[float], list[float], list[float]]:
    """Nitrogen plant and vacuum vessel costs for rows 31-33.

    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    s_cref = _zeros(3)
    s_k = _zeros(3)
    s_kref = _zeros(3)
    s_cost = _zeros(3)

    #  Vacuum vessel
    #  ITER reference vacuum vessel cost (2014 $)
    s_cref[0] = 537.0e6
    #  Scale with outermost midplane radius of vacuum vessel squared (m2)
    s_k[0] = (r_shld_outboard_outer + dr_vv_outboard) ** 2
    s_kref[0] = 94.09e0
    s_cost[0] = cost_factor * s_cref[0] * (s_k[0] / s_kref[0]) ** costexp

    #  Nitrogen plant
    #  ITER reference cost (2014 $)
    s_cref[1] = 86.0e6
    #  Scale with 4.5K cryopower (W)
    s_k[1] = helpow
    s_kref[1] = 50.0e3
    s_cost[1] = cost_factor * s_cref[1] * (s_k[1] / s_kref[1]) ** costexp

    # Total liquid nitrogen plant and vacuum vessel
    s_cost[2] = 0.0e0
    for j in range(2):
        s_cost[2] += s_cost[j]

    labels = (
        "Vacuum vessel",
        "Liquid nitrogen plant",
        "Total liquid nitrogen plant and vacuum vessel",
    )
    return labels, s_kref, s_k, s_cref, s_cost


def _energy_conversion(
    cost_factor: float, costexp: float, p_plant_electric_gross_mw: float
) -> tuple[str, float, float, float, float]:
    """Energy conversion system cost for row 34 (label, kref, k, cref, cost).

    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    #  Cost of reference energy conversion system (Rolls Royce)
    cref = 511.0e6
    #  Scale with gross electric power (MWe)
    k = p_plant_electric_gross_mw
    kref = 692.0e0
    cost = cost_factor * cref * (k / kref) ** costexp
    return "Energy conversion system", kref, k, cref, cost


def _remaining_subsystems_part1(
    cost_factor: float,
    costexp: float,
    itr_sum: float,
    m_vv: float,
    p_plasma_separatrix_mw: float,
    p_hcd_injected_total_mw: float,
    p_plant_primary_heat_mw: float,
    p_plant_secondary_heat_mw: float,
    r_cryostat_inboard: float,
    z_cryostat_half_inside: float,
    p_fusion_total_mw: float,
    helpow: float,
) -> tuple[
    tuple[str, ...],
    list[float],
    list[float],
    list[float],
    list[float],
    list[float],
    list[float],
]:
    """Remaining subsystems costs for rows 35-50.

    Returns the 16-row (35-50) labels plus the per-row kref/k/cref/cost arrays
    and the freshly computed costs of rows 35, 36, 37, 43, 45 and 48 (needed by
    the assembly and control rows). No row in this range can raise, so it is
    computed atomically.
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    s_kref = _zeros(16)
    s_k = _zeros(16)
    s_cref = _zeros(16)
    s_cost = _zeros(16)

    # Row 35: CS and PF coils
    s_cref[0] = 1538.0e6
    s_k[0] = itr_sum
    s_kref[0] = 7.4e8
    s_cost[0] = cost_factor * s_cref[0] * (s_k[0] / s_kref[0]) ** costexp

    # Row 36: Vacuum vessel in-wall shielding, ports and in-vessel coils
    s_cref[1] = 211.0e6
    s_k[1] = m_vv
    s_kref[1] = 5.2360e6
    s_cost[1] = cost_factor * s_cref[1] * (s_k[1] / s_kref[1]) ** costexp

    # Row 37: Divertor
    s_cref[2] = 381.0e6
    s_k[2] = p_plasma_separatrix_mw
    s_kref[2] = 140.0e0
    s_cost[2] = cost_factor * s_cref[2] * (s_k[2] / s_kref[2]) ** costexp

    # Row 40: Ex-vessel neutral beam remote handling equipment
    s_cref[5] = 90.0e6
    s_k[5] = p_hcd_injected_total_mw
    s_kref[5] = 50.0e0
    s_cost[5] = cost_factor * s_cref[5] * (s_k[5] / s_kref[5]) ** costexp

    # Row 42: Vacuum vessel pressure suppression system
    s_cref[7] = 40.0e6
    s_k[7] = p_plant_primary_heat_mw + p_plant_secondary_heat_mw
    s_kref[7] = 550.0e0
    s_cost[7] = cost_factor * s_cref[7] * (s_k[7] / s_kref[7]) ** costexp

    # Row 43: Cryostat
    s_cref[8] = 351.0e6
    s_k[8] = (np.pi * r_cryostat_inboard**2.0e0) * 2.0e0 * z_cryostat_half_inside
    s_kref[8] = 18700.0e0
    s_cost[8] = cost_factor * s_cref[8] * (s_k[8] / s_kref[8]) ** costexp

    # Row 44: Heat removal system
    s_cref[9] = 724.0e6
    s_k[9] = p_plant_primary_heat_mw + p_plant_secondary_heat_mw
    s_kref[9] = 550.0e0
    s_cost[9] = cost_factor * s_cref[9] * (s_k[9] / s_kref[9]) ** costexp

    # Row 45: Thermal shields
    s_cref[10] = 126.0e6
    s_k[10] = 2.0e0 * np.pi * r_cryostat_inboard * 2.0e0 * z_cryostat_half_inside + 2 * (
        np.pi * r_cryostat_inboard**2
    )
    s_kref[10] = 3902.0e0
    s_cost[10] = cost_factor * s_cref[10] * (s_k[10] / s_kref[10]) ** costexp

    # Row 46: Pellet injection system
    s_cref[11] = 25.0e6
    s_k[11] = p_fusion_total_mw
    s_kref[11] = 500.0e0
    s_cost[11] = cost_factor * s_cref[11] * (s_k[11] / s_kref[11]) ** costexp

    # Row 47: Gas injection and wall conditioning system
    s_cref[12] = 32.0e6
    s_k[12] = p_fusion_total_mw
    s_kref[12] = 500.0e0
    s_cost[12] = cost_factor * s_cref[12] * (s_k[12] / s_kref[12]) ** costexp

    # Row 48: Vacuum pumping
    s_cref[13] = 201.0e6
    s_k[13] = p_fusion_total_mw
    s_kref[13] = 500.0e0
    s_cost[13] = cost_factor * s_cref[13] * (s_k[13] / s_kref[13]) ** costexp

    # Row 49: Tritium plant
    s_cref[14] = 226.0e6
    s_k[14] = p_fusion_total_mw
    s_kref[14] = 500.0e0
    s_cost[14] = cost_factor * s_cref[14] * (s_k[14] / s_kref[14]) ** costexp

    # Row 50: Cryoplant and distribution
    s_cref[15] = 397.0e6
    s_k[15] = helpow
    s_kref[15] = 50000.0e0
    s_cost[15] = cost_factor * s_cref[15] * (s_k[15] / s_kref[15]) ** costexp

    labels = (
        "CS and PF coils",
        "Vacuum vessel in-wall shielding, ports and in-vessel coils",
        "Divertor",
        "not used",
        "not used",
        "Ex-vessel neutral beam remote handling equipment",
        "not used",
        "Vacuum vessel pressure suppression system",
        "Cryostat",
        "Heat removal system",
        "Thermal shields",
        "Pellet injection system",
        "Gas injection and wall conditioning system",
        "Vacuum pumping",
        "Tritium plant",
        "Cryoplant and distribution",
    )
    return (
        labels,
        s_kref,
        s_k,
        s_cref,
        s_cost,
        [s_cost[0], s_cost[1], s_cost[2], s_cost[8], s_cost[10], s_cost[13]],
        [s_cref[0], s_cref[1], s_cref[2], s_cref[8], s_cref[10], s_cref[13]],
    )


def _remaining_subsystems_part2(
    cost_factor: float,
    costexp: float,
    p_hcd_injected_total_mw: float,
    p_fusion_total_mw: float,
    r_cryostat_inboard: float,
    z_cryostat_half_inside: float,
    reactor_items_cost: float,
    reactor_items_cref: float,
) -> tuple[tuple[str, ...], list[float], list[float], list[float], list[float]]:
    """Remaining subsystems costs for rows 52-60.

    Row 51 (electrical power supply and distribution) is computed and committed
    inline by the adapter so that a divide-by-zero mid-calculation preserves the
    exact partial state of the baseline. No row in this range can raise.
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    s_kref = _zeros(9)
    s_k = _zeros(9)
    s_cref = _zeros(9)
    s_cost = _zeros(9)

    # Row 52: Neutral beam heating and current drive system
    s_cref[0] = 814.0e6
    s_k[0] = p_hcd_injected_total_mw
    s_kref[0] = 50.0e0
    s_cost[0] = cost_factor * s_cref[0] * (s_k[0] / s_kref[0]) ** costexp

    # Row 53: Diagnostics systems
    s_cref[1] = 640.0e6
    s_cost[1] = cost_factor * s_cref[1]

    # Row 54: Radiological protection
    s_cref[2] = 19.0e6
    s_k[2] = p_fusion_total_mw
    s_kref[2] = 500.0e0
    s_cost[2] = cost_factor * s_cref[2] * (s_k[2] / s_kref[2]) ** costexp

    # Row 55: Access control and security systems
    s_k[3] = np.pi * r_cryostat_inboard**2
    s_kref[3] = 640.0e0
    s_cref[3] = 42.0e6
    s_cost[3] = cost_factor * s_cref[3] * (s_k[3] / s_kref[3]) ** costexp

    # Row 56: Assembly
    s_cref[4] = 732.0e6
    s_k[4] = reactor_items_cost
    s_kref[4] = reactor_items_cref
    s_cost[4] = cost_factor * s_cref[4] * (s_k[4] / s_kref[4])

    # Row 57: Control and communication
    s_cref[5] = 219.0e6
    s_k[5] = reactor_items_cost
    s_kref[5] = reactor_items_cref
    s_cost[5] = cost_factor * s_cref[5] * (s_k[5] / s_kref[5]) ** costexp

    # Row 58: Additional project expenditure
    s_cref[6] = 1624.0e6
    s_cost[6] = cost_factor * s_cref[6]

    # Row 59: Logistics
    s_cref[7] = 129.0e6
    s_k[7] = np.pi * r_cryostat_inboard**2 * 2.0e0 * z_cryostat_half_inside
    s_kref[7] = 18700.0e0
    s_cost[7] = cost_factor * s_cref[7] * (s_k[7] / s_kref[7]) ** costexp

    labels = (
        "Neutral beam heating and current drive system",
        "Diagnostics systems",
        "Radiological protection",
        "Access control and security systems",
        "Assembly",
        "Control and communication",
        "Additional project expenditure",
        "Logistics",
    )
    return labels, s_kref, s_k, s_cref, s_cost


# Per-adapter write masks (global row indices). The baseline writes only the
# slots it computes; any row omitted from a mask is left untouched by the
# adapter so it retains its prior value (e.g. "not used" rows 14 / 29 / 38 /
# 39 / 41, subtotals, and the TF winding slot). Kernels return full per-block
# arrays; the adapter commits only the listed slots.
_BLD_LABELS = tuple(range(9))
_BLD_CREFS = tuple(range(8))
_BLD_KS = tuple(range(1, 8))
_BLD_KREFS = tuple(range(1, 8))
_BLD_COSTS = tuple(range(9))
_LND_LABELS = tuple(range(9, 13))
_LND_CREFS = tuple(range(9, 12))
_LND_KS = tuple(range(9, 12))
_LND_KREFS = tuple(range(9, 12))
_LND_COSTS = tuple(range(9, 13))
_TF_LABELS = (13, 15, 16, 17, 18, 19, 20)
_TF_CREFS = (13, 15, 16, 17, 18, 19)
_TF_KS = (13, 15, 16, 17, 19)
_TF_KREFS = (13, 15, 16, 17, 19)
_TF_COSTS = (13, 15, 16, 17, 18, 19, 20)
_RH_LABELS = (27, 28, 30)
_RH_CREFS = (27, 28)
_RH_KS = (27, 28)
_RH_KREFS = (27, 28)
_RH_COSTS = (27, 28, 30)
_VV_LABELS = (31, 32, 33)
_VV_CREFS = (31, 32)
_VV_KS = (31, 32)
_VV_KREFS = (31, 32)
_VV_COSTS = (31, 32, 33)
_R1_LABELS = tuple(range(35, 51))
_R1_CREFS = (35, 36, 37, 40, 42, 43, 44, 45, 46, 47, 48, 49, 50)
_R1_KS = (35, 36, 37, 40, 42, 43, 44, 45, 46, 47, 48, 49, 50)
_R1_KREFS = (35, 36, 37, 40, 42, 43, 44, 45, 46, 47, 48, 49, 50)
_R1_COSTS = (35, 36, 37, 40, 42, 43, 44, 45, 46, 47, 48, 49, 50)
_R2_LABELS = tuple(range(52, 60))
_R2_CREFS = (52, 53, 54, 55, 56, 57, 58, 59)
_R2_KS = (52, 54, 55, 56, 57, 59)
_R2_KREFS = (52, 54, 55, 56, 57, 59)
_R2_COSTS = (52, 53, 54, 55, 56, 57, 58, 59)


class Costs2015(Model):
    """Cost 2015 accounting calculations"""

    def __init__(self):
        self.outfile = constants.NOUT

    def run(self):
        """Cost accounting for a fusion power plant

        This routine performs the cost accounting for a fusion power plant.
        PROCESS Costs Paper (M. Kovari, J. Morris)
        """
        self.outfile = self.outfile

        # Calculate building costs
        self.calc_building_costs()

        # Calculate land costs
        self.calc_land_costs()

        # Calculate tf coil costs
        self.calc_tf_coil_costs()

        # Calculate fwbs costs
        self.calc_fwbs_costs()

        # Calculate remote handling costs
        self.calc_remote_handling_costs()

        # Calculate N plant and vacuum vessel costs
        self.calc_n_plant_and_vv_costs()

        # Calculate energy conversion system costs
        self.calc_energy_conversion_system()

        # Calculate remaining subsystems costs
        self.calc_remaining_subsystems()

        # Calculate total capital cost
        self.data.costs_2015.total_costs = (
            self.data.costs_2015.s_cost[8]
            + self.data.costs_2015.s_cost[12]
            + self.data.costs_2015.s_cost[20]
            + self.data.costs_2015.s_cost[26]
            + self.data.costs_2015.s_cost[30]
            + self.data.costs_2015.s_cost[33]
            + self.data.costs_2015.s_cost[34]
            + self.data.costs_2015.s_cost[60]
        )

        # Save as concost, the variable used as a Figure of Merit (M$)
        self.data.costs.concost = self.data.costs_2015.total_costs / 1.0e6

        # Electrical output (given availability) for a whole year
        self.data.costs_2015.mean_electric_output = (
            self.data.heat_transport.p_plant_electric_net_mw * self.data.costs.cpfact
        )
        self.data.costs_2015.annual_electric_output = (
            self.data.costs_2015.mean_electric_output * 24.0e0 * 365.25e0
        )

        # Annual maintenance cost.
        self.data.costs_2015.maintenance = (
            self.data.costs_2015.s_cost[26] + self.data.costs_2015.s_cost[37]
        ) * self.data.costs.maintenance_fwbs + (
            self.data.costs_2015.s_cost[8]
            + self.data.costs_2015.s_cost[30]
            + self.data.costs_2015.s_cost[33]
            + self.data.costs_2015.s_cost[34]
            + self.data.costs_2015.s_cost[40]
            + self.data.costs_2015.s_cost[42]
            + self.data.costs_2015.s_cost[44]
            + self.data.costs_2015.s_cost[46]
            + self.data.costs_2015.s_cost[47]
            + self.data.costs_2015.s_cost[48]
            + self.data.costs_2015.s_cost[49]
            + self.data.costs_2015.s_cost[50]
            + self.data.costs_2015.s_cost[51]
            + self.data.costs_2015.s_cost[52]
            + self.data.costs_2015.s_cost[53]
            + self.data.costs_2015.s_cost[57]
        ) * self.data.costs.maintenance_gen

        # Levelized cost of electricity (LCOE) ($/MWh)
        if self.data.costs_2015.annual_electric_output > 0.00001:
            self.data.costs.coe = (
                1.0e0 / self.data.costs_2015.annual_electric_output
            ) * (
                self.data.costs_2015.total_costs / self.data.costs.amortization
                + self.data.costs_2015.maintenance
            )

        # Switch on output if there is a NaN error
        if (abs(self.data.costs.concost) > 9.99e99) or (
            self.data.costs.concost != self.data.costs.concost
        ):
            self.output()

            for i in range(100):
                nan_diags = [
                    self.data.costs_2015.s_label[i],
                    self.data.costs_2015.s_kref[i],
                    self.data.costs_2015.s_k[i],
                    self.data.costs_2015.s_cref[i],
                    self.data.costs_2015.s_cost[i],
                    self.data.costs_2015.s_cost_factor[i],
                ]

                nan_diags_str = ",".join(str(x) for x in nan_diags)

                logger.info(nan_diags_str)
                po.ocmmnt(self.outfile, nan_diags_str)

            return

    def output(self):
        """Function to output the costs calculations
        This routine outputs the costs to output file
        PROCESS Costs Paper (M. Kovari, J. Morris)
        """
        po.oheadr(
            self.outfile,
            'Estimate of "overnight" capital cost for a first of kind power plant '
            "(2014 M$)",
        )

        po.oshead(self.outfile, "Buildings (M$)")
        for i in range(9):
            self.ocost(
                self.outfile,
                self.data.costs_2015.s_label[i],
                i + 1,
                self.data.costs_2015.s_cost[i] / 1.0e6,
            )

        po.oshead(self.outfile, "Land (M$)")

        for j in range(9, 13):
            self.ocost(
                self.outfile,
                self.data.costs_2015.s_label[j],
                j + 1,
                self.data.costs_2015.s_cost[j] / 1.0e6,
            )

        po.oshead(self.outfile, "TF Coils (M$)")

        for k in range(13, 21):
            self.ocost(
                self.outfile,
                self.data.costs_2015.s_label[k],
                k + 1,
                self.data.costs_2015.s_cost[k] / 1.0e6,
            )

        po.oshead(self.outfile, "First wall and blanket (M$)")
        for l_ in range(21, 27):
            self.ocost(
                self.outfile,
                self.data.costs_2015.s_label[l_],
                l_ + 1,
                self.data.costs_2015.s_cost[l_] / 1.0e6,
            )

        po.oshead(self.outfile, "Active maintenance and remote handling (M$)")
        self.ocost(
            self.outfile,
            self.data.costs_2015.s_label[27],
            28,
            self.data.costs_2015.s_cost[27] / 1.0e6,
        )
        self.ocost(
            self.outfile,
            self.data.costs_2015.s_label[28],
            29,
            self.data.costs_2015.s_cost[28] / 1.0e6,
        )
        self.ocost(
            self.outfile,
            self.data.costs_2015.s_label[30],
            31,
            self.data.costs_2015.s_cost[30] / 1.0e6,
        )

        po.oshead(self.outfile, "Vacuum vessel and liquid nitrogen plant (M$)")
        for n in range(31, 34):
            self.ocost(
                self.outfile,
                self.data.costs_2015.s_label[n],
                n + 1,
                self.data.costs_2015.s_cost[n] / 1.0e6,
            )

        po.oshead(self.outfile, "System for converting heat to electricity (M$)")
        self.ocost(
            self.outfile,
            self.data.costs_2015.s_label[34],
            35,
            self.data.costs_2015.s_cost[34] / 1.0e6,
        )

        po.oshead(self.outfile, "Remaining subsystems (M$)")
        for q in range(35, 61):
            self.ocost(
                self.outfile,
                self.data.costs_2015.s_label[q],
                q + 1,
                self.data.costs_2015.s_cost[q] / 1.0e6,
            )

        po.oblnkl(self.outfile)
        self.ocost(
            self.outfile,
            "TOTAL OVERNIGHT CAPITAL COST (M$)",
            "(total_costs)",
            self.data.costs_2015.total_costs / 1.0e6,
        )
        self.ocost(
            self.outfile,
            "Annual maintenance cost (M$)",
            "(maintenance)",
            self.data.costs_2015.maintenance / 1.0e6,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "Net electric output (MW)",
            "(p_plant_electric_net_mw)",
            self.data.heat_transport.p_plant_electric_net_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile, "Capacity factor", "(cpfact)", self.data.costs.cpfact, "OP "
        )
        po.ovarre(
            self.outfile,
            "Mean electric output (MW)",
            "(mean_electric_output)",
            self.data.costs_2015.mean_electric_output,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Capital cost / mean electric output ($/W)",
            "",
            self.data.costs_2015.total_costs
            / self.data.costs_2015.mean_electric_output
            / 1.0e6,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Levelized cost of electricity ($/MWh)",
            "(coe)",
            self.data.costs.coe,
            "OP ",
        )

    def calc_building_costs(self):
        """Function to calculate the cost of all buildings.

        Adapter: reads state, calls the ``_buildings`` kernel, and commits the
        per-row results (including the per-row cost factor and the row-8
        subtotal) in the baseline's original order.
        PROCESS Costs Paper (M. Kovari, J. Morris)
        """
        factor = self.data.costs.cost_factor_buildings
        (labels, s_kref, s_k, s_cref, s_cost) = _buildings(
            factor,
            self.data.costs.light_build_cost_per_vol,
            self.data.costs.tok_build_cost_per_vol,
            self.data.fwbs.r_cryostat_inboard,
            self.data.fwbs.z_cryostat_half_inside,
            self.data.current_drive.pwpnb,
            self.data.heat_transport.helpow,
            self.data.pf_coil.r_pf_coil_outer_max,
            self.data.tfcoil.c_tf_total,
            self.data.tfcoil.n_tf_coils,
            self.data.tfcoil.e_tf_magnetic_stored_total_gj,
            self.data.heat_transport.p_plant_primary_heat_mw,
            self.data.heat_transport.p_plant_secondary_heat_mw,
        )
        c2015 = self.data.costs_2015
        for i in range(9):
            c2015.s_cost_factor[i] = factor
        for i in _BLD_LABELS:
            c2015.s_label[i] = labels[i]
        for i in _BLD_CREFS:
            c2015.s_cref[i] = s_cref[i]
        for i in _BLD_KS:
            c2015.s_k[i] = s_k[i]
        for i in _BLD_KREFS:
            c2015.s_kref[i] = s_kref[i]
        for i in _BLD_COSTS:
            c2015.s_cost[i] = s_cost[i]

    def calc_land_costs(self):
        """Function to calculate the cost of land for the power plant

        Adapter: reads state, calls the ``_land`` kernel, and commits the
        per-row results (including the per-row cost factor and the row-12
        subtotal) in the baseline's original order.
        PROCESS Costs Paper (M. Kovari, J. Morris)
        """
        factor = self.data.costs.cost_factor_land
        (labels, s_kref, s_k, s_cref, s_cost) = _land(
            factor,
            self.data.costs.costexp,
            self.data.fwbs.r_cryostat_inboard,
            self.data.build.dh_tf_inner_bore,
            self.data.build.dr_tf_inner_bore,
            self.data.build.dr_tf_inboard,
        )
        c2015 = self.data.costs_2015
        for i in range(9, 13):
            c2015.s_cost_factor[i] = factor
        for i in _LND_LABELS:
            c2015.s_label[i] = labels[i - 9]
        for i in _LND_CREFS:
            c2015.s_cref[i] = s_cref[i - 9]
        for i in _LND_KS:
            c2015.s_k[i] = s_k[i - 9]
        for i in _LND_KREFS:
            c2015.s_kref[i] = s_kref[i - 9]
        for i in _LND_COSTS:
            c2015.s_cost[i] = s_cost[i - 9]

    def calc_tf_coil_costs(self):
        """Function to calculate the cost of the TF coils for the power plant

        Adapter: reads state, calls the ``_tf_coils`` kernel, and commits the
        per-row results (including the per-row cost factor and the row-20
        subtotal) in the baseline's original order. Row 15 (label "not used")
        keeps its zero k/cref/cost as in the baseline.
        PROCESS Costs Paper (M. Kovari, J. Morris)
        """
        factor = self.data.costs.cost_factor_tf_coils
        (labels, s_kref, s_k, s_cref, s_cost) = _tf_coils(
            factor,
            self.data.costs.costexp,
            self.data.tfcoil.n_tf_coils,
            self.data.tfcoil.len_tf_coil,
            self.data.tfcoil.n_tf_coil_turns,
            self.data.tfcoil.m_tf_coil_copper,
            self.data.tfcoil.m_tf_coil_superconductor,
        )
        c2015 = self.data.costs_2015
        for i in range(13, 20):
            c2015.s_cost_factor[i] = factor
        for i in _TF_LABELS:
            c2015.s_label[i] = labels[i - 13]
        for i in _TF_CREFS:
            c2015.s_cref[i] = s_cref[i - 13]
        for i in _TF_KS:
            c2015.s_k[i] = s_k[i - 13]
        for i in _TF_KREFS:
            c2015.s_kref[i] = s_kref[i - 13]
        for i in _TF_COSTS:
            c2015.s_cost[i] = s_cost[i - 13]

    def calc_fwbs_costs(self):
        """Function to calculate the cost of the first wall, blanket and shield

        Adapter: reads state, calls the ``_fwbs`` kernel, and commits the
        row-21 enrichment scalars first (so the zero-enrichment path writes
        only ``s_cost[21]`` and preserves the retained reference scalars), then
        the remaining rows and the row-26 subtotal, in the baseline's order.
        PROCESS Costs Paper (M. Kovari, J. Morris)
        """
        factor = self.data.costs.cost_factor_fwbs
        (labels, s_kref, s_k, s_cref, s_cost, cost21, k21, kref21, cref21, subtotal) = (
            _fwbs(
                factor,
                self.data.costs.costexp,
                self.data.costs.costexp_pebbles,
                self.data.fwbs.f_blkt_li6_enrichment,
                self.data.fwbs.m_blkt_li2o,
                self.data.fwbs.m_blkt_beryllium,
                self.data.first_wall.a_fw_total,
                self.data.fwbs.fw_armour_thickness,
                self.data.fwbs.m_blkt_steel_total,
                self.data.fwbs.whtshld,
            )
        )
        c2015 = self.data.costs_2015
        for i in range(21, 27):
            c2015.s_cost_factor[i] = factor

        # Enrichment row-21 scalars are committed first (baseline order). On the
        # zero-enrichment path only the cost is set; the reference scalars are
        # left untouched so previously-retained values persist.
        c2015.s_label[21] = "Lithium enrichment"
        c2015.s_cost[21] = cost21
        if self.data.fwbs.f_blkt_li6_enrichment > 7.42e0:
            c2015.s_cref[21] = cref21
            c2015.s_k[21] = k21
            c2015.s_kref[21] = kref21

        # Remaining fwbs rows (22-25) and subtotal (26)
        for j, i in enumerate(range(22, 26)):
            c2015.s_label[i] = labels[j + 1]
            c2015.s_cref[i] = s_cref[j + 1]
            c2015.s_k[i] = s_k[j + 1]
            c2015.s_kref[i] = s_kref[j + 1]
            c2015.s_cost[i] = s_cost[j + 1]
        c2015.s_label[26] = "Total first wall and blanket cost"
        c2015.s_cost[26] = subtotal

    def calc_remote_handling_costs(self):
        """Function to calculate the cost of the remote handling facilities

        Adapter: reads state, calls the ``_remote_handling`` kernel, and commits
        the per-row results (including the per-row cost factor and the row-30
        subtotal) in the baseline's order.
        PROCESS Costs Paper (M. Kovari, J. Morris)
        """
        factor = self.data.costs.cost_factor_rh
        (labels, s_kref, s_k, s_cref, s_cost) = _remote_handling(
            factor,
            self.data.costs.costexp,
            self.data.costs.num_rh_systems,
            self.data.fwbs.armour_fw_bl_mass,
        )
        c2015 = self.data.costs_2015
        for i in range(27, 31):
            c2015.s_cost_factor[i] = factor
        for i in _RH_LABELS:
            c2015.s_label[i] = labels[i - 27]
        for i in _RH_CREFS:
            c2015.s_cref[i] = s_cref[i - 27]
        for i in _RH_KS:
            c2015.s_k[i] = s_k[i - 27]
        for i in _RH_KREFS:
            c2015.s_kref[i] = s_kref[i - 27]
        for i in _RH_COSTS:
            c2015.s_cost[i] = s_cost[i - 27]

    def calc_n_plant_and_vv_costs(self):
        """Function to calculate the cost of the nitrogen plant and vacuum vessel

        Adapter: reads state, calls the ``_n_plant_and_vv`` kernel, and commits
        the per-row results (including the per-row cost factor and the row-33
        subtotal) in the baseline's order.
        PROCESS Costs Paper (M. Kovari, J. Morris)
        """
        factor = self.data.costs.cost_factor_vv
        (labels, s_kref, s_k, s_cref, s_cost) = _n_plant_and_vv(
            factor,
            self.data.costs.costexp,
            self.data.build.r_shld_outboard_outer,
            self.data.build.dr_vv_outboard,
            self.data.heat_transport.helpow,
        )
        c2015 = self.data.costs_2015
        for i in range(31, 34):
            c2015.s_cost_factor[i] = factor
        for i in _VV_LABELS:
            c2015.s_label[i] = labels[i - 31]
        for i in _VV_CREFS:
            c2015.s_cref[i] = s_cref[i - 31]
        for i in _VV_KS:
            c2015.s_k[i] = s_k[i - 31]
        for i in _VV_KREFS:
            c2015.s_kref[i] = s_kref[i - 31]
        for i in _VV_COSTS:
            c2015.s_cost[i] = s_cost[i - 31]

    def calc_energy_conversion_system(self):
        """Function to calculate the cost of the energy conversion system

        Adapter: reads state, calls the ``_energy_conversion`` kernel, and
        commits the row-34 result in the baseline's order.
        PROCESS Costs Paper (M. Kovari, J. Morris)
        """
        label, s_kref, s_k, s_cref, s_cost = _energy_conversion(
            self.data.costs.cost_factor_bop,
            self.data.costs.costexp,
            self.data.heat_transport.p_plant_electric_gross_mw,
        )
        c2015 = self.data.costs_2015
        c2015.s_label[34] = label
        c2015.s_cost_factor[34] = self.data.costs.cost_factor_bop
        c2015.s_cref[34] = s_cref
        c2015.s_k[34] = s_k
        c2015.s_kref[34] = s_kref
        c2015.s_cost[34] = s_cost

    def calc_remaining_subsystems(self):
        """Function to calculate the cost of the remaining subsystems

        Adapter: reads state (including the earlier row values reused by the
        assembly and control rows), calls the ``_remaining_subsystems`` kernel,
        and commits the per-row results (including the per-row cost factor and
        the row-60 subtotal) in the baseline's order.
        PROCESS Costs Paper (M. Kovari, J. Morris)
        """
        factor = self.data.costs.cost_factor_misc
        costexp = self.data.costs.costexp
        c2015 = self.data.costs_2015

        # Cost factors are committed first (baseline order), before any row.
        for i in range(35, 60):
            c2015.s_cost_factor[i] = factor

        # Rows 35-50 (part 1), committed in order; none can raise.
        (labels1, s_kref1, s_k1, s_cref1, s_cost1, reactor_costs, reactor_crefs) = (
            _remaining_subsystems_part1(
                factor,
                costexp,
                self.data.pf_coil.itr_sum,
                self.data.fwbs.m_vv,
                self.data.physics.p_plasma_separatrix_mw,
                self.data.current_drive.p_hcd_injected_total_mw,
                self.data.heat_transport.p_plant_primary_heat_mw,
                self.data.heat_transport.p_plant_secondary_heat_mw,
                self.data.fwbs.r_cryostat_inboard,
                self.data.fwbs.z_cryostat_half_inside,
                self.data.physics.p_fusion_total_mw,
                self.data.heat_transport.helpow,
            )
        )
        for i in _R1_LABELS:
            c2015.s_label[i] = labels1[i - 35]
        for i in _R1_CREFS:
            c2015.s_cref[i] = s_cref1[i - 35]
        for i in _R1_KS:
            c2015.s_k[i] = s_k1[i - 35]
        for i in _R1_KREFS:
            c2015.s_kref[i] = s_kref1[i - 35]
        for i in _R1_COSTS:
            c2015.s_cost[i] = s_cost1[i - 35]

        # Row 51 (electrical power supply and distribution) is committed inline:
        # the label and reference value are written before the scaling key, so a
        # divide-by-zero mid-calculation preserves the baseline's partial state.
        reactor_items_cost = (
            c2015.s_cost[20]
            + c2015.s_cost[26]
            + c2015.s_cost[31]
            + reactor_costs[0]
            + reactor_costs[1]
            + reactor_costs[2]
            + reactor_costs[3]
            + reactor_costs[4]
            + reactor_costs[5]
        )
        reactor_items_cref = (
            c2015.s_cref[20]
            + c2015.s_cref[26]
            + c2015.s_cref[31]
            + reactor_crefs[0]
            + reactor_crefs[1]
            + reactor_crefs[2]
            + reactor_crefs[3]
            + reactor_crefs[4]
            + reactor_crefs[5]
        )

        c2015.s_label[51] = "Electrical power supply and distribution"
        #  Cost of ITER electrical power supply and distribution
        c2015.s_cref[51] = 1188.0e6
        #  Scale with total magnetic energy in the
        #  poloidal field / resistive diffusion time (W)
        c2015.s_k[51] = (
            self.data.pf_power.ensxpfm * 1.0e6 / self.data.physics.t_plasma_res_diffusion
        )
        c2015.s_kref[51] = 8.0e9 / 953.0e0
        c2015.s_cost[51] = (
            c2015.s_cost_factor[51]
            * c2015.s_cref[51]
            * (c2015.s_k[51] / c2015.s_kref[51]) ** costexp
        )

        # Rows 52-60 (part 2), committed in order; none can raise.
        (labels2, s_kref2, s_k2, s_cref2, s_cost2) = _remaining_subsystems_part2(
            factor,
            costexp,
            self.data.current_drive.p_hcd_injected_total_mw,
            self.data.physics.p_fusion_total_mw,
            self.data.fwbs.r_cryostat_inboard,
            self.data.fwbs.z_cryostat_half_inside,
            reactor_items_cost,
            reactor_items_cref,
        )
        for i in _R2_LABELS:
            c2015.s_label[i] = labels2[i - 52]
        for i in _R2_CREFS:
            c2015.s_cref[i] = s_cref2[i - 52]
        for i in _R2_KS:
            c2015.s_k[i] = s_k2[i - 52]
        for i in _R2_KREFS:
            c2015.s_kref[i] = s_kref2[i - 52]
        for i in _R2_COSTS:
            c2015.s_cost[i] = s_cost2[i - 52]

        # Row 60: Total remaining subsystem costs = sum of all committed rows 35-59
        c2015.s_label[60] = "Total remaining subsystem costs"
        c2015.s_cost[60] = 0.0e0
        for j in range(35, 60):
            c2015.s_cost[60] += c2015.s_cost[j]

    @staticmethod
    def value_function(x):
        """Value function
        Function for separative work unit calculation for enrichment cost
        PROCESS Costs Paper (M. Kovari, J. Morris)

        Thin compatibility forwarder to the module-level kernel.
        """
        return _value_function(x)

    @staticmethod
    def ocost(file, descr, vname, value):
        """Routine to print out the code, description and value
        of a cost item from array s in costs_2015

        Output-boundary adapter: keeps the "not used" skip and the ``ovarre``
        formatting at the output boundary (not a numerical kernel).
        """
        if descr == "not used":
            return

        po.ovarre(file, descr, str(vname), value)
