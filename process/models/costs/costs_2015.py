"""Module containing cost 2015 routines"""

import logging
from functools import reduce
from operator import add
from typing import cast

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.model import Model

logger = logging.getLogger(__name__)


_CostRow = tuple[float, float, float, float | complex]
_CostColumn = np.ndarray | tuple[float | complex, ...]
_Account = tuple[tuple[str, ...], np.ndarray, np.ndarray, np.ndarray, _CostColumn]
_EMPTY_ROW = (0.0, 0.0, 0.0, 0.0)


def _scaled_cost_row(
    cost_factor: float, costexp: float, kref: float, k: float, cref: float
) -> _CostRow:
    """Return a reference key, actual key, reference cost and scaled cost."""
    return kref, k, cref, cost_factor * cref * (k / kref) ** costexp


def _cost_column(values: tuple[float | complex, ...]) -> _CostColumn:
    """Store real costs as float64 without moving an invalid complex write."""
    column = np.asarray(values)
    if np.iscomplexobj(column):
        # A Python fractional power of a negative scaling key yields a complex
        # cost. Preserve its scalar type so the adapter's row write still fails
        # at the same point, with any preceding rows already committed.
        return values
    return column.astype(np.float64, copy=False)


def _account_columns(labels: tuple[str, ...], rows: tuple[_CostRow, ...]) -> _Account:
    """Package scalar row calculations as fresh numeric cost columns."""
    kref, k, cref, cost = zip(*rows, strict=True)
    return (
        labels,
        np.asarray(kref, dtype=np.float64),
        np.asarray(k, dtype=np.float64),
        np.asarray(cref, dtype=np.float64),
        _cost_column(cost),
    )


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
) -> tuple[tuple[str, ...], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Building costs for rows 0-8 (labels, kref, k, cref, cost).

    Buildings use a unit cost per volume with exponent 1.
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    # Labels are report metadata, not outputs to include in a traced calculation.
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
    # Reference costs ($), in label order. The subtotal has no reference cost.
    s_cref = np.asarray(
        (
            129000.0e0 * light_build_cost_per_vol,
            1100000.0e0 * tok_build_cost_per_vol,
            28000.0e0 * light_build_cost_per_vol,
            130000.0e0 * light_build_cost_per_vol,
            190000.0e0 * light_build_cost_per_vol,
            110000.0e0 * light_build_cost_per_vol,
            35000.0e0 * light_build_cost_per_vol,
            51000.0e0 * light_build_cost_per_vol,
            0.0,
        ),
        dtype=np.float64,
    )
    # Actual scaling keys and corresponding ITER reference values.
    s_k = np.asarray(
        (
            0.0,  # Admin buildings use a fixed cost.
            (np.pi * r_cryostat_inboard**2) * 2.0e0 * z_cryostat_half_inside,  # m^3
            pwpnb,  # Neutral beam wall plug power (MW)
            helpow / 1.0e3,  # Cryoplant heat load at ~4.5 K (kW)
            r_pf_coil_outer_max**2,  # Largest PF coil radius squared (m^2)
            (c_tf_total / n_tf_coils) / 1.0e6,  # TF current per coil (MA)
            e_tf_magnetic_stored_total_gj,
            p_plant_primary_heat_mw + p_plant_secondary_heat_mw,
            0.0,
        ),
        dtype=np.float64,
    )
    s_kref = np.asarray(
        (0.0, 18712.0, 120.0, 61.0, 12.4**2, 9.1, 41.0, 880.0, 0.0), dtype=np.float64
    )

    fixed_cost = cost_factor * s_cref[:1]
    scaled_costs = cost_factor * s_cref[1:8] * (s_k[1:8] / s_kref[1:8])
    costs = np.concatenate((fixed_cost, scaled_costs))
    # Sum left to right to preserve the account's floating-point order.
    subtotal = reduce(add, costs, 0.0)
    s_cost = np.concatenate((costs, np.asarray((subtotal,))))

    return labels, s_kref, s_k, s_cref, s_cost


def _land(
    cost_factor: float,
    costexp: float,
    r_cryostat_inboard: float,
    dh_tf_inner_bore: float,
    dr_tf_inner_bore: float,
    dr_tf_inboard: float,
) -> _Account:
    """Land costs for rows 9-12 (labels, kref, k, cref, cost).

    Land also uses a unit cost, but area is scaled.
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    # ITER total land, key buildings and buffer areas (hectares).
    iter_total_land_area = 180.0
    iter_key_buildings_land_area = 42.0
    iter_buffer_land_area = iter_total_land_area - iter_key_buildings_land_area

    # Land purchasing and clearing: scale with cryostat area (m²).
    area_ref = 638.0
    land_area = np.pi * r_cryostat_inboard**2
    land_unit_cost = 318000.0  # 2014 $/ha
    land_cost = (
        cost_factor
        * land_unit_cost
        * (
            iter_key_buildings_land_area * (land_area / area_ref) ** costexp
            + iter_buffer_land_area
        )
    )
    clearing_area = np.pi * r_cryostat_inboard**2
    clearing_ref = 214.0e6
    clearing_cost = cost_factor * (clearing_area / area_ref) ** costexp * clearing_ref

    # Road improvements scale with the longest TF coil dimension (m).
    tf_dimension = max(dh_tf_inner_bore, dr_tf_inner_bore) + 2.0 * dr_tf_inboard
    roads = _scaled_cost_row(cost_factor, costexp, 14.0, tf_dimension, 150.0e6)
    subtotal = reduce(add, (land_cost, clearing_cost, roads[3]), 0.0)
    return _account_columns(
        ("Land purchasing", "Land improvement", "Road improvements", "Total land costs"),
        (
            (area_ref, land_area, land_unit_cost, land_cost),
            (area_ref, clearing_area, clearing_ref, clearing_cost),
            roads,
            (0.0, 0.0, 0.0, subtotal),
        ),
    )


def _tf_coils(
    cost_factor: float,
    costexp: float,
    n_tf_coils: float,
    len_tf_coil: float,
    n_tf_coil_turns: float,
    m_tf_coil_copper: float,
    m_tf_coil_superconductor: float,
) -> _Account:
    """TF coil costs for rows 13-20 (labels, kref, k, cref, cost).

    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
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
    rows = (
        # Insertion uses coil length; winding and jacketing use turn length (m).
        _scaled_cost_row(
            cost_factor, costexp, 18.0 * 34.1, n_tf_coils * len_tf_coil, 258.0e6
        ),
        _EMPTY_ROW,
        _scaled_cost_row(
            cost_factor,
            costexp,
            82249.0,
            n_tf_coils * len_tf_coil * n_tf_coil_turns,
            414.0e6,
        ),
        # Chromium-plated copper and Nb3Sn strand costs scale with mass (kg).
        _scaled_cost_row(
            cost_factor, costexp, 244.0e3, m_tf_coil_copper * n_tf_coils, 21.0e6
        ),
        _scaled_cost_row(
            cost_factor, costexp, 210.0e3, m_tf_coil_superconductor * n_tf_coils, 526.0e6
        ),
        (0.0, 0.0, 4.0e6, cost_factor * 4.0e6),
        _scaled_cost_row(
            cost_factor,
            costexp,
            82249.0,
            n_tf_coils * len_tf_coil * n_tf_coil_turns,
            81.0e6,
        ),
    )
    subtotal = reduce(add, (row[3] for row in rows), 0.0)
    return _account_columns(labels, (*rows, (0.0, 0.0, 0.0, subtotal)))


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
    np.ndarray,
    np.ndarray,
    np.ndarray,
    _CostColumn,
    float | complex,
    float,
    float,
    float,
    float | complex,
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

    labels = (
        "Lithium enrichment",
        "Lithium orthosilicate pebble manufacturing",
        "Titanium beryllide pebble manufacturing",
        "First wall W coating manufacturing",
        "Blanket and shield materials and manufacturing",
    )
    rows = (
        (kref21, k21, cref21, cost21),
        # Pebble manufacturing scales with the lithium or beryllide mass (kg).
        _scaled_cost_row(cost_factor, costexp_pebbles, 10.0, m_blkt_li2o, 6.5e4),
        _scaled_cost_row(cost_factor, costexp_pebbles, 1.0e5, m_blkt_beryllium, 450.0e6),
        # PPCS A reference for first-wall tungsten coating, scaling by mass (kg).
        _scaled_cost_row(
            cost_factor,
            costexp,
            29000.0,
            a_fw_total * fw_armour_thickness * constants.DEN_TUNGSTEN,
            25.0e6,
        ),
        # PPCS A manufacturing only, excluding breeder and multiplier; scale
        # with blanket steel plus shield mass (kg).
        _scaled_cost_row(
            cost_factor, costexp, 4.07e6, m_blkt_steel_total + whtshld, 317.0e6
        ),
    )
    subtotal = reduce(add, (row[3] for row in rows), 0.0)
    return (*_account_columns(labels, rows), cost21, k21, kref21, cref21, subtotal)


def _remote_handling(
    cost_factor: float, costexp: float, num_rh_systems: float, armour_fw_bl_mass: float
) -> _Account:
    """Remote handling costs for rows 27-30 (labels, kref, k, cref, cost).

    Row 30 is the sum of rows 27 and 28, with no scaling keys or reference cost.
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    # Sam Ha: K:\\Power Plant Physics and Technology\\Costs\\Remote handling.
    # Scale equipment and fixed facility costs with armour/FW/blanket mass (kg).
    moveable = _scaled_cost_row(
        cost_factor,
        costexp,
        4.35e6,
        armour_fw_bl_mass,
        1.0e6 * (139.0 * num_rh_systems + 410.0),
    )
    facility = _scaled_cost_row(
        cost_factor,
        costexp,
        4.35e6,
        armour_fw_bl_mass,
        1.0e6 * (95.0 * num_rh_systems + 2562.0),
    )
    labels = (
        "Moveable equipment",
        "Active maintenance facility with fixed equipment",
        "not used",
        "Total remote handling costs",
    )
    return _account_columns(
        labels,
        (moveable, facility, _EMPTY_ROW, (0.0, 0.0, 0.0, moveable[3] + facility[3])),
    )


def _n_plant_and_vv(
    cost_factor: float,
    costexp: float,
    r_shld_outboard_outer: float,
    dr_vv_outboard: float,
    helpow: float,
) -> _Account:
    """Nitrogen plant and vacuum vessel costs for rows 31-33.

    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
    # ITER vessel cost scales with outermost midplane radius squared (m²).
    vessel = _scaled_cost_row(
        cost_factor,
        costexp,
        94.09,
        (r_shld_outboard_outer + dr_vv_outboard) ** 2,
        537.0e6,
    )
    # ITER nitrogen plant cost scales with 4.5 K cryopower (W).
    nitrogen = _scaled_cost_row(cost_factor, costexp, 50.0e3, helpow, 86.0e6)
    subtotal = reduce(add, (vessel[3], nitrogen[3]), 0.0)
    labels = (
        "Vacuum vessel",
        "Liquid nitrogen plant",
        "Total liquid nitrogen plant and vacuum vessel",
    )
    return _account_columns(labels, (vessel, nitrogen, (0.0, 0.0, 0.0, subtotal)))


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
    np.ndarray,
    np.ndarray,
    np.ndarray,
    _CostColumn,
    _CostColumn,
    np.ndarray,
]:
    """Remaining subsystems costs for rows 35-50.

    Returns the 16-row (35-50) labels plus the per-row kref/k/cref/cost arrays
    and the freshly computed costs and reference costs of rows 35, 36, 37,
    43, 45 and 48 (needed by the assembly and control rows).
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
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
    rows = (
        _scaled_cost_row(cost_factor, costexp, 7.4e8, itr_sum, 1538.0e6),
        _scaled_cost_row(cost_factor, costexp, 5.2360e6, m_vv, 211.0e6),
        _scaled_cost_row(cost_factor, costexp, 140.0, p_plasma_separatrix_mw, 381.0e6),
        _EMPTY_ROW,
        _EMPTY_ROW,
        _scaled_cost_row(cost_factor, costexp, 50.0, p_hcd_injected_total_mw, 90.0e6),
        _EMPTY_ROW,
        # Pressure suppression and heat removal scale with total thermal power.
        _scaled_cost_row(
            cost_factor,
            costexp,
            550.0,
            p_plant_primary_heat_mw + p_plant_secondary_heat_mw,
            40.0e6,
        ),
        # Cryostat cost scales with volume (m³); thermal shields with area (m²).
        _scaled_cost_row(
            cost_factor,
            costexp,
            18700.0,
            (np.pi * r_cryostat_inboard**2.0) * 2.0 * z_cryostat_half_inside,
            351.0e6,
        ),
        _scaled_cost_row(
            cost_factor,
            costexp,
            550.0,
            p_plant_primary_heat_mw + p_plant_secondary_heat_mw,
            724.0e6,
        ),
        _scaled_cost_row(
            cost_factor,
            costexp,
            3902.0,
            2.0 * np.pi * r_cryostat_inboard * 2.0 * z_cryostat_half_inside
            + 2 * (np.pi * r_cryostat_inboard**2),
            126.0e6,
        ),
        _scaled_cost_row(cost_factor, costexp, 500.0, p_fusion_total_mw, 25.0e6),
        _scaled_cost_row(cost_factor, costexp, 500.0, p_fusion_total_mw, 32.0e6),
        _scaled_cost_row(cost_factor, costexp, 500.0, p_fusion_total_mw, 201.0e6),
        _scaled_cost_row(cost_factor, costexp, 500.0, p_fusion_total_mw, 226.0e6),
        _scaled_cost_row(cost_factor, costexp, 50000.0, helpow, 397.0e6),
    )
    reactor_rows = (0, 1, 2, 8, 10, 13)
    return (
        *_account_columns(labels, rows),
        _cost_column(tuple(rows[i][3] for i in reactor_rows)),
        np.asarray(tuple(rows[i][2] for i in reactor_rows), dtype=np.float64),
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
) -> _Account:
    """Remaining subsystems costs for rows 52-60.

    The adapter commits row 51 separately before calling this kernel. Only the
    adapter computes the actual row-60 subtotal from committed amounts.
    PROCESS Costs Paper (M. Kovari, J. Morris)
    """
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
    return _account_columns(
        labels,
        (
            _scaled_cost_row(
                cost_factor, costexp, 50.0, p_hcd_injected_total_mw, 814.0e6
            ),
            (0.0, 0.0, 640.0e6, cost_factor * 640.0e6),
            _scaled_cost_row(cost_factor, costexp, 500.0, p_fusion_total_mw, 19.0e6),
            _scaled_cost_row(
                cost_factor, costexp, 640.0, np.pi * r_cryostat_inboard**2, 42.0e6
            ),
            # Assembly scales linearly, but control uses the cost exponent.
            (
                reactor_items_cref,
                reactor_items_cost,
                732.0e6,
                cost_factor * 732.0e6 * (reactor_items_cost / reactor_items_cref),
            ),
            _scaled_cost_row(
                cost_factor, costexp, reactor_items_cref, reactor_items_cost, 219.0e6
            ),
            (0.0, 0.0, 1624.0e6, cost_factor * 1624.0e6),
            _scaled_cost_row(
                cost_factor,
                costexp,
                18700.0,
                np.pi * r_cryostat_inboard**2 * 2.0 * z_cryostat_half_inside,
                129.0e6,
            ),
            _EMPTY_ROW,
        ),
    )


# Per-adapter write masks (global row indices). The baseline writes only the
# slots it computes; any row omitted from a mask is left untouched by the
# adapter so it retains its prior value (e.g. "not used" rows 14 / 29 / 38 /
# 39 / 41, subtotals, and the TF winding slot). The adapter commits only the
# listed slots from the returned account columns.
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
        cast("np.ndarray", c2015.s_cost_factor)[:9] = factor
        c2015.s_label[:9] = labels
        # Rows without reference data retain their previous state.
        c2015.s_cref[:8] = s_cref[:8]
        c2015.s_k[1:8] = s_k[1:8]
        c2015.s_kref[1:8] = s_kref[1:8]
        c2015.s_cost[:9] = s_cost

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
            cast("np.ndarray", c2015.s_cost)[i] = s_cost[i - 9]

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
            cast("np.ndarray", c2015.s_cost)[i] = s_cost[i - 13]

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
        # Cost2015Data's runtime columns are arrays despite their annotations.
        cast("np.ndarray", c2015.s_cost)[21] = cost21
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
            cast("np.ndarray", c2015.s_cost)[i] = s_cost[j + 1]
        c2015.s_label[26] = "Total first wall and blanket cost"
        cast("np.ndarray", c2015.s_cost)[26] = subtotal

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
            cast("np.ndarray", c2015.s_cost)[i] = s_cost[i - 27]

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
            cast("np.ndarray", c2015.s_cost)[i] = s_cost[i - 31]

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

        # Rows 35-50 (part 1), committed before row 51.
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
            cast("np.ndarray", c2015.s_cost)[i] = s_cost1[i - 35]

        # Keep the left-to-right sum of the three stored rows and six new rows.
        reactor_items_cost = reduce(
            add, reactor_costs, c2015.s_cost[20] + c2015.s_cost[26] + c2015.s_cost[31]
        )
        reactor_items_cref = reduce(
            add, reactor_crefs, c2015.s_cref[20] + c2015.s_cref[26] + c2015.s_cref[31]
        )

        # Commit the label and reference cost before the scaling key so a
        # division by zero on row 51 leaves the same partial state.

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

        # Rows 52-59 (part 2), committed before the row-60 subtotal.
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
            cast("np.ndarray", c2015.s_cost)[i] = s_cost2[i - 52]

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
