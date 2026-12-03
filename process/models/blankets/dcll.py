"""Module containing Dual Coolant Lead Lithium (DCLL) routines"""

from process.core import constants
from process.core import process_output as po
from process.data_structure.build_variables import InboardBlanketConfiguration
from process.models.blankets.blanket_library import InboardBlanket, OutboardBlanket
from process.models.engineering.ivc_functions import (
    calculate_pipe_bend_radius,
    pumping_powers_as_fractions,
)
from process.models.engineering.pumping import pipe_hydraulic_diameter
from process.models.power import PumpingPowerModelTypes

# Fixed DCLL material data (LT MMS DCLL model, [Pal2016]).
# Back wall thickness (m)
DCLL_BACKWALL_THICKNESS = 2.0e-2
# Fraction of EUROfer in BZ stiffening plates (volume composition)
DCLL_F_VOL_STFF_PLATES = 0.91
# Fraction of EUROfer in the BZ structure (volume composition)
DCLL_F_VOL_STL_BZ_STRUCT = 0.53
# Fraction of EUROfer in the back wall (volume composition)
DCLL_F_VOL_STL_BACK_WALL = 0.86
# Fraction of EUROfer in the first wall (volume composition)
DCLL_F_VOL_STL_FW = 0.86
# Radial fraction of BZ liquid breeder/coolant (from DEMO). The baseline sets
# r_f_liq_ib twice (0.75 then 0.79); the value used downstream is 0.79.
DCLL_R_F_LIQ_IB = 0.79
# Manifold/BSS volume fractions (steel, helium, lead-lithium)
DCLL_F_VOL_MFBSS_STL = 0.5129
DCLL_F_VOL_MFBSS_HE = 0.0435
DCLL_F_VOL_MFBSS_PBLI = 0.4436


def _coverage_factor(
    n_divertors: int, f_ster_div_single: float, f_a_fw_outboard_hcd: float
) -> float:
    """Calculate the blanket coverage factor.

    Parameters
    ----------
    n_divertors : int
        Number of divertors (1 for single null, 2 for double null).
    f_ster_div_single : float
        Solid angle fraction taken by one divertor.
    f_a_fw_outboard_hcd : float
        Fraction of outboard first wall area covered by HCD and diagnostics.

    Returns
    -------
    float
        Blanket coverage factor.
    """
    if n_divertors == 2:
        # Double null configuration
        return 1 - (2 * f_ster_div_single) - f_a_fw_outboard_hcd
    # Single null configuration
    return 1 - f_ster_div_single - f_a_fw_outboard_hcd


def _nuclear_power(
    p_neutron_total_mw: float,
    pnuc_fw_ratio_dcll: float,
    f_p_blkt_multiplication: float,
    covf: float,
) -> tuple[float, float, float]:
    """Calculate DCLL nuclear heating powers.

    Parameters
    ----------
    p_neutron_total_mw : float
        Total neutron power (MW).
    pnuc_fw_ratio_dcll : float
        Fraction of nuclear power deposited in the first wall.
    f_p_blkt_multiplication : float
        Blanket energy multiplication factor.
    covf : float
        Blanket coverage factor.

    Returns
    -------
    tuple[float, float, float]
        (p_fw_nuclear_heat_total_mw, p_blkt_nuclear_heat_total_mw,
        p_blkt_multiplication_mw), all in MW.
    """
    # Nuclear heating in the first wall (MW)
    p_fw_nuclear_heat_total_mw = p_neutron_total_mw * pnuc_fw_ratio_dcll * covf

    # Nuclear heating in the blanket with energy multiplication (MW)
    pnuc_blkt_ratio_dcll = 1 - pnuc_fw_ratio_dcll
    p_blkt_nuclear_heat_total_mw = (
        p_neutron_total_mw * pnuc_blkt_ratio_dcll * f_p_blkt_multiplication * covf
    )

    # Energy multiplication energy (MW)
    p_blkt_multiplication_mw = (
        (p_neutron_total_mw * pnuc_blkt_ratio_dcll)
        * (f_p_blkt_multiplication - 1)
        * covf
    )

    return (
        p_fw_nuclear_heat_total_mw,
        p_blkt_nuclear_heat_total_mw,
        p_blkt_multiplication_mw,
    )


def _neutronics_hcd(p_plasma_rad_mw: float, f_a_fw_outboard_hcd: float) -> float:
    """Calculate radiation power incident on the HCD apparatus.

    Parameters
    ----------
    p_plasma_rad_mw : float
        Total plasma radiation power (MW).
    f_a_fw_outboard_hcd : float
        Fraction of outboard first wall area covered by HCD and diagnostics.

    Returns
    -------
    float
        Radiation power incident on HCD apparatus (MW).
    """
    # Radiation power incident on HCD apparatus (MW)
    return p_plasma_rad_mw * f_a_fw_outboard_hcd


def _fw_radiation_power(
    p_plasma_rad_mw: float, p_div_rad_total_mw: float, p_fw_hcd_rad_total_mw: float
) -> float:
    """Calculate radiation power incident on the first wall.

    Parameters
    ----------
    p_plasma_rad_mw : float
        Total plasma radiation power (MW).
    p_div_rad_total_mw : float
        Radiation power into the divertor (MW).
    p_fw_hcd_rad_total_mw : float
        Radiation power incident on HCD apparatus (MW).

    Returns
    -------
    float
        Radiation power incident on first wall (MW).
    """
    # Radiation power incident on first wall (MW)
    return p_plasma_rad_mw - p_div_rad_total_mw - p_fw_hcd_rad_total_mw


def _fw_surface_heat_fluxes(
    p_fw_rad_total_mw: float,
    a_fw_outboard: float,
    a_fw_total: float,
    p_beam_orbit_loss_mw: float,
    p_fw_alpha_mw: float,
) -> tuple[float, float]:
    """Calculate first wall surface heat fluxes.

    Parameters
    ----------
    p_fw_rad_total_mw : float
        Radiation power incident on first wall (MW).
    a_fw_outboard : float
        Outboard first wall area (m2).
    a_fw_total : float
        Total first wall area (m2).
    p_beam_orbit_loss_mw : float
        Beam orbit loss power (MW).
    p_fw_alpha_mw : float
        First wall alpha power (MW).

    Returns
    -------
    tuple[float, float]
        (psurffwo, psurffwi), all in MW.
    """
    # Surface heat flux on first wall (MW)
    # All of the fast particle losses go to the outer wall.
    psurffwo = (
        p_fw_rad_total_mw * a_fw_outboard / a_fw_total
        + p_beam_orbit_loss_mw
        + p_fw_alpha_mw
    )
    psurffwi = p_fw_rad_total_mw * (1 - a_fw_outboard / a_fw_total)

    return psurffwo, psurffwi


def _dcll_masses_volumes(
    r_fci: float,
    blbuith: float,
    blbuoth: float,
    dr_blkt_inboard: float,
    dr_blkt_outboard: float,
    inboard_present: bool,
    i_blkt_dual_coolant: int,
    i_blkt_liquid_breeder_channel_type: int,
    r_f_liq_ob: float,
    vol_blkt_inboard: float,
    vol_blkt_outboard: float,
    vol_blkt_total: float,
) -> tuple:
    """Calculate DCLL radial thicknesses and component volumes.

    Parameters
    ----------
    r_fci : float
        FCI radial thickness (m); 0.0 without FCIs (resolved by the adapter).
    blbuith, blbuoth : float
        Inboard / outboard breeder zone radial thicknesses (m).
    dr_blkt_inboard, dr_blkt_outboard : float
        Inboard / outboard blanket radial thicknesses (m).
    inboard_present : bool
        Resolved ``InboardBlanketConfiguration`` branch (adapter).
    i_blkt_dual_coolant : int
        Dual-coolant switch (numeric gate, > 0 enables cooling channels).
    i_blkt_liquid_breeder_channel_type : int
        FCI switch (numeric gate, > 0 enables FCI volumes).
    r_f_liq_ob : float
        Outboard radial fraction of the BZ liquid breeder/coolant.
    vol_blkt_inboard, vol_blkt_outboard, vol_blkt_total : float
        Blanket volumes (m3).

    Returns
    -------
    tuple
        (bz_r_ib, bz_r_ob, blbmith, blbmoth, vol_bz_struct,
        f_a_blkt_cooling_channels, vol_bz_liq, vol_bz_liq_ib, vol_bz_liq_ob,
        vol_fci, vol_bw, vol_bss), in m (thicknesses) and m3 (volumes).

    ``f_a_blkt_cooling_channels`` is ``None`` for single coolant;
    ``vol_bz_liq_ib`` is ``None`` in the OB-only branch; ``vol_fci`` is
    ``None`` when the FCI gate is closed (fields the baseline does not write).
    """
    r_backwall = DCLL_BACKWALL_THICKNESS
    # Back wall set 0.02m thickness but the BZ thickness varies
    bz_r_ib = blbuith - r_fci
    bz_r_ob = blbuoth - r_fci

    # Manifold/BSS (m) also vars from elsewhere in process but set here
    blbmith = dr_blkt_inboard - r_backwall - blbuith
    blbmoth = dr_blkt_outboard - r_backwall - blbuoth

    # Radial Fraction of BZ Liquid Breeder/Coolant (from DEMO). The baseline
    # sets r_f_liq_ib twice (0.75 then 0.79); downstream uses 0.79.
    r_f_liq_ib = DCLL_R_F_LIQ_IB

    if inboard_present:
        # IB and OB blanket
        vol_bz_struct = (
            vol_blkt_inboard * bz_r_ib * (1 - r_f_liq_ib) / dr_blkt_inboard
        ) + (vol_blkt_outboard * (bz_r_ob * (1 - r_f_liq_ob)) / dr_blkt_outboard)
        f_a_blkt_cooling_channels = (
            ((1 - DCLL_F_VOL_STL_BZ_STRUCT) * vol_bz_struct / vol_blkt_total)
            if i_blkt_dual_coolant > 0
            else None
        )

        vol_bz_liq = (vol_blkt_inboard * bz_r_ib * r_f_liq_ib / dr_blkt_inboard) + (
            vol_blkt_outboard * bz_r_ob * r_f_liq_ob / dr_blkt_outboard
        )
        vol_bz_liq_ib = vol_blkt_inboard * bz_r_ib * r_f_liq_ib / dr_blkt_inboard
        vol_bz_liq_ob = vol_blkt_outboard * bz_r_ob * r_f_liq_ob / dr_blkt_outboard
        vol_fci = (
            (vol_blkt_inboard * r_fci / dr_blkt_inboard)
            + (vol_blkt_outboard * r_fci / dr_blkt_outboard)
            if i_blkt_liquid_breeder_channel_type > 0
            else None
        )
        vol_bw = (vol_blkt_inboard * r_backwall / dr_blkt_inboard) + (
            vol_blkt_outboard * r_backwall / dr_blkt_outboard
        )
        vol_bss = (vol_blkt_inboard * blbmith / dr_blkt_inboard) + (
            vol_blkt_outboard * blbmoth / dr_blkt_outboard
        )
    else:
        # Only OB blanket
        vol_bz_struct = vol_blkt_outboard * bz_r_ob * (1 - r_f_liq_ob) / dr_blkt_outboard
        f_a_blkt_cooling_channels = (
            ((1 - DCLL_F_VOL_STL_BZ_STRUCT) * vol_bz_struct / vol_blkt_total)
            if i_blkt_dual_coolant > 0
            else None
        )
        vol_bz_liq = vol_blkt_outboard * bz_r_ob * r_f_liq_ob / dr_blkt_outboard
        vol_bz_liq_ib = None
        vol_bz_liq_ob = vol_blkt_outboard * bz_r_ob * r_f_liq_ob / dr_blkt_outboard
        vol_fci = (
            (vol_blkt_outboard * r_fci / dr_blkt_outboard)
            if i_blkt_liquid_breeder_channel_type > 0
            else None
        )
        vol_bw = vol_blkt_outboard * r_backwall / dr_blkt_outboard
        vol_bss = vol_blkt_outboard * blbmoth / dr_blkt_outboard

    return (
        bz_r_ib,
        bz_r_ob,
        blbmith,
        blbmoth,
        vol_bz_struct,
        f_a_blkt_cooling_channels,
        vol_bz_liq,
        vol_bz_liq_ib,
        vol_bz_liq_ob,
        vol_fci,
        vol_bw,
        vol_bss,
    )


def _dcll_masses_components(
    masses_volumes: tuple,
    den_steel: float,
    den_blkt_coolant: float,
    den_liq: float,
    den_ceramic: float,
    den_fw_coolant: float,
    den_tungsten: float,
    a_fw_inboard: float,
    a_fw_outboard: float,
    dr_fw_inboard: float,
    dr_fw_outboard: float,
    a_plasma_surface: float,
    fw_armour_thickness: float,
    vol_bz_liq_ib_stale: float,
    vol_fci_stale: float,
) -> tuple:
    """Calculate DCLL component masses from the component volumes.

    ``masses_volumes`` is the tuple returned by :func:`_dcll_masses_volumes`
    (see its field order).

    Returns
    -------
    tuple
        (wht_stl_struct, wht_cool_struct, wht_liq, wht_liq_ib, wht_liq_ob,
        wht_cer, wht_bw_stl, wht_bw_cool, wht_mfbss_stl, wht_mfbss_cool,
        wht_mfbss_pbli, vol_fw_total, fwmass_stl, fwmass_cool, m_fw_total,
        fw_armour_vol, fw_armour_mass), in kg (masses) and m3 (volumes).

    ``wht_liq_ib`` / ``wht_cer`` fall back to the stale operands
    (``vol_bz_liq_ib_stale`` / ``vol_fci_stale``) when the corresponding
    volume is ``None`` (not written in the current branch).
    """
    (
        _,
        _,
        _,
        _,
        vol_bz_struct,
        _,
        vol_bz_liq,
        vol_bz_liq_ib,
        vol_bz_liq_ob,
        vol_fci,
        vol_bw,
        vol_bss,
    ) = masses_volumes

    # Calculate masses
    # BZ
    wht_stl_struct = den_steel * DCLL_F_VOL_STL_BZ_STRUCT * vol_bz_struct
    wht_cool_struct = den_blkt_coolant * (1 - DCLL_F_VOL_STL_BZ_STRUCT) * vol_bz_struct
    wht_liq = den_liq * vol_bz_liq
    wht_liq_ib = den_liq * (
        vol_bz_liq_ib if vol_bz_liq_ib is not None else vol_bz_liq_ib_stale
    )
    wht_liq_ob = den_liq * vol_bz_liq_ob
    wht_cer = den_ceramic * (vol_fci if vol_fci is not None else vol_fci_stale)
    # Back Wall
    wht_bw_stl = den_steel * DCLL_F_VOL_STL_BACK_WALL * vol_bw
    wht_bw_cool = den_blkt_coolant * (1 - DCLL_F_VOL_STL_BACK_WALL) * vol_bw
    # Manifold/BSS
    wht_mfbss_stl = den_steel * DCLL_F_VOL_MFBSS_STL * vol_bss
    wht_mfbss_cool = den_blkt_coolant * DCLL_F_VOL_MFBSS_HE * vol_bss
    wht_mfbss_pbli = den_liq * DCLL_F_VOL_MFBSS_PBLI * vol_bss
    # FW
    # First wall volume (m^3)
    vol_fw_total = a_fw_inboard * dr_fw_inboard + a_fw_outboard * dr_fw_outboard
    # First wall mass, excluding armour (kg)
    fwmass_stl = den_steel * DCLL_F_VOL_STL_FW * vol_fw_total
    fwmass_cool = den_fw_coolant * (1 - DCLL_F_VOL_STL_FW) * vol_fw_total
    m_fw_total = fwmass_stl + fwmass_cool
    # First wall armour volume (m^3)
    fw_armour_vol = a_plasma_surface * fw_armour_thickness
    # First wall armour mass (kg)
    fw_armour_mass = fw_armour_vol * den_tungsten

    return (
        wht_stl_struct,
        wht_cool_struct,
        wht_liq,
        wht_liq_ib,
        wht_liq_ob,
        wht_cer,
        wht_bw_stl,
        wht_bw_cool,
        wht_mfbss_stl,
        wht_mfbss_cool,
        wht_mfbss_pbli,
        vol_fw_total,
        fwmass_stl,
        fwmass_cool,
        m_fw_total,
        fw_armour_vol,
        fw_armour_mass,
    )


def _dcll_masses_totals(
    masses_components: tuple,
    inboard_present: bool,
    vol_blkt_inboard: float,
    vol_blkt_outboard: float,
    vol_blkt_total: float,
    a_fw_inboard: float,
    dr_fw_inboard: float,
    a_fw_outboard: float,
    dr_fw_outboard: float,
    a_plasma_surface: float,
    a_plasma_surface_outboard: float,
    fw_armour_thickness: float,
    n_blkt_inboard_modules_toroidal: int,
    n_blkt_outboard_modules_toroidal: int,
) -> tuple:
    """Calculate DCLL total and segment masses.

    ``masses_components`` is the tuple returned by
    :func:`_dcll_masses_components` (see its field order).

    Returns
    -------
    tuple
        (m_blkt_total, armour_fw_bl_mass, mass_segm_ib, mass_segm_ob,
        mass_cool_blanket, mass_liq_blanket, mass_stl_blanket), in kg.

    ``mass_segm_ib`` is ``None`` without an inboard blanket.
    """
    (
        wht_stl_struct,
        wht_cool_struct,
        wht_liq,
        _,
        _,
        wht_cer,
        wht_bw_stl,
        wht_bw_cool,
        wht_mfbss_stl,
        wht_mfbss_cool,
        wht_mfbss_pbli,
        vol_fw_total,
        fwmass_stl,
        fwmass_cool,
        m_fw_total,
        fw_armour_vol,
        fw_armour_mass,
    ) = masses_components

    # Total mass of blanket
    m_blkt_total = (
        wht_stl_struct
        + wht_cool_struct
        + wht_liq
        + wht_bw_stl
        + wht_bw_cool
        + wht_mfbss_stl
        + wht_mfbss_cool
        + wht_mfbss_pbli
        + wht_cer
    )
    # Total mass of first wall and blanket
    armour_fw_bl_mass = fw_armour_mass + m_fw_total + m_blkt_total
    # Total mass of IB/OB segment
    if inboard_present:
        mass_segm_ib = (
            m_blkt_total * (vol_blkt_inboard / vol_blkt_total)
            + m_fw_total * (a_fw_inboard * dr_fw_inboard / vol_fw_total)
            + fw_armour_mass
            * (
                (a_plasma_surface - a_plasma_surface_outboard)
                * fw_armour_thickness
                / fw_armour_vol
            )
        ) / n_blkt_inboard_modules_toroidal
    else:
        mass_segm_ib = None
    mass_segm_ob = (
        m_blkt_total * (vol_blkt_outboard / vol_blkt_total)
        + m_fw_total * (a_fw_outboard * dr_fw_outboard / vol_fw_total)
        + fw_armour_mass
        * (a_plasma_surface_outboard * fw_armour_thickness / fw_armour_vol)
    ) / n_blkt_outboard_modules_toroidal
    # Total FW/Structure Coolant Mass
    mass_cool_blanket = fwmass_cool + wht_cool_struct + wht_bw_cool + wht_mfbss_cool
    # Total Liquid Breeder/Coolant Mass
    mass_liq_blanket = wht_liq + wht_mfbss_pbli
    # Total Steel Mass
    mass_stl_blanket = fwmass_stl + wht_stl_struct + wht_bw_stl + wht_mfbss_stl

    return (
        m_blkt_total,
        armour_fw_bl_mass,
        mass_segm_ib,
        mass_segm_ob,
        mass_cool_blanket,
        mass_liq_blanket,
        mass_stl_blanket,
    )


class DCLL(InboardBlanket, OutboardBlanket):
    """Module containing the Dual Coolant Lead Lithium (DCLL)
    routines.


    Acronyms for this module:

         BB          Breeding Blanket
         FW          First Wall
         BZ          Breeder Zone
         MF/BSS      Manifold/Back Supporting Structure
         LT          Low Temperature
         HT          High Temperature
         MMS         Multi Module Segment
         SMS         Single Module Segment
         IB          Inboard
         OB          Outboard
         HCD         Heating & Current Drive
         FCI         Flow Channel Insert

    IN.DAT info for DCLL:

         Select DCLL model
             i_blanket_type = 5 * DCLL

         Liquid Metal Breeder Material = PbLi
             i_blkt_liquid_breeder_type = 0 * Liquid Metal Breeder Material = PbLi

         Specify dual-coolant i.e., get mass flow required from heat extracted
         from liquid metal breeder
             i_blkt_dual_coolant = 2

         FIC switch: 0 = no FIC, Eurofer; 1 = FCIs, perfect electrical insulator,
        2 = FCIs, with specified conductance
             i_blkt_liquid_breeder_channel_type = 0, 1, or 2

         Liquid metal duct wall conductance initialised at Eurofer value in
         fwbs_variables, or can input other value,
         used for i_blkt_liquid_breeder_channel_type = 0 or 2
             (bz_channel_conduct_liq)

         Choose if FW and BB structure are on the same pumping system
         (unless have different coolants), default is same coolant with
         flow IN->FW->BB->OUT
             (i_fw_blkt_shared_coolant)

         Can set inlet and oulet temperature for liquid metal breeder
             (inlet_temp_liq)
             (outlet_temp_liq)

    References
    ----------
         [Nat1995]   Natesan et al. (1995), Assessment of alkali metal coolants for
                     for the ITER blanket, Fusion Engineering and Design 27, 457-466

         [Mal1995]   Malang and Mattas (1995), Comparison of lithium and the eutectic
                     lead-lithium alloy, two candidate liquid metal breeder materials
                     for self-cooled blankets, Fusion Engineering and Design 27, 399-406

         [Gas2001]   Gasior and Mozer (2001), Thermodynamic study of liquid lithium-lead
                     alloys using the EMF method, Journal of Nuclear Materials, 294,
                     77-83

         [Pal2016]   Palermo et al. (2016), Neutronic analyses of the preliminary design
                     of a DCLL blanket for the EUROfusion DEMO power plant,
                     Fusion Engineering and Design 109-111.

         [Gar2017]   Garcinuno et al. (2017), Design of a permeator against vacuum for
                     tritium extraction from eutectic lithium-lead in a DCLL DEMO,
                     Fusion Engineering and Design, 117, 226-231

         [Fer2021]   Fernandez-Berceruelo et al. (2021), Alternatives for upgrading the
                     eu dcll breeding blanket from mms to sms, Fusion Engineering and
                     Design 167, 112380


    Note: request for when CCFE Bluemira neutronics work is added: output maximum values,
    as well as average values, for wall neutronics calculation if possible.
    """

    def output(self):
        """Output DCLL information"""
        self.run(output=True)

    def run(self, output: bool = False):
        """Run DCLL routines"""
        self.component_volumes()

        # If Shafranov shift is added, the angle formula can be used where the shift is
        # added to the minor radius. For now, the shift is neglected
        # and the angle is calculated using the minor radius only.
        self.data.blanket.deg_blkt_outboard_poloidal_plasma = (
            self.blkt_outboard_poloidal_plasma_angle(
                n_divertors=self.data.divertor.n_divertors,
                deg_div_poloidal_plasma=self.data.divertor.deg_div_poloidal_plasma,
            )
        )
        self.data.blanket.f_deg_blkt_outboard_poloidal_plasma = (
            self.f_deg_blkt_outboard_poloidal_plasma
        )

        self.data.blanket.deg_blkt_inboard_poloidal_plasma = (
            self.calculate_blkt_inboard_poloidal_plasma_angle(
                rminor=self.data.physics.rminor,
                dz_blkt_half=self.data.blanket.dz_blkt_half,
                dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
            )
        )

        self.data.blanket.f_deg_blkt_inboard_poloidal_plasma = (
            self.data.blanket.deg_blkt_inboard_poloidal_plasma / 360.0
        )

        self.data.blanket.len_blkt_inboard_segment_toroidal = self.calculate_blanket_inboard_module_geometry(  # noqa: E501
            n_blkt_inboard_modules_toroidal=self.data.fwbs.n_blkt_inboard_modules_toroidal,
            rmajor=self.data.physics.rmajor,
            rminor=self.data.physics.rminor,
            dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
        )
        self.data.blanket.len_blkt_outboard_segment_toroidal = self.calculate_blanket_outboard_module_geometry(  # noqa: E501
            n_blkt_outboard_modules_toroidal=self.data.fwbs.n_blkt_outboard_modules_toroidal,
            rmajor=self.data.physics.rmajor,
            rminor=self.data.physics.rminor,
            dr_fw_plasma_gap_outboard=self.data.build.dr_fw_plasma_gap_outboard,
        )

        dia_blkt_channel = pipe_hydraulic_diameter(
            i_channel_shape=1,
            radius_fw_channel=self.data.fwbs.radius_fw_channel,
            a_bz_liq=self.data.fwbs.a_bz_liq,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )
        self.data.fwbs.radius_blkt_channel = dia_blkt_channel / 2
        (
            self.data.fwbs.radius_blkt_channel_90_bend,
            self.data.fwbs.radius_blkt_channel_180_bend,
        ) = calculate_pipe_bend_radius(
            i_ps=1,
            radius_fw_channel=self.data.fwbs.radius_fw_channel,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )

        self.set_blanket_module_geometry()

        self.primary_coolant_properties(output=output)
        self.liquid_breeder_properties(output=output)
        self.dcll_neutronics_and_power(output=output)
        self.dcll_masses(output=output)
        self.dcll_power_and_heating(output=output)

        if output:
            self.write_output()

    def dcll_neutronics_and_power(self, output: bool):
        """Temporary module that will use results from
        CCFE Bluemira neutronics work (once completed).
        Database will provide values for power deposition in FW & BB, BB TBR,
        and neutron fluence at TF coil for different thicknesses of BB
        and material fractions.

        For now we use the same method as KIT HCLL and the user can select
        appropriate fractional values from DCLL neutronics studies as inputs.
        See fwbs_variables:
             - pnuc_fw_ratio_dcll
             - pnuc_blkt_ratio_dcll
             - f_nuc_pow_bz_struct
             - f_nuc_pow_bz_liq

        Parameters
        ----------
        output: bool

        """
        covf = _coverage_factor(
            n_divertors=self.data.divertor.n_divertors,
            f_ster_div_single=self.data.fwbs.f_ster_div_single,
            f_a_fw_outboard_hcd=self.data.fwbs.f_a_fw_outboard_hcd,
        )

        # Nuclear heating in the first wall (MW)
        (
            p_fw_nuclear_heat_total_mw,
            p_blkt_nuclear_heat_total_mw,
            p_blkt_multiplication_mw,
        ) = _nuclear_power(
            p_neutron_total_mw=self.data.physics.p_neutron_total_mw,
            pnuc_fw_ratio_dcll=self.data.fwbs.pnuc_fw_ratio_dcll,
            f_p_blkt_multiplication=self.data.fwbs.f_p_blkt_multiplication,
            covf=covf,
        )
        self.data.fwbs.p_fw_nuclear_heat_total_mw = p_fw_nuclear_heat_total_mw

        # Nuclear heating in the blanket with energy multiplication (MW)
        self.data.fwbs.pnuc_blkt_ratio_dcll = 1 - self.data.fwbs.pnuc_fw_ratio_dcll
        self.data.fwbs.p_blkt_nuclear_heat_total_mw = p_blkt_nuclear_heat_total_mw

        # Energy multiplication energy (MW)
        self.data.fwbs.p_blkt_multiplication_mw = p_blkt_multiplication_mw

        # HCD Apparatus

        # No nuclear heating of the H & CD
        self.data.fwbs.p_fw_hcd_nuclear_heat_mw = 0
        # Radiation power incident on HCD apparatus (MW)
        self.data.fwbs.p_fw_hcd_rad_total_mw = _neutronics_hcd(
            p_plasma_rad_mw=self.data.physics.p_plasma_rad_mw,
            f_a_fw_outboard_hcd=self.data.fwbs.f_a_fw_outboard_hcd,
        )

        # FW

        # Radiation power incident on first wall (MW)
        self.data.fwbs.p_fw_rad_total_mw = _fw_radiation_power(
            p_plasma_rad_mw=self.data.physics.p_plasma_rad_mw,
            p_div_rad_total_mw=self.data.fwbs.p_div_rad_total_mw,
            p_fw_hcd_rad_total_mw=self.data.fwbs.p_fw_hcd_rad_total_mw,
        )

        # Surface heat flux on first wall (MW)
        # All of the fast particle losses go to the outer wall.
        (psurffwo, psurffwi) = _fw_surface_heat_fluxes(
            p_fw_rad_total_mw=self.data.fwbs.p_fw_rad_total_mw,
            a_fw_outboard=self.data.first_wall.a_fw_outboard,
            a_fw_total=self.data.first_wall.a_fw_total,
            p_beam_orbit_loss_mw=self.data.current_drive.p_beam_orbit_loss_mw,
            p_fw_alpha_mw=self.data.physics.p_fw_alpha_mw,
        )
        self.data.fwbs.psurffwo = psurffwo
        self.data.fwbs.psurffwi = psurffwi
        if output:
            po.osubhd(
                self.outfile, "DCLL model: Nuclear and Radiation Heating of Components"
            )

            po.osubhd(self.outfile, "Component Coverage :")

            po.ovarre(
                self.outfile,
                "Solid angle fraction taken by on divertor",
                "(f_ster_div_single)",
                self.data.fwbs.f_ster_div_single,
            )
            po.ovarre(
                self.outfile,
                "Fraction of outboard first wall area covered by HCD and diagnostics",
                "(f_a_fw_outboard_hcd)",
                self.data.fwbs.f_a_fw_outboard_hcd,
            )
            po.ovarre(self.outfile, "Blanket coverage factor", "(covf)", covf)

            po.osubhd(self.outfile, "Nuclear heating :")

            po.ovarre(
                self.outfile,
                "Total nuclear heating in FW (MW)",
                "(p_fw_nuclear_heat_total_mw)",
                self.data.fwbs.p_fw_nuclear_heat_total_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Energy multiplication in the blanket",
                "(f_p_blkt_multiplication)",
                self.data.fwbs.f_p_blkt_multiplication,
                "OP ",
            )
            po.ocmmnt(
                self.outfile,
                "(Note: f_p_blkt_multiplication is fixed for "
                "this model inside the code)",
            )
            po.ovarre(
                self.outfile,
                "Total nuclear heating in the blanket "
                "(including f_p_blkt_multiplication) (MW)",
                "(p_blkt_nuclear_heat_total_mw)",
                self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total nuclear heating in the shield (MW)",
                "(p_shld_nuclear_heat_mw)",
                self.data.fwbs.p_shld_nuclear_heat_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total nuclear heating in the divertor (MW)",
                "(p_div_nuclear_heat_total_mw)",
                self.data.fwbs.p_div_nuclear_heat_total_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total nuclear heating in TF+PF coils (CS is negligible) (MW)",
                "(p_tf_nuclear_heat_mw)",
                self.data.fwbs.p_tf_nuclear_heat_mw,
                "OP ",
            )

            po.osubhd(self.outfile, "Radiation heating :")

            po.ovarre(
                self.outfile,
                "Radiation heating power into the divertor (MW)",
                "(p_div_rad_total_mw)",
                self.data.fwbs.p_div_rad_total_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Radiation heating power into the first wall (MW)",
                "(p_fw_rad_total_mw)",
                self.data.fwbs.p_fw_rad_total_mw,
                "OP ",
            )

    def dcll_power_and_heating(self, output: bool):
        """DCLL power and heating calculations"""
        # Mechanical Pumping

        # For i_p_coolant_pumping == 0:
        # User sets mechanical pumping power directly (primary_pumping_power)
        # Values of p_blkt_coolant_pump_mw, p_div_coolant_pump_mw, p_fw_coolant_pump_mw,
        # p_shld_coolant_pump_mw set in input file
        i_p_coolant_pumping = PumpingPowerModelTypes(self.data.fwbs.i_p_coolant_pumping)
        if i_p_coolant_pumping == PumpingPowerModelTypes.FRACTION_OF_HEAT:
            # User sets mechanical pumping power directly
            (
                self.data.heat_transport.p_fw_coolant_pump_mw,
                self.data.heat_transport.p_blkt_coolant_pump_mw,
                self.data.heat_transport.p_shld_coolant_pump_mw,
                self.data.heat_transport.p_div_coolant_pump_mw,
            ) = pumping_powers_as_fractions(
                f_p_fw_coolant_pump_total_heat=self.data.heat_transport.f_p_fw_coolant_pump_total_heat,
                f_p_blkt_coolant_pump_total_heat=self.data.heat_transport.f_p_blkt_coolant_pump_total_heat,
                f_p_shld_coolant_pump_total_heat=self.data.heat_transport.f_p_shld_coolant_pump_total_heat,
                f_p_div_coolant_pump_total_heat=self.data.heat_transport.f_p_div_coolant_pump_total_heat,
                p_fw_nuclear_heat_total_mw=self.data.fwbs.p_fw_nuclear_heat_total_mw,
                psurffwi=self.data.fwbs.psurffwi,
                psurffwo=self.data.fwbs.psurffwo,
                p_blkt_nuclear_heat_total_mw=self.data.fwbs.p_blkt_nuclear_heat_total_mw,
                p_shld_nuclear_heat_mw=self.data.fwbs.p_shld_nuclear_heat_mw,
                p_cp_shield_nuclear_heat_mw=self.data.fwbs.p_cp_shield_nuclear_heat_mw,
                p_plasma_separatrix_mw=self.data.physics.p_plasma_separatrix_mw,
                p_div_nuclear_heat_total_mw=self.data.fwbs.p_div_nuclear_heat_total_mw,
                p_div_rad_total_mw=self.data.fwbs.p_div_rad_total_mw,
            )

        elif i_p_coolant_pumping in {
            PumpingPowerModelTypes.CALCULATE_PRESSURE_DROP,
            PumpingPowerModelTypes.INPUT_PRESSURE_DROP,
        }:
            # Mechanical pumping power is calculated for first wall and blanket
            self.thermo_hydraulic_model(output=output)
            # For divertor,mechanical pumping power is a fraction of
            # thermal power removed by coolant
            self.data.heat_transport.p_div_coolant_pump_mw = (
                self.data.heat_transport.f_p_div_coolant_pump_total_heat
                * (
                    self.data.physics.p_plasma_separatrix_mw
                    + self.data.fwbs.p_div_nuclear_heat_total_mw
                    + self.data.fwbs.p_div_rad_total_mw
                )
            )

            # Shield power is negligible and this model doesn't have
            # nuclear heating to the shield
            self.data.heat_transport.p_shld_coolant_pump_mw = (
                self.data.heat_transport.f_p_shld_coolant_pump_total_heat * 0.0
            )

        if output:
            po.osubhd(self.outfile, "DCLL model: Thermal-hydraulics Component Totals")

            if self.data.fwbs.i_p_coolant_pumping not in {
                PumpingPowerModelTypes.CALCULATE_PRESSURE_DROP,
                PumpingPowerModelTypes.INPUT_PRESSURE_DROP,
            }:
                po.ovarre(
                    self.outfile,
                    "Mechanical pumping power for first wall (MW)",
                    "(p_fw_coolant_pump_mw)",
                    self.data.heat_transport.p_fw_coolant_pump_mw,
                    "OP ",
                )
                po.ovarre(
                    self.outfile,
                    "Mechanical pumping power for blanket (MW)",
                    "(p_blkt_coolant_pump_mw)",
                    self.data.heat_transport.p_blkt_coolant_pump_mw,
                    "OP ",
                )
            else:
                po.ovarre(
                    self.outfile,
                    "Mechanical pumping power for FW and blanket cooling loop including "
                    "heat exchanger (MW)",
                    "(p_fw_blkt_coolant_pump_mw)",
                    self.data.primary_pumping.p_fw_blkt_coolant_pump_mw,
                    "OP ",
                )

            if self.data.fwbs.i_blkt_dual_coolant > 0:
                po.ovarre(
                    self.outfile,
                    "Mechanical pumping power for liquid metal breeder (MW)",
                    "(p_blkt_breeder_pump_mw)",
                    self.data.heat_transport.p_blkt_breeder_pump_mw,
                    "OP ",
                )

            po.ovarre(
                self.outfile,
                "Mechanical pumping power for divertor (MW)",
                "(p_div_coolant_pump_mw)",
                self.data.heat_transport.p_div_coolant_pump_mw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Mechanical pumping power for shield and vacuum vessel (MW)",
                "(p_shld_coolant_pump_mw)",
                self.data.heat_transport.p_shld_coolant_pump_mw,
                "OP ",
            )

            po.ovarre(
                self.outfile,
                "Switch for plant secondary cycle ",
                "(i_thermal_electric_conversion)",
                self.data.fwbs.i_thermal_electric_conversion,
            )
            po.ovarre(
                self.outfile,
                "Switch for plant secondary cycle (liquid metal breeder) ",
                "(secondary_cycle_liq)",
                self.data.fwbs.secondary_cycle_liq,
            )
            po.ovarre(
                self.outfile,
                "First wall coolant pressure (Pa)",
                "(pres_fw_coolant)",
                self.data.fwbs.pres_fw_coolant,
            )
            po.ovarre(
                self.outfile,
                "Blanket coolant pressure (Pa)",
                "(pres_blkt_coolant)",
                self.data.fwbs.pres_blkt_coolant,
            )
            if self.data.fwbs.i_blkt_dual_coolant > 0:
                po.ovarre(
                    self.outfile,
                    "Blanket liquid metal breeder pressure (Pa)",
                    "(blpressure_liq)",
                    self.data.fwbs.blpressure_liq,
                )

    def dcll_masses(self, output: bool):
        """Material Density Info !

        FW Armour
             - Tungsten
             - Use den_tungsten form constants.f90
        FW and BB Structure Coolant
             - Helium
             - See primary_coolant_properties for density etc.
        BB Breeder
             - PbLi
             - See submodule liquid_breeder_properties for density etc.
        Structure
             - EUROFER
             - den_steel in fwbs_variables
        Ceramic FCIs
             - SiC
             - den_ceramic in fwbs_variables


        LT MMS DCLL model [Pal2016]

             Radial Build (m, % vol):

                  FW
                 IB/OB armour = 2.0D-3 m, 100% W
                 IB/OB FW = 1.98D-2 m, 85.54% EUROfer, 14.46% He

                  BZ
                 IB/OB BZ radial stiffening plates
                 total = 6.0D-2 m, 91.33% EUROfer, 8.67% He

                 IB PbLi Channels = 3.0D-1 m, 100% PbLi
                 OB PbLi Channels = 6.4D-1 m, 100% PbLi
                 IB He plena EUROfer walls = 1.0D-1 m, 53% EUROfer, 47% He
                 OB He plena EUROfer walls = 1.7D-1 m, 53% EUROfer, 47% He

                 Back wall = 2.0D-2 m, 85.54% EUROfer, 14.46% He

                 MF/BSS = variable thickness, 51.29% EUROfer, 4.35% He, 44.36% PbLi

             Other info (m, % vol):

                 Side walls = 2.0D-2 m, 85.54% EUROfer, 14.46% He
                 Top walls = 2.0D-2 m, 85.54% EUROfer, 14.46% He
                 Bottom walls = 2.0D-2 m, 85.54% EUROfer, 14.46% He

        Parameters
        ----------
        output: bool

        """
        # If there are FCIs then how much of the radial build is FCI?
        if self.data.fwbs.i_blkt_liquid_breeder_channel_type > 0:
            self.data.dcll.r_fci = (
                2 * self.data.fwbs.nopol * self.data.fwbs.th_wall_secondary
            )
        else:
            self.data.dcll.r_fci = 0.0

        inboard_present = (
            self.data.build.i_blkt_inboard
            == InboardBlanketConfiguration.INBOARD_BLANKET_PRESENT
        )

        # Stale state read at the baseline's evaluation point (before this
        # method writes the volume fields), used as the wht_liq_ib / wht_cer
        # fallback when the current branch does not write the volume.
        vol_bz_liq_ib_stale = self.data.dcll.vol_bz_liq_ib
        vol_fci_stale = self.data.dcll.vol_fci

        (
            bz_r_ib,
            bz_r_ob,
            blbmith,
            blbmoth,
            vol_bz_struct,
            f_a_blkt_cooling_channels,
            vol_bz_liq,
            vol_bz_liq_ib,
            vol_bz_liq_ob,
            vol_fci,
            vol_bw,
            vol_bss,
        ) = _dcll_masses_volumes(
            r_fci=self.data.dcll.r_fci,
            blbuith=self.data.build.blbuith,
            blbuoth=self.data.build.blbuoth,
            dr_blkt_inboard=self.data.build.dr_blkt_inboard,
            dr_blkt_outboard=self.data.build.dr_blkt_outboard,
            inboard_present=inboard_present,
            i_blkt_dual_coolant=self.data.fwbs.i_blkt_dual_coolant,
            i_blkt_liquid_breeder_channel_type=self.data.fwbs.i_blkt_liquid_breeder_channel_type,
            r_f_liq_ob=self.data.fwbs.r_f_liq_ob,
            vol_blkt_inboard=self.data.fwbs.vol_blkt_inboard,
            vol_blkt_outboard=self.data.fwbs.vol_blkt_outboard,
            vol_blkt_total=self.data.fwbs.vol_blkt_total,
        )
        (
            wht_stl_struct,
            wht_cool_struct,
            wht_liq,
            wht_liq_ib,
            wht_liq_ob,
            wht_cer,
            wht_bw_stl,
            wht_bw_cool,
            wht_mfbss_stl,
            wht_mfbss_cool,
            wht_mfbss_pbli,
            vol_fw_total,
            fwmass_stl,
            fwmass_cool,
            m_fw_total,
            fw_armour_vol,
            fw_armour_mass,
        ) = _dcll_masses_components(
            masses_volumes=(
                bz_r_ib,
                bz_r_ob,
                blbmith,
                blbmoth,
                vol_bz_struct,
                f_a_blkt_cooling_channels,
                vol_bz_liq,
                vol_bz_liq_ib,
                vol_bz_liq_ob,
                vol_fci,
                vol_bw,
                vol_bss,
            ),
            den_steel=self.data.fwbs.den_steel,
            den_blkt_coolant=self.data.fwbs.den_blkt_coolant,
            den_liq=self.data.fwbs.den_liq,
            den_ceramic=self.data.fwbs.den_ceramic,
            den_fw_coolant=self.data.fwbs.den_fw_coolant,
            den_tungsten=constants.DEN_TUNGSTEN,
            a_fw_inboard=self.data.first_wall.a_fw_inboard,
            a_fw_outboard=self.data.first_wall.a_fw_outboard,
            dr_fw_inboard=self.data.build.dr_fw_inboard,
            dr_fw_outboard=self.data.build.dr_fw_outboard,
            a_plasma_surface=self.data.physics.a_plasma_surface,
            fw_armour_thickness=self.data.fwbs.fw_armour_thickness,
            vol_bz_liq_ib_stale=vol_bz_liq_ib_stale,
            vol_fci_stale=vol_fci_stale,
        )
        (
            m_blkt_total,
            armour_fw_bl_mass,
            mass_segm_ib,
            mass_segm_ob,
            mass_cool_blanket,
            mass_liq_blanket,
            mass_stl_blanket,
        ) = _dcll_masses_totals(
            masses_components=(
                wht_stl_struct,
                wht_cool_struct,
                wht_liq,
                wht_liq_ib,
                wht_liq_ob,
                wht_cer,
                wht_bw_stl,
                wht_bw_cool,
                wht_mfbss_stl,
                wht_mfbss_cool,
                wht_mfbss_pbli,
                vol_fw_total,
                fwmass_stl,
                fwmass_cool,
                m_fw_total,
                fw_armour_vol,
                fw_armour_mass,
            ),
            inboard_present=inboard_present,
            vol_blkt_inboard=self.data.fwbs.vol_blkt_inboard,
            vol_blkt_outboard=self.data.fwbs.vol_blkt_outboard,
            vol_blkt_total=self.data.fwbs.vol_blkt_total,
            a_fw_inboard=self.data.first_wall.a_fw_inboard,
            dr_fw_inboard=self.data.build.dr_fw_inboard,
            a_fw_outboard=self.data.first_wall.a_fw_outboard,
            dr_fw_outboard=self.data.build.dr_fw_outboard,
            a_plasma_surface=self.data.physics.a_plasma_surface,
            a_plasma_surface_outboard=self.data.physics.a_plasma_surface_outboard,
            fw_armour_thickness=self.data.fwbs.fw_armour_thickness,
            n_blkt_inboard_modules_toroidal=self.data.fwbs.n_blkt_inboard_modules_toroidal,
            n_blkt_outboard_modules_toroidal=self.data.fwbs.n_blkt_outboard_modules_toroidal,
        )

        # Back wall set 0.02m thickness
        # but will vary BZ (structure and breeder) thickness
        self.data.dcll.bz_r_ib = bz_r_ib
        self.data.dcll.bz_r_ob = bz_r_ob
        # Back wall thickness (m)
        self.data.dcll.r_backwall = DCLL_BACKWALL_THICKNESS

        # Manifold/BSS (m) also vars from elsewhere in process but set here
        self.data.build.blbmith = blbmith
        self.data.build.blbmoth = blbmoth

        # Fraction of EUROfer (volume composition for EURO + He structures)
        self.data.dcll.f_vol_stff_plates = DCLL_F_VOL_STFF_PLATES
        self.data.dcll.f_vol_stl_bz_struct = DCLL_F_VOL_STL_BZ_STRUCT
        self.data.dcll.f_vol_stl_back_wall = DCLL_F_VOL_STL_BACK_WALL
        self.data.dcll.f_vol_stl_fw = DCLL_F_VOL_STL_FW

        # Radial Fraction of BZ Liquid Breeder/Coolant (from DEMO)
        self.data.fwbs.r_f_liq_ib = 0.75
        self.data.fwbs.r_f_liq_ib = 0.79
        self.data.fwbs.w_f_liq_ib = self.data.fwbs.r_f_liq_ib
        self.data.fwbs.w_f_liq_ob = self.data.fwbs.r_f_liq_ib

        # Manifold/BSS Fractions
        self.data.dcll.f_vol_mfbss_stl = DCLL_F_VOL_MFBSS_STL
        self.data.dcll.f_vol_mfbss_he = DCLL_F_VOL_MFBSS_HE
        self.data.dcll.f_vol_mfbss_pbli = DCLL_F_VOL_MFBSS_PBLI

        # Calculate Volumes
        self.data.dcll.vol_bz_struct = vol_bz_struct
        if f_a_blkt_cooling_channels is not None:
            self.data.fwbs.f_a_blkt_cooling_channels = f_a_blkt_cooling_channels
        self.data.dcll.vol_bz_liq = vol_bz_liq
        if vol_bz_liq_ib is not None:
            self.data.dcll.vol_bz_liq_ib = vol_bz_liq_ib
        self.data.dcll.vol_bz_liq_ob = vol_bz_liq_ob
        if vol_fci is not None:
            self.data.dcll.vol_fci = vol_fci
        # Back Wall
        self.data.dcll.vol_bw = vol_bw
        # Manifold/BSS
        self.data.dcll.vol_bss = vol_bss

        # Calculate masses
        # BZ
        self.data.dcll.wht_stl_struct = wht_stl_struct
        self.data.dcll.wht_cool_struct = wht_cool_struct
        self.data.fwbs.wht_liq = wht_liq
        self.data.fwbs.wht_liq_ib = wht_liq_ib
        self.data.fwbs.wht_liq_ob = wht_liq_ob
        self.data.dcll.wht_cer = wht_cer
        # Back Wall
        self.data.dcll.wht_bw_stl = wht_bw_stl
        self.data.dcll.wht_bw_cool = wht_bw_cool

        # Manifold/BSS
        self.data.dcll.wht_mfbss_stl = wht_mfbss_stl
        self.data.dcll.wht_mfbss_cool = wht_mfbss_cool
        self.data.dcll.wht_mfbss_pbli = wht_mfbss_pbli

        # FW
        # First wall volume (m^3)
        self.data.fwbs.vol_fw_total = vol_fw_total
        # First wall mass, excluding armour (kg)
        self.data.dcll.fwmass_stl = fwmass_stl
        self.data.dcll.fwmass_cool = fwmass_cool
        self.data.fwbs.m_fw_total = m_fw_total
        # First wall armour volume (m^3)
        self.data.fwbs.fw_armour_vol = fw_armour_vol
        # First wall armour mass (kg)
        self.data.fwbs.fw_armour_mass = fw_armour_mass

        # Total mass of blanket
        self.data.fwbs.m_blkt_total = m_blkt_total

        # Total mass of first wall and blanket
        self.data.fwbs.armour_fw_bl_mass = armour_fw_bl_mass

        # Total mass of IB/OB segment
        if inboard_present:
            self.data.dcll.mass_segm_ib = mass_segm_ib

        self.data.dcll.mass_segm_ob = mass_segm_ob

        # Total FW/Structure Coolant Mass
        self.data.dcll.mass_cool_blanket = mass_cool_blanket
        # Total Liquid Breeder/Coolant Mass
        self.data.dcll.mass_liq_blanket = mass_liq_blanket
        # Total Steel Mass
        self.data.dcll.mass_stl_blanket = mass_stl_blanket
        if output:
            po.osubhd(self.outfile, "DCLL model: Masses")

            po.osubhd(self.outfile, "Component Masses: ")

            po.ovarre(
                self.outfile,
                "First Wall Armour Mass (kg)",
                "(fw_armour_mass)",
                self.data.fwbs.fw_armour_mass,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "First Wall Mass, excluding armour (kg)",
                "(m_fw_total)",
                self.data.fwbs.m_fw_total,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total Blanket Mass (kg)",
                "(m_blkt_total)",
                self.data.fwbs.m_blkt_total,
                "OP ",
            )
            if self.data.fwbs.i_blkt_liquid_breeder_channel_type == 1:
                po.ovarre(
                    self.outfile,
                    "Blanket FCI Mass (kg)",
                    "(wht_cer)",
                    self.data.dcll.wht_cer,
                    "OP ",
                )
            po.ovarre(
                self.outfile,
                "Total mass of armour, first wall and blanket (kg)",
                "(armour_fw_bl_mass)",
                self.data.fwbs.armour_fw_bl_mass,
                "OP ",
            )

            po.ovarre(
                self.outfile,
                "Total mass for an inboard blanket segment (kg)",
                "(mass_segm_ib)",
                self.data.dcll.mass_segm_ib,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total mass for an outboard blanket segment (kg)",
                "(mass_segm_ob)",
                self.data.dcll.mass_segm_ob,
                "OP ",
            )

            po.osubhd(self.outfile, "Compositional Masses: ")

            po.ovarre(
                self.outfile,
                "Total FW/Structure Coolant Mass (kg)",
                "(mass_cool_blanket)",
                self.data.dcll.mass_cool_blanket,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total Liquid Breeder/Coolant mass (kg)",
                "(mass_liq_blanket)",
                self.data.dcll.mass_liq_blanket,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total Steel Mass (FW + Structure) (kg)",
                "(mass_stl_blanket)",
                self.data.dcll.mass_stl_blanket,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Total W mass (kg)",
                "(fw_armour_mass)",
                self.data.fwbs.fw_armour_mass,
                "OP ",
            )

            po.osubhd(self.outfile, "Radial Thickness: ")

            po.ovarre(
                self.outfile,
                "Inboard radial first wall thickness (m)",
                "(dr_fw_inboard)",
                self.data.build.dr_fw_inboard,
            )
            po.ovarre(
                self.outfile,
                "Outboard radial first wall thickness (m)",
                "(dr_fw_outboard)",
                self.data.build.dr_fw_outboard,
            )
            po.ovarre(
                self.outfile,
                "Inboard radial breeder zone thickness (m)",
                "(blbuith)",
                self.data.build.blbuith,
            )
            po.ovarre(
                self.outfile,
                "Outboard radial breeder zone thickness (m)",
                "(blbuoth)",
                self.data.build.blbuoth,
            )

    def write_output(self):
        """Output DCLL information"""
        # Component Volumes
        po.osubhd(self.outfile, "Component Volumes :")

        self.output_blkt_volumes_and_areas()

        po.ovarre(
            self.outfile,
            "First Wall Armour Volume (m3)",
            "(fw_armour_vol)",
            self.data.fwbs.fw_armour_vol,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "First Wall Volume (m3)",
            "(vol_fw_total)",
            self.data.fwbs.vol_fw_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Blanket Volume (m3)",
            "(vol_blkt_total)",
            self.data.fwbs.vol_blkt_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Shield Volume (m3)",
            "(vol_shld_total)",
            self.data.fwbs.vol_shld_total,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Vacuum vessel volume (m3)",
            "(vol_vv)",
            self.data.fwbs.vol_vv,
            "OP ",
        )
