"""Module containing first wall routines"""

import logging

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.coolprop_interface import FluidProperties
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.models.build import FwBlktVVShape
from process.models.engineering.ivc_functions import (
    calculate_pipe_bend_radius,
    dshellarea,
    eshellarea,
)
from process.models.engineering.materials import eurofer97_thermal_conductivity
from process.models.engineering.pumping import (
    CoolantType,
    gnielinski_heat_transfer_coefficient,
)

logger = logging.getLogger(__name__)


N_FW_PIPE_90_DEG_BENDS = 2
"Number of 90 degree bends in first wall coolant channels."
N_FW_PIPE_180_DEG_BENDS = 0
"Number of 180 degree bends in first wall coolant channels."


def _bottom_height(
    z_plasma_xpoint_lower: float,
    dz_xpoint_divertor: float,
    dz_divertor: float,
    dz_blkt_upper: float,
    dr_fw_inboard: float,
    dr_fw_outboard: float,
) -> float:
    """Return the lower extent of the first-wall internal surface (m)."""
    return (
        z_plasma_xpoint_lower
        + dz_xpoint_divertor
        + dz_divertor
        - dz_blkt_upper
        - 0.5e0 * (dr_fw_inboard + dr_fw_outboard)
    )


def _top_height(z_plasma_xpoint_upper: float, dz_fw_plasma_gap: float) -> float:
    """Return the upper extent from the X-point and wall gap (m)."""
    return z_plasma_xpoint_upper + dz_fw_plasma_gap


def _half_height(z_top: float, z_bottom: float) -> float:
    """Return half the internal height from resolved extents (m)."""
    return 0.5e0 * (z_top + z_bottom)


def _resolve_half_height(
    z_plasma_xpoint_lower: float,
    dz_xpoint_divertor: float,
    dz_divertor: float,
    dz_blkt_upper: float,
    upper_geometry: tuple[float, float],
    n_divertors: int,
    wall_thicknesses: tuple[float, float],
) -> float:
    """Compatibility adapter for the divertor-dependent half-height."""
    z_bottom = _bottom_height(
        z_plasma_xpoint_lower,
        dz_xpoint_divertor,
        dz_divertor,
        dz_blkt_upper,
        *wall_thicknesses,
    )
    z_top = z_bottom if n_divertors == 2 else _top_height(*upper_geometry)
    return _half_height(z_top, z_bottom)


def _dshaped_areas(
    rmajor: float,
    rminor: float,
    dz_fw_half: float,
    dr_fw_plasma_gap_inboard: float,
    dr_fw_plasma_gap_outboard: float,
) -> tuple[float, float, float]:
    """Return full-coverage D-shaped shell areas (m²)."""
    # Major radius to the outer edge of the inboard section.
    r1 = rmajor - rminor - dr_fw_plasma_gap_inboard
    # Horizontal distance between the inside edges of the shell.
    r2 = (rmajor + rminor + dr_fw_plasma_gap_outboard) - r1
    return dshellarea(rmajor=r1, rminor=r2, zminor=dz_fw_half)


def _elliptical_areas(
    rmajor: float,
    rminor: float,
    triang: float,
    dz_fw_half: float,
    dr_fw_plasma_gap_inboard: float,
    dr_fw_plasma_gap_outboard: float,
) -> tuple[float, float, float]:
    """Return full-coverage elliptical shell areas (m²)."""
    # Both ellipses are centred at the major radius of the plasma top.
    r1 = rmajor - rminor * triang
    r2 = r1 - (rmajor - rminor - dr_fw_plasma_gap_inboard)
    r3 = (rmajor + rminor + dr_fw_plasma_gap_outboard) - r1
    return eshellarea(rshell=r1, rmini=r2, rmino=r3, zminor=dz_fw_half)


def _covered_areas(
    f_blocked: float,
    f_a_fw_outboard_hcd: float,
    a_fw_inboard_full_coverage: float,
    a_fw_outboard_full_coverage: float,
) -> tuple[float, float, float]:
    """Return the covered inboard, outboard and total areas (m²)."""
    a_fw_outboard = a_fw_outboard_full_coverage * (
        1.0e0 - f_blocked - f_a_fw_outboard_hcd
    )
    a_fw_inboard = a_fw_inboard_full_coverage * (1.0e0 - f_blocked)
    return a_fw_inboard, a_fw_outboard, a_fw_inboard + a_fw_outboard


def _resolve_coverage(
    n_divertors: int,
    f_ster_div_single: float,
    f_a_fw_outboard_hcd: float,
    a_fw_inboard_full_coverage: float,
    a_fw_outboard_full_coverage: float,
) -> tuple[float, float, float]:
    """Resolve divertor coverage and validate the resulting areas.

    Raises
    ------
    ProcessValueError
        If the covered outboard area is not positive.
    """
    if n_divertors == 2:
        areas = _double_null_areas(
            f_ster_div_single,
            f_a_fw_outboard_hcd,
            a_fw_inboard_full_coverage,
            a_fw_outboard_full_coverage,
        )
    else:
        areas = _covered_areas(
            f_ster_div_single,
            f_a_fw_outboard_hcd,
            a_fw_inboard_full_coverage,
            a_fw_outboard_full_coverage,
        )
    if areas[1] <= 0.0e0:
        raise ProcessValueError(
            "fhole+f_ster_div_single+f_a_fw_outboard_hcd is too high "
            "for a credible outboard wall area",
            f_ster_div_single=f_ster_div_single,
            f_a_fw_outboard_hcd=f_a_fw_outboard_hcd,
        )
    return areas


def _double_null_areas(
    f_ster_div_single: float,
    f_a_fw_outboard_hcd: float,
    a_fw_inboard_full_coverage: float,
    a_fw_outboard_full_coverage: float,
) -> tuple[float, float, float]:
    """Return covered areas (m²) for two divertors."""
    a_fw_outboard = a_fw_outboard_full_coverage * (
        1.0e0 - 2.0e0 * f_ster_div_single - f_a_fw_outboard_hcd
    )
    a_fw_inboard = a_fw_inboard_full_coverage * (1.0e0 - 2.0e0 * f_ster_div_single)
    return a_fw_inboard, a_fw_outboard, a_fw_inboard + a_fw_outboard


def _channel_counts(
    a_fw_inboard: float, a_fw_outboard: float, len_fw_channel: float, dx_fw_module: float
) -> tuple[int, int]:
    """Return truncated counts of inboard and outboard channels."""
    n_fw_inboard_channels = a_fw_inboard / (len_fw_channel * dx_fw_module)
    n_fw_outboard_channels = a_fw_outboard / (len_fw_channel * dx_fw_module)
    return int(n_fw_inboard_channels), int(n_fw_outboard_channels)


def _wall_thickness(radius_fw_channel: float, dr_fw_wall: float) -> float:
    """Return the radial wall thickness around a coolant channel (m)."""
    return 2 * radius_fw_channel + 2 * dr_fw_wall


def _scaled_flux(factor: float, flux: float) -> float:
    """Scale a surface flux (MW/m²) by a dimensionless factor."""
    return factor * flux


def _surface_flux(power_mw: float, area: float) -> float:
    """Return power per unit surface area (MW/m²)."""
    return power_mw / area


def _escaped_alpha_power(p_alpha_total_mw: float, f_deposited: float) -> float:
    """Return the alpha power (MW) not deposited in the plasma."""
    return p_alpha_total_mw * (1.0e0 - f_deposited)


def _applied_heat(
    a_fw: float,
    dr_fw: float,
    radius_fw_channel: float,
    prad_incident: float,
    pnuc_deposited: float,
) -> tuple[float, float, float, float]:
    """Return channel area (m²), nuclear heat (W/m³, W/m²) and radiation (W/m²)."""
    # First-wall volume includes coolant, despite its small nuclear heating.
    vol_fw = a_fw * dr_fw
    a_fw_channel = np.pi * radius_fw_channel**2
    pden_fw_nuclear = 1e6 * pnuc_deposited / vol_fw
    nuclear_heat_per_area = pden_fw_nuclear * dr_fw
    pflux_fw_rad = 1e6 * prad_incident / a_fw
    return a_fw_channel, pden_fw_nuclear, nuclear_heat_per_area, pflux_fw_rad


def _mean(first: float, second: float) -> float:
    """Return the arithmetic mean of two values."""
    return (first + second) / 2


def _linear_heat_load(
    nuclear_heat_per_area: float, pflux_fw_rad: float, dx_fw_module: float
) -> float:
    """Return total heat load per unit channel length (W/m)."""
    return (nuclear_heat_per_area + pflux_fw_rad) * dx_fw_module


def _heat_capacity_flow(
    len_fw_channel: float, load: float, heat_capacity: float
) -> float:
    """Return the coolant mass flow times temperature rise (kg K/s)."""
    return len_fw_channel * load / heat_capacity


def _mass_flow(flow_times_rise: float, temp_out: float, temp_in: float) -> float:
    """Return coolant mass flow per channel (kg/s)."""
    return flow_times_rise / (temp_out - temp_in)


def _coolant_outlet_flow(
    mass_flow: float, area: float, outlet_density: float
) -> tuple[float, float]:
    """Return channel mass flux (kg/m²/s) and outlet velocity (m/s)."""
    mass_flux = mass_flow / area
    return mass_flux, mass_flux / outlet_density


def _peak_linear_load(
    f_fw_peak: float,
    pden_fw_nuclear: float,
    dx_fw_module: float,
    dr_fw: float,
    pflux_fw_rad: float,
) -> float:
    """Return the Model B worst-case linear load, also used by Model C (W/m)."""
    return f_fw_peak * (
        pden_fw_nuclear * dx_fw_module * dr_fw / 4 + pflux_fw_rad * dx_fw_module
    )


def _solid_drop_1d(
    onedload: float, dr_fw: float, tkfw: float, radius_fw_channel: float
) -> float:
    """Return the Model B one-dimensional solid temperature drop (K)."""
    effective_area_for_heat_transfer = 2 * radius_fw_channel
    return onedload * dr_fw / (tkfw * effective_area_for_heat_transfer)


def _solid_drop(
    onedload: float,
    dx_fw_module: float,
    radius_fw_channel: float,
    dr_fw: float,
    dr_fw_wall: float,
    tkfw: float,
) -> float:
    """Return the Model C temperature drop through the first-wall solid (K)."""
    # Mean of the minimum and maximum distances for the surface heat load.
    diagonal = np.sqrt(
        (dx_fw_module / 2 - radius_fw_channel) ** 2 + (radius_fw_channel + dr_fw) ** 2
    )
    mean_distance = (dr_fw_wall + diagonal) / 2
    # Heat spreads from the module width to half the channel circumference.
    mean_width = (dx_fw_module + np.pi * radius_fw_channel) / 2
    return onedload * mean_distance / (tkfw * mean_width)


def _coolant_drop(load: float, radius_fw_channel: float, hcoeff: float) -> float:
    """Return the temperature drop from inner wall to bulk coolant (K)."""
    return load / (2 * np.pi * radius_fw_channel * hcoeff)


def _peak_temperature(
    temp_out: float, deltat_solid: float, deltat_coolant: float
) -> float:
    """Return peak first-wall temperature excluding armour (K)."""
    return temp_out + deltat_solid + deltat_coolant


class FirstWall(Model):
    """Calculate the first wall parameters"""

    def __init__(self):
        self.outfile = constants.NOUT

    def output(self):
        """Output first wall information"""
        # First wall geometry
        self.output_fw_geometry()

        # First wall surface loads
        self.output_fw_surface_loads()

        # First wall pumping
        self.output_fw_pumping()

    def run(self):
        """Run the first wall model routines"""
        self.data.fwbs.dz_fw_half = self.calculate_first_wall_half_height(
            z_plasma_xpoint_lower=self.data.build.z_plasma_xpoint_lower,
            dz_xpoint_divertor=self.data.build.dz_xpoint_divertor,
            dz_divertor=self.data.divertor.dz_divertor,
            dz_blkt_upper=self.data.build.dz_blkt_upper,
            z_plasma_xpoint_upper=self.data.build.z_plasma_xpoint_upper,
            dz_fw_plasma_gap=self.data.build.dz_fw_plasma_gap,
            n_divertors=self.data.divertor.n_divertors,
            dr_fw_inboard=self.data.build.dr_fw_inboard,
            dr_fw_outboard=self.data.build.dr_fw_outboard,
        )

        if (
            self.data.physics.itart == 1
            or self.data.fwbs.i_fw_blkt_vv_shape == FwBlktVVShape.D_SHAPED
        ):
            (
                self.data.first_wall.a_fw_inboard_full_coverage,
                self.data.first_wall.a_fw_outboard_full_coverage,
                self.data.first_wall.a_fw_total_full_coverage,
            ) = self.calculate_dshaped_first_wall_areas(
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
                dz_fw_half=self.data.fwbs.dz_fw_half,
                dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
                dr_fw_plasma_gap_outboard=self.data.build.dr_fw_plasma_gap_outboard,
            )

        else:
            (
                self.data.first_wall.a_fw_inboard_full_coverage,
                self.data.first_wall.a_fw_outboard_full_coverage,
                self.data.first_wall.a_fw_total_full_coverage,
            ) = self.calculate_elliptical_first_wall_areas(
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
                triang=self.data.physics.triang,
                dz_fw_half=self.data.fwbs.dz_fw_half,
                dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
                dr_fw_plasma_gap_outboard=self.data.build.dr_fw_plasma_gap_outboard,
            )

        self._set_covered_geometry()
        self._set_surface_loads()

    def _set_covered_geometry(self):
        """Commit covered areas, channel counts, thicknesses and pipe bends."""
        (
            self.data.first_wall.a_fw_inboard,
            self.data.first_wall.a_fw_outboard,
            self.data.first_wall.a_fw_total,
        ) = self.apply_first_wall_coverage_factors(
            n_divertors=self.data.divertor.n_divertors,
            f_ster_div_single=self.data.fwbs.f_ster_div_single,
            f_a_fw_outboard_hcd=self.data.fwbs.f_a_fw_outboard_hcd,
            a_fw_inboard_full_coverage=self.data.first_wall.a_fw_inboard_full_coverage,
            a_fw_outboard_full_coverage=self.data.first_wall.a_fw_outboard_full_coverage,
        )

        (
            self.data.blanket.n_fw_inboard_channels,
            self.data.blanket.n_fw_outboard_channels,
        ) = self.calculate_total_fw_channels(
            self.data.first_wall.a_fw_inboard,
            self.data.first_wall.a_fw_outboard,
            self.data.fwbs.len_fw_channel,
            self.data.fwbs.dx_fw_module,
        )

        self.set_fw_geometry()

        (
            self.data.fwbs.radius_fw_channel_90_bend,
            self.data.fwbs.radius_fw_channel_180_bend,
        ) = calculate_pipe_bend_radius(
            i_ps=1,
            radius_fw_channel=self.data.fwbs.radius_fw_channel,
            b_bz_liq=self.data.fwbs.b_bz_liq,
        )

    def _set_surface_loads(self):
        """Set surface loads in neutron, radiation, constraint and alpha order."""
        if self.data.physics.i_pflux_fw_neutron == 1:
            self.data.physics.pflux_fw_neutron_mw = _scaled_flux(
                self.data.physics.ffwal,
                self.data.physics.pflux_plasma_surface_neutron_avg_mw,
            )
        else:
            self.data.physics.pflux_fw_neutron_mw = _surface_flux(
                self.data.physics.p_neutron_total_mw, self.data.first_wall.a_fw_total
            )

        if self.data.physics.i_pflux_fw_neutron == 1:
            self.data.physics.pflux_fw_rad_mw = _surface_flux(
                _scaled_flux(self.data.physics.ffwal, self.data.physics.p_plasma_rad_mw),
                self.data.physics.a_plasma_surface,
            )
        else:
            self.data.physics.pflux_fw_rad_mw = _surface_flux(
                self.data.physics.p_plasma_rad_mw, self.data.first_wall.a_fw_total
            )

        self.data.constraints.pflux_fw_rad_max_mw = _scaled_flux(
            self.data.physics.pflux_fw_rad_mw, self.data.constraints.f_fw_rad_max
        )

        # Power transported to the first wall by escaped alpha particles
        self.data.physics.p_fw_alpha_mw = _escaped_alpha_power(
            self.data.physics.p_alpha_total_mw,
            self.data.physics.f_p_alpha_plasma_deposited,
        )

    @staticmethod
    def calculate_first_wall_half_height(
        z_plasma_xpoint_lower: float,
        dz_xpoint_divertor: float,
        dz_divertor: float,
        dz_blkt_upper: float,
        z_plasma_xpoint_upper: float,
        dz_fw_plasma_gap: float,
        n_divertors: int,
        dr_fw_inboard: float,
        dr_fw_outboard: float,
    ) -> float:
        """Calculate the half-height of the first wall.

        Parameters
        ----------
        z_plasma_xpoint_lower:

        dz_xpoint_divertor:

        dz_divertor:

        dz_blkt_upper:

        z_plasma_xpoint_upper:

        dz_fw_plasma_gap:

        n_divertors: int :

        dr_fw_inboard:

        dr_fw_outboard:

        """
        return _resolve_half_height(
            z_plasma_xpoint_lower,
            dz_xpoint_divertor,
            dz_divertor,
            dz_blkt_upper,
            (z_plasma_xpoint_upper, dz_fw_plasma_gap),
            n_divertors,
            (dr_fw_inboard, dr_fw_outboard),
        )

    @staticmethod
    def calculate_dshaped_first_wall_areas(
        rmajor: float,
        rminor: float,
        dz_fw_half: float,
        dr_fw_plasma_gap_inboard: float,
        dr_fw_plasma_gap_outboard: float,
    ) -> tuple[float, float, float]:
        """Calculate d-shaped first wall areas"""
        return _dshaped_areas(
            rmajor,
            rminor,
            dz_fw_half,
            dr_fw_plasma_gap_inboard,
            dr_fw_plasma_gap_outboard,
        )

    @staticmethod
    def calculate_elliptical_first_wall_areas(
        rmajor: float,
        rminor: float,
        triang: float,
        dz_fw_half: float,
        dr_fw_plasma_gap_inboard: float,
        dr_fw_plasma_gap_outboard: float,
    ) -> tuple[float, float, float]:
        """Calculate the first wall areas for an elliptical cross-section.

        Parameters
        ----------
        rmajor:

        rminor:

        triang:

        dz_fw_half:

        dr_fw_plasma_gap_inboard:

        dr_fw_plasma_gap_outboard:

        """
        return _elliptical_areas(
            rmajor,
            rminor,
            triang,
            dz_fw_half,
            dr_fw_plasma_gap_inboard,
            dr_fw_plasma_gap_outboard,
        )

    @staticmethod
    def apply_first_wall_coverage_factors(
        n_divertors: int,
        f_ster_div_single: float,
        f_a_fw_outboard_hcd: float,
        a_fw_inboard_full_coverage: float,
        a_fw_outboard_full_coverage: float,
    ) -> tuple[float, float, float]:
        """Apply first wall coverage factors to calculate actual first wall areas.

        Parameters
        ----------
        n_divertors : int
            Number of divertors (1 or 2).
        f_ster_div_single : float
            Fractional area of first wall sterically blocked by single divertor.
        f_a_fw_outboard_hcd : float
            Fractional area of outboard first wall covered by high heat flux components.
        a_fw_inboard_full_coverage : float
            First wall inboard area assuming 100% coverage (m^2).
        a_fw_outboard_full_coverage : float
            First wall outboard area assuming 100% coverage (m^2).

        Returns
        -------
        tuple[float, float, float]
            Contains first wall inboard area, outboard area, and total area (m^2).

        Raises
        ------
        ProcessValueError
            If fhole+f_ster_div_single+f_a_fw_outboard_hcd is too high
            for a credible outboard wall area
        """
        return _resolve_coverage(
            n_divertors,
            f_ster_div_single,
            f_a_fw_outboard_hcd,
            a_fw_inboard_full_coverage,
            a_fw_outboard_full_coverage,
        )

    def set_fw_geometry(self):
        """Set dr_fw_inboard and dr_fw_outboard"""
        self.data.build.dr_fw_inboard = _wall_thickness(
            self.data.fwbs.radius_fw_channel, self.data.fwbs.dr_fw_wall
        )
        self.data.build.dr_fw_outboard = self.data.build.dr_fw_inboard

    def fw_temp(
        self,
        output: bool,
        radius_fw_channel: float,
        dr_fw: float,
        a_fw: float,
        prad_incident: float,
        pnuc_deposited: float,
        label: str,
    ) -> tuple:
        """Thermo-hydraulic calculations for the first wall.

        Parameters
        ----------
        output:
            Flag to indicate if output is required.
        radius_fw_channel:
            First wall coolant channel radius (m).
        dr_fw:
            First wall thickness (m).
        a_fw:
            Area of first wall section under consideration (m^2).
        prad_incident:
            Radiation surface heat flux on first wall (MW).
        pnuc_deposited:
            Nuclear power deposited in FW (MW).
        label:
            Information string.

        Returns
        -------
        :

        Notes
        -----
        Detailed thermal hydraulic model for the blanket (first wall + breeding zone).
        Given the heating incident on the first wall, and the coolant outlet temperature,
        the maximum temperature of the first wall is calculated to check it is below
        material limits.
        The routine is called separately for the inboard and outboard sides.
        The calculation of the maximum temperature is described by Gardner:
        "Temperature distribution in the first wall",

        K:\\Power Plant Physics and Technology\\ PROCESS\\
        PROCESS References & Systems Codes\\Pulsed option - Gardner.

        This is in turn taken from "Methods of First Wall Structural Analysis with
        Application to the Long Pulse Commercial Tokamak Reactor Design", R.J. LeClaire,
        MIT, PFC/RR-84-9.

        Contains peak first wall temperature (K), coolant specific heat capacity
        at constant pressure (J/kg/K),
        """
        a_fw_channel, pden_fw_nuclear, nuclear_heat_per_area, pflux_fw_rad = (
            _applied_heat(a_fw, dr_fw, radius_fw_channel, prad_incident, pnuc_deposited)
        )

        # Calculate inlet coolant fluid properties (fixed pressure)
        inlet_coolant_properties = FluidProperties.of(
            CoolantType(self.data.fwbs.i_fw_coolant_type).full_name,
            temperature=self.data.fwbs.temp_fw_coolant_in,
            pressure=self.data.fwbs.pres_fw_coolant,
        )

        # Calculate outlet coolant fluid properties (fixed pressure)
        outlet_coolant_properties = FluidProperties.of(
            CoolantType(self.data.fwbs.i_fw_coolant_type).full_name,
            temperature=self.data.fwbs.temp_fw_coolant_out,
            pressure=self.data.fwbs.pres_fw_coolant,
        )

        den_fw_coolant_average = _mean(
            inlet_coolant_properties.density, outlet_coolant_properties.density
        )
        heatcap_fw_coolant_average = _mean(
            inlet_coolant_properties.specific_heat_const_p,
            outlet_coolant_properties.specific_heat_const_p,
        )
        load = _linear_heat_load(
            nuclear_heat_per_area, pflux_fw_rad, self.data.fwbs.dx_fw_module
        )
        mflow_fw_coolant = _mass_flow(
            _heat_capacity_flow(
                self.data.fwbs.len_fw_channel, load, heatcap_fw_coolant_average
            ),
            self.data.fwbs.temp_fw_coolant_out,
            self.data.fwbs.temp_fw_coolant_in,
        )
        mflux_fw_coolant, vel_fw_coolant_average = _coolant_outlet_flow(
            mflow_fw_coolant, a_fw_channel, outlet_coolant_properties.density
        )

        # Wall material mean uses the previous peak estimate under the armour.
        temp_k = _mean(self.data.fwbs.temp_fw_coolant_out, self.data.fwbs.temp_fw_peak)

        # Print debug info if temperature too low/high or NaN/Inf
        if np.isnan(temp_k):
            logger.error("NaN first wall temperature")
        elif (temp_k <= 100) or (temp_k > 1500):
            logger.error(
                "First wall temperature (temp_k) out of range [100-1500] K: %s", temp_k
            )

        # Thermal conductivity of first wall material (W/m.K)
        tkfw = eurofer97_thermal_conductivity(
            temp=temp_k, fw_th_conductivity=self.data.fwbs.fw_th_conductivity
        )

        # Heat transfer coefficient (W m^-2 K^-1)
        hcoeff = gnielinski_heat_transfer_coefficient(
            mflux_coolant=mflux_fw_coolant,
            den_coolant=outlet_coolant_properties.density,
            radius_channel=radius_fw_channel,
            heatcap_coolant=outlet_coolant_properties.specific_heat_const_p,
            visc_coolant=outlet_coolant_properties.viscosity,
            thermcond_coolant=outlet_coolant_properties.thermal_conductivity,
            roughness_channel=self.data.fwbs.roughness_fw_channel,
        )

        # Temperature drops between first-wall surface and bulk coolant !
        # !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

        # Model B is given for comparison
        # Model C is used
        # Model A LeClaire formula for circular pipes (removed GitHub #389).

        # Model B: Simple 1-dimensional calculation !
        # !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

        # This is optimistic as it neglects the higher temperature midway between the
        # channels.
        # I have included 1/4 of the volume load:
        # 1/2 is absorbed in the plasma-facing wall (A)
        # which on average has to pass through 1/2 the wall thickness.
        #  ______________
        #        A
        #  --------------
        #     'channel'
        #  --------------
        #  ______________

        onedload = _peak_linear_load(
            self.data.fwbs.f_fw_peak,
            pden_fw_nuclear,
            self.data.fwbs.dx_fw_module,
            dr_fw,
            pflux_fw_rad,
        )
        deltat_solid_1D = _solid_drop_1d(onedload, dr_fw, tkfw, radius_fw_channel)
        deltat_solid = _solid_drop(
            onedload,
            self.data.fwbs.dx_fw_module,
            radius_fw_channel,
            dr_fw,
            self.data.fwbs.dr_fw_wall,
            tkfw,
        )
        deltat_coolant = _coolant_drop(load, radius_fw_channel, hcoeff)
        tpeakfw = _peak_temperature(
            self.data.fwbs.temp_fw_coolant_out, deltat_solid, deltat_coolant
        )

        if output:
            po.oheadr(
                self.outfile, "Heat transfer parameters at the coolant outlet: " + label
            )
            po.ovarre(
                self.outfile,
                "Radius of FW coolant channel (m)",
                "(radius_fw_channel)",
                radius_fw_channel,
            )
            po.ovarre(
                self.outfile,
                "Mean surface radiation flux on first wall (W/m2) ",
                "(pflux_fw_rad)",
                pflux_fw_rad,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Mean nuclear power deposited in first wall per unit area (W/m2)",
                "",
                nuclear_heat_per_area,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Ratio of peak local heat load (surface and nuclear) to mean",
                "(f_fw_peak)",
                self.data.fwbs.f_fw_peak,
            )
            po.ovarre(
                self.outfile,
                "Vertical length of a single coolant channel (all in parallel) (m)",
                "(len_fw_channel)",
                self.data.fwbs.len_fw_channel,
            )
            po.ovarre(
                self.outfile,
                "Width of a FW module containing a cooling channel [m]",
                "(dx_fw_module)",
                self.data.fwbs.dx_fw_module,
            )
            po.ovarre(
                self.outfile,
                "Thermal conductivity of first wall material (W/K/m)",
                "(tkfw)",
                tkfw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Coolant density (kg/m3)",
                "(rhofo)",
                outlet_coolant_properties.density,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Coolant mass flow rate in one channel (kg/s)",
                "(mflow_fw_coolant)",
                mflow_fw_coolant,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Coolant velocity (m/s)",
                "(vel_fw_coolant_average)",
                vel_fw_coolant_average,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Outlet temperature of first wall coolant (K)",
                "(temp_fw_coolant_out)",
                self.data.fwbs.temp_fw_coolant_out,
            )
            po.ovarre(
                self.outfile, "Heat transfer coefficient", "(hcoeff)", hcoeff, "OP "
            )
            po.ovarre(
                self.outfile,
                "Temperature drop in the wall material (simple model)",
                "(deltat_solid)",
                deltat_solid,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Temperature drop in the coolant (wall to bulk)",
                "(deltat_coolant)",
                deltat_coolant,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "First wall temperature (excluding armour) (K)",
                "(tpeakfw)",
                tpeakfw,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Temperature drop in the wall material: 1D estimate",
                "(deltat_solid_1D)",
                deltat_solid_1D,
                "OP ",
            )

        return (
            tpeakfw,
            heatcap_fw_coolant_average,
            den_fw_coolant_average,
            mflow_fw_coolant,
        )

    @staticmethod
    def calculate_total_fw_channels(
        a_fw_inboard: float,
        a_fw_outboard: float,
        len_fw_channel: float,
        dx_fw_module: float,
    ) -> tuple[int, int]:
        """Calculate the total number of first wall channels for inboard and outboard
        sections.

        Parameters
        ----------
        a_fw_inboard:
            Area of the inboard first wall section (m^2).
        a_fw_outboard:
            Area of the outboard first wall section (m^2).
        len_fw_channel:
            Length of each first wall channel (m).
        dx_fw_module:
            Toroidal width of each first wall module (m).

        Returns
        -------
        tuple
            Number of inboard and outboard first wall channels.
        """
        return _channel_counts(a_fw_inboard, a_fw_outboard, len_fw_channel, dx_fw_module)

    def output_fw_geometry(self):
        """Outputs the first wall geometry details to the output file."""
        po.oheadr(self.outfile, "First wall build")

        po.ovarre(
            self.outfile,
            "Radius of first wall cooling channels (m)",
            "(radius_fw_channel)",
            self.data.fwbs.radius_fw_channel,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Radius of 90 degree coolant channel bend (m)",
            "(radius_fw_channel_90_bend)",
            self.data.fwbs.radius_fw_channel_90_bend,
        )
        po.ovarre(
            self.outfile,
            "Radius of 180 degree coolant channel bend (m)",
            "(radius_fw_channel_180_bend)",
            self.data.fwbs.radius_fw_channel_180_bend,
        )
        po.ovarre(
            self.outfile,
            "Radial wall thickness surrounding first wall coolant channel (m)",
            "(dr_fw_wall)",
            self.data.fwbs.dr_fw_wall,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Toroidal width of each first wall module (m)",
            "(dx_fw_module)",
            self.data.fwbs.dx_fw_module,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Length of each first wall channel (m)",
            "(len_fw_channel)",
            self.data.fwbs.len_fw_channel,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Radial thickness off inboard first wall (m)",
            "(dr_fw_inboard)",
            self.data.build.dr_fw_inboard,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Radial thickness off outboard first wall (m)",
            "(dr_fw_outboard)",
            self.data.build.dr_fw_outboard,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Number of inboard first wall cooling channels",
            "(n_fw_inboard_channels)",
            self.data.blanket.n_fw_inboard_channels,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Number of outboard first wall cooling channels",
            "(n_fw_outboard_channels)",
            self.data.blanket.n_fw_outboard_channels,
            "OP ",
        )

    def output_fw_pumping(self):
        """Outputs the first wall pumping details to the output file."""
        po.oheadr(self.outfile, "First wall pumping")
        po.ovarre(
            self.outfile,
            "Pumping power calculation option",
            "(i_p_coolant_pumping)",
            self.data.fwbs.i_p_coolant_pumping,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "First wall coolant type",
            "(i_fw_coolant_type)",
            f"'{CoolantType(self.data.fwbs.i_fw_coolant_type).full_name}'",
        )
        po.ovarre(
            self.outfile,
            "Outlet temperature of first wall coolant [K]",
            "(temp_fw_coolant_out)",
            self.data.fwbs.temp_fw_coolant_out,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Inlet temperature of first wall coolant [K]",
            "(temp_fw_coolant_in)",
            self.data.fwbs.temp_fw_coolant_in,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Pressure of first wall coolant [Pa]",
            "(pres_fw_coolant)",
            self.data.fwbs.pres_fw_coolant,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Peak temperature of first wall [K]",
            "(temp_fw_peak)",
            self.data.fwbs.temp_fw_peak,
            "OP ",
        )

    def output_fw_surface_loads(self):
        """Outputs the first wall surface load details to the output file."""
        po.oheadr(self.outfile, "First wall surface loads")

        po.ovarre(
            self.outfile,
            "Nominal mean radiation load on vessel first-wall (MW/m^2)",
            "(pflux_fw_rad_mw)",
            self.data.physics.pflux_fw_rad_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Peaking factor for radiation first-wall load",
            "(f_fw_rad_max)",
            self.data.constraints.f_fw_rad_max,
            "IP ",
        )
        po.ovarre(
            self.outfile,
            "Maximum permitted radiation first-wall load (MW/m^2)",
            "(pflux_fw_rad_max)",
            self.data.constraints.pflux_fw_rad_max,
            "IP ",
        )
        po.ovarre(
            self.outfile,
            "Peak radiation wall load (MW/m^2)",
            "(pflux_fw_rad_max_mw)",
            self.data.constraints.pflux_fw_rad_max_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Fast alpha particle power incident on the first-wall (MW)",
            "(p_fw_alpha_mw)",
            self.data.physics.p_fw_alpha_mw,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Nominal mean neutron load on vessel first-wall (MW/m^2)",
            "(pflux_fw_neutron_mw)",
            self.data.physics.pflux_fw_neutron_mw,
            "OP ",
        )
