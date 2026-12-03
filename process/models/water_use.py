"""Water use model for calculating water usage during plant operation."""

from dataclasses import dataclass

import numpy as np

from process.core import constants
from process.core import process_output as po
from process.core.constants import SECDAY
from process.core.model import Model


class WaterUse(Model):
    """Model to calculate water use during plant operation, based on the amount of heat
    that needs to be rejected through the cooling system, and the cooling mechanism
    used.

    The water use is calculated for two different cooling mechanisms: cooling towers,
    and cooling through water bodies (pond, lake, river). The water use for cooling
    through water bodies is calculated for both recirculating and once-through systems.

    The water use for cooling towers is calculated as a single value, as the water use
    for cooling towers is not expected to differ significantly between recirculating
    and once-through systems.
    """

    def __init__(self):
        self.outfile = constants.NOUT

    def output(self):
        """Routine to call the water usage calculation routines and write output to
        file.
        """
        self.run(output=True)

    def run(self, output: bool = False):
        """Routine to call the water usage calculation routines.
        This routine calls the different water usage routines.

        Parameters
        ----------
        output :
            indicate whether output should be written to the output file, or not
        """
        wastethermeng = _daily_rejected_heat(
            self.data.heat_transport.p_plant_primary_heat_mw,
            self.data.heat_transport.eta_turbine,
        )

        if output:
            po.oheadr(
                self.outfile, "Water usage during plant operation (secondary cooling)"
            )
            po.ocmmnt(
                self.outfile,
                "Estimated amount of water used through different cooling system "
                "options:",
            )
            po.ocmmnt(self.outfile, "1. Cooling towers")
            po.ocmmnt(
                self.outfile,
                "2. Water bodies (pond, lake, river): recirculating or once-through",
            )

        # call subroutines for cooling mechanisms:

        # cooling towers
        self.cooling_towers(wastethermeng, output=output)

        # water-body cooling
        self.cooling_water_body(wastethermeng, output=output)

    def cooling_towers(self, wastetherm: float, output: bool):
        """Water used in cooling towers

        Parameters
        ----------
        wastetherm:
            thermal energy per day (MJ/day) to be cooled by this system
        output:

        """
        (evapratio, volheat, energypervol, volperenergy, evapvol, waterusetower) = (
            _cooling_towers(
                wastetherm,
                self.data.water_use.airtemp,
                self.data.water_use.waterdens,
                self.data.water_use.latentheat,
            )
        )

        self.data.water_use.evapratio = evapratio
        self.data.water_use.volheat = volheat
        self.data.water_use.energypervol = energypervol
        self.data.water_use.volperenergy = volperenergy
        self.data.water_use.evapvol = evapvol
        self.data.water_use.waterusetower = waterusetower

        #  Output section
        if output:
            po.ovarre(
                self.outfile,
                "Volume used in cooling tower (m3/day)",
                "(waterusetower)",
                self.data.water_use.waterusetower,
                "OP ",
            )

    def cooling_water_body(self, wastetherm: float, output: bool):
        """Water evaporated in cooling through water bodies
        Based on spreadsheet from Diehl et al. USGS Report 2013-5188, which includes
        cooling coefficients found through fits across a dataset containing a wide range
        of temperatures, windspeeds, and heat loading:
        http://pubs.usgs.gov/sir/2013/5188/appendix/sir2013-5188_appendix4_fews_version_3.104.xlsx


        Parameters
        ----------
        wastetherm:
            thermal energy per day (MJ/day) to be cooled by this system
        output:

        """
        (
            evapratio,
            volheat,
            energypervol,
            volperenergy,
            evapvol,
            wateruserecirc,
            wateruseonethru,
        ) = _cooling_water_body(
            _cooling_water_body_coeffs(),
            wastetherm,
            self.data.water_use.watertemp,
            self.data.water_use.windspeed,
            self.data.water_use.waterdens,
            self.data.water_use.latentheat,
        )

        self.data.water_use.evapratio = evapratio
        self.data.water_use.volheat = volheat
        self.data.water_use.energypervol = energypervol
        self.data.water_use.volperenergy = volperenergy
        self.data.water_use.evapvol = evapvol
        self.data.water_use.wateruserecirc = wateruserecirc
        self.data.water_use.wateruseonethru = wateruseonethru

        #  Output section
        if output:
            po.ovarre(
                self.outfile,
                "Volume used in recirculating water system (m3/day)",
                "(wateruserecirc)",
                self.data.water_use.wateruserecirc,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Volume used in once-through water system (m3/day)",
                "(wateruseonethru)",
                self.data.water_use.wateruseonethru,
                "OP ",
            )


def _heat_ratio(
    coeffs: "CoolingWaterBodyCoeffs", watertemp: float, windspeed: float
) -> float:
    """Estimate how heat loading will raise temperature, for this water body.

    Parameters
    ----------
    coeffs :
        Cooling water body coefficients (wind function and heat loading fit).
    watertemp :
        Natural water temperature (degC).
    windspeed :
        Wind speed (m/s).

    Returns
    -------
    Estimated temperature-rise-related heat loading term (non-metric source
    units, as in the fit).
    """
    # convert windspeed to mph
    windspeedmph = windspeed * 2.237
    return (
        coeffs.d
        + (coeffs.e * watertemp)
        + (coeffs.f * windspeedmph)
        + (coeffs.g * coeffs.heatload)
        + (coeffs.h * watertemp**2)
        + (coeffs.i * windspeedmph**2)
        + (coeffs.j * coeffs.heatload**2)
    )


def _imp_heatload_conversion(coeffs: "CoolingWaterBodyCoeffs") -> float:
    """Convert heat loading into cal/(cm2.sec).

    Parameters
    ----------
    coeffs :
        Cooling water body coefficients.

    Returns
    -------
    Heat loading in cal/(cm2.sec).
    """
    return coeffs.heatload * 1e6 * 0.239 / 40469000.0


def _met_heatload_conversion(coeffs: "CoolingWaterBodyCoeffs") -> float:
    """Convert heat loading to J/(m2.day).

    Parameters
    ----------
    coeffs :
        Cooling water body coefficients.

    Returns
    -------
    Heat loading in J/(m2.day).
    """
    return coeffs.heatload * 1e6 / 4046.85642 * SECDAY


def _delta_e(
    coeffs: "CoolingWaterBodyCoeffs",
    windspeed: float,
    watertempheated: float,
    watertemp: float,
    waterdens: float,
    latentheat: float,
) -> np.float64:
    """Find 'forced evaporation' driven by heat inserted into system.

    Parameters
    ----------
    coeffs :
        Cooling water body coefficients (wind function coefficients a, b, c).
    windspeed :
        Wind speed (m/s).
    watertempheated :
        Estimate of the resultant heated water temperature (degC).
    watertemp :
        Natural water temperature (degC).
    waterdens :
        Water density (kg/m3).
    latentheat :
        Latent heat of evaporation (J/kg).

    Returns
    -------
    Forced evaporation energy (MJ/day); negative if the heated temperature
    estimate falls below the natural temperature (outside the fit's validity).
    """
    # find wind function, m/(day.kPa), applicable to this water body:
    windfunction = (coeffs.a + (coeffs.b * windspeed) + (coeffs.c * windspeed**2)) / 1e3

    # difference in saturation vapour pressure (Clausius-Clapeyron approximation)
    satvapdelta = (
        0.611 * np.exp((17.27 * watertempheated) / (237.3 + watertempheated))
    ) - (0.611 * np.exp((17.27 * watertemp) / (237.3 + watertemp)))

    return waterdens * latentheat * windfunction * satvapdelta


def _cooling_towers(
    wastetherm: float, airtemp: float, waterdens: float, latentheat: float
) -> tuple[float, float, float, float, float, float]:
    """Water used in cooling towers.

    Parameters
    ----------
    wastetherm :
        Thermal energy per day (MJ/day) to be cooled by this system.
    airtemp :
        Air temperature (degC), used in the evaporation ratio fit.
    waterdens :
        Water density (kg/m3).
    latentheat :
        Latent heat of evaporation (J/kg).

    Returns
    -------
    ``(evapratio, volheat, energypervol, volperenergy, evapvol,
    waterusetower)``: evaporation ratio (-), volumetric heat content
    (J/m3), energy per volume (J/m3), volume per unit energy (m3/MJ),
    evaporated water volume (m3/day), and total water withdrawal (m3/day).
    """
    evapratio = 1.0e0 - (
        (-0.000279e0 * airtemp**3 + 0.00109e0 * airtemp**2 - 0.345e0 * airtemp + 26.7e0)
        / 100.0e0
    )
    # Diehl et al. USGS Report 2013-5188, http://dx.doi.org/10.3133/sir20135188

    volheat = waterdens * latentheat

    energypervol = volheat / evapratio

    volperenergy = 1.0e0 / energypervol * 1000000.0e0

    evapvol = wastetherm * volperenergy

    # find water withdrawn from external source
    waterusetower = 1.4e0 * evapvol
    # Estimated as a ratio to evaporated water (averaged across observed dataset)
    #  as per Diehl et al. USGS Report 2014-5184, http://dx.doi.org/10.3133/sir20145184

    return evapratio, volheat, energypervol, volperenergy, evapvol, waterusetower


def _cooling_water_body_coeffs() -> tuple[
    "CoolingWaterBodyCoeffs", "CoolingWaterBodyCoeffs", "CoolingWaterBodyCoeffs"
]:
    """Build the fixed water-body cooling coefficient sets.

    Returns a fresh tuple on each call so callers cannot observe cross-call
    aliasing. Coefficients are as per the source fits (Brady et al. 1969,
    Webster et al. 1995, Gulliver et al. 1986) for a small pond, a large lake
    or reservoir, and a stream or river respectively.
    """
    return (
        # coefficients as per Brady et al. 1969:
        CoolingWaterBodyCoeffs(
            # wind function coefficients
            a=2.47e0,
            b=0e0,
            c=0.12e0,
            # fitted coefficients of heat loading
            d=3061.331e0,
            e=-48.810e0,
            f=-78.559e0,
            g=-291.820e0,
            h=0.267e0,
            i=-0.610e0,
            j=33.497e0,
            # small pond as a cooling body
            # heat loading, MW/acre, based on estimations from US power plants
            heatload=0.35e0,
        ),
        # coefficients as per Webster et al. 1995:
        CoolingWaterBodyCoeffs(
            # wind function coefficients
            a=1.04e0,
            b=1.05e0,
            c=0.0e0,
            # fitted coefficients of heat loading
            d=3876.843e0,
            e=-49.071e0,
            f=-295.246e0,
            g=-327.935e0,
            h=0.260e0,
            i=10.528e0,
            j=40.188e0,
            # large lake or reservoir as a cooling body
            # heat loading, MW/acre, based on estimations from US power plants
            heatload=0.10e0,
        ),
        # coefficients as per Gulliver et al. 1986:
        CoolingWaterBodyCoeffs(
            # wind function coefficients
            a=2.96e0,
            b=0.64e0,
            c=0.0e0,
            # fitted coefficients of heat loading
            d=2565.009e0,
            e=-43.636e0,
            f=-93.834e0,
            g=-203.767e0,
            h=0.257e0,
            i=2.408e0,
            j=20.596e0,
            # stream or river as a cooling body
            # heat loading, MW/acre, based on estimations from US power plants
            heatload=0.20e0,
        ),
    )


def _water_body_evap_iteration(
    coeffs: "CoolingWaterBodyCoeffs",
    wastetherm: float,
    watertemp: float,
    windspeed: float,
    waterdens: float,
    latentheat: float,
) -> tuple[float, float, float, float, np.float64]:
    """Evaporation estimate for one water-body coefficient set.

    Parameters
    ----------
    coeffs :
        Cooling water body coefficients for one cooling body type.
    wastetherm :
        Thermal energy per day (MJ/day) to be cooled by this system.
    watertemp :
        Natural water temperature (degC).
    windspeed :
        Wind speed (m/s).
    waterdens :
        Water density (kg/m3).
    latentheat :
        Latent heat of evaporation (J/kg).

    Returns
    -------
    ``(evapratio, volheat, energypervol, volperenergy, evapvol)`` for this
    coefficient set: evaporation ratio (-), volumetric heat content (J/m3),
    energy per volume (J/m3), volume per unit energy (m3/MJ), evaporated
    water volume (m3/day).
    """
    # Unfortunately, the source spreadsheet was from the US, so the fits for
    # water body heating due to heat loading and the cooling wind functions
    # are in non-metric units, hence the conversions required here.
    # Limitations: maximum wind speed of ~5 m/s; initial watertemp < 25 degC

    # find evaporation ratio: ratio of the heat used to evaporate water
    # to the total heat discharged through the tower
    evapratio = _delta_e(
        coeffs,
        windspeed=windspeed,
        # estimate resultant heated water temperature
        watertempheated=watertemp
        + (_imp_heatload_conversion(coeffs) * _heat_ratio(coeffs, watertemp, windspeed)),
        watertemp=watertemp,
        waterdens=waterdens,
        latentheat=latentheat,
    ) / _met_heatload_conversion(coeffs)
    # Diehl et al. USGS Report 2013-5188, http://dx.doi.org/10.3133/sir20135188
    volheat = waterdens * latentheat

    energypervol = volheat / evapratio

    volperenergy = 1.0e0 / energypervol * 1000000.0e0

    evapvol = wastetherm * volperenergy

    return evapratio, volheat, energypervol, volperenergy, evapvol


def _cooling_water_body(
    icools: tuple[
        "CoolingWaterBodyCoeffs", "CoolingWaterBodyCoeffs", "CoolingWaterBodyCoeffs"
    ],
    wastetherm: float,
    watertemp: float,
    windspeed: float,
    waterdens: float,
    latentheat: float,
) -> tuple[float, float, float, float, np.float64, np.float64, np.float64]:
    """Water evaporated in cooling through water bodies (pond, lake, river).

    Based on Diehl et al. USGS Report 2013-5188; see ``_cooling_water_body_coeffs``.
    Inputs: the three coefficient sets (icools), wasted heat per day in MJ/day
    (wastetherm), water temperature in degC (watertemp), wind speed in m/s
    (windspeed), water density in kg/m3 (waterdens), latent heat in J/kg
    (latentheat). Returns ``(evapratio, volheat, energypervol, volperenergy,
    evapvol, wateruserecirc, wateruseonethru)``: the last iteration's evaporation
    ratio (-), volumetric heat content (J/m3), energy per volume (J/m3), volume
    per unit energy (m3/MJ), evaporated volume (m3/day), plus recirculating and
    once-through water withdrawals (m3/day), fixed ratios of the three-way
    average evaporated volume.
    """
    evapsum = 0.0e0

    for icool in icools:
        # using this method the estimates for pond, lake and river evaporation
        # produce similar results, the average will be taken and used in the
        # next stage of calculation
        last_iteration = _water_body_evap_iteration(
            icool, wastetherm, watertemp, windspeed, waterdens, latentheat
        )
        evapsum += last_iteration[-1]

    evapsum /= len(icools)

    # water volume withdrawn from external source depends on recirculation or
    # 'once-through' system choice. Estimated as a ratio to evaporated water
    # (averaged across observed dataset) as per Diehl et al. USGS Report 2014-5184,
    # http://dx.doi.org/10.3133/sir20145184

    # recirculating water system:
    wateruserecirc = 1.0e0 * evapsum

    # once-through water system:
    wateruseonethru = 98.0e0 * evapsum

    # last iteration's shared fields (last writer wins, as in the baseline loop)
    (evapratio, volheat, energypervol, volperenergy, evapvol) = last_iteration

    return (
        evapratio,
        volheat,
        energypervol,
        volperenergy,
        evapvol,
        wateruserecirc,
        wateruseonethru,
    )


def _daily_rejected_heat(p_plant_primary_heat_mw: float, eta_turbine: float) -> float:
    """Thermal energy per day rejected by the plant's cooling system.

    Parameters
    ----------
    p_plant_primary_heat_mw :
        Plant primary heat (MW).
    eta_turbine :
        Turbine efficiency (-).

    Returns
    -------
    Rejected thermal energy per day (MJ/day).
    """
    rejected_heat = p_plant_primary_heat_mw * (1 - eta_turbine)

    return rejected_heat * SECDAY


@dataclass(slots=True)
class CoolingWaterBodyCoeffs:
    """Cooling water body coefficients"""

    a: float = 0.0
    """Constant coefficient in wind function f(W)"""

    b: float = 0.0
    """Wind speed coefficient in wind function f(W), with W in m/s"""

    c: float = 0.0
    """Squared wind speed coefficient in wind function f(W), with W in m/s"""

    d: float = 0.0
    """Constant coefficient in the initial temperature estimate"""

    e: float = 0.0
    """Natural water temperature coefficient in the initial temperature estimate"""

    f: float = 0.0
    """Wind speed coefficient in the initial temperature estimate, with W in mph"""

    g: float = 0.0
    """Added heat load coefficient in the initial temperature estimate"""

    h: float = 0.0
    """Squared water temperature coefficient in the initial temperature estimate"""

    i: float = 0.0
    """Squared wind speed coefficient in the initial temperature estimate"""

    j: float = 0.0
    """Squared added heat load coefficient in the initial temperature estimate"""

    heatload: float = 0.0
    """Added heat load to the water body (MW/acre)"""

    def heat_ratio(self, watertemp, windspeed):
        """Estimate how heat loading will raise temperature, for this water body"""
        return _heat_ratio(self, watertemp, windspeed)

    def imp_heatload_conversion(self):
        """Convert heat loading into cal/(cm2.sec)"""
        return _imp_heatload_conversion(self)

    def met_heatload_conversion(self):
        """Convert heat loading to J/(m2.day)"""
        return _met_heatload_conversion(self)

    def delta_e(self, windspeed, watertempheated, watertemp, waterdens, latentheat):
        """Find 'forced evaporation' driven by heat inserted into system"""
        return _delta_e(
            self, windspeed, watertempheated, watertemp, waterdens, latentheat
        )
