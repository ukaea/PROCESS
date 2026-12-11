"""Module containing vacuum system routines"""

import logging
import math

import numpy as np

from process.core import constants, process_output
from process.core import process_output as po
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.vacuum_variables import VacuumPumpType
from process.models.build import FwBlktVVShape
from process.models.engineering.ivc_functions import dshellvol, eshellvol

logger = logging.getLogger(__name__)


def _steady_pump_count(fuelling, pump_throughput):
    """Calculate the steady-state pump count."""
    return fuelling / pump_throughput


def _simple_pump_speed(
    pump_speed, port_fraction, impedance_fraction, plasma_area, n_tf_coils
):
    """Calculate the available pumping speed per pump (m³/s)."""
    return pump_speed * port_fraction * impedance_fraction * plasma_area / n_tf_coils


def _pumpdown_count(
    plasma_area, outgasfactor, base_pressure, dwell, outgasindex, pumpspeed
):
    """Calculate the number of pumps required for pump-down."""
    wallarea = (plasma_area / 1084.0e0) * 2000.0e0
    pumpdownspeed = (outgasfactor * wallarea / base_pressure) * dwell ** (-outgasindex)
    return pumpdownspeed / pumpspeed


def _overall_pump_count(steady, pumpdown):
    """Select the larger numerical pump count."""
    return max(steady, pumpdown)


def vacuum_simple(
    fuelling,
    pump_throughput,
    pump_speed,
    port_fraction,
    impedance_fraction,
    plasma_area,
    n_tf_coils,
    outgasfactor,
    base_pressure,
    dwell,
    outgasindex,
):
    """Calculate the simple vacuum-pumping model."""
    n_iter_vacuum_pumps = _steady_pump_count(fuelling, pump_throughput)
    pumpspeed = _simple_pump_speed(
        pump_speed, port_fraction, impedance_fraction, plasma_area, n_tf_coils
    )
    npumpdown = _pumpdown_count(
        plasma_area, outgasfactor, base_pressure, dwell, outgasindex, pumpspeed
    )
    npump = _overall_pump_count(n_iter_vacuum_pumps, npumpdown)
    return n_iter_vacuum_pumps, npumpdown, npump


def _fuel_gas_load(fuelling, fuel_mass, atomic_mass):
    """Calculate the total fuel gas load (kg/s)."""
    return 2.0e0 * fuelling * fuel_mass * atomic_mass


def _dwell_pumping_speed(volume, tpump, pend, pstart):
    """Calculate the pump-down speed between burns (m³/s)."""
    return volume / tpump * math.log(pend / pstart)


def _pumping_time(i_vac_pump_dwell, t_plant_pulse_dwell, t_precharge):
    """Calculate the allowable pumping time between burns (s)."""
    match i_vac_pump_dwell:
        case 1:
            tpump = t_precharge
        case 2:
            tpump = t_plant_pulse_dwell + t_precharge
        case _:
            tpump = t_plant_pulse_dwell
    tpump = t_precharge if t_plant_pulse_dwell == 0 else t_plant_pulse_dwell
    return tpump  # noqa: RET504


def _duct_area_limit(ntf, r0, aw, ritf, thcsh):
    """Calculate available duct area and equivalent diameter."""
    theta = math.pi / ntf
    a1max = (r0 + aw - ritf - thcsh / math.tan(theta)) ** 2 * math.tan(theta)
    d1max = math.sqrt(4.0 * a1max / math.pi)
    return a1max, d1max


def _newton_relative_change(diameter, next_diameter):
    """Calculate the relative Newton diameter change."""
    return abs((diameter - next_diameter) / diameter)


def _base_pumping_load(plasma_sarea, aw, dsol, outgrat_fw, base_pressure):
    """Calculate outgassing and the required base-pressure pumping speed."""
    area = plasma_sarea * (aw + dsol) / aw
    ogas = outgrat_fw * area * 10.0e0
    return ogas, ogas / base_pressure


def _burn_pumping_load(nplasma, k, temperature, plasma_vol, aw, dsol):
    """Calculate end and start pressures and chamber volume."""
    pend = 0.5e0 * nplasma * k * temperature
    pstart = 0.01e0 * pend
    volume = plasma_vol * (aw + dsol) * (aw + dsol) / (aw * aw)
    return pend, pstart, volume


def _fuel_pumping_loads(pfus, frate, pressure):
    """Calculate the helium fraction and steady-state pumping speeds."""
    source = pfus * 1.47e-09
    fhe = source / (frate * 4.985e5)
    helium_speed = source / pressure / fhe
    fuel_speed = (frate * 4.985e5 - source) / (pressure * (1.0e0 - fhe))
    return fhe, helium_speed, fuel_speed


def _duct_candidate(nduct, sp_i, pumpn, cmax, xmult_i, xmult_max):
    """Calculate the net pumping speed available for one gas species."""
    return nduct / (1.0e0 / sp_i / pumpn + 1.0e0 / cmax * xmult_i / xmult_max)


def _duct_requirements(s_i, nduct, sp_i, pumpn):
    """Calculate the per-duct pump count and required conductance."""
    ccc = 2.0e0 * s_i / nduct
    pumpn1 = 1.0e0 / (sp_i * (nduct / s_i - 1.0e0 / ccc))
    pumpn2 = 1.01e0 * s_i / (sp_i * nduct)
    pumpn = max(pumpn, pumpn1, pumpn2)
    ceff = 1.0e0 / (nduct / s_i - 1.0e0 / (sp_i * pumpn))
    return pumpn, ceff


def _provided_pumping_speeds(ceff1, xmult_max, xmult, sp, pumpn):
    """Calculate the four net pumping speeds provided (m³/s)."""
    return [
        1 / (1 / (ceff1 * xmult_max / xmult[i]) + 1 / sp[i] / pumpn) for i in range(4)
    ]


def _duct_costing(l1, ltot, diameter, thdsh, densh, fsolid):
    """Calculate duct length equivalent and shielding mass."""
    dlscalc = l1 * diameter**1.4e0 + (ltot - l1) * (diameter * 1.2e0) ** 1.4e0
    arsh = 0.25e0 * math.pi * ((diameter * 1.2e0 + thdsh) ** 2 - (diameter * 1.2e0) ** 2)
    return dlscalc, arsh * (ltot - l1) * densh * fsolid


def _vv_volume(coverage, volume):
    """Apply the vessel coverage fraction to the total volume (m³)."""
    return coverage * volume


def _vv_mass(volume, density):
    """Calculate the vacuum vessel mass (kg)."""
    return volume * density


def _vessel_bottom(z_tf_inside_half, dz_shld_vv_gap, dz_vv_lower):
    """Calculate the vessel internal lower half-height (m)."""
    return z_tf_inside_half - dz_shld_vv_gap - dz_vv_lower


def _vessel_symmetric_height(z_bottom):
    """Calculate the average half-height for a symmetric vessel (m)."""
    z_top = z_bottom
    return 0.5 * (z_top + z_bottom)


def _vessel_asymmetric_height(
    z_bottom, dz_blkt_upper, dz_shld_upper, z_plasma_xpoint_upper, radial_gaps
):
    """Calculate the average half-height for an asymmetric vessel (m)."""
    (
        dr_fw_plasma_gap_inboard,
        dr_fw_plasma_gap_outboard,
        dr_fw_inboard,
        dr_fw_outboard,
    ) = radial_gaps
    z_top = z_plasma_xpoint_upper + 0.5 * (
        dr_fw_plasma_gap_inboard
        + dr_fw_plasma_gap_outboard
        + dr_fw_inboard
        + dr_fw_outboard
    )
    z_top = z_top + dz_blkt_upper + dz_shld_upper
    return 0.5 * (z_top + z_bottom)


def _dshaped_vessel_volumes(
    r_shld_inboard_inner,
    r_shld_outboard_outer,
    dz_vv_half,
    dr_vv_inboard,
    dr_vv_outboard,
    dz_vv_upper,
    dz_vv_lower,
):
    """Calculate inboard, outboard and total D-shaped vessel volumes (m³)."""
    r_1 = r_shld_inboard_inner
    r_2 = r_shld_outboard_outer - r_1
    return dshellvol(
        rmajor=r_1,
        rminor=r_2,
        zminor=dz_vv_half,
        drin=dr_vv_inboard,
        drout=dr_vv_outboard,
        dz=(dz_vv_upper + dz_vv_lower) / 2,
    )


def _elliptical_vessel_volumes(
    plasma_geometry,
    r_shld_inboard_inner,
    r_shld_outboard_outer,
    dz_vv_half,
    dr_vv_inboard,
    dr_vv_outboard,
    vertical_thicknesses,
):
    """Calculate inboard, outboard and total elliptical vessel volumes (m³)."""
    rmajor, rminor, triang = plasma_geometry
    dz_vv_upper, dz_vv_lower = vertical_thicknesses
    r_1 = rmajor - rminor * triang
    r_2 = r_1 - r_shld_inboard_inner
    r_3 = r_shld_outboard_outer - r_1
    return eshellvol(
        r_1,
        r_2,
        r_3,
        dz_vv_half,
        dr_vv_inboard,
        dr_vv_outboard,
        (dz_vv_upper + dz_vv_lower) / 2,
    )


def _newton_duct_step(d_i, l1, l2, l3, xmult_i, ceff_i) -> tuple[float, float]:
    """Calculate one Newton duct-diameter step and aperture area."""
    a1 = 0.25 * math.pi * d_i * d_i  # Area of aperture and duct (m^2)
    a2 = 1.44 * a1
    a3 = a2
    k1 = 4 / 3 * d_i / (l1 + 4 / 3 * d_i)
    k2 = 4 / 3 * d_i * 1.2 / (l2 + 4 / 3 * d_i * 1.2)
    k3 = 4 / 3 * d_i * 1.2 / (l3 + 4 / 3 * d_i * 1.2)
    cap = 119 * a1 / xmult_i
    dcap = 2 * cap / d_i
    c1 = 119 * a1 * k1 / xmult_i
    dc1 = c1 / d_i * (3 - k1)
    c2 = 119 * a2 * k2 / xmult_i
    dc2 = c2 / d_i / 1.2 * (3 - k2)
    c3 = 119 * a3 * k3 / xmult_i
    dc3 = c3 / d_i / 1.2 * (3 - k3)
    cnew = 1 / (1 / cap + 1 / c1 + 1 / c2 + 1 / c3)
    y = -ceff_i + cnew
    dy = cnew * cnew * (dcap / cap / cap + dc1 / c1 / c1 + dc2 / c2 / c2 + dc3 / c3 / c3)
    return d_i - y / dy, a1


def _newton_method_duct_diameter(
    d_i: float,
    s_i: float,
    xmult_i: float,
    l1: float,
    l2: float,
    l3: float,
    ntf: int,
    r0: float,
    aw: float,
    ritf: float,
    thcsh: float,
    ceff_i: float,
) -> tuple[float, float, int, float, bool]:
    """Calculate a duct diameter using Newton's method."""
    nflag = 0
    converged = True

    while True:
        d_i = type(d_i)(1.0e0)
        for _ in range(100):
            dnew, a1 = _newton_duct_step(d_i, l1, l2, l3, xmult_i, ceff_i)
            dd = _newton_relative_change(d_i, dnew)
            d_i = dnew
            if dd <= 0.01:
                break
        else:
            # Logger statement used to be here.
            converged = False

        a1max, d1max = _duct_area_limit(ntf, r0, aw, ritf, thcsh)
        if a1 < a1max:
            break

        ceff_i *= 0.9
        if ceff_i <= (1.1 * s_i):
            nflag = 1
            break
    return d_i, ceff_i, nflag, d1max, converged


def vacuum(  # noqa: PLR0917
    pfusmw,
    r0,
    aw,
    dr_fw_plasma_gap_inboard,
    dr_fw_plasma_gap_outboard,
    plasma_sarea,
    plasma_vol,
    thshldo,
    thshldi,
    thtf,
    ritf,
    n_tf_coils,
    nplasma,
    ndiv,
    qtorus,
    gasld,
    i_vacuum_pump_type,
    i_vac_pump_dwell,
    t_plant_pulse_dwell,
    t_precharge,
    outgrat_fw,
    pres_vv_chamber_base,
    pres_div_chamber_burn,
    temp_vv_chamber_gas_burn_end,
):
    """Calculate the vacuum pumping-system parameters."""
    dsol = 0.5e0 * (dr_fw_plasma_gap_inboard + dr_fw_plasma_gap_outboard)
    k = 1.38e-23
    densh = 7900.0e0
    fsolid = 0.9e0
    pfus = pfusmw * 1.0e6
    ntf = int(n_tf_coils)
    frate = gasld + qtorus * 6.64e-27
    thdsh = 0.0e0
    thcsh = thshldi / 3.0e0
    xmult = [1.0e0, 0.423e0, 0.378e0, 0.423e0]
    nduct = ntf * ndiv
    sp = (
        [1.95, 1.8, 1.8, 1.8]
        if VacuumPumpType(i_vacuum_pump_type) == VacuumPumpType.TURBOMOLECULAR
        else [9.0, 25.0, 5.0, 25.0]
    )
    tpump = _pumping_time(i_vac_pump_dwell, t_plant_pulse_dwell, t_precharge)
    pump_multiplier = (
        2.0
        if VacuumPumpType(i_vacuum_pump_type) == VacuumPumpType.COMPOUND_CRYOPUMP
        else 1.0
    )

    ogas, base_speed = _base_pumping_load(
        plasma_sarea, aw, dsol, outgrat_fw, pres_vv_chamber_base
    )
    pend, pstart, volume = _burn_pumping_load(
        nplasma, k, temp_vv_chamber_gas_burn_end, plasma_vol, aw, dsol
    )
    s = [base_speed, _dwell_pumping_speed(volume, tpump, pend, pstart)]
    fhe, helium_speed, fuel_speed = _fuel_pumping_loads(
        pfus, frate, pres_div_chamber_burn
    )
    s.extend((helium_speed, fuel_speed))

    imax = 1
    cmax = 0.01e0
    pumpn = 1.0e0
    l1 = thshldo + thtf
    l2 = thshldo + 4.0e0
    l3 = 2.0e0
    ltot = l1 + l2 + l3
    ceff = np.full(4, 1e-6)
    d = np.full(4, 1e-6)
    converged = True

    for i in range(4):
        sss = _duct_candidate(nduct, sp[i], pumpn, cmax, xmult[i], xmult[imax])
        if sss > s[i]:
            continue
        imax = i
        pumpn, ceff_i = _duct_requirements(s[i], nduct, sp[i], pumpn)
        d[i], ceff[i], nflag, d1max, duct_converged = _newton_method_duct_diameter(
            d[i], s[i], xmult[i], l1, l2, l3, ntf, r0, aw, ritf, thcsh, ceff_i
        )
        converged = converged and duct_converged
        cmax = ceff[i]

    pumpn *= nduct
    dout = d[imax] * 1.2e0
    ceff1 = ceff[imax] * nduct
    snet = _provided_pumping_speeds(ceff1, xmult[imax], xmult, sp, pumpn)
    pumpn *= pump_multiplier
    dlscalc, mvdsh = _duct_costing(l1, ltot, d[imax], thdsh, densh, fsolid)
    dimax = d[imax]
    return (
        pumpn,
        nduct,
        dlscalc,
        mvdsh,
        dimax,
        converged,
        (
            ogas,
            s,
            snet,
            volume,
            pend,
            pstart,
            fhe,
            frate,
            nflag,
            d1max,
            imax,
            l1,
            l2,
            l3,
            tpump,
            dout,
        ),
    )


class Vacuum(Model):
    """Module containing vacuum system routines

    This module contains routines for calculating the
    parameters of the vacuum system for a fusion power plant.
    """

    def __init__(self):
        self.outfile: int = constants.NOUT

    def output(self):
        """Routine to call the vacuum module and write output to file"""
        self.run(output=True)

    def run(self, output: bool = False):
        """Routine to call the vacuum module
        This routine calls the main vacuum package.

        Parameters
        ----------
        output :
            Indicate whether output should be written to the output file, or not.

        """
        # (should be) NBI gas load (deuterons/second)

        qtorus = 0.0e0

        #  Total fuel gas load (kg/s)
        #  2 nuclei * nucleus-pairs/sec * mass/nucleus

        # MDK Check this!!
        gasld = _fuel_gas_load(
            self.data.physics.molflow_plasma_fuelling,
            self.data.physics.m_fuel_amu,
            constants.UMASS,
        )

        vp = self.data.vacuum
        bld = self.data.build
        phy = self.data.physics

        match vp.i_vacuum_pumping:
            case "old":
                (
                    pumpn,
                    vp.n_vv_vacuum_ducts,
                    vp.dlscal,
                    vp.m_vv_vacuum_duct_shield,
                    vp.dia_vv_vacuum_ducts,
                ) = self.vacuum(
                    phy.p_fusion_total_mw,
                    phy.rmajor,
                    phy.rminor,
                    bld.dr_fw_plasma_gap_inboard,
                    bld.dr_fw_plasma_gap_outboard,
                    phy.a_plasma_surface,
                    phy.vol_plasma,
                    bld.dr_shld_outboard,
                    bld.dr_shld_inboard,
                    bld.dr_tf_inboard,
                    bld.r_shld_inboard_inner
                    - bld.dr_shld_vv_gap_inboard
                    - bld.dr_vv_inboard,
                    self.data.tfcoil.n_tf_coils,
                    self.data.times.t_plant_pulse_dwell,
                    phy.nd_plasma_electrons_vol_avg,
                    self.data.divertor.n_divertors,
                    qtorus,
                    gasld,
                    output=output,
                )
                # MDK pumpn is real: convert to integer by rounding.
                vp.n_vac_pumps_high = math.floor(pumpn + 0.5e0)
            case "simple":
                n_iter_vacuum_pumps, npumpdown, vp.n_iter_vacuum_pumps = vacuum_simple(
                    self.data.physics.molflow_plasma_fuelling,
                    self.data.vacuum.molflow_vac_pumps,
                    self.data.vacuum.volflow_vac_pumps_max,
                    self.data.vacuum.f_a_vac_pump_port_plasma_surface,
                    self.data.vacuum.f_volflow_vac_pumps_impedance,
                    self.data.physics.a_plasma_surface,
                    self.data.tfcoil.n_tf_coils,
                    self.data.vacuum.outgasfactor,
                    self.data.vacuum.pres_vv_chamber_base,
                    self.data.times.t_plant_pulse_dwell,
                    self.data.vacuum.outgasindex,
                )
                if output:
                    self._vacuum_simple_output(
                        n_iter_vacuum_pumps, npumpdown, vp.n_iter_vacuum_pumps
                    )
            case _:
                ProcessValueError(
                    f"i_vacuum_pumping is invalid: {self.data.vacuum.i_vacuum_pumping}"
                )

    def vacuum_simple(self, output=False) -> float:
        """Simple model of vacuum pumping system

        Returns
        -------
        npump :
            Number of pumps for pumpdown and steady-state.
        """
        n_iter_vacuum_pumps, npumpdown, npump = vacuum_simple(
            self.data.physics.molflow_plasma_fuelling,
            self.data.vacuum.molflow_vac_pumps,
            self.data.vacuum.volflow_vac_pumps_max,
            self.data.vacuum.f_a_vac_pump_port_plasma_surface,
            self.data.vacuum.f_volflow_vac_pumps_impedance,
            self.data.physics.a_plasma_surface,
            self.data.tfcoil.n_tf_coils,
            self.data.vacuum.outgasfactor,
            self.data.vacuum.pres_vv_chamber_base,
            self.data.times.t_plant_pulse_dwell,
            self.data.vacuum.outgasindex,
        )
        if output:
            self._vacuum_simple_output(n_iter_vacuum_pumps, npumpdown, npump)
        return npump

    def _vacuum_simple_output(self, n_iter_vacuum_pumps, npumpdown, npump):
        process_output.oheadr(self.outfile, "Vacuum System")
        process_output.ovarre(
            self.outfile,
            "Switch for vacuum pumping model",
            "(i_vacuum_pumping)",
            f'"{self.data.vacuum.i_vacuum_pumping}"',
        )
        process_output.ocmmnt(
            self.outfile, "Simple steady-state model with comparison to ITER cryopumps"
        )
        process_output.ovarre(
            self.outfile,
            "Plasma fuelling rate (nucleus-pairs/s)",
            "(molflow_plasma_fuelling)",
            self.data.physics.molflow_plasma_fuelling,
            "OP ",
        )

        process_output.ovarre(
            self.outfile,
            "Number of high vacuum pumps, each with the throughput of one ITER cryopump"
            "(n_iter_vacuum_pumps)",
            n_iter_vacuum_pumps,
            "OP ",
        )
        process_output.ocmmnt(
            self.outfile,
            " (50 Pa m3 s-1 = 1.2e+22 molecules/s), all operating at the same time",
        )
        process_output.ovarre(
            self.outfile,
            "Dwell time",
            "(t_plant_pulse_dwell)",
            self.data.times.t_plant_pulse_dwell,
        )
        process_output.ovarre(
            self.outfile,
            "Number of pumps required for pump-down",
            "(npumpdown)",
            npumpdown,
            "OP ",
        )
        process_output.ovarre(
            self.outfile, "Number of pumps required overall", "(npump)", npump, "OP "
        )

    def vacuum(  # noqa: PLR0917
        self,
        pfusmw,
        r0,
        aw,
        dr_fw_plasma_gap_inboard,
        dr_fw_plasma_gap_outboard,
        plasma_sarea,
        plasma_vol,
        thshldo,
        thshldi,
        thtf,
        ritf,
        n_tf_coils,
        t_plant_pulse_dwell,
        nplasma,
        ndiv,
        qtorus,
        gasld,
        output,
    ):
        """Calculate the vacuum-system parameters with the pure kernel."""
        (pumpn, nduct, dlscalc, mvdsh, dimax, converged, output_values) = vacuum(
            pfusmw,
            r0,
            aw,
            dr_fw_plasma_gap_inboard,
            dr_fw_plasma_gap_outboard,
            plasma_sarea,
            plasma_vol,
            thshldo,
            thshldi,
            thtf,
            ritf,
            n_tf_coils,
            nplasma,
            ndiv,
            qtorus,
            gasld,
            self.data.vacuum.i_vacuum_pump_type,
            self.data.vacuum.i_vac_pump_dwell,
            t_plant_pulse_dwell,
            self.data.times.t_plant_pulse_coil_precharge,
            self.data.vacuum.outgrat_fw,
            self.data.vacuum.pres_vv_chamber_base,
            self.data.vacuum.pres_div_chamber_burn,
            self.data.vacuum.temp_vv_chamber_gas_burn_end,
        )
        if not converged:
            logger.error(
                "Newton's method not converging; check "
                "p_fusion_total_mw and temp_plasma_electron_vol_avg_kev: "
                f"{self.data.physics.p_fusion_total_mw=}, "
                f"{self.data.physics.temp_plasma_electron_vol_avg_kev=}"
            )
        if output:
            (
                ogas,
                s,
                snet,
                volume,
                pend,
                pstart,
                fhe,
                frate,
                nflag,
                d1max,
                imax,
                l1,
                l2,
                l3,
                tpump,
                dout,
            ) = output_values
            self._write_to_outfile(
                ogas,
                s,
                snet,
                volume,
                pend,
                pstart,
                t_plant_pulse_dwell,
                tpump,
                fhe,
                frate,
                nflag,
                d1max,
                nduct,
                dimax,
                imax,
                l1,
                l2,
                l3,
                dout,
                pumpn,
            )
        return pumpn, nduct, dlscalc, mvdsh, dimax

    def _newton_method_duct_diameter(
        self, d_i, s_i, xmult_i, l1, l2, l3, ntf, r0, aw, ritf, thcsh, ceff_i
    ):
        d_i, ceff_i, nflag, d1max, converged = _newton_method_duct_diameter(
            d_i, s_i, xmult_i, l1, l2, l3, ntf, r0, aw, ritf, thcsh, ceff_i
        )
        if not converged:
            logger.error(
                "Newton's method not converging; check "
                "p_fusion_total_mw and temp_plasma_electron_vol_avg_kev: "
                f"{self.data.physics.p_fusion_total_mw=}, "
                f"{self.data.physics.temp_plasma_electron_vol_avg_kev=}"
            )
        return d_i, ceff_i, nflag, d1max

    @staticmethod
    def _newton_function(d_i, l1, l2, l3, xmult_i, ceff_i):
        return _newton_duct_step(d_i, l1, l2, l3, xmult_i, ceff_i)

    def _write_to_outfile(  # noqa: PLR0917
        self,
        ogas,
        s,
        snet,
        volume,
        pend,
        pstart,
        t_plant_pulse_dwell,
        tpump,
        fhe,
        frate,
        nflag,
        d1max,
        nduct,
        dimax,
        imax,
        l1,
        l2,
        l3,
        dout,
        pumpn,
    ):
        #  Output section

        process_output.oheadr(self.outfile, "Vacuum System")

        process_output.ocmmnt(self.outfile, "Pumpdown to Base Pressure :")
        process_output.oblnkl(self.outfile)
        process_output.ovarre(
            self.outfile,
            "First wall outgassing rate (Pa m/s)",
            "(outgrat_fw)",
            self.data.vacuum.outgrat_fw,
        )
        process_output.ovarre(
            self.outfile, "Total outgassing load (Pa m3/s)", "(ogas)", ogas, "OP "
        )
        process_output.ovarre(
            self.outfile,
            "Base pressure required (Pa)",
            "(pres_vv_chamber_base)",
            self.data.vacuum.pres_vv_chamber_base,
        )
        process_output.ovarre(
            self.outfile, "Required N2 pump speed (m3/s)", "(s(1))", s[0], "OP "
        )
        process_output.ovarre(
            self.outfile, "N2 pump speed provided (m3/s)", "(snet(1))", snet[0], "OP "
        )

        process_output.osubhd(self.outfile, "Pumpdown between Burns :")
        process_output.ovarre(
            self.outfile, "Plasma chamber volume (m3)", "(volume)", volume, "OP "
        )
        process_output.ovarre(
            self.outfile, "Chamber pressure after burn (Pa)", "(pend)", pend, "OP "
        )
        process_output.ovarre(
            self.outfile, "Chamber pressure before burn (Pa)", "(pstart)", pstart
        )
        process_output.ovarre(
            self.outfile,
            "Allowable pumping time switch",
            "(i_vac_pump_dwell)",
            self.data.vacuum.i_vac_pump_dwell,
        )
        process_output.ovarre(
            self.outfile,
            "Dwell time between burns (s)",
            "(t_plant_pulse_dwell.)",
            t_plant_pulse_dwell,
        )
        process_output.ovarre(
            self.outfile,
            "CS ramp-up time burns (s)",
            "(t_plant_pulse_coil_precharge.)",
            self.data.times.t_plant_pulse_coil_precharge,
        )
        process_output.ovarre(
            self.outfile, "Allowable pumping time between burns (s)", "(tpump)", tpump
        )
        process_output.ovarre(
            self.outfile, "Required D-T pump speed (m3/s)", "(s(2))", s[1], "OP "
        )
        process_output.ovarre(
            self.outfile, "D-T pump speed provided (m3/s)", "(snet(2))", snet[1], "OP "
        )

        process_output.osubhd(self.outfile, "Helium Ash Removal :")
        process_output.ovarre(
            self.outfile,
            "Divertor chamber gas pressure (Pa)",
            "(pres_div_chamber_burn)",
            self.data.vacuum.pres_div_chamber_burn,
        )
        process_output.ovarre(
            self.outfile, "Helium gas fraction in divertor chamber", "(fhe)", fhe, "OP "
        )
        process_output.ovarre(
            self.outfile, "Required helium pump speed (m3/s)", "(s(3))", s[2], "OP "
        )
        process_output.ovarre(
            self.outfile,
            "Helium pump speed provided (m3/s)",
            "(snet(3))",
            snet[2],
            "OP ",
        )

        process_output.osubhd(self.outfile, "D-T Removal at Fuelling Rate :")
        process_output.ovarre(
            self.outfile, "D-T fuelling rate (kg/s)", "(frate)", frate, "OP "
        )
        process_output.ovarre(
            self.outfile, "Required D-T pump speed (m3/s)", "(s(4))", s[3], "OP "
        )
        process_output.ovarre(
            self.outfile, "D-T pump speed provided (m3/s)", "(snet(4))", snet[3], "OP "
        )

        if nflag == 1:
            process_output.oblnkl(self.outfile)
            process_output.ocmmnt(
                self.outfile, "Vacuum pumping ducts are space limited."
            )
            process_output.ocmmnt(
                self.outfile, f"Maximum duct diameter is only {d1max} m"
            )
            process_output.ocmmnt(self.outfile, "Conductance is inadequate.")
            process_output.oblnkl(self.outfile)

        i_fw_blkt_shared_coolant = (
            "cryo"
            if VacuumPumpType(self.data.vacuum.i_vacuum_pump_type)
            == VacuumPumpType.COMPOUND_CRYOPUMP
            else "turbo"
        )

        process_output.oblnkl(self.outfile)
        process_output.ocmmnt(
            self.outfile, "The vacuum pumping system size is governed by the"
        )

        match imax:
            case 1:
                process_output.ocmmnt(
                    self.outfile, "requirements for pumpdown to base pressure."
                )
            case 2:
                process_output.ocmmnt(
                    self.outfile, "requirements for pumpdown between burns."
                )
            case 3:
                process_output.ocmmnt(
                    self.outfile, "requirements for helium ash removal."
                )
            case _:
                process_output.ocmmnt(
                    self.outfile, "requirements for D-T removal at fuelling rate."
                )

        process_output.oblnkl(self.outfile)
        process_output.ovarre(
            self.outfile, "Number of large pump ducts", "(nduct)", nduct
        )
        process_output.ovarre(
            self.outfile,
            "Passage diameter, divertor to ducts (m)",
            "(d(imax))",
            dimax,
            "OP ",
        )
        process_output.ovarre(self.outfile, "Passage length (m)", "(l1)", l1, "OP ")
        process_output.ovarre(
            self.outfile, "Diameter of ducts (m)", "(dout)", dout, "OP "
        )

        process_output.ovarre(
            self.outfile, "Duct length, divertor to elbow (m)", "(l2)", l2, "OP "
        )
        process_output.ovarre(
            self.outfile, "Duct length, elbow to pumps (m)", "(l3)", l3
        )
        process_output.ovarre(self.outfile, "Number of pumps", "(pumpn)", pumpn, "OP ")
        process_output.oblnkl(self.outfile)
        process_output.ocmmnt(
            self.outfile, f"The vacuum system uses {i_fw_blkt_shared_coolant} pumps."
        )


class VacuumVessel(Model):
    """Class containing vacuum vessel routines"""

    def __init__(self):
        self.outfile = constants.NOUT

    def run(self):
        """Routine to calculate the parameters of the vacuum vessel"""
        self.data.blanket.dz_vv_half = self.calculate_vessel_half_height(
            z_tf_inside_half=self.data.build.z_tf_inside_half,
            dz_shld_vv_gap=self.data.build.dz_shld_vv_gap,
            dz_vv_lower=self.data.build.dz_vv_lower,
            n_divertors=self.data.divertor.n_divertors,
            dz_blkt_upper=self.data.build.dz_blkt_upper,
            dz_shld_upper=self.data.build.dz_shld_upper,
            z_plasma_xpoint_upper=self.data.build.z_plasma_xpoint_upper,
            dr_fw_plasma_gap_inboard=self.data.build.dr_fw_plasma_gap_inboard,
            dr_fw_plasma_gap_outboard=self.data.build.dr_fw_plasma_gap_outboard,
            dr_fw_inboard=self.data.build.dr_fw_inboard,
            dr_fw_outboard=self.data.build.dr_fw_outboard,
        )
        # D-shaped blanket and shield
        if (
            self.data.physics.itart == 1
            or self.data.fwbs.i_fw_blkt_vv_shape == FwBlktVVShape.D_SHAPED
        ):
            (
                self.data.blanket.vol_vv_inboard,
                self.data.blanket.vol_vv_outboard,
                self.data.fwbs.vol_vv,
            ) = self.calculate_dshaped_vessel_volumes(
                r_shld_inboard_inner=self.data.build.r_shld_inboard_inner,
                r_shld_outboard_outer=self.data.build.r_shld_outboard_outer,
                dz_vv_half=self.data.blanket.dz_vv_half,
                dr_vv_inboard=self.data.build.dr_vv_inboard,
                dr_vv_outboard=self.data.build.dr_vv_outboard,
                dz_vv_upper=self.data.build.dz_vv_upper,
                dz_vv_lower=self.data.build.dz_vv_lower,
            )
        else:
            (
                self.data.blanket.vol_vv_inboard,
                self.data.blanket.vol_vv_outboard,
                self.data.fwbs.vol_vv,
            ) = self.calculate_elliptical_vessel_volumes(
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
                triang=self.data.physics.triang,
                r_shld_inboard_inner=self.data.build.r_shld_inboard_inner,
                r_shld_outboard_outer=self.data.build.r_shld_outboard_outer,
                dz_vv_half=self.data.blanket.dz_vv_half,
                dr_vv_inboard=self.data.build.dr_vv_inboard,
                dr_vv_outboard=self.data.build.dr_vv_outboard,
                dz_vv_upper=self.data.build.dz_vv_upper,
                dz_vv_lower=self.data.build.dz_vv_lower,
            )

        # Apply vacuum vessel coverage factor
        # moved from dshaped_* and elliptical_* to keep coverage factor
        # changes in the same location.
        self.data.fwbs.vol_vv = _vv_volume(self.data.fwbs.fvoldw, self.data.fwbs.vol_vv)

        # Vacuum vessel mass (kg)
        self.data.fwbs.m_vv = _vv_mass(self.data.fwbs.vol_vv, self.data.fwbs.den_steel)

    @staticmethod
    def calculate_vessel_half_height(
        z_tf_inside_half: float,
        dz_shld_vv_gap: float,
        dz_vv_lower: float,
        n_divertors: int,
        dz_blkt_upper: float,
        dz_shld_upper: float,
        z_plasma_xpoint_upper: float,
        dr_fw_plasma_gap_inboard: float,
        dr_fw_plasma_gap_outboard: float,
        dr_fw_inboard: float,
        dr_fw_outboard: float,
    ) -> float:
        """Calculate vacuum vessel internal half-height (m)

        Parameters
        ----------
        z_tf_inside_half :

        dz_shld_vv_gap :

        dz_vv_lower :

        n_divertors : int

        dz_blkt_upper :

        dz_shld_upper :

        z_plasma_xpoint_upper :

        dr_fw_plasma_gap_inboard :

        dr_fw_plasma_gap_outboard :

        dr_fw_inboard :

        dr_fw_outboard :

        """
        z_bottom = _vessel_bottom(z_tf_inside_half, dz_shld_vv_gap, dz_vv_lower)
        if n_divertors == 2:
            return _vessel_symmetric_height(z_bottom)
        return _vessel_asymmetric_height(
            z_bottom,
            dz_blkt_upper,
            dz_shld_upper,
            z_plasma_xpoint_upper,
            (
                dr_fw_plasma_gap_inboard,
                dr_fw_plasma_gap_outboard,
                dr_fw_inboard,
                dr_fw_outboard,
            ),
        )

    @staticmethod
    def calculate_dshaped_vessel_volumes(
        r_shld_inboard_inner: float,
        r_shld_outboard_outer: float,
        dz_vv_half: float,
        dr_vv_inboard: float,
        dr_vv_outboard: float,
        dz_vv_upper: float,
        dz_vv_lower: float,
    ) -> tuple[float, float, float]:
        """Calculate volumes of D-shaped vacuum vessel segments

        Parameters
        ----------
        r_shld_inboard_inner :

        r_shld_outboard_outer :

        dz_vv_half :

        dr_vv_inboard :

        dr_vv_outboard :

        dz_vv_upper :

        dz_vv_lower :

        """
        return _dshaped_vessel_volumes(
            r_shld_inboard_inner,
            r_shld_outboard_outer,
            dz_vv_half,
            dr_vv_inboard,
            dr_vv_outboard,
            dz_vv_upper,
            dz_vv_lower,
        )

    @staticmethod
    def calculate_elliptical_vessel_volumes(
        rmajor: float,
        rminor: float,
        triang: float,
        r_shld_inboard_inner: float,
        r_shld_outboard_outer: float,
        dz_vv_half: float,
        dr_vv_inboard: float,
        dr_vv_outboard: float,
        dz_vv_upper: float,
        dz_vv_lower: float,
    ) -> tuple[float, float, float]:
        """Calculate volumes of elliptical vacuum vessel segments

        Parameters
        ----------
        rmajor :

        rminor :

        triang :

        r_shld_inboard_inner :

        r_shld_outboard_outer :

        dz_vv_half :

        dr_vv_inboard :

        dr_vv_outboard :

        dz_vv_upper :

        dz_vv_lower :

        """
        return _elliptical_vessel_volumes(
            (rmajor, rminor, triang),
            r_shld_inboard_inner,
            r_shld_outboard_outer,
            dz_vv_half,
            dr_vv_inboard,
            dr_vv_outboard,
            (dz_vv_upper, dz_vv_lower),
        )

    def output(self):
        """Output shield areas and volumes to log."""
        po.oheadr(self.outfile, "Vacuum Vessel Areas and Volumes")

        po.ovarre(
            self.outfile,
            "Volume of inboard vacuum vessel (m^3)",
            "(vol_vv_inboard)",
            self.data.blanket.vol_vv_inboard,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Volume of outboard vacuum vessel (m^3)",
            "(vol_vv_outboard)",
            self.data.blanket.vol_vv_outboard,
            "OP ",
        )
        po.ovarre(
            self.outfile,
            "Total volume of vacuum vessel (m^3)",
            "(vol_vv)",
            self.data.fwbs.vol_vv,
            "OP ",
        )
