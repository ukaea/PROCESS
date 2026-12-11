"""Unit tests for fusion_reactions.py."""

from typing import Any, NamedTuple

import numpy as np
import pytest

from process.core import constants
from process.models.physics import fusion_reactions as reactions


class SetFusionPowersParam(NamedTuple):
    f_p_alpha_plasma_deposited: Any = None

    f_p_alpha_electrons: Any = None

    f_p_alpha_ions: Any = None

    p_beam_alpha_mw: Any = None

    pden_non_alpha_charged_mw: Any = None

    vol_plasma: Any = None

    pden_plasma_alpha_vol_avg_mw: Any = None

    pden_plasma_neutron_vol_avg_mw: Any = None

    expected_alpha_power_density: Any = None

    expected_neutron_power_density: Any = None

    expected_alpha_power_total: Any = None

    expected_neutron_power_total: Any = None

    expected_non_alpha_charged_power: Any = None

    expected_alpha_power_electron_density: Any = None

    expected_alpha_power_ion_density: Any = None

    expected_charged_particle_power: Any = None

    expected_fusion_power: Any = None

    expected_alpha_heating_electrons: Any = None

    expected_alpha_heating_ions: Any = None


@pytest.mark.parametrize(
    "setfusionpowersparam",
    [
        SetFusionPowersParam(
            f_p_alpha_plasma_deposited=0.95,
            f_p_alpha_electrons=0.68,
            f_p_alpha_ions=0.32,
            p_beam_alpha_mw=0,
            pden_non_alpha_charged_mw=0.00066,
            vol_plasma=2426.25,
            pden_plasma_alpha_vol_avg_mw=0.163,
            pden_plasma_neutron_vol_avg_mw=0.654,
            expected_alpha_power_density=0.163,
            expected_neutron_power_density=0.654,
            expected_alpha_power_total=395.47875,
            expected_neutron_power_total=1586.7675,
            expected_non_alpha_charged_power=1.601325,
            expected_alpha_power_ion_density=0.049552,
            expected_alpha_power_electron_density=0.105298,
            expected_charged_particle_power=397.080075,
            expected_fusion_power=1983.847575,
            expected_alpha_heating_electrons=395.47875 * 0.95 * 0.68,
            expected_alpha_heating_ions=395.47875 * 0.95 * 0.32,
        ),
        SetFusionPowersParam(
            f_p_alpha_plasma_deposited=0.95,
            f_p_alpha_electrons=0.68,
            f_p_alpha_ions=0.32,
            p_beam_alpha_mw=100.5,
            pden_non_alpha_charged_mw=0.00066,
            vol_plasma=2426.25,
            pden_plasma_alpha_vol_avg_mw=0.163,
            pden_plasma_neutron_vol_avg_mw=0.654,
            expected_alpha_power_density=0.20442195,
            expected_neutron_power_density=0.8183263050336705,
            expected_alpha_power_total=495.97875,
            expected_neutron_power_total=1985.464197587943,
            expected_non_alpha_charged_power=1.601325,
            expected_alpha_power_ion_density=0.062144272,
            expected_alpha_power_electron_density=0.132056578,
            expected_alpha_heating_electrons=495.97875 * 0.95 * 0.68,
            expected_alpha_heating_ions=495.97875 * 0.95 * 0.32,
            expected_charged_particle_power=497.580075,
            expected_fusion_power=2483.04427258794345,
        ),
    ],
)
def test_set_fusion_powers(setfusionpowersparam):
    """
    Automatically generated Unit Test for set_fusion_powers().

    This test was generated using data from baseline_2018_IN.DAT
    (no longer exists in the PROCESS repository).

    :param setfusionpowersparam: the data used to mock and assert in this test.
    :type setfusionpowersparam: setfusionpowersparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """

    (
        pden_neutron_total_vol_avg_mw,
        _p_plasma_alpha_mw,
        p_alpha_total_mw,
        _p_plasma_neutron_mw,
        p_neutron_total_mw,
        p_non_alpha_charged_mw,
        pden_alpha_total_vol_avg_mw,
        f_pden_alpha_electron_mw,
        f_pden_alpha_ions_mw,
        p_charged_particle_mw,
        p_fusion_total_mw,
        p_alpha_heating_electrons_mw,
        p_alpha_heating_ions_mw,
    ) = reactions.set_fusion_powers(
        f_p_alpha_electrons=setfusionpowersparam.f_p_alpha_electrons,
        f_p_alpha_ions=setfusionpowersparam.f_p_alpha_ions,
        p_beam_alpha_mw=setfusionpowersparam.p_beam_alpha_mw,
        pden_non_alpha_charged_mw=setfusionpowersparam.pden_non_alpha_charged_mw,
        pden_plasma_neutron_vol_avg_mw=setfusionpowersparam.pden_plasma_neutron_vol_avg_mw,
        vol_plasma=setfusionpowersparam.vol_plasma,
        pden_plasma_alpha_vol_avg_mw=setfusionpowersparam.pden_plasma_alpha_vol_avg_mw,
        f_p_alpha_plasma_deposited=setfusionpowersparam.f_p_alpha_plasma_deposited,
    )

    assert pden_alpha_total_vol_avg_mw == pytest.approx(
        setfusionpowersparam.expected_alpha_power_density
    )
    assert pden_neutron_total_vol_avg_mw == pytest.approx(
        setfusionpowersparam.expected_neutron_power_density
    )
    assert p_alpha_total_mw == pytest.approx(
        setfusionpowersparam.expected_alpha_power_total
    )
    assert p_neutron_total_mw == pytest.approx(
        setfusionpowersparam.expected_neutron_power_total
    )
    assert p_non_alpha_charged_mw == pytest.approx(
        setfusionpowersparam.expected_non_alpha_charged_power
    )
    assert f_pden_alpha_electron_mw == pytest.approx(
        setfusionpowersparam.expected_alpha_power_electron_density
    )
    assert f_pden_alpha_ions_mw == pytest.approx(
        setfusionpowersparam.expected_alpha_power_ion_density
    )
    assert p_charged_particle_mw == pytest.approx(
        setfusionpowersparam.expected_charged_particle_power
    )
    assert p_fusion_total_mw == pytest.approx(setfusionpowersparam.expected_fusion_power)
    assert p_alpha_heating_electrons_mw == pytest.approx(
        setfusionpowersparam.expected_alpha_heating_electrons
    )
    assert p_alpha_heating_ions_mw == pytest.approx(
        setfusionpowersparam.expected_alpha_heating_ions
    )


@pytest.mark.parametrize(
    ("t", "reaction", "expected_bosch_hale"),
    [
        (55.73, reactions.REACTION_CONSTANTS_DT, 8.832857074192583e-22),
        (55.73, reactions.REACTION_CONSTANTS_DHE3, 7.067916724597656e-23),
        (55.73, reactions.REACTION_CONSTANTS_DD1, 1.3127277533210717e-23),
        (55.73, reactions.REACTION_CONSTANTS_DD2, 1.1329338540436287e-23),
    ],
    ids=["DT", "DHE3", "DD1", "DD2"],
)
def test_bosch_hale(t, reaction, expected_bosch_hale):
    """
    Unit test for the bosch_hale function.

    :param t: input Maxwellian density-weighted ion temperature
    :type t: float
    :param reaction: input flag for fusion reaction to use
    :type reaction: int
    :param expected_bosch_hale: expected return value from the bosch_hale function
    :type expected_bosch_hale: float
    """
    bosch_hale = reactions.bosch_hale_reactivity(
        np.array([t]), reactions.BoschHaleConstants(**reaction)
    )

    assert bosch_hale == pytest.approx(expected_bosch_hale, abs=1e-23)


def test_beam_fusion():
    beta_beam, nd_beam_ions_out, p_beam_alpha_mw = reactions.beam_fusion(
        1.0,
        1.5,
        5.367727,
        130,
        7.8e19,
        6.6e19,
        17.8,
        1000.0,
        0.5,
        0.5,
        1e-06,
        13.5,
        1888.0,
        0.425,
    )

    assert beta_beam == pytest.approx(0.0026264022466211366)
    assert nd_beam_ions_out == pytest.approx(4.2133504058678246e17)
    assert p_beam_alpha_mw == pytest.approx(9.271206216041564)


def test_beam_slowing_down_state():
    beam_state = reactions.beam_slowing_down_state(
        1000.0, 276.7, 415.0, 1.42, 1e-06, 130, 1888.0
    )

    assert beam_state.deuterium_beam_density == pytest.approx(4.1968331737565126e17)
    assert beam_state.tritium_beam_density == pytest.approx(316553077182.4059, rel=1e-6)
    assert beam_state.deuterium_critical_energy_speed == pytest.approx(
        5.1495e6, rel=1e-4
    )
    assert beam_state.tritium_critical_energy_speed == pytest.approx(5.1534e6, rel=1e-4)
    assert beam_state.nd_beam_hot == pytest.approx(4.1968331737565126e17)
    assert beam_state.e_beam_deposited_kev == pytest.approx(445.05787301616635)


def test__fast_ion_pressure_integral():
    pressure_integral = reactions.fast_ion_pressure_integral(1000.0, 276.7)

    assert pressure_integral == pytest.approx(1.1061397270783706)


def test_beam_target_reaction_rate():
    reaction_rate = reactions.beam_target_reaction_rate(
        nd_beam_ion=3.16e11, nd_target_ion=3.3e19, sigv_beam=7.5e-22, vol_plasma=1888.0
    )

    assert reaction_rate == pytest.approx(1.4766048e13)


def test_alpha_power_beam():
    beam_target_rate = 1.0e13  # s^-1
    result = reactions.alpha_power_beam(beam_target_rate)
    expected = beam_target_rate * constants.DT_ALPHA_ENERGY / 1.0e6

    assert result == pytest.approx(expected)


def test_beam_reaction_rate_coefficient():
    beam_reaction_rate = reactions.beam_reaction_rate_coefficient(
        3.01550071597, 5140000.0, 1000.0
    )

    assert beam_reaction_rate == pytest.approx(7.465047902975452e-22)


def test_fusion_yield_densities_iadd():
    density_a = reactions.FusionYieldDensities(
        pden_plasma_alpha_vol_avg_mw=1.0,
        pden_non_alpha_charged_vol_avg_mw=2.0,
        pden_neutron_vol_avg_mw=3.0,
        fusden_vol_avg=4.0,
        fusden_plasma_alpha_vol_avg=5.0,
        fusden_plasma_protons_vol_avg=6.0,
    )
    density_b = reactions.FusionYieldDensities(
        pden_plasma_alpha_vol_avg_mw=0.1,
        pden_non_alpha_charged_vol_avg_mw=0.2,
        pden_neutron_vol_avg_mw=0.3,
        fusden_vol_avg=0.4,
        fusden_plasma_alpha_vol_avg=0.5,
        fusden_plasma_protons_vol_avg=0.6,
    )

    density_a += density_b

    assert density_a.pden_plasma_alpha_vol_avg_mw == pytest.approx(1.1)
    assert density_a.pden_non_alpha_charged_vol_avg_mw == pytest.approx(2.2)
    assert density_a.pden_neutron_vol_avg_mw == pytest.approx(3.3)
    assert density_a.fusden_vol_avg == pytest.approx(4.4)
    assert density_a.fusden_plasma_alpha_vol_avg == pytest.approx(5.5)
    assert density_a.fusden_plasma_protons_vol_avg == pytest.approx(6.6)


def test_fusion_yield_densities_iadd_type_error():
    density_a = reactions.FusionYieldDensities()

    with pytest.raises(TypeError):
        density_a += 1.0
