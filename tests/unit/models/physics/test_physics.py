"""Unit tests for physics.f90."""

from typing import Any, NamedTuple

import numpy as np
import pytest

from process.core import constants
from process.core.exceptions import ProcessValueError
from process.data_structure.physics_variables import (
    ConfinementRadiationLossModel,
    ConfinementTimeModel,
    PlasmaIgnitionModel,
)
from process.models.physics.impurity_radiation import initialise_imprad
from process.models.physics.physics import (
    DetailedPhysics,
    Physics,
    PlasmaBeta,
    PlasmaInductance,
    _calculate_electron_ion_equilibration_time,
    _calculate_total_electron_heating_power,
    _calculate_total_ion_heating_power,
    calculate_cylindrical_safety_factor,
    calculate_total_ion_electron_equilibration_power_density,
    ps_fraction_scene,
    res_diff_time,
    rether,
)


@pytest.fixture
def physics(process_models):
    """Fixture to get the Physics instance from process_models.

    :returns: initialised Physics object
    :rtype: process.physics.Physics
    """
    return process_models.physics


def test_calculate_poloidal_beta():
    """Test calculate_poloidal_beta()"""
    beta_poloidal = PlasmaBeta.calculate_poloidal_beta(5.347, 0.852, 0.0307)
    assert beta_poloidal == pytest.approx(1.209, abs=0.001)


def test_res_diff_time():
    """Test res_diff_time()"""
    t_plasma_res_diffusion = res_diff_time(9.137, 2.909e-9, 1.65)
    assert t_plasma_res_diffusion == pytest.approx(4784.3, abs=0.1)


def test_diamagnetic_fraction_hender(physics):
    """Test diamagnetic_fraction_hender()."""
    beta = 0.14
    diacf = physics.dia_current.diamagnetic_fraction_hender(beta)
    assert diacf == pytest.approx(0.05, abs=0.0001)


def test_diamagnetic_fraction_scene(physics):
    """Test diamagnetic_fraction_scene."""
    beta = 0.15
    q95 = 3.0
    q0 = 1.0
    diacf = physics.dia_current.diamagnetic_fraction_scene(beta, q95, q0)
    assert diacf == pytest.approx(0.0460, abs=0.0001)


def test_ps_fraction_scene():
    """Test ps_fraction_scene."""
    beta = 0.15
    pscf = ps_fraction_scene(beta)
    assert pscf == pytest.approx(-0.0135, abs=0.0001)


def test_calculate_total_plasma_heating_power():
    """Test calculate_total_plasma_heating_power()."""
    p_plasma_heating_total_mw = Physics.calculate_total_plasma_heating_power(
        f_p_alpha_plasma_deposited=0.25,
        p_alpha_total_mw=40.0,
        p_non_alpha_charged_mw=3.0,
        p_plasma_ohmic_mw=5.0,
        p_hcd_injected_total_mw=7.0,
    )

    assert p_plasma_heating_total_mw == pytest.approx(25.0)


@pytest.mark.parametrize(
    ("equilibration_power", "expected_ions", "expected_electrons"),
    [(4.0, 8.6, 20.4), (-4.0, 0.6, 20.4), (-10.0, -5.4, 20.4)],
)
def test_calculate_ion_and_electron_heating_power(
    equilibration_power, expected_ions, expected_electrons
):
    ions = _calculate_total_ion_heating_power(2.0, 0.6, 2.0, equilibration_power)
    electrons = _calculate_total_electron_heating_power(8.0, 2.4, 5.0, 5.0)
    assert ions == pytest.approx(expected_ions)
    assert electrons == pytest.approx(expected_electrons)
    assert ions + electrons == pytest.approx(
        Physics.calculate_total_plasma_heating_power(0.25, 40.0, 3.0, 5.0, 7.0)
        + equilibration_power
    )


class BootstrapFractionIter89Param(NamedTuple):
    aspect: Any = None

    beta: Any = None

    b_plasma_toroidal_on_axis: Any = None

    plasma_current: Any = None

    q95: Any = None

    q0: Any = None

    rmajor: Any = None

    vol_plasma: Any = None

    expected_bootipf: Any = None


@pytest.mark.parametrize(
    "bootstrapfractioniter89param",
    [
        BootstrapFractionIter89Param(
            aspect=3,
            beta=0.030000000000000006,
            b_plasma_toroidal_on_axis=5.7802910787445487,
            plasma_current=18398455.678867526,
            q95=3.5,
            q0=1,
            rmajor=8,
            vol_plasma=1888.1711539956691,
            expected_bootipf=0.30255906256775245,
        )
    ],
)
def test_bootstrap_fraction_iter89(bootstrapfractioniter89param, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_iter89.

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param bootstrapfractioniter89param: the data used to mock and assert in this test.
    :type bootstrapfractioniter89param: bootstrapfractioniter89param

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """

    f_c_plasma_bootstrap = physics.plasma_bootstrap_current.bootstrap_fraction_iter89(
        aspect=bootstrapfractioniter89param.aspect,
        beta=bootstrapfractioniter89param.beta,
        b_plasma_toroidal_on_axis=bootstrapfractioniter89param.b_plasma_toroidal_on_axis,
        plasma_current=bootstrapfractioniter89param.plasma_current,
        q95=bootstrapfractioniter89param.q95,
        q0=bootstrapfractioniter89param.q0,
        rmajor=bootstrapfractioniter89param.rmajor,
        vol_plasma=bootstrapfractioniter89param.vol_plasma,
    )

    assert f_c_plasma_bootstrap == pytest.approx(
        bootstrapfractioniter89param.expected_bootipf
    )


class BootstrapFractionNevinsParam(NamedTuple):
    temp_plasma_electron_on_axis_kev: Any = None

    nd_plasma_electron_on_axis: Any = None

    alphan: Any = None

    beta_toroidal: Any = None

    b_plasma_toroidal_on_axis: Any = None

    nd_plasma_electrons_vol_avg: Any = None

    plasma_current: Any = None

    q0: Any = None

    q95: Any = None

    alphat: Any = None

    rmajor: Any = None

    rminor: Any = None

    te: Any = None

    zeff: Any = None

    expected_fibs: Any = None


@pytest.mark.parametrize(
    "bootstrapfractionnevinsparam",
    [
        BootstrapFractionNevinsParam(
            temp_plasma_electron_on_axis_kev=24.402321098330372,
            nd_plasma_electron_on_axis=8.515060981068918e19,
            alphan=1.0,
            beta_toroidal=0.03,
            b_plasma_toroidal_on_axis=5.7,
            nd_plasma_electrons_vol_avg=18398455.678867526,
            plasma_current=18398455.678867526,
            q0=1,
            q95=3.5,
            alphat=1.45,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.626131115905864,
            zeff=2.0913454745,
            expected_fibs=889246320135.0845,
        )
    ],
)
def test_bootstrap_fraction_nevins(bootstrapfractionnevinsparam, monkeypatch, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_nevins.

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param bootstrapfractionnevinsparam: the data used to mock and assert in this test.
    :type bootstrapfractionnevinsparam: bootstrapfractionnevinsparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """

    monkeypatch.setattr(
        physics.data.physics,
        "temp_plasma_electron_on_axis_kev",
        bootstrapfractionnevinsparam.temp_plasma_electron_on_axis_kev,
    )

    monkeypatch.setattr(
        physics.data.physics,
        "nd_plasma_electron_on_axis",
        bootstrapfractionnevinsparam.nd_plasma_electron_on_axis,
    )

    fibs = physics.plasma_bootstrap_current.bootstrap_fraction_nevins(
        alphan=bootstrapfractionnevinsparam.alphan,
        alphat=bootstrapfractionnevinsparam.alphat,
        beta_toroidal=bootstrapfractionnevinsparam.beta_toroidal,
        b_plasma_toroidal_on_axis=bootstrapfractionnevinsparam.b_plasma_toroidal_on_axis,
        nd_plasma_electrons_vol_avg=bootstrapfractionnevinsparam.nd_plasma_electrons_vol_avg,
        plasma_current=bootstrapfractionnevinsparam.plasma_current,
        q0=bootstrapfractionnevinsparam.q0,
        q95=bootstrapfractionnevinsparam.q95,
        rmajor=bootstrapfractionnevinsparam.rmajor,
        rminor=bootstrapfractionnevinsparam.rminor,
        te=bootstrapfractionnevinsparam.te,
        zeff=bootstrapfractionnevinsparam.zeff,
    )

    assert fibs == pytest.approx(bootstrapfractionnevinsparam.expected_fibs)


class BootstrapFractionWilsonParam(NamedTuple):
    alphaj: Any = None

    alphap: Any = None

    alphat: Any = None

    betpth: Any = None

    q0: Any = None

    q95: Any = None

    rmajor: Any = None

    rminor: Any = None

    expected_bfw: Any = None


@pytest.mark.parametrize(
    "bootstrapfractionwilsonparam",
    [
        BootstrapFractionWilsonParam(
            alphaj=1.9008029008029004,
            alphap=2.4500000000000002,
            alphat=1.45,
            betpth=1.0874279209664601,
            q0=1,
            q95=3.5,
            rmajor=8,
            rminor=2.6666666666666665,
            expected_bfw=0.42321339288758714,
        ),
        BootstrapFractionWilsonParam(
            alphaj=1.9008029008029004,
            alphap=2.4500000000000002,
            alphat=1.45,
            betpth=0.99075943086768326,
            q0=1,
            q95=3.5,
            rmajor=8,
            rminor=2.6666666666666665,
            expected_bfw=0.38559122143951252,
        ),
    ],
)
def test_bootstrap_fraction_wilson(bootstrapfractionwilsonparam, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_wilson.

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param bootstrapfractionwilsonparam: the data used to mock and assert in this test.
    :type bootstrapfractionwilsonparam: bootstrapfractionwilsonparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """

    bfw = physics.plasma_bootstrap_current.bootstrap_fraction_wilson(
        alphaj=bootstrapfractionwilsonparam.alphaj,
        alphap=bootstrapfractionwilsonparam.alphap,
        alphat=bootstrapfractionwilsonparam.alphat,
        betpth=bootstrapfractionwilsonparam.betpth,
        q0=bootstrapfractionwilsonparam.q0,
        q95=bootstrapfractionwilsonparam.q95,
        rmajor=bootstrapfractionwilsonparam.rmajor,
        rminor=bootstrapfractionwilsonparam.rminor,
    )

    assert bfw == pytest.approx(bootstrapfractionwilsonparam.expected_bfw)


class BootstrapFractionSauterParam(NamedTuple):
    nd_plasma_ions_total_vol_avg: Any = None

    rminor: Any = None

    temp_plasma_separatrix_electron_kev: Any = None

    temp_plasma_ion_vol_avg_kev: Any = None

    triang: Any = None

    q0: Any = None

    m_ions_total_amu: Any = None

    n_charge_plasma_effective_vol_avg: Any = None

    radius_plasma_pedestal_density_norm: Any = None

    b_plasma_toroidal_on_axis: Any = None

    plasma_current: Any = None

    a_plasma_poloidal: Any = None

    f_plasma_fuel_helium3: Any = None

    temp_plasma_pedestal_electron_kev: Any = None

    nd_plasma_electrons_vol_avg: Any = None

    temp_plasma_electron_vol_avg_kev: Any = None

    rmajor: Any = None

    q95: Any = None

    nd_plasma_separatrix_electron: Any = None

    temp_plasma_electron_on_axis_kev: Any = None

    nd_plasma_pedestal_electron: Any = None

    tbeta: Any = None

    nd_plasma_electron_on_axis: Any = None

    alphan: Any = None

    radius_plasma_pedestal_temp_norm: Any = None

    alphat: Any = None

    expected_bfs: Any = None

    n_plasma_profile_elements: int = None


@pytest.mark.parametrize(
    "bootstrapfractionsauterparam",
    [
        BootstrapFractionSauterParam(
            nd_plasma_ions_total_vol_avg=7.1297522422781575e19,
            rminor=2.6666666666666665,
            temp_plasma_separatrix_electron_kev=0.10000000000000001,
            temp_plasma_ion_vol_avg_kev=12.570861186498382,
            triang=0.5,
            q0=1,
            m_ions_total_amu=2.5,
            n_charge_plasma_effective_vol_avg=2.5211399464385624,
            radius_plasma_pedestal_density_norm=0.9400000000000001,
            b_plasma_toroidal_on_axis=5.326133750416047,
            plasma_current=16528278.760008096,
            a_plasma_poloidal=38.39822223637151,
            f_plasma_fuel_helium3=0,
            temp_plasma_pedestal_electron_kev=5.5,
            nd_plasma_electrons_vol_avg=8.016748468651018e19,
            temp_plasma_electron_vol_avg_kev=12.570861186498382,
            rmajor=8,
            q95=3.5,
            nd_plasma_separatrix_electron=3.6992211545476006e19,
            temp_plasma_electron_on_axis_kev=25.986118047669795,
            nd_plasma_pedestal_electron=6.2886759627309195e19,
            tbeta=2,
            nd_plasma_electron_on_axis=1.054474759840606e20,
            alphan=1,
            radius_plasma_pedestal_temp_norm=0.9400000000000001,
            alphat=1.45,
            n_plasma_profile_elements=501,
            expected_bfs=0.3790845895596959,
        )
    ],
)
def test_bootstrap_fraction_sauter(bootstrapfractionsauterparam, monkeypatch, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_sauter.

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param bootstrapfractionsauterparam: data used to mock and assert in this test.
    :type bootstrapfractionsauterparam: bootstrapfractionsauterparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """

    for field in [
        "nd_plasma_ions_total_vol_avg",
        "rminor",
        "temp_plasma_separatrix_electron_kev",
        "temp_plasma_ion_vol_avg_kev",
        "triang",
        "q0",
        "m_ions_total_amu",
        "n_charge_plasma_effective_vol_avg",
        "radius_plasma_pedestal_density_norm",
        "b_plasma_toroidal_on_axis",
        "plasma_current",
        "a_plasma_poloidal",
        "f_plasma_fuel_helium3",
        "temp_plasma_pedestal_electron_kev",
        "nd_plasma_electrons_vol_avg",
        "temp_plasma_electron_vol_avg_kev",
        "rmajor",
        "q95",
        "nd_plasma_separatrix_electron",
        "temp_plasma_electron_on_axis_kev",
        "nd_plasma_pedestal_electron",
        "tbeta",
        "nd_plasma_electron_on_axis",
        "alphan",
        "radius_plasma_pedestal_temp_norm",
        "alphat",
        "n_plasma_profile_elements",
    ]:
        monkeypatch.setattr(
            physics.data.physics, field, getattr(bootstrapfractionsauterparam, field)
        )

    physics.plasma_profile.run()
    sauter = physics.plasma_bootstrap_current.sauter_bootstrap
    sauter_result = sauter.bootstrap_fraction_sauter(
        a_plasma_poloidal=physics.data.physics.a_plasma_poloidal,
        rminor=physics.data.physics.rminor,
        rmajor=physics.data.physics.rmajor,
        triang=physics.data.physics.triang,
        n_charge_plasma_effective_vol_avg=(
            physics.data.physics.n_charge_plasma_effective_vol_avg
        ),
        nd_plasma_electron_profile=physics.plasma_profile.neprofile.profile_y,
        roa=physics.plasma_profile.neprofile.profile_x,
        temp_plasma_electron_profile_kev=(physics.plasma_profile.teprofile.profile_y),
        temp_plasma_ion_profile_kev=physics.plasma_profile.tiprofile.profile_y,
        nd_plasma_ions_total_vol_avg=(physics.data.physics.nd_plasma_ions_total_vol_avg),
        nd_plasma_electrons_vol_avg=(physics.data.physics.nd_plasma_electrons_vol_avg),
        q0=physics.data.physics.q0,
        q95=physics.data.physics.q95,
        m_ions_total_amu=physics.data.physics.m_ions_total_amu,
        f_plasma_fuel_helium3=physics.data.physics.f_plasma_fuel_helium3,
        b_plasma_toroidal_on_axis=(physics.data.physics.b_plasma_toroidal_on_axis),
        plasma_current=physics.data.physics.plasma_current,
    )

    assert sauter_result.f_cur_plasma_bootstrap == pytest.approx(
        bootstrapfractionsauterparam.expected_bfs
    )
    assert sauter_result.j_bootstrap.shape == (499,)
    for coefficient in (
        sauter_result.l31_coefficient,
        sauter_result.l32_coefficient,
        sauter_result.l34_coefficient,
        sauter_result.alpha,
        sauter_result.alpha_0,
    ):
        assert coefficient.shape == sauter_result.j_bootstrap.shape

    bootstrap = physics.plasma_bootstrap_current
    for method in (
        "bootstrap_fraction_iter89",
        "bootstrap_fraction_nevins",
        "bootstrap_fraction_wilson",
        "bootstrap_fraction_sakai",
        "bootstrap_fraction_aries",
        "bootstrap_fraction_andrade",
        "bootstrap_fraction_hoang",
        "bootstrap_fraction_wong",
        "bootstrap_fraction_gi_I",
        "bootstrap_fraction_gi_II",
        "bootstrap_fraction_sugiyama_l_mode",
        "bootstrap_fraction_sugiyama_h_mode",
    ):
        monkeypatch.setattr(bootstrap, method, lambda **_kwargs: 0.0)
    monkeypatch.setattr(physics.data.current_drive, "cboot", 1.5)
    monkeypatch.setattr(physics.data.physics, "i_bootstrap_current", 4)

    bootstrap.run()

    assert physics.data.current_drive.f_c_plasma_bootstrap_sauter == pytest.approx(
        1.5 * bootstrapfractionsauterparam.expected_bfs
    )
    assert physics.data.current_drive.f_c_plasma_bootstrap == pytest.approx(
        1.5 * bootstrapfractionsauterparam.expected_bfs
    )
    np.testing.assert_array_equal(
        physics.data.physics.j_plasma_bootstrap_sauter_profile, sauter_result.j_bootstrap
    )

    full_r_area = (
        np.sqrt(physics.data.physics.a_plasma_poloidal / np.pi)
        * physics.plasma_profile.neprofile.profile_x
    )
    annulus_areas = 2 * np.pi * full_r_area[1:-1] * np.diff(full_r_area)[1:]
    assert physics.data.current_drive.f_c_plasma_bootstrap == pytest.approx(
        1.5
        * np.sum(annulus_areas * sauter_result.j_bootstrap)
        / physics.data.physics.plasma_current
    )


def test_sauter_collisionalities_match_paper(physics):
    sauter = physics.plasma_bootstrap_current.sauter_bootstrap
    radial_elements = np.array([2, 3])
    ne = np.array([10.0, 10.0, 4.0, 2.0]) * 1.0e19
    ni = np.array([10.0, 10.0, 3.0, 1.0]) * 1.0e19
    tempe = np.array([10.0, 10.0, 2.0, 1.0])
    tempi = np.array([10.0, 10.0, 3.0, 1.0])
    zeff = np.array([2.0, 2.0, 3.0, 2.0])
    zmain = np.array([1.0, 1.0, 1.5, 1.0])
    inverse_q = np.array([0.5, 0.5, 0.25, 0.2])
    sqrt_inverse_aspect = np.sqrt(np.array([0.1, 0.1, 0.2, 0.3]))
    selected = radial_elements - 1
    ne_si = ne[selected]
    ni_si = ni[selected]
    te_ev = tempe[selected] * 1.0e3
    ti_ev = tempi[selected] * 1.0e3
    log_e = 31.3 - np.log(np.sqrt(ne_si) / te_ev)
    log_i = 30.0 - np.log(zmain[selected] ** 3 * np.sqrt(ni_si) / ti_ev**1.5)
    denominator = inverse_q[selected] * sqrt_inverse_aspect[selected] ** 3

    electron = sauter._electron_collisionality_sauter(
        radial_elements, 6.0, zeff, inverse_q, sqrt_inverse_aspect, tempe, ne
    )
    np.testing.assert_allclose(
        electron,
        6.921e-18 * 6.0 * ne_si * zeff[selected] * log_e / te_ev**2 / denominator,
    )
    ion = sauter._ion_collisionality_sauter(
        radial_elements, 6.0, inverse_q, sqrt_inverse_aspect, tempi, zmain, ni
    )
    np.testing.assert_allclose(
        ion,
        4.90e-18 * 6.0 * ni_si * zmain[selected] ** 4 * log_i / ti_ev**2 / denominator,
    )
    assert electron[0] == pytest.approx(0.0918402476)
    assert ion[0] == pytest.approx(0.0386566936)


@pytest.mark.parametrize("zeff", [1.0, 2.5])
def test_sauter_uses_effective_charge_for_electron_collisionality(physics, zeff):
    sauter = physics.plasma_bootstrap_current.sauter_bootstrap
    roa = np.linspace(0.0, 1.0, 5)
    ne = np.full(5, 1.0e20)
    te = np.full(5, 10)
    result = sauter.bootstrap_fraction_sauter(
        a_plasma_poloidal=np.pi,
        rminor=1.0,
        rmajor=6.0,
        triang=0.0,
        n_charge_plasma_effective_vol_avg=zeff,
        nd_plasma_electron_profile=ne,
        roa=roa,
        temp_plasma_electron_profile_kev=te,
        temp_plasma_ion_profile_kev=te,
        nd_plasma_ions_total_vol_avg=0.8e20,
        nd_plasma_electrons_vol_avg=1e20,
        q0=1.0,
        q95=3.0,
        m_ions_total_amu=2.5,
        f_plasma_fuel_helium3=0.25,
        b_plasma_toroidal_on_axis=5.0,
        plasma_current=1e7,
    )
    q = 1.0 + 2.0 * roa[1:-1] ** 2
    epsilon = roa[1:-1] / 6.0
    log_lambda = 31.3 - np.log(np.sqrt(1e20) / 1e4)
    expected = 6.921e-18 * q * 6.0 * 1e20 * zeff * log_lambda / (1e4**2 * epsilon**1.5)
    np.testing.assert_allclose(result.normalised_electron_collisionality, expected)


@pytest.mark.parametrize("species", ["electron", "ion"])
@pytest.mark.parametrize("bad_input", ["density", "inverse_q", "aspect"])
def test_sauter_collisionality_rejects_invalid_inputs(physics, species, bad_input):
    sauter = physics.plasma_bootstrap_current.sauter_bootstrap
    density = np.full(3, 1.0e20)
    inverse_q = np.array([0.5, 0.5, 0.5])
    sqrt_inverse_aspect = np.sqrt(np.array([0.1, 0.1, 0.1]))
    if bad_input == "density":
        density[1] = 0.0
    elif bad_input == "inverse_q":
        inverse_q[1] = 0.0
    else:
        sqrt_inverse_aspect[1] = np.nan

    if species == "electron":
        method = sauter._electron_collisionality_sauter
        args = (
            np.array([2]),
            6.0,
            np.ones(3),
            inverse_q,
            sqrt_inverse_aspect,
            np.full(3, 10.0),
            density,
        )
    else:
        method = sauter._ion_collisionality_sauter
        args = (
            np.array([2]),
            6.0,
            inverse_q,
            sqrt_inverse_aspect,
            np.full(3, 10.0),
            np.ones(3),
            density,
        )
    with pytest.raises(ProcessValueError, match="positive and finite"):
        method(*args)


def test_sauter_density_floor_preserves_results(physics):
    sauter = physics.plasma_bootstrap_current.sauter_bootstrap
    kwargs = {
        "a_plasma_poloidal": np.pi,
        "rminor": 1.0,
        "rmajor": 6.0,
        "triang": 0.0,
        "n_charge_plasma_effective_vol_avg": 2.0,
        "nd_plasma_electron_profile": np.array([5e19, 3e19, 2e13, 0.0, 0.0]),
        "roa": np.linspace(0.0, 1.0, 5),
        "temp_plasma_electron_profile_kev": np.array([10.0, 9.0, 7.0, 4.0, 1.0]),
        "temp_plasma_ion_profile_kev": np.array([9.0, 8.0, 6.0, 3.0, 1.0]),
        "nd_plasma_ions_total_vol_avg": 0.9e20,
        "nd_plasma_electrons_vol_avg": 1e20,
        "q0": 1.0,
        "q95": 3.0,
        "m_ions_total_amu": 2.5,
        "f_plasma_fuel_helium3": 0.0,
        "b_plasma_toroidal_on_axis": 5.0,
        "plasma_current": 1e7,
    }
    result = sauter.bootstrap_fraction_sauter(**kwargs)
    floored = sauter.bootstrap_fraction_sauter(**{
        **kwargs,
        "nd_plasma_electron_profile": np.array([5e19, 3e19, 2e13, 1e13, 1e13]),
    })
    np.testing.assert_allclose(result.j_bootstrap, floored.j_bootstrap, rtol=1e-12)
    assert np.all(np.isfinite(result.j_bootstrap))
    np.testing.assert_allclose(
        result.normalised_electron_collisionality,
        [0.0731597718912268, 5.250537669650822e-8, 6.146669829940684e-8],
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        result.normalised_ion_collisionality,
        [0.03463225217746871, 2.5471044247292564e-8, 3.8303394980871553e-8],
        rtol=1e-12,
    )


@pytest.mark.parametrize("kappa", [1.0, 1.8, 3.0])
@pytest.mark.parametrize(("q0", "q95"), [(1.0, 3.0), (1.0, 20.0), (1e4, 2e4)])
@pytest.mark.parametrize("rmajor", [3.0, 6.0])
def test_sauter_elliptical_surfaces(physics, kappa, q0, q95, rmajor):
    sauter = physics.plasma_bootstrap_current.sauter_bootstrap
    roa = np.linspace(0.0, 1.0, 21)
    kwargs = {
        "a_plasma_poloidal": kappa * np.pi * 2.0**2,
        "rminor": 2.0,
        "rmajor": rmajor,
        "triang": 0.0,
        "n_charge_plasma_effective_vol_avg": 2.0,
        "nd_plasma_electron_profile": 1e20 * (1.0 - 0.5 * roa**2),
        "roa": roa,
        "temp_plasma_electron_profile_kev": 10.0 - 7.0 * roa**2,
        "temp_plasma_ion_profile_kev": 9.0 - 6.0 * roa**2,
        "nd_plasma_ions_total_vol_avg": 0.9e20,
        "nd_plasma_electrons_vol_avg": 1e20,
        "q0": q0,
        "q95": q95,
        "m_ions_total_amu": 2.5,
        "f_plasma_fuel_helium3": 0.0,
        "b_plasma_toroidal_on_axis": 5.0,
        "plasma_current": 1e7,
    }
    result = sauter.bootstrap_fraction_sauter(**kwargs)

    rho = np.sqrt(kwargs["a_plasma_poloidal"] / np.pi) * roa
    annulus_areas = 2.0 * np.pi * rho[1:-1] * np.diff(rho)[1:]
    assert result.f_cur_plasma_bootstrap == pytest.approx(
        np.sum(annulus_areas * result.j_bootstrap) / kwargs["plasma_current"]
    )

    theta = 2 * np.pi * np.arange(4096) / 4096
    r = (kwargs["rminor"] * roa[1:-1])[:, np.newaxis]
    major_radius = kwargs["rmajor"] + r * np.cos(theta)
    q = (kwargs["q0"] + (kwargs["q95"] - kwargs["q0"]) * roa[1:-1] ** 2)[:, np.newaxis]
    flux_function = kwargs["rmajor"] * kwargs["b_plasma_toroidal_on_axis"]
    flux_derivative = (
        flux_function * kappa * r * np.mean(1 / major_radius, axis=1, keepdims=True) / q
    )
    toroidal_field = flux_function / major_radius
    gradient_squared = np.cos(theta) ** 2 + np.sin(theta) ** 2 / kappa**2
    total_field_squared = (
        flux_function**2 + flux_derivative**2 * gradient_squared
    ) / major_radius**2
    flux_average_b_squared = (
        np.mean(major_radius * total_field_squared, axis=1) / kwargs["rmajor"]
    )
    projection = np.mean(toroidal_field, axis=1) / flux_average_b_squared
    ne = kwargs["nd_plasma_electron_profile"]
    ni = (
        ne
        * kwargs["nd_plasma_ions_total_vol_avg"]
        / kwargs["nd_plasma_electrons_vol_avg"]
    )
    te = kwargs["temp_plasma_electron_profile_kev"]
    ti = kwargs["temp_plasma_ion_profile_kev"]
    pressure_e = (
        constants.KILOELECTRON_VOLT * (ne[1:-1] + ne[2:]) * (te[1:-1] + te[2:]) / 4
    )
    pressure_i = (
        constants.KILOELECTRON_VOLT * (ni[1:-1] + ni[2:]) * (ti[1:-1] + ti[2:]) / 4
    )
    pressure_gradient = (
        (pressure_e + pressure_i)
        * result.l31_coefficient
        * np.gradient(np.log(ne), rho)[1:-1]
        + pressure_e
        * (result.l31_coefficient + result.l32_coefficient)
        * np.gradient(np.log(te), rho)[1:-1]
        + pressure_i
        * (result.l31_coefficient + result.alpha * result.l34_coefficient)
        * np.gradient(np.log(ti), rho)[1:-1]
    )
    expected_current = (
        -flux_function
        / flux_derivative[:, 0]
        * np.sqrt(kappa)
        * pressure_gradient
        * projection
    )
    np.testing.assert_allclose(result.j_bootstrap, expected_current, rtol=1e-12)

    if kappa == pytest.approx(1.0):
        epsilon = rho[1:-1] / kwargs["rmajor"]
        geometry = np.sqrt(1 - epsilon**2)
        pitch = epsilon / (q[:, 0] * geometry)
        effective_field = kwargs["b_plasma_toroidal_on_axis"] * epsilon / q[:, 0]
        np.testing.assert_allclose(
            result.j_bootstrap,
            -pressure_gradient * geometry / ((1 + pitch**2) * effective_field),
            rtol=1e-12,
        )

    with pytest.raises(ProcessValueError, match="r_horizontal < rmajor"):
        sauter.bootstrap_fraction_sauter(**{**kwargs, "rmajor": kwargs["rminor"]})
    with pytest.raises(ProcessValueError, match="finite, positive minor radius"):
        sauter.bootstrap_fraction_sauter(**{**kwargs, "rminor": 0.0})
    with pytest.raises(ProcessValueError, match="finite, positive plasma area"):
        sauter.bootstrap_fraction_sauter(**{**kwargs, "a_plasma_poloidal": -1.0})

    for parameter in ("q0", "q95"):
        for invalid in (0.0, -1.0, np.nan, np.inf):
            with pytest.raises(ProcessValueError, match=r"safety factors.*positive"):
                sauter.bootstrap_fraction_sauter(**{**kwargs, parameter: invalid})
    with pytest.raises(ProcessValueError, match=r"safety factor profile.*positive"):
        sauter.bootstrap_fraction_sauter(**{
            **kwargs,
            "q0": 3.0,
            "q95": 1.0,
            "roa": np.linspace(0.0, 1.3, len(roa)),
        })

    # A tall ellipse can be valid even if its area-equivalent radius exceeds R0.
    low_aspect = sauter.bootstrap_fraction_sauter(**{
        **kwargs,
        "a_plasma_poloidal": 3 * np.pi * kwargs["rminor"] ** 2,
        "rmajor": 3.0,
    })
    assert np.all(np.isfinite(low_aspect.j_bootstrap))


class BootstrapFractionSakaiParam(NamedTuple):
    beta_poloidal: Any = None

    q95: Any = None

    q0: Any = None

    alphan: Any = None

    alphat: Any = None

    eps: Any = None

    ind_plasma_internal_norm: Any = None

    expected_bfs: Any = None


@pytest.mark.parametrize(
    "bootstrapfractionsakaiparam",
    [
        BootstrapFractionSakaiParam(
            beta_poloidal=1.3184383457774960,
            q95=3.5151046634673557,
            q0=1.0,
            alphan=1.0,
            alphat=1.45,
            eps=1 / 3,
            ind_plasma_internal_norm=1.2098126022585098,
            expected_bfs=0.3501274900057279,
        ),
        BootstrapFractionSakaiParam(
            beta_poloidal=1.1701245502231756,
            q95=5.1746754543339177,
            q0=2.0,
            alphan=0.9,
            alphat=1.3999999999999999,
            eps=1 / 1.8,
            ind_plasma_internal_norm=0.3,
            expected_bfs=0.81877746774625,
        ),
    ],
)
def test_bootstrap_fraction_sakai(bootstrapfractionsakaiparam, monkeypatch, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_sakai.

    This test was generated using data from
    large_tokamak.IN.DAT.
    and st_regression.IN.DAT.

    :param bootstrapfractionsauterparam: the data used to mock and assert in this test.
    :type bootstrapfractionsauterparam: bootstrapfractionsauterparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """

    bfs = physics.plasma_bootstrap_current.bootstrap_fraction_sakai(
        beta_poloidal=bootstrapfractionsakaiparam.beta_poloidal,
        q95=bootstrapfractionsakaiparam.q95,
        q0=bootstrapfractionsakaiparam.q0,
        alphan=bootstrapfractionsakaiparam.alphan,
        alphat=bootstrapfractionsakaiparam.alphat,
        eps=bootstrapfractionsakaiparam.eps,
        ind_plasma_internal_norm=bootstrapfractionsakaiparam.ind_plasma_internal_norm,
    )

    assert bfs == pytest.approx(bootstrapfractionsakaiparam.expected_bfs)


class BootstrapFractionAriesParam(NamedTuple):
    beta_poloidal: Any = None

    ind_plasma_internal_norm: Any = None

    core_density: Any = None

    average_density: Any = None

    inverse_aspect: Any = None

    expected_bfs: Any = None


@pytest.mark.parametrize(
    "bootstrapfractionariesparam",
    [
        BootstrapFractionAriesParam(
            beta_poloidal=1.2708883332338736,
            ind_plasma_internal_norm=1.4279108047138775,
            core_density=1.0695994460047332e20,
            average_density=8.1317358967210131e19,
            inverse_aspect=1 / 3,
            expected_bfs=4.3237405809568441e-01,
        )
    ],
)
def test_bootstrap_fraction_aries(bootstrapfractionariesparam, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_aries.

    This test was generated using data from
    large_tokamak.IN.DAT.

    :param bootstrapfractionsauterparam: the data used to mock and assert in this test.
    :type bootstrapfractionsauterparam: bootstrapfractionsauterparam
    """

    bfs = physics.plasma_bootstrap_current.bootstrap_fraction_aries(
        beta_poloidal=bootstrapfractionariesparam.beta_poloidal,
        ind_plasma_internal_norm=bootstrapfractionariesparam.ind_plasma_internal_norm,
        core_density=bootstrapfractionariesparam.core_density,
        average_density=bootstrapfractionariesparam.average_density,
        inverse_aspect=bootstrapfractionariesparam.inverse_aspect,
    )

    assert bfs == pytest.approx(bootstrapfractionariesparam.expected_bfs)


class BootstrapFractionAndradeParam(NamedTuple):
    beta_poloidal: Any = None

    core_pressure: Any = None

    average_pressure: Any = None

    inverse_aspect: Any = None

    expected_bfs: Any = None


@pytest.mark.parametrize(
    "bootstrapfractionandradeparam",
    [
        BootstrapFractionAndradeParam(
            beta_poloidal=1.2708883332338736,
            core_pressure=8.3049163275475602e05,
            average_pressure=2.4072221239268288e05,
            inverse_aspect=1 / 3,
            expected_bfs=4.6240007834873120e-01,
        )
    ],
)
def test_bootstrap_fraction_andrade(bootstrapfractionandradeparam, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_andrade.

    This test was generated using data from
    large_tokamak.IN.DAT.

    :param bootstrapfractionsauterparam: the data used to mock and assert in this test.
    :type bootstrapfractionsauterparam: bootstrapfractionsauterparam
    """

    bfs = physics.plasma_bootstrap_current.bootstrap_fraction_andrade(
        beta_poloidal=bootstrapfractionandradeparam.beta_poloidal,
        core_pressure=bootstrapfractionandradeparam.core_pressure,
        average_pressure=bootstrapfractionandradeparam.average_pressure,
        inverse_aspect=bootstrapfractionandradeparam.inverse_aspect,
    )

    assert bfs == pytest.approx(bootstrapfractionandradeparam.expected_bfs)


class BootstrapFractionHoangParam(NamedTuple):
    beta_poloidal: Any = None

    pressure_index: Any = None

    current_index: Any = None

    inverse_aspect: Any = None

    expected_bfs: Any = None


@pytest.mark.parametrize(
    "bootstrapfractionhoangparam",
    [
        BootstrapFractionHoangParam(
            beta_poloidal=1.2708883332338736,
            pressure_index=2.4500000000000002e00,
            current_index=2.8314361644755763e00,
            inverse_aspect=1 / 3,
            expected_bfs=0.27190974213794156,
        )
    ],
)
def test_bootstrap_fraction_hoang(bootstrapfractionhoangparam, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_hoang.

    This test was generated using data from
    large_tokamak.IN.DAT.

    :param bootstrapfractionsauterparam: the data used to mock and assert in this test.
    :type bootstrapfractionsauterparam: bootstrapfractionsauterparam
    """

    bfs = physics.plasma_bootstrap_current.bootstrap_fraction_hoang(
        beta_poloidal=bootstrapfractionhoangparam.beta_poloidal,
        pressure_index=bootstrapfractionhoangparam.pressure_index,
        current_index=bootstrapfractionhoangparam.current_index,
        inverse_aspect=bootstrapfractionhoangparam.inverse_aspect,
    )

    assert bfs == pytest.approx(bootstrapfractionhoangparam.expected_bfs)


class BootstrapFractionWongParam(NamedTuple):
    beta_poloidal: Any = None

    density_index: Any = None

    temperature_index: Any = None

    inverse_aspect: Any = None

    elongation: Any = None

    expected_bfs: Any = None


@pytest.mark.parametrize(
    "bootstrapfractionwongparam",
    [
        BootstrapFractionWongParam(
            beta_poloidal=1.2708883332338736,
            density_index=1.0000000000000000e00,
            temperature_index=1.4500000000000000e00,
            inverse_aspect=1 / 3,
            elongation=1.8500000000000001e00,
            expected_bfs=7.0706527916080808e-01,
        )
    ],
)
def test_bootstrap_fraction_wong(bootstrapfractionwongparam, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_wong.

    This test was generated using data from
    large_tokamak.IN.DAT.

    :param bootstrapfractionsauterparam: the data used to mock and assert in this test.
    :type bootstrapfractionsauterparam: bootstrapfractionsauterparam
    """

    bfs = physics.plasma_bootstrap_current.bootstrap_fraction_wong(
        beta_poloidal=bootstrapfractionwongparam.beta_poloidal,
        density_index=bootstrapfractionwongparam.density_index,
        temperature_index=bootstrapfractionwongparam.temperature_index,
        inverse_aspect=bootstrapfractionwongparam.inverse_aspect,
        elongation=bootstrapfractionwongparam.elongation,
    )

    assert bfs == pytest.approx(bootstrapfractionwongparam.expected_bfs)


class BootstrapFractionGiIParam(NamedTuple):
    beta_poloidal: Any = None

    pressure_index: Any = None

    temperature_index: Any = None

    inverse_aspect: Any = None

    effective_charge: Any = None

    q95: Any = None

    q0: Any = None

    expected_bfs: Any = None


@pytest.mark.parametrize(
    "bootstrapfractiongiiparam",
    [
        BootstrapFractionGiIParam(
            beta_poloidal=1.2708883332338736,
            pressure_index=2.4500000000000002e00,
            temperature_index=1.4500000000000000e00,
            inverse_aspect=1 / 3,
            effective_charge=2.5368733516769737e00,
            q95=3.4656394133756647e00,
            q0=1.0,
            expected_bfs=7.9639753138719782e-01,
        )
    ],
)
def test_bootstrap_fraction_gi_I(bootstrapfractiongiiparam, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_gi.

    This test was generated using data from
    large_tokamak.IN.DAT.

    :param bootstrapfractionsauterparam: the data used to mock and assert in this test.
    :type bootstrapfractionsauterparam: bootstrapfractionsauterparam
    """

    bfs = physics.plasma_bootstrap_current.bootstrap_fraction_gi_I(
        beta_poloidal=bootstrapfractiongiiparam.beta_poloidal,
        pressure_index=bootstrapfractiongiiparam.pressure_index,
        temperature_index=bootstrapfractiongiiparam.temperature_index,
        inverse_aspect=bootstrapfractiongiiparam.inverse_aspect,
        effective_charge=bootstrapfractiongiiparam.effective_charge,
        q95=bootstrapfractiongiiparam.q95,
        q0=bootstrapfractiongiiparam.q0,
    )

    assert bfs == pytest.approx(bootstrapfractiongiiparam.expected_bfs)


class BootstrapFractionGiIIParam(NamedTuple):
    beta_poloidal: Any = None

    pressure_index: Any = None

    temperature_index: Any = None

    inverse_aspect: Any = None

    effective_charge: Any = None

    expected_bfs: Any = None


@pytest.mark.parametrize(
    "bootstrapfractiongiiiparam",
    [
        BootstrapFractionGiIIParam(
            beta_poloidal=1.2708883332338736,
            pressure_index=2.4500000000000002e00,
            temperature_index=1.4500000000000000e00,
            inverse_aspect=1 / 3,
            effective_charge=2.5368733516769737e00,
            expected_bfs=8.8502865710180589e-01,
        )
    ],
)
def test_bootstrap_fraction_gi_II(bootstrapfractiongiiiparam, physics):
    """
    Automatically generated Unit Test for bootstrap_fraction_gi.

    This test was generated using data from
    large_tokamak.IN.DAT.

    :param bootstrapfractionsauterparam: the data used to mock and assert in this test.
    :type bootstrapfractionsauterparam: bootstrapfractionsauterparam
    """

    bfs = physics.plasma_bootstrap_current.bootstrap_fraction_gi_II(
        beta_poloidal=bootstrapfractiongiiiparam.beta_poloidal,
        pressure_index=bootstrapfractiongiiiparam.pressure_index,
        temperature_index=bootstrapfractiongiiiparam.temperature_index,
        inverse_aspect=bootstrapfractiongiiiparam.inverse_aspect,
        effective_charge=bootstrapfractiongiiiparam.effective_charge,
    )

    assert bfs == pytest.approx(bootstrapfractiongiiiparam.expected_bfs)


class BootstrapFractionSugiyamaLModeParam(NamedTuple):
    eps: Any = None
    beta_poloidal: Any = None
    alphan: Any = None
    alphat: Any = None
    zeff: Any = None
    q95: Any = None
    q0: Any = None
    expected_bfs: Any = None


@pytest.mark.parametrize(
    "bootstrapfractionsugiyamalparam",
    [
        BootstrapFractionSugiyamaLModeParam(
            eps=0.33333333,
            beta_poloidal=1.2708883332338736,
            alphan=1.0,
            alphat=1.45,
            zeff=2.5,
            q95=3.5,
            q0=1.0,
            expected_bfs=0.5700433347072669,
        ),
        BootstrapFractionSugiyamaLModeParam(
            eps=0.25,
            beta_poloidal=1.1,
            alphan=0.9,
            alphat=1.3,
            zeff=2.0,
            q95=4.0,
            q0=1.2,
            expected_bfs=0.42806341892858024,
        ),
    ],
)
def test_bootstrap_fraction_sugiyama_l_mode(bootstrapfractionsugiyamalparam, physics):
    """
    Test bootstrap_fraction_sugiyama_l_mode function.

    This test validates the Sugiyama L-mode bootstrap fraction calculation
    using predefined parameters and expected results.

    :param bootstrapfractionsugiyamalparam: Parameters for the test case.
    :type bootstrapfractionsugiyamalparam: BootstrapFractionSugiyamaLModeParam
    """
    bfs = physics.plasma_bootstrap_current.bootstrap_fraction_sugiyama_l_mode(
        eps=bootstrapfractionsugiyamalparam.eps,
        beta_poloidal=bootstrapfractionsugiyamalparam.beta_poloidal,
        alphan=bootstrapfractionsugiyamalparam.alphan,
        alphat=bootstrapfractionsugiyamalparam.alphat,
        zeff=bootstrapfractionsugiyamalparam.zeff,
        q95=bootstrapfractionsugiyamalparam.q95,
        q0=bootstrapfractionsugiyamalparam.q0,
    )

    assert bfs == pytest.approx(bootstrapfractionsugiyamalparam.expected_bfs)


class BootstrapFractionSugiyamaHModeParam(NamedTuple):
    eps: Any = None
    beta_poloidal: Any = None
    alphan: Any = None
    alphat: Any = None
    tbeta: Any = None
    zeff: Any = None
    q95: Any = None
    q0: Any = None
    radius_plasma_pedestal_density_norm: Any = None
    nd_plasma_pedestal_electron: Any = None
    n_greenwald: Any = None
    temp_plasma_pedestal_electron_kev: Any = None
    expected_bfs: Any = None


@pytest.mark.parametrize(
    "bootstrapfractionsugiyamahparam",
    [
        BootstrapFractionSugiyamaHModeParam(
            eps=0.33333333,
            beta_poloidal=1.2708883332338736,
            alphan=1.0,
            alphat=1.45,
            tbeta=2.0,
            zeff=2.5,
            q95=3.5,
            q0=1.0,
            radius_plasma_pedestal_density_norm=0.9,
            nd_plasma_pedestal_electron=6.0e19,
            n_greenwald=8.0e19,
            temp_plasma_pedestal_electron_kev=5.0,
            expected_bfs=0.5875359328840783,
        ),
        BootstrapFractionSugiyamaHModeParam(
            eps=0.25,
            beta_poloidal=1.1,
            alphan=0.9,
            alphat=1.3,
            tbeta=1.8,
            zeff=2.0,
            q95=4.0,
            q0=1.2,
            radius_plasma_pedestal_density_norm=0.85,
            nd_plasma_pedestal_electron=5.5e19,
            n_greenwald=7.5e19,
            temp_plasma_pedestal_electron_kev=4.5,
            expected_bfs=0.40154857221044604,
        ),
        # JA-DEMO steady state case from the paper
        BootstrapFractionSugiyamaHModeParam(
            eps=0.2847058823529412,
            beta_poloidal=1.52,
            alphan=1.7,
            alphat=4.5,
            tbeta=2.65,
            zeff=1.84,
            q95=4.09,
            q0=1.0,
            radius_plasma_pedestal_density_norm=0.91,
            nd_plasma_pedestal_electron=0.98e20,
            n_greenwald=1e20,
            temp_plasma_pedestal_electron_kev=6.0,
            expected_bfs=0.5634482876932788,
        ),
        # ITER 15MA case from the paper
        BootstrapFractionSugiyamaHModeParam(
            eps=0.3225806451612903,
            beta_poloidal=0.691,
            alphan=0.3,
            alphat=4.0,
            tbeta=2.0,
            zeff=1.8,
            q95=6.26,
            q0=1.0,
            radius_plasma_pedestal_density_norm=0.93,
            nd_plasma_pedestal_electron=0.75e20,
            n_greenwald=1e20,
            temp_plasma_pedestal_electron_kev=6.0,
            expected_bfs=0.2770187998673241,
        ),
    ],
)
def test_bootstrap_fraction_sugiyama_h_mode(bootstrapfractionsugiyamahparam, physics):
    """
    Test bootstrap_fraction_sugiyama_h_mode function.

    This test validates the Sugiyama H-mode bootstrap fraction calculation
    using predefined parameters and expected results.

    :param bootstrapfractionsugiyamahparam: Parameters for the test case.
    :type bootstrapfractionsugiyamahparam: BootstrapFractionSugiyamaHModeParam
    """
    bfs = physics.plasma_bootstrap_current.bootstrap_fraction_sugiyama_h_mode(
        eps=bootstrapfractionsugiyamahparam.eps,
        beta_poloidal=bootstrapfractionsugiyamahparam.beta_poloidal,
        alphan=bootstrapfractionsugiyamahparam.alphan,
        alphat=bootstrapfractionsugiyamahparam.alphat,
        tbeta=bootstrapfractionsugiyamahparam.tbeta,
        zeff=bootstrapfractionsugiyamahparam.zeff,
        q95=bootstrapfractionsugiyamahparam.q95,
        q0=bootstrapfractionsugiyamahparam.q0,
        radius_plasma_pedestal_density_norm=bootstrapfractionsugiyamahparam.radius_plasma_pedestal_density_norm,
        nd_plasma_pedestal_electron=bootstrapfractionsugiyamahparam.nd_plasma_pedestal_electron,
        n_greenwald=bootstrapfractionsugiyamahparam.n_greenwald,
        temp_plasma_pedestal_electron_kev=bootstrapfractionsugiyamahparam.temp_plasma_pedestal_electron_kev,
    )

    assert bfs == pytest.approx(bootstrapfractionsugiyamahparam.expected_bfs)


class PlasmaCurrentParam(NamedTuple):
    beta: Any = None

    i_plasma_current: Any = None

    alphaj: Any = None

    alphap: Any = None

    b_plasma_toroidal_on_axis: Any = None

    eps: Any = None

    kappa: Any = None

    kappa95: Any = None

    pres_plasma_on_axis: Any = None

    len_plasma_poloidal: Any = None

    q95: Any = None

    rmajor: Any = None

    rminor: Any = None

    triang: Any = None

    triang95: Any = None

    expected_plasma_current: Any = None


@pytest.mark.parametrize(
    "plasmacurrentparam",
    [
        PlasmaCurrentParam(
            beta=0.030000000000000006,
            i_plasma_current=4,
            alphaj=1,
            alphap=0,
            b_plasma_toroidal_on_axis=5.7000000000000002,
            eps=0.33333333333333331,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            pres_plasma_on_axis=0,
            len_plasma_poloidal=24.081367139525412,
            q95=3.5,
            rmajor=8,
            rminor=2.6666666666666665,
            triang=0.5,
            triang95=0.33333333333333331,
            expected_plasma_current=18398455.678867526,
        ),
        PlasmaCurrentParam(
            beta=0.030000000000000006,
            i_plasma_current=4,
            alphaj=1.9008029008029004,
            alphap=2.4500000000000002,
            b_plasma_toroidal_on_axis=5.7000000000000002,
            eps=0.33333333333333331,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            pres_plasma_on_axis=626431.90482713911,
            len_plasma_poloidal=24.081367139525412,
            q95=3.5,
            rmajor=8,
            rminor=2.6666666666666665,
            triang=0.5,
            triang95=0.33333333333333331,
            expected_plasma_current=18398455.678867526,
        ),
    ],
)
def test_calculate_plasma_current(plasmacurrentparam, monkeypatch, physics):
    """
    Automatically generated Unit Test for calculate_plasma_current().

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param plasmacurrentparam: the data used to mock and assert in this test.
    :type plasmacurrentparam: plasmacurrentparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """

    monkeypatch.setattr(
        physics.data.physics, "beta_total_vol_avg", plasmacurrentparam.beta
    )

    plasma_current = physics.current.calculate_plasma_current(
        i_plasma_current=plasmacurrentparam.i_plasma_current,
        alphaj=plasmacurrentparam.alphaj,
        alphap=plasmacurrentparam.alphap,
        b_plasma_toroidal_on_axis=(plasmacurrentparam.b_plasma_toroidal_on_axis),
        eps=plasmacurrentparam.eps,
        kappa=plasmacurrentparam.kappa,
        kappa95=plasmacurrentparam.kappa95,
        pres_plasma_on_axis=plasmacurrentparam.pres_plasma_on_axis,
        len_plasma_poloidal=plasmacurrentparam.len_plasma_poloidal,
        q95=plasmacurrentparam.q95,
        rmajor=plasmacurrentparam.rmajor,
        rminor=plasmacurrentparam.rminor,
        triang=plasmacurrentparam.triang,
        triang95=plasmacurrentparam.triang95,
    )

    assert plasma_current == pytest.approx(plasmacurrentparam.expected_plasma_current)


@pytest.mark.parametrize(
    ("arguments", "expected"),
    [
        # Expected values updated when the q95 -> qbar transform was
        # corrected from multiplication to division by 1.3*(1-eps)^0.6:
        # relative to the old values this scales the current by
        # (1.3*(1-eps)^0.6)^2 (-3.0% at A=2.7, +3.9% at A=3.0).
        (
            {
                "q95": 2.5,
                "aspect": 2.7,
                "rminor": 1.5,
                "b_plasma_toroidal_on_axis": 12,
                "kappa": 1.85,
                "triang": 0.5,
            },
            36.86802557693355,
        ),
        (
            {
                "q95": 2.5,
                "aspect": 3.0,
                "rminor": 1.5,
                "b_plasma_toroidal_on_axis": 12,
                "kappa": 1.85,
                "triang": 0.5,
            },
            32.50792056059886,
        ),
    ],
)
def test_calculate_plasma_current_peng(arguments, expected, physics):
    assert physics.current.calculate_plasma_current_peng(**arguments) == pytest.approx(
        expected
    )


@pytest.mark.parametrize(
    ("arguments", "expected"),
    [
        # Expected values for the i_plasma_current=2 (Peng TART) branch
        # updated when the q95 -> qbar transform was corrected from
        # multiplication to division by 1.3*(1-eps)^0.6 (scales bpol by
        # (1.3*(1-eps)^0.6)^2).
        (
            {
                "i_plasma_current": 2,
                "cur_plasma": 1.6e7,
                "q95": 2.5,
                "aspect": 2.7,
                "b_plasma_toroidal_on_axis": 12,
                "kappa": 1.85,
                "triang": 0.5,
                "len_plasma_poloidal": 24,
            },
            3.4202360358630237,
        ),
        (
            {
                "i_plasma_current": 2,
                "cur_plasma": 1.6e7,
                "q95": 2.5,
                "aspect": 3.0,
                "b_plasma_toroidal_on_axis": 12,
                "kappa": 1.85,
                "triang": 0.5,
                "len_plasma_poloidal": 24,
            },
            3.0157503585409073,
        ),
        (
            {
                "i_plasma_current": 3,
                "cur_plasma": 1.6e7,
                "q95": 2.5,
                "aspect": 3.0,
                "b_plasma_toroidal_on_axis": 12,
                "kappa": 1.85,
                "triang": 0.5,
                "len_plasma_poloidal": 24,
            },
            0.8377580413333333,
        ),
        (
            {
                "i_plasma_current": 4,
                "cur_plasma": 18398455.678867526,
                "q95": 3.5,
                "aspect": (8.0 / 2.6666666666666665),
                "b_plasma_toroidal_on_axis": 5.7000000000000002,
                "kappa": 1.8500000000000001,
                "triang": 0.5,
                "len_plasma_poloidal": 24.081367139525412,
            },
            0.96008591022564971,
        ),
    ],
)
def test_calculate_surface_averaged_poloidal_field(arguments, expected, physics):
    """Parametrized test for calculate_surface_averaged_poloidal_field."""
    assert physics.fields.calculate_surface_averaged_poloidal_field(
        **arguments
    ) == pytest.approx(expected, rel=1e-12)


def test_calculate_beta_limit():
    assert PlasmaBeta.calculate_beta_limit_from_norm(
        12, 4.879, 18300000, 2.5
    ) == pytest.approx(0.0297619)


def test_conhas(physics):
    assert physics.current.calculate_current_coefficient_hastie(
        5, 5, 12, 0.5, 0.33, 1.85, 2e3, constants.RMU0
    ) == pytest.approx(2.518876726889116)


class PlasmaCompositionParam(NamedTuple):
    f_beam_tritium: Any = None

    f_nd_impurity_electrons: Any = None

    alphat: Any = None

    i_plasma_ignited: Any = None

    f_p_alpha_electrons: Any = None

    m_fuel_amu: Any = None

    f_plasma_fuel_tritium: Any = None

    nd_plasma_fuel_ions_vol_avg: Any = None

    m_ions_total_amu: Any = None

    nd_plasma_ions_total_vol_avg: Any = None

    f_nd_protium_electrons: Any = None

    n_charge_plasma_effective_mass_weighted_vol_avg: Any = None

    f_nd_plasma_carbon_electron: Any = None

    f_nd_plasma_oxygen_electron: Any = None

    f_p_alpha_ions: Any = None

    f_nd_alpha_thermal_electron: Any = None

    f_nd_beam_electron: Any = None

    n_charge_plasma_effective_vol_avg: Any = None

    nd_plasma_impurities_vol_avg: Any = None

    f_temp_plasma_electron_density_vol_avg: Any = None

    fusden_alpha_total_vol_avg: Any = None

    f_nd_plasma_iron_argon_electron: Any = None

    m_beam_amu: Any = None

    temp_plasma_electron_vol_avg_kev: Any = None

    fusden_plasma_protons_vol_avg: Any = None

    f_plasma_fuel_deuterium: Any = None

    alphan: Any = None

    nd_beam_ions: Any = None

    f_plasma_fuel_helium3: Any = None

    nd_plasma_alphas_thermal_vol_avg: Any = None

    nd_plasma_electrons_vol_avg: Any = None

    nd_plasma_protons_vol_avg: Any = None

    first_call: Any = None

    expected_impurity_arr_frac: Any = None

    expected_f_alpha_electron: Any = None

    expected_m_fuel_amu: Any = None

    expected_nd_fuel_ions: Any = None

    expected_m_ions_total_amu: Any = None

    expected_nd_ions_total: Any = None

    expected_zeffai: Any = None

    expected_f_alpha_ion: Any = None

    expected_dlamee: Any = None

    expected_zeff: Any = None

    expected_nd_impurities: Any = None

    expected_m_beam_amu: Any = None

    expected_nd_alphas: Any = None

    expected_nd_protons: Any = None

    expected_first_call: Any = None


@pytest.mark.parametrize(
    "plasmacompositionparam",
    [
        PlasmaCompositionParam(
            f_beam_tritium=9.9999999999999995e-07,
            f_nd_impurity_electrons=np.array([
                0.90000000000000002,
                0.10000000000000001,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0.00038000000000000008,
                5.0000000000000021e-06,
            ]),
            alphat=1.45,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            f_p_alpha_electrons=0,
            m_fuel_amu=0,
            f_plasma_fuel_tritium=0.5,
            nd_plasma_fuel_ions_vol_avg=0,
            m_ions_total_amu=0,
            nd_plasma_ions_total_vol_avg=0,
            f_nd_protium_electrons=0,
            n_charge_plasma_effective_mass_weighted_vol_avg=0,
            f_nd_plasma_carbon_electron=0,
            f_nd_plasma_oxygen_electron=0,
            f_p_alpha_ions=0,
            f_nd_alpha_thermal_electron=0.10000000000000001,
            f_nd_beam_electron=0,
            n_charge_plasma_effective_vol_avg=0,
            nd_plasma_impurities_vol_avg=0,
            f_temp_plasma_electron_density_vol_avg=0,
            fusden_alpha_total_vol_avg=0,
            f_nd_plasma_iron_argon_electron=0,
            m_beam_amu=0,
            temp_plasma_electron_vol_avg_kev=12,
            fusden_plasma_protons_vol_avg=0,
            f_plasma_fuel_deuterium=0.5,
            alphan=1,
            nd_beam_ions=0,
            f_plasma_fuel_helium3=0,
            nd_plasma_alphas_thermal_vol_avg=0,
            nd_plasma_electrons_vol_avg=7.5e19,
            nd_plasma_protons_vol_avg=0,
            first_call=1,
            expected_impurity_arr_frac=np.array([
                0.7812853500936605694,
                0.10000000000000001,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0.00038000000000000008,
                5.0000000000000021e-06,
            ]),
            expected_f_alpha_electron=0.6845930883190634,
            expected_m_fuel_amu=2.5145269632339478,
            expected_nd_fuel_ions=5.858890125e19,
            expected_m_ions_total_amu=2.7395439636787726,
            expected_nd_ions_total=6.612527625000001e19,
            expected_zeffai=0.4304676079821312,
            expected_f_alpha_ion=0.3154069116809366,
            expected_dlamee=17.510652035055571,
            expected_zeff=2.0913454745,
            expected_nd_impurities=28875000000000004,
            expected_m_beam_amu=2.01355414,
            expected_nd_alphas=7.5e18,
            expected_nd_protons=7500000000000000,
            expected_first_call=0,
        ),
        PlasmaCompositionParam(
            f_beam_tritium=9.9999999999999995e-07,
            f_nd_impurity_electrons=np.array([
                0.78128535,
                0.10000000000000001,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0.00038000000000000008,
                5.0000000000000021e-06,
            ]),
            alphat=1.45,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            f_p_alpha_electrons=0.6845930883190634,
            m_fuel_amu=2.5,
            f_plasma_fuel_tritium=0.5,
            nd_plasma_fuel_ions_vol_avg=5.8589175702454272e19,
            m_ions_total_amu=2.7395439636787726,
            nd_plasma_ions_total_vol_avg=6.6125550702454276e19,
            f_nd_protium_electrons=0,
            n_charge_plasma_effective_mass_weighted_vol_avg=0.43046641789338563,
            f_nd_plasma_carbon_electron=0,
            f_nd_plasma_oxygen_electron=0,
            f_p_alpha_ions=0.3154069116809366,
            f_nd_alpha_thermal_electron=0.10000000000000001,
            f_nd_beam_electron=0,
            n_charge_plasma_effective_vol_avg=2.0913454745,
            nd_plasma_impurities_vol_avg=28875000000000004,
            f_temp_plasma_electron_density_vol_avg=1.0521775929921553,
            fusden_alpha_total_vol_avg=1.973996644759543e17,
            f_nd_plasma_iron_argon_electron=0,
            m_beam_amu=2.01355414,
            temp_plasma_electron_vol_avg_kev=12,
            fusden_plasma_protons_vol_avg=540072280299564.38,
            f_plasma_fuel_deuterium=0.5,
            alphan=1,
            nd_beam_ions=0,
            f_plasma_fuel_helium3=0,
            nd_plasma_alphas_thermal_vol_avg=7.5e18,
            nd_plasma_electrons_vol_avg=7.5e19,
            nd_plasma_protons_vol_avg=7500000000000000,
            first_call=0,
            expected_impurity_arr_frac=np.array([
                0.78128535,
                0.10000000000000001,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0.00038000000000000008,
                5.0000000000000021e-06,
            ]),
            expected_f_alpha_electron=0.73096121787894142,
            expected_m_fuel_amu=2.5145269632339478,
            expected_nd_fuel_ions=5.857588175158546e19,
            expected_m_ions_total_amu=2.7392458684937084,
            expected_nd_ions_total=6.612527625000001e19,
            expected_zeffai=0.43056805756193167,
            expected_f_alpha_ion=0.26903878212105858,
            expected_dlamee=17.510652035055571,
            expected_zeff=2.0913454745,
            expected_nd_impurities=28875000000000004,
            expected_m_beam_amu=2.01355414,
            expected_nd_alphas=7.5e18,
            expected_nd_protons=20519498414548412,
            expected_first_call=0,
        ),
    ],
)
def test_plasma_composition(plasmacompositionparam, monkeypatch, physics):
    """
    Automatically generated Unit Test for plasma_composition.

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param plasmacompositionparam: the data used to mock and assert in this test.
    :type plasmacompositionparam: plasmacompositionparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """
    initialise_imprad(physics.data)

    monkeypatch.setattr(
        physics.data.current_drive,
        "f_beam_tritium",
        plasmacompositionparam.f_beam_tritium,
    )
    for field in ["f_nd_impurity_electrons"]:
        monkeypatch.setattr(
            physics.data.impurity_radiation,
            field,
            getattr(plasmacompositionparam, field),
        )

    for field in [
        "alphat",
        "i_plasma_ignited",
        "f_p_alpha_electrons",
        "m_fuel_amu",
        "f_plasma_fuel_tritium",
        "nd_plasma_fuel_ions_vol_avg",
        "m_ions_total_amu",
        "nd_plasma_ions_total_vol_avg",
        "f_nd_protium_electrons",
        "n_charge_plasma_effective_mass_weighted_vol_avg",
        "f_nd_plasma_carbon_electron",
        "f_nd_plasma_oxygen_electron",
        "f_p_alpha_ions",
        "f_nd_alpha_thermal_electron",
        "f_nd_beam_electron",
        "n_charge_plasma_effective_vol_avg",
        "nd_plasma_impurities_vol_avg",
        "f_temp_plasma_electron_density_vol_avg",
        "fusden_alpha_total_vol_avg",
        "f_nd_plasma_iron_argon_electron",
        "m_beam_amu",
        "temp_plasma_electron_vol_avg_kev",
        "fusden_plasma_protons_vol_avg",
        "f_plasma_fuel_deuterium",
        "alphan",
        "nd_beam_ions",
        "f_plasma_fuel_helium3",
        "nd_plasma_alphas_thermal_vol_avg",
        "nd_plasma_electrons_vol_avg",
        "nd_plasma_protons_vol_avg",
        "first_call",
    ]:
        monkeypatch.setattr(
            physics.data.physics, field, getattr(plasmacompositionparam, field)
        )

    physics.plasma_composition()

    assert physics.data.impurity_radiation.f_nd_impurity_electrons == pytest.approx(
        plasmacompositionparam.expected_impurity_arr_frac
    )

    assert physics.data.physics.f_p_alpha_electrons == pytest.approx(
        plasmacompositionparam.expected_f_alpha_electron
    )

    assert physics.data.physics.m_fuel_amu == pytest.approx(
        plasmacompositionparam.expected_m_fuel_amu
    )

    assert physics.data.physics.nd_plasma_fuel_ions_vol_avg == pytest.approx(
        plasmacompositionparam.expected_nd_fuel_ions
    )

    assert physics.data.physics.m_ions_total_amu == pytest.approx(
        plasmacompositionparam.expected_m_ions_total_amu
    )

    assert physics.data.physics.nd_plasma_ions_total_vol_avg == pytest.approx(
        plasmacompositionparam.expected_nd_ions_total
    )

    assert (
        physics.data.physics.n_charge_plasma_effective_mass_weighted_vol_avg
        == pytest.approx(plasmacompositionparam.expected_zeffai)
    )

    assert physics.data.physics.f_p_alpha_ions == pytest.approx(
        plasmacompositionparam.expected_f_alpha_ion
    )

    assert physics.data.physics.n_charge_plasma_effective_vol_avg == pytest.approx(
        plasmacompositionparam.expected_zeff
    )

    assert physics.data.physics.nd_plasma_impurities_vol_avg == pytest.approx(
        plasmacompositionparam.expected_nd_impurities
    )

    assert physics.data.physics.m_beam_amu == pytest.approx(
        plasmacompositionparam.expected_m_beam_amu
    )

    assert physics.data.physics.nd_plasma_alphas_thermal_vol_avg == pytest.approx(
        plasmacompositionparam.expected_nd_alphas
    )

    assert physics.data.physics.nd_plasma_protons_vol_avg == pytest.approx(
        plasmacompositionparam.expected_nd_protons
    )

    assert physics.data.physics.first_call == pytest.approx(
        plasmacompositionparam.expected_first_call
    )


class VoltSecondReqParam(NamedTuple):
    csawth: Any = None

    eps: Any = None

    f_c_plasma_inductive: Any = None

    ejima_coeff: Any = None

    kappa: Any = None

    plasma_current: Any = None

    ind_plasma_internal_norm: Any = None

    rmajor: Any = None

    res_plasma: Any = None

    t_plant_pulse_burn: Any = None

    t_plant_pulse_fusion_ramp: Any = None

    expected_vs_plasma_internal: Any = None

    expected_ind_plasma: Any = None

    expected_vs_plasma_burn_required: Any = None

    expected_vs_plasma_ramp_required: Any = None

    expected_vs_plasma_ind_ramp: Any = None

    expected_vs_plasma_res_ramp: Any = None

    expected_vs_plasma_total_required: Any = None

    expected_v_plasma_loop_burn: Any = None


@pytest.mark.parametrize(
    "voltsecondreqparam",
    [
        VoltSecondReqParam(
            csawth=1,
            eps=0.33333333333333331,
            f_c_plasma_inductive=0.59999999999999998,
            ejima_coeff=0.30000000000000004,
            kappa=1.8500000000000001,
            plasma_current=18398455.678867526,
            ind_plasma_internal_norm=1.2064840230894305,
            rmajor=8,
            res_plasma=3.7767895536275952e-09,
            t_plant_pulse_burn=1000,
            t_plant_pulse_fusion_ramp=10,
            expected_vs_plasma_internal=111.57651734747576,
            expected_ind_plasma=1.4075705307248088e-05,
            expected_vs_plasma_burn_required=42.109179697761263,
            expected_vs_plasma_ramp_required=314.4596753393147,
            expected_vs_plasma_ind_ramp=258.97124024420435,
            expected_vs_plasma_res_ramp=55.488435095110333,
            expected_vs_plasma_total_required=356.56885503707593,
            expected_v_plasma_loop_burn=0.0416922571264963,
        ),
        VoltSecondReqParam(
            csawth=1,
            eps=0.33333333333333331,
            f_c_plasma_inductive=0.59999999999999998,
            ejima_coeff=0.30000000000000004,
            kappa=1.8500000000000001,
            plasma_current=18398455.678867526,
            ind_plasma_internal_norm=1.2064840230894305,
            rmajor=8,
            res_plasma=3.7767895536275952e-09,
            t_plant_pulse_burn=0,
            t_plant_pulse_fusion_ramp=10,
            expected_vs_plasma_internal=111.57651734747576,
            expected_ind_plasma=1.4075705307248088e-05,
            expected_vs_plasma_burn_required=0.41692257126496302,
            expected_vs_plasma_ramp_required=314.4596753393147,
            expected_vs_plasma_ind_ramp=258.97124024420435,
            expected_vs_plasma_res_ramp=55.488435095110333,
            expected_vs_plasma_total_required=314.87659791057968,
            expected_v_plasma_loop_burn=0.0416922571264963,
        ),
    ],
)
def test_vscalc(voltsecondreqparam):
    """
    Automatically generated Unit Test for
    calculate_volt_second_requirements().

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param voltsecondreqparam: the data used to mock and assert in this test.
    :type voltsecondreqparam: voltsecondreqparam
    """

    (
        vs_plasma_internal,
        ind_plasma,
        vs_plasma_burn_required,
        vs_plasma_ramp_required,
        vs_plasma_ind_ramp,
        vs_plasma_res_ramp,
        vs_plasma_total_required,
        v_plasma_loop_burn,
    ) = PlasmaInductance.calculate_volt_second_requirements(
        csawth=voltsecondreqparam.csawth,
        eps=voltsecondreqparam.eps,
        f_c_plasma_inductive=voltsecondreqparam.f_c_plasma_inductive,
        ejima_coeff=voltsecondreqparam.ejima_coeff,
        kappa=voltsecondreqparam.kappa,
        plasma_current=voltsecondreqparam.plasma_current,
        ind_plasma_internal_norm=voltsecondreqparam.ind_plasma_internal_norm,
        rmajor=voltsecondreqparam.rmajor,
        res_plasma=voltsecondreqparam.res_plasma,
        t_plant_pulse_burn=voltsecondreqparam.t_plant_pulse_burn,
        t_plant_pulse_fusion_ramp=voltsecondreqparam.t_plant_pulse_fusion_ramp,
    )

    assert vs_plasma_internal == pytest.approx(
        voltsecondreqparam.expected_vs_plasma_internal
    )

    assert ind_plasma == pytest.approx(voltsecondreqparam.expected_ind_plasma)

    assert vs_plasma_burn_required == pytest.approx(
        voltsecondreqparam.expected_vs_plasma_burn_required
    )

    assert vs_plasma_ramp_required == pytest.approx(
        voltsecondreqparam.expected_vs_plasma_ramp_required
    )

    assert vs_plasma_ind_ramp == pytest.approx(
        voltsecondreqparam.expected_vs_plasma_ind_ramp
    )

    assert vs_plasma_res_ramp == pytest.approx(
        voltsecondreqparam.expected_vs_plasma_res_ramp
    )

    assert vs_plasma_total_required == pytest.approx(
        voltsecondreqparam.expected_vs_plasma_total_required
    )

    assert v_plasma_loop_burn == pytest.approx(
        voltsecondreqparam.expected_v_plasma_loop_burn
    )


class PhyauxParam(NamedTuple):
    tauratio: Any = None

    burnup_in: Any = None

    aspect: Any = None

    nd_plasma_electrons_vol_avg: Any = None

    te: Any = None

    nd_plasma_fuel_ions_vol_avg: Any = None

    nd_plasma_alphas_thermal_vol_avg: Any = None

    fusden_total_vol_avg: Any = None

    fusden_alpha_total_vol_avg: Any = None

    plasma_current: Any = None

    sbar: Any = None

    t_energy_confinement: Any = None

    vol_plasma: Any = None

    expected_burnup: Any = None

    expected_ntau: Any = None

    expected_nTtau: Any = None

    expected_figmer: Any = None

    expected_fusrat: Any = None

    expected_molflow_plasma_fuelling_equilibrium: Any = None

    expected_rndfuel: Any = None

    expected_t_alpha_confinement: Any = None


@pytest.mark.parametrize(
    "phyauxparam",
    [
        PhyauxParam(
            tauratio=1,
            burnup_in=0,
            aspect=3,
            nd_plasma_fuel_ions_vol_avg=5.858890125e19,
            nd_plasma_alphas_thermal_vol_avg=7.5e18,
            fusden_total_vol_avg=1.9852091609123786e17,
            fusden_alpha_total_vol_avg=1.973996644759543e17,
            plasma_current=18398455.678867526,
            sbar=1,
            t_energy_confinement=3.401323521525641,
            vol_plasma=1888.1711539956691,
            expected_burnup=0.20383508579699033,
            expected_figmer=55.195367036602576,
            expected_fusrat=3.7484146722826997e20,
            expected_molflow_plasma_fuelling_equilibrium=1.838944781084418e21,
            expected_rndfuel=3.7484146722826997e20,
            expected_t_alpha_confinement=37.993985551650177,
        ),
        PhyauxParam(
            tauratio=1,
            burnup_in=0,
            aspect=3,
            nd_plasma_fuel_ions_vol_avg=5.8576156204039725e19,
            nd_plasma_alphas_thermal_vol_avg=7.5e18,
            fusden_total_vol_avg=1.9843269653375773e17,
            fusden_alpha_total_vol_avg=1.9731194318497056e17,
            plasma_current=18398455.678867526,
            sbar=1,
            t_energy_confinement=3.402116961408892,
            vol_plasma=1888.1711539956691,
            expected_burnup=0.20387039462081086,
            expected_figmer=55.195367036602576,
            expected_fusrat=3.7467489360461772e20,
            expected_molflow_plasma_fuelling_equilibrium=1.8378092331723546e21,
            expected_rndfuel=3.7467489360461772e20,
            expected_t_alpha_confinement=38.010876984618747,
        ),
    ],
)
def test_phyaux(phyauxparam, monkeypatch, physics):
    """
    Automatically generated Unit Test for phyaux.

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param phyauxparam: the data used to mock and assert in this test.
    :type phyauxparam: phyauxparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """

    monkeypatch.setattr(physics.data.physics, "tauratio", phyauxparam.tauratio)

    monkeypatch.setattr(physics.data.physics, "burnup_in", phyauxparam.burnup_in)

    (
        burnup,
        figmer,
        fusrat,
        molflow_plasma_fuelling_equilibrium,
        rndfuel,
        t_alpha_confinement,
        _,
    ) = physics.phyaux(
        aspect=phyauxparam.aspect,
        nd_plasma_fuel_ions_vol_avg=phyauxparam.nd_plasma_fuel_ions_vol_avg,
        nd_plasma_alphas_thermal_vol_avg=phyauxparam.nd_plasma_alphas_thermal_vol_avg,
        fusden_total_vol_avg=phyauxparam.fusden_total_vol_avg,
        fusden_alpha_total_vol_avg=phyauxparam.fusden_alpha_total_vol_avg,
        plasma_current=phyauxparam.plasma_current,
        sbar=phyauxparam.sbar,
        t_energy_confinement=phyauxparam.t_energy_confinement,
        vol_plasma=phyauxparam.vol_plasma,
        burnup_in=phyauxparam.burnup_in,
        tauratio=phyauxparam.tauratio,
    )

    assert burnup == pytest.approx(phyauxparam.expected_burnup)

    assert figmer == pytest.approx(phyauxparam.expected_figmer)

    assert fusrat == pytest.approx(phyauxparam.expected_fusrat)

    assert molflow_plasma_fuelling_equilibrium == pytest.approx(
        phyauxparam.expected_molflow_plasma_fuelling_equilibrium
    )

    assert rndfuel == pytest.approx(phyauxparam.expected_rndfuel)

    assert t_alpha_confinement == pytest.approx(phyauxparam.expected_t_alpha_confinement)


def test_rether():
    assert rether(
        1.0, 1.45, 7.5e19, 17.81065204, 12.0, 13.0, 0.43258985
    ) == pytest.approx(0.028360489673597476)


class PohmParam(NamedTuple):
    aspect: Any = None

    plasma_res_factor: Any = None

    f_c_plasma_inductive: Any = None

    kappa95: Any = None

    plasma_current: Any = None

    rmajor: Any = None

    rminor: Any = None

    temp_plasma_electron_density_weighted_kev: Any = None

    vol_plasma: Any = None

    zeff: Any = None

    expected_pden_plasma_ohmic_mw: Any = None

    expected_p_plasma_ohmic_mw: Any = None

    expected_f_res_plasma_neo: Any = None

    expected_res_plasma: Any = None


@pytest.mark.parametrize(
    "pohmparam",
    [
        PohmParam(
            aspect=3,
            plasma_res_factor=0.70000000000000007,
            f_c_plasma_inductive=0.59999999999999998,
            kappa95=1.6517857142857142,
            plasma_current=18398455.678867526,
            rmajor=8,
            rminor=2.6666666666666665,
            temp_plasma_electron_density_weighted_kev=12.626131115905864,
            vol_plasma=1888.1711539956691,
            zeff=2.0913454745,
            expected_pden_plasma_ohmic_mw=0.00040632009141325685,
            expected_p_plasma_ohmic_mw=0.7672018758953949,
            expected_f_res_plasma_neo=2.5,
            expected_res_plasma=3.7767895536275952e-09,
        )
    ],
)
def test_pohm(pohmparam, monkeypatch, physics):
    """
    Automatically generated Unit Test for plasma_ohmic_heating.

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param pohmparam: the data used to mock and assert in this test.
    :type pohmparam: pohmparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """

    monkeypatch.setattr(physics.data.physics, "aspect", pohmparam.aspect)

    monkeypatch.setattr(
        physics.data.physics, "plasma_res_factor", pohmparam.plasma_res_factor
    )

    (pden_plasma_ohmic_mw, p_plasma_ohmic_mw, f_res_plasma_neo, res_plasma) = (
        physics.plasma_ohmic_heating(
            f_c_plasma_inductive=pohmparam.f_c_plasma_inductive,
            kappa95=pohmparam.kappa95,
            plasma_current=pohmparam.plasma_current,
            rmajor=pohmparam.rmajor,
            rminor=pohmparam.rminor,
            temp_plasma_electron_density_weighted_kev=pohmparam.temp_plasma_electron_density_weighted_kev,
            vol_plasma=pohmparam.vol_plasma,
            zeff=pohmparam.zeff,
            plasma_res_factor=pohmparam.plasma_res_factor,
            aspect=pohmparam.aspect,
        )
    )

    assert pden_plasma_ohmic_mw == pytest.approx(pohmparam.expected_pden_plasma_ohmic_mw)

    assert p_plasma_ohmic_mw == pytest.approx(pohmparam.expected_p_plasma_ohmic_mw)

    assert f_res_plasma_neo == pytest.approx(pohmparam.expected_f_res_plasma_neo)

    assert res_plasma == pytest.approx(pohmparam.expected_res_plasma)


class CalculateDensityLimitParam(NamedTuple):
    i_density_limit: Any = None

    b_plasma_toroidal_on_axis: Any = None

    p_plasma_separatrix_mw: Any = None

    p_hcd_injected_total_mw: Any = None

    plasma_current: Any = None

    prn1: Any = None

    q95: Any = None

    qcyl: Any = None

    rmajor: Any = None

    rminor: Any = None

    a_plasma_surface: Any = None

    zeff: Any = None

    expected_dnelimt: Any = None

    expected_dlimit: Any = None


@pytest.mark.parametrize(
    "calculatedensitylimitparam",
    [
        CalculateDensityLimitParam(
            i_density_limit=7,
            b_plasma_toroidal_on_axis=5.1847188735686647,
            p_plasma_separatrix_mw=162.32943903093374,
            p_hcd_injected_total_mw=79.928763793309031,
            plasma_current=16702766.338258133,
            prn1=0.4614366315228275,
            q95=3.5068029786872268,
            qcyl=3.8769445264202052,
            rmajor=8,
            rminor=2.6666666666666665,
            a_plasma_surface=1173.8427771245592,
            zeff=2.5668755115791471,
            expected_dnelimt=7.4765470107450917e19,
            expected_dlimit=(
                5.2955542598288974e19,
                1.0934080161360552e20,
                4.3286395478282289e19,
                1.9109162908046821e21,
                4.2410183109151497e20,
                5.0149533075302982e19,
                7.4765470107450917e19,
                8.7406037163890049e20,
            ),
        )
    ],
)
def test_calculate_density_limit(calculatedensitylimitparam, physics):
    """
    Automatically generated Unit Test for calculate_density_limit().

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param calculatedensitylimitparam: the data used to mock and assert in this test.
    :type calculatedensitylimitparam: calculatedensitylimitparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """

    nd_plasma_electron_max_array, nd_plasma_electrons_max = (
        physics.density_limit.calculate_density_limit(
            i_density_limit=calculatedensitylimitparam.i_density_limit,
            b_plasma_toroidal_on_axis=calculatedensitylimitparam.b_plasma_toroidal_on_axis,
            p_plasma_separatrix_mw=calculatedensitylimitparam.p_plasma_separatrix_mw,
            p_hcd_injected_total_mw=calculatedensitylimitparam.p_hcd_injected_total_mw,
            plasma_current=calculatedensitylimitparam.plasma_current,
            prn1=calculatedensitylimitparam.prn1,
            q95=calculatedensitylimitparam.q95,
            qcyl=calculatedensitylimitparam.qcyl,
            rmajor=calculatedensitylimitparam.rmajor,
            rminor=calculatedensitylimitparam.rminor,
            a_plasma_surface=calculatedensitylimitparam.a_plasma_surface,
            zeff=calculatedensitylimitparam.zeff,
        )
    )

    assert nd_plasma_electrons_max == pytest.approx(
        calculatedensitylimitparam.expected_dnelimt
    )

    assert nd_plasma_electron_max_array == pytest.approx(
        calculatedensitylimitparam.expected_dlimit
    )


class ConfinementTimeParam(NamedTuple):
    i_rad_loss: Any = None

    tauee_in: Any = None

    pden_plasma_rad_vol_avg_mw: Any = None

    kappa_ipb: Any = None

    p_plasma_ohmic_mw: Any = None

    f_p_alpha_plasma_deposited: Any = None

    i_confinement_time: Any = None

    i_plasma_ignited: Any = None

    m_fuel_amu: Any = None

    p_alpha_total_mw: Any = None

    aspect: Any = None

    b_plasma_toroidal_on_axis: Any = None

    nd_plasma_electrons_vol_avg: Any = None

    nd_plasma_ions_total_vol_avg: Any = None

    nd_plasma_electron_line: Any = None

    eps: Any = None

    hfact: Any = None

    kappa: Any = None

    kappa95: Any = None

    p_non_alpha_charged_mw: Any = None

    p_hcd_injected_total_mw: Any = None

    plasma_current: Any = None

    pden_plasma_core_rad_reduced_vol_avg_mw: Any = None

    q95: Any = None

    qstar: Any = None

    rmajor: Any = None

    rminor: Any = None

    te: Any = None

    temp_plasma_electron_density_weighted_kev: Any = None

    temp_plasma_ion_density_weighted_kev: Any = None

    vol_plasma: Any = None

    a_plasma_poloidal: Any = None

    zeff: Any = None

    eden_plasma_electrons_thermal_vol_avg: Any = None

    eden_plasma_ions_thermal_vol_avg: Any = None

    expected_kappa_ipb: Any = None

    expected_kappaa: Any = None

    expected_p_plasma_loss_mw: Any = None

    expected_pden_electron_transport_loss_mw: Any = None

    expected_pden_ion_transport_loss_mw: Any = None

    expected_tauee: Any = None

    expected_t_energy_confinement: Any = None

    expected_t_ion_energy_confinement: Any = None


@pytest.mark.parametrize(
    "confinementtimeparam",
    [
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=32,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=6.1946504123280199,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.012572050692511346,
            expected_pden_ion_transport_loss_mw=0.011158066358576262,
            expected_tauee=21.17616899712392,
            expected_t_ion_energy_confinement=21.17616899712392,
            expected_t_energy_confinement=21.17616899712392,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=33,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=0.96163409847948844,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.08146744024696746,
            expected_pden_ion_transport_loss_mw=0.07230475970642361,
            expected_tauee=3.2679051814806361,
            expected_t_ion_energy_confinement=3.2679051814806361,
            expected_t_energy_confinement=3.2679051814806366,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=34,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=1.1960655150953154,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.0813367174682195,
            expected_pden_ion_transport_loss_mw=0.07218873937883169,
            expected_tauee=3.2731572946627923,
            expected_t_ion_energy_confinement=3.2731572946627923,
            expected_t_energy_confinement=3.2731572946627923,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=35,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=0.78453691772934719,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.12079262973297819,
            expected_pden_ion_transport_loss_mw=0.10720702701193681,
            expected_tauee=2.2040075681235445,
            expected_t_ion_energy_confinement=2.2040075681235445,
            expected_t_energy_confinement=2.2040075681235445,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=36,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=1.1619079679077555,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.08131814759597392,
            expected_pden_ion_transport_loss_mw=0.07217225806867361,
            expected_tauee=3.2739047552801135,
            expected_t_ion_energy_confinement=3.2739047552801135,
            expected_t_energy_confinement=3.2739047552801135,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=37,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=1.7340642483550435,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.08143510701705373,
            expected_pden_ion_transport_loss_mw=0.07227606300977574,
            expected_tauee=3.269202679985145,
            expected_t_ion_energy_confinement=3.269202679985145,
            expected_t_energy_confinement=3.2692026799851455,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=38,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=1.1117392853827024,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.07271716311087716,
            expected_pden_ion_transport_loss_mw=0.06453863027150285,
            expected_tauee=3.6611421391548524,
            expected_t_ion_energy_confinement=3.6611421391548524,
            expected_t_energy_confinement=3.6611421391548529,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=39,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=0.84477227311274361,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.07853774801394538,
            expected_pden_ion_transport_loss_mw=0.06970457130869961,
            expected_tauee=3.3898077909969717,
            expected_t_ion_energy_confinement=3.3898077909969717,
            expected_t_energy_confinement=3.3898077909969717,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=40,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=1.6096667103064701,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.0840021318362596,
            expected_pden_ion_transport_loss_mw=0.07455437336481374,
            expected_tauee=3.169298972363837,
            expected_t_ion_energy_confinement=3.169298972363837,
            expected_t_energy_confinement=3.169298972363837,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=41,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=0.67053301699102119,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.08311313602000579,
            expected_pden_ion_transport_loss_mw=0.07376536331761714,
            expected_tauee=3.203198469625145,
            expected_t_ion_energy_confinement=3.203198469625145,
            expected_t_energy_confinement=3.203198469625145,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=42,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=2.1212580310552207,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.07310605194452542,
            expected_pden_ion_transport_loss_mw=0.0648837805988509,
            expected_tauee=3.6416666339340682,
            expected_t_ion_energy_confinement=3.6416666339340682,
            expected_t_energy_confinement=3.6416666339340686,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=43,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=50.095480115636271,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.08143238415417252,
            expected_pden_ion_transport_loss_mw=0.07227364638853734,
            expected_tauee=3.2693119926464509,
            expected_t_ion_energy_confinement=3.2693119926464509,
            expected_t_energy_confinement=3.2693119926464513,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=44,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=87.869318916638761,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.08142885867164847,
            expected_pden_ion_transport_loss_mw=0.07227051741865713,
            expected_tauee=3.2694535383156871,
            expected_t_ion_energy_confinement=3.2694535383156871,
            expected_t_energy_confinement=3.2694535383156871,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=45,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=28.562137619592285,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.08143011939694184,
            expected_pden_ion_transport_loss_mw=0.07227163634959588,
            expected_tauee=3.2694029195542003,
            expected_t_ion_energy_confinement=3.2694029195542003,
            expected_t_energy_confinement=3.2694029195542003,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=46,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=0.50082256309019457,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.07960828601702878,
            expected_pden_ion_transport_loss_mw=0.07065470540932789,
            expected_tauee=3.3442231132583498,
            expected_t_ion_energy_confinement=3.3442231132583498,
            expected_t_energy_confinement=3.3442231132583502,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
        ConfinementTimeParam(
            i_rad_loss=1,
            tauee_in=0,
            pden_plasma_rad_vol_avg_mw=0.11824275660100725,
            kappa_ipb=1.68145080681586,
            p_plasma_ohmic_mw=0.63634001890069991,
            f_p_alpha_plasma_deposited=0.94999999999999996,
            i_confinement_time=47,
            i_plasma_ignited=PlasmaIgnitionModel.NON_IGNITED,
            m_fuel_amu=2.5,
            p_alpha_total_mw=319.03020327154269,
            aspect=3,
            b_plasma_toroidal_on_axis=5.2375830857646202,
            nd_plasma_electrons_vol_avg=8.0593948787884524e19,
            nd_plasma_electron_line=8.925359201116491e19,
            eps=0.33333333333333331,
            hfact=0.77961193402355955,
            kappa=1.8500000000000001,
            kappa95=1.6517857142857142,
            p_non_alpha_charged_mw=1.2453296074483358,
            p_hcd_injected_total_mw=75.397788712812741,
            plasma_current=16616203.759182997,
            pden_plasma_core_rad_reduced_vol_avg_mw=0.047757569353246924,
            q95=3.5610139569387185,
            qstar=2.9513713188821282,
            rmajor=8,
            rminor=2.6666666666666665,
            te=12.437097421317889,
            temp_plasma_electron_density_weighted_kev=13.745148298980761,
            vol_plasma=1888.1711539956691,
            a_plasma_poloidal=38.39822223637151,
            zeff=2.4987360098030775,
            eden_plasma_electrons_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 8.0593948787884524e19
                * 13.745148298980761
            ),
            eden_plasma_ions_thermal_vol_avg=(
                constants.KILOELECTRON_VOLT
                * 1.5
                * 7.1529510234203251e19
                * 13.745148298980761
            ),
            expected_kappa_ipb=1.68145080681586,
            expected_pden_electron_transport_loss_mw=0.07148441348179191,
            expected_pden_ion_transport_loss_mw=0.06344452856118785,
            expected_tauee=3.7242785823911264,
            expected_t_ion_energy_confinement=3.7242785823911264,
            expected_t_energy_confinement=3.7242785823911264,
            expected_p_plasma_loss_mw=290.18368660937881,
        ),
    ],
)
def test_calculate_confinement_time(confinementtimeparam, monkeypatch, physics):
    """
    Automatically generated Unit Test for calculate_confinement_time().

    This test was generated using data from
    large_tokamak_nof.IN.DAT.

    :param confinementtimeparam: the data used to mock and assert in this test.
    :type confinementtimeparam: confinementtimeparam

    :param monkeypatch: pytest fixture used to mock module/class variables
    :type monkeypatch: _pytest.monkeypatch.monkeypatch
    """
    for field in [
        "i_rad_loss",
        "tauee_in",
        "pden_plasma_rad_vol_avg_mw",
        "kappa_ipb",
        "p_plasma_ohmic_mw",
        "f_p_alpha_plasma_deposited",
    ]:
        monkeypatch.setattr(
            physics.data.physics, field, getattr(confinementtimeparam, field)
        )

    confinement_time_data = physics.confinement.calculate_confinement_time(
        i_confinement_time=confinementtimeparam.i_confinement_time,
        i_plasma_ignited=confinementtimeparam.i_plasma_ignited,
        m_fuel_amu=confinementtimeparam.m_fuel_amu,
        p_alpha_total_mw=confinementtimeparam.p_alpha_total_mw,
        aspect=confinementtimeparam.aspect,
        b_plasma_toroidal_on_axis=confinementtimeparam.b_plasma_toroidal_on_axis,
        nd_plasma_electrons_vol_avg=confinementtimeparam.nd_plasma_electrons_vol_avg,
        nd_plasma_electron_line=confinementtimeparam.nd_plasma_electron_line,
        eps=confinementtimeparam.eps,
        hfact=confinementtimeparam.hfact,
        kappa=confinementtimeparam.kappa,
        kappa95=confinementtimeparam.kappa95,
        p_non_alpha_charged_mw=confinementtimeparam.p_non_alpha_charged_mw,
        p_hcd_injected_total_mw=confinementtimeparam.p_hcd_injected_total_mw,
        plasma_current=confinementtimeparam.plasma_current,
        pden_plasma_core_rad_reduced_vol_avg_mw=confinementtimeparam.pden_plasma_core_rad_reduced_vol_avg_mw,
        q95=confinementtimeparam.q95,
        qstar=confinementtimeparam.qstar,
        rmajor=confinementtimeparam.rmajor,
        rminor=confinementtimeparam.rminor,
        temp_plasma_electron_density_weighted_kev=confinementtimeparam.temp_plasma_electron_density_weighted_kev,
        vol_plasma=confinementtimeparam.vol_plasma,
        zeff=confinementtimeparam.zeff,
        eden_plasma_electrons_thermal_vol_avg=confinementtimeparam.eden_plasma_electrons_thermal_vol_avg,
        eden_plasma_ions_thermal_vol_avg=confinementtimeparam.eden_plasma_ions_thermal_vol_avg,
    )

    assert physics.data.physics.kappa_ipb == pytest.approx(
        confinementtimeparam.expected_kappa_ipb
    )

    assert confinement_time_data.p_plasma_loss_mw == pytest.approx(
        confinementtimeparam.expected_p_plasma_loss_mw
    )

    factor_names = ("hfact_full_radiation", "hfact_core_radiation", "hfact_no_radiation")
    assert getattr(
        confinement_time_data, factor_names[confinementtimeparam.i_rad_loss]
    ) == pytest.approx(confinementtimeparam.hfact)

    assert confinement_time_data.pden_electron_transport_loss_mw == pytest.approx(
        confinementtimeparam.expected_pden_electron_transport_loss_mw
    )

    assert confinement_time_data.pden_ion_transport_loss_mw == pytest.approx(
        confinementtimeparam.expected_pden_ion_transport_loss_mw
    )

    assert confinement_time_data.t_electron_energy_confinement == pytest.approx(
        confinementtimeparam.expected_tauee
    )

    assert confinement_time_data.t_plasma_energy_confinement == pytest.approx(
        confinementtimeparam.expected_t_energy_confinement
    )

    assert confinement_time_data.t_ion_energy_confinement == pytest.approx(
        confinementtimeparam.expected_t_ion_energy_confinement
    )


@pytest.mark.parametrize("radiation_model", list(ConfinementRadiationLossModel))
@pytest.mark.parametrize(
    "scaling",
    [
        ConfinementTimeModel.USER_INPUT,
        ConfinementTimeModel.ITER_IPB98Y2,
        ConfinementTimeModel.ITER_89_0,
        ConfinementTimeModel.REBUT_LALLIA,
        ConfinementTimeModel.JAERI,
        ConfinementTimeModel.MINIMUM_OF_ITER_89P_AND_ITER_89_0,
        ConfinementTimeModel.MENARD_NSTX_PETTY08_HYBRID,
    ],
)
@pytest.mark.parametrize("ignited", list(PlasmaIgnitionModel))
@pytest.mark.parametrize("full_radiation_density", [0.1, 0.4])
def test_radiation_corrected_h_factors(
    physics, monkeypatch, radiation_model, scaling, ignited, full_radiation_density
):
    """Each reported H-factor reproduces the selected confinement time."""
    data = physics.data.physics
    monkeypatch.setattr(data, "i_rad_loss", radiation_model)
    monkeypatch.setattr(data, "tauee_in", 2.0)
    monkeypatch.setattr(data, "pden_plasma_rad_vol_avg_mw", full_radiation_density)
    monkeypatch.setattr(data, "p_plasma_ohmic_mw", 5.0)
    monkeypatch.setattr(data, "f_p_alpha_plasma_deposited", 0.9)
    monkeypatch.setattr(data, "pden_plasma_sync_vol_avg_mw", 0.01)
    monkeypatch.setattr(data, "p_plasma_core_rad_reduced_mw", 40.0)
    factor_names = ("hfact_full_radiation", "hfact_core_radiation", "hfact_no_radiation")
    for name in factor_names:
        monkeypatch.setattr(data, name, -1.0)

    kwargs = {
        "m_fuel_amu": 2.5,
        "p_alpha_total_mw": 100.0,
        "aspect": 2.0,
        "b_plasma_toroidal_on_axis": 5.0,
        "nd_plasma_electrons_vol_avg": 8e19,
        "nd_plasma_electron_line": 9e19,
        "eps": 0.5,
        "hfact": 1.7,
        "i_confinement_time": scaling,
        "i_plasma_ignited": ignited,
        "kappa": 1.8,
        "kappa95": 1.6,
        "p_non_alpha_charged_mw": 2.0,
        "p_hcd_injected_total_mw": 20.0,
        "plasma_current": 15e6,
        "pden_plasma_core_rad_reduced_vol_avg_mw": 0.04,
        "rmajor": 8.0,
        "rminor": 4.0,
        "temp_plasma_electron_density_weighted_kev": 12.0,
        "q95": 3.5,
        "qstar": 3.0,
        "vol_plasma": 1000.0,
        "zeff": 2.0,
        "eden_plasma_electrons_thermal_vol_avg": 2e5,
        "eden_plasma_ions_thermal_vol_avg": 1e5,
    }
    selected = physics.confinement.calculate_confinement_time(**kwargs)
    assert getattr(selected, factor_names[radiation_model]) == pytest.approx(
        kwargs["hfact"]
    )

    for model, name in zip(ConfinementRadiationLossModel, factor_names, strict=True):
        monkeypatch.setattr(data, "i_rad_loss", model)
        kwargs["hfact"] = getattr(selected, name)
        equivalent = physics.confinement.calculate_confinement_time(**kwargs)
        assert equivalent.t_electron_energy_confinement == pytest.approx(
            selected.t_electron_energy_confinement
        )

    assert tuple(getattr(data, name) for name in factor_names) == (-1.0,) * 3


def test_calculate_plasma_masses(physics):
    """Test calculate_plasma_masses()"""
    m_fuel_amu = 2.5
    m_ions_total_amu = 3.0
    nd_plasma_ions_total_vol_avg = 1.0e20
    nd_plasma_fuel_ions_vol_avg = 0.8e20
    nd_plasma_alphas_thermal_vol_avg = 0.1e20
    vol_plasma = 100.0
    nd_plasma_electrons_vol_avg = 1.0e20

    (
        m_plasma_fuel_ions,
        m_plasma_ions_total,
        m_plasma_alpha,
        m_plasma_electron,
        m_plasma,
    ) = physics.calculate_plasma_masses(
        m_fuel_amu=m_fuel_amu,
        m_ions_total_amu=m_ions_total_amu,
        nd_plasma_ions_total_vol_avg=nd_plasma_ions_total_vol_avg,
        nd_plasma_fuel_ions_vol_avg=nd_plasma_fuel_ions_vol_avg,
        nd_plasma_alphas_thermal_vol_avg=nd_plasma_alphas_thermal_vol_avg,
        vol_plasma=vol_plasma,
        nd_plasma_electrons_vol_avg=nd_plasma_electrons_vol_avg,
    )

    assert m_plasma_fuel_ions == pytest.approx(3.32107813784e-05, abs=1e-30)
    assert m_plasma_ions_total == pytest.approx(4.9816172067599995e-05, abs=1e-30)
    assert m_plasma_alpha == pytest.approx(6.644657345e-06, abs=1e-30)
    assert m_plasma_electron == pytest.approx(9.1093837139e-09, abs=1e-34)
    assert m_plasma == pytest.approx(4.982528145131389e-05, abs=1e-30)


def test_calaculate_stored_thermal_energy(physics):
    """Test calaculate_stored_thermal_energy()"""

    (eden_plasma_electrons_thermal_vol_avg, e_plasma_electrons_thermal) = (
        physics.calaculate_stored_thermal_energy(
            vol_plasma=100.0,
            nd_plasma_vol_avg=1e20,
            temp_plasma_density_weighted_vol_avg_kev=13.745148298980761,
        )
    )

    assert eden_plasma_electrons_thermal_vol_avg == pytest.approx(
        330332.3315323773, abs=1e-30
    )
    assert e_plasma_electrons_thermal == pytest.approx(33033233.15323773, abs=1e-30)


def test_calculate_current_profile_index_wesson(physics):
    """Test calculate_current_profile_index_wesson()."""
    qstar = 3.5
    q0 = 1.5
    result = physics.calculate_current_profile_index_wesson(qstar, q0)
    assert result == pytest.approx(1.33333, abs=0.0001)


def test_calculate_internal_inductance_wesson():
    """Test calculate_internal_inductance_wesson()."""
    alphaj = 0.8
    result = PlasmaInductance.calculate_internal_inductance_wesson(alphaj)
    assert result == pytest.approx(0.8595087177751706, abs=0.0001)


def test_calculate_internal_inductance_menard():
    """Test calculate_internal_inductance_menard()."""
    kappa = 2.8
    result = PlasmaInductance.calculate_internal_inductance_menard(kappa)
    assert result == pytest.approx(0.6, abs=0.001)


def test_calculate_beta_norm_max_wesson():
    """Test calculate_beta_norm_max_wesson()."""
    ind_plasma_internal_norm = 1.5
    result = PlasmaBeta.calculate_beta_norm_max_wesson(ind_plasma_internal_norm)
    assert result == pytest.approx(6.0, abs=0.001)


def test_calculate_beta_norm_max_original():
    """Test calculate_beta_norm_max_original()"""
    eps = 0.5
    result = PlasmaBeta.calculate_beta_norm_max_original(eps)
    assert result == pytest.approx(3.8932426932522994, abs=0.00001)


def test_calculate_beta_norm_max_menard():
    """Test calculate_beta_norm_max_menard()."""
    eps = 0.5
    result = PlasmaBeta.calculate_beta_norm_max_menard(eps)
    assert result == pytest.approx(4.197251361676802, abs=0.000001)


def test_calculate_beta_norm_max_tholerus():
    """Test calculate_beta_norm_max_tholerus()"""
    c_beta = 0.5
    pres_plasma_on_axis = 2.0
    pres_plasma_vol_avg = 1.0
    result = PlasmaBeta.calculate_beta_norm_max_tholerus(
        c_beta, pres_plasma_on_axis, pres_plasma_vol_avg
    )
    assert result == pytest.approx(5.075, abs=0.00001)


def test_calculate_beta_norm_max_stambaugh():
    """Test calculate_beta_norm_max_tholerus()"""
    f_c_plasma_bootstrap = 0.7
    kappa = 2.0
    aspect = 2.5
    result = PlasmaBeta.calculate_beta_norm_max_stambaugh(
        f_c_plasma_bootstrap, kappa, aspect
    )
    assert result == pytest.approx(3.840954484207041, abs=0.00001)


def test_calculate_internal_inductance_iter_3():
    """Test calculate_normalised_internal_inductance_iter_3."""
    result = PlasmaInductance.calculate_normalised_internal_inductance_iter_3(
        b_plasma_poloidal_vol_avg=1.0, c_plasma=1.5e7, vol_plasma=1000.0, rmajor=6.2
    )
    assert result == pytest.approx(0.9078959099585583, abs=0.00001)


def test_calculate_normalised_beta():
    """Test calculate_normalised_beta()"""
    beta = 0.05
    rminor = 2.0
    c_plasma = 15.0e6
    b_field = 5.0

    result = PlasmaBeta.calculate_normalised_beta(
        beta=beta, rminor=rminor, c_plasma=c_plasma, b_field=b_field
    )
    assert result == pytest.approx(3.3333333333333335, abs=1e-6)


def test_calculate_plasma_energy_from_beta():
    """Test calculate_plasma_energy_from_beta()"""
    beta = 0.02
    b_field = 5.3
    vol_plasma = 1000.0
    result = PlasmaBeta.calculate_plasma_energy_from_beta(
        beta=beta, b_field=b_field, vol_plasma=vol_plasma
    )
    assert result == pytest.approx(335299676.2083403, rel=0.01)


def test_calculate_electron_ion_equilibration_time():
    """Test the electron-ion equilibration time against the SI formula."""
    result = _calculate_electron_ion_equilibration_time(
        temp_plasma_electron_kev=10.0,
        temp_plasma_ion_kev=10.0,
        nd_plasma_ions=1e20,
        plasma_coulomb_log_electron_ion=17.0,
        m_ion=2 * constants.PROTON_MASS,
        n_charge_ion=1.0,
    )

    assert result == pytest.approx(0.3717870576939467, rel=1e-10)


@pytest.mark.parametrize(
    ("density", "electron_temp", "ion_temp", "time", "expected"),
    [
        (1e20, 10.0, 5.0, 0.5, 240326.4951),
        (1e20, 5.0, 10.0, 0.5, -240326.4951),
        (1e20, 5.0, 5.0, 0.5, 0.0),
        (2e20, 10.0, 5.0, 2.0, 120163.24755),
    ],
)
def test_ion_electron_equilibration_power_density(
    density, electron_temp, ion_temp, time, expected
):
    result = DetailedPhysics.calculate_ion_electron_equilibration_power_density(
        nd_plasma_electrons=density,
        temp_plasma_electron_kev=electron_temp,
        temp_plasma_ion_kev=ion_temp,
        t_plasma_ion_electron_equilibration=time,
    )

    assert result == pytest.approx(expected)


def test_ion_electron_equilibration_power_density_profile():
    result = DetailedPhysics.calculate_ion_electron_equilibration_power_density(
        nd_plasma_electrons=np.array([1e20, 2e20, 1e20]),
        temp_plasma_electron_kev=np.array([10.0, 5.0, 5.0]),
        temp_plasma_ion_kev=np.array([5.0, 10.0, 5.0]),
        t_plasma_ion_electron_equilibration=np.array([0.5, 1.0, 1.0]),
    )

    assert result == pytest.approx([240326.4951, -240326.4951, 0.0])


@pytest.mark.parametrize(
    ("deuterons", "tritons", "alphas", "expected"),
    [
        (4e19, 4e19, 1e19, -0.11232336205051228),
        (4e19, 0.0, 0.0, -0.051734156262965646),
        (0.0, 4e19, 0.0, -0.03455029753418304),
        (0.0, 0.0, 1e19, -0.026038908253363597),
        (0.0, 0.0, 0.0, 0.0),
    ],
)
def test_total_ion_electron_equilibration_power_density(
    deuterons, tritons, alphas, expected
):
    result = calculate_total_ion_electron_equilibration_power_density(
        nd_electrons=1e20,
        temp_plasma_electron_kev=10.0,
        temp_plasma_ion_kev=12.0,
        nd_deuterons=deuterons,
        nd_tritons=tritons,
        nd_thermal_alphas=alphas,
        plasma_coulomb_log_electron_ion=17.0,
    )
    assert result == pytest.approx(expected)


def test_total_ion_electron_equilibration_power_density_sign_and_invalid_density():
    kwargs = {
        "nd_electrons": 1e20,
        "temp_plasma_electron_kev": 12.0,
        "temp_plasma_ion_kev": 10.0,
        "nd_deuterons": 4e19,
        "nd_tritons": 4e19,
        "nd_thermal_alphas": 1e19,
        "plasma_coulomb_log_electron_ion": 17.0,
    }
    assert calculate_total_ion_electron_equilibration_power_density(**kwargs) > 0

    kwargs["temp_plasma_ion_kev"] = 12.0
    assert calculate_total_ion_electron_equilibration_power_density(
        **kwargs
    ) == pytest.approx(0.0)

    kwargs["nd_thermal_alphas"] = -1.0
    with pytest.raises(ProcessValueError, match="Ion densities"):
        calculate_total_ion_electron_equilibration_power_density(**kwargs)


@pytest.mark.parametrize(
    ("b_field", "m_particle", "z_particle", "expected"),
    [
        (1.0, constants.ELECTRON_MASS, 1.0, 2.799249e10),  # typical electron in 1T field
        (2.0, constants.ELECTRON_MASS, 1.0, 5.598498e10),  # double field
        (1.0, constants.PROTON_MASS, 1.0, 15245186.43761083),  # proton in 1T field
        (0.5, constants.ELECTRON_MASS, 2.0, 2.799249e10),  # half field, double charge
        (0.0, constants.ELECTRON_MASS, 1.0, 0.0),  # zero field
    ],
)
def test_calculate_larmor_frequency(b_field, m_particle, z_particle, expected):
    """Test calculate_larmor_frequency for various particles and fields."""
    result = DetailedPhysics.calculate_larmor_frequency(
        b_field=b_field, m_particle=m_particle, z_particle=z_particle
    )
    assert result == pytest.approx(expected, rel=1e-5)


@pytest.mark.parametrize(
    ("nd_particle", "m_particle", "z_particle", "expected"),
    [
        (1.0e20, constants.ELECTRON_MASS, 1.0, 89786628157.96086),
        (1.0e19, constants.PROTON_MASS, 1.0, 662608904.2919972),
        (5.0e19, constants.PROTON_MASS, 2.0, 2963277104.987116),
        (0.0, constants.ELECTRON_MASS, 1.0, 0.0),
    ],
)
def test_calculate_plasma_frequency(nd_particle, m_particle, z_particle, expected):
    """Parametrised tests for DetailedPhysics.calculate_plasma_frequency()."""

    result = DetailedPhysics.calculate_plasma_frequency(
        nd_particle, m_particle, z_particle
    )
    assert result == pytest.approx(expected, rel=1e-12, abs=1e-12)


@pytest.mark.parametrize(
    ("mass", "velocity", "expected"),
    [
        (constants.ELECTRON_MASS, constants.SPEED_LIGHT * 0.1, 3.861592674352376e-12),
        (constants.PROTON_MASS, constants.SPEED_LIGHT * 0.5, 4.2061782010279145e-16),
        (constants.PROTON_MASS, 1e3, 6.304902508360882e-11),
    ],
)
def test_calculate_debroglie_wavelength(mass, velocity, expected):
    """Test DetailedPhysics.calculate_debroglie_wavelength with several parameters."""
    result = DetailedPhysics.calculate_debroglie_wavelength(mass, velocity)
    assert result == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize(
    ("e_kev", "mass", "expected"),
    [
        (0.0, constants.ELECTRON_MASS, 0.0),
        (1.6e-19, constants.ELECTRON_MASS, 592693.0770572403),
        (1.0e-13, constants.ELECTRON_MASS, 267699064.11978555),
        (1.0e-10, constants.PROTON_MASS, 239716127.82335472),
    ],
)
def test_calculate_relativistic_particle_speed(e_kev, mass, expected):
    """Parametrised tests for DetailedPhysics.calculate_relativistic_particle_speed"""

    result = DetailedPhysics.calculate_relativistic_particle_speed(
        e_kinetic=e_kev, mass=mass
    )
    assert result == pytest.approx(expected, rel=1e-5)


@pytest.mark.parametrize(
    ("velocity", "expected_gamma"),
    [
        (0.0, 1.0),
        (0.6 * constants.SPEED_LIGHT, 1.25),
        (0.99 * constants.SPEED_LIGHT, 7.088812050083354),
    ],
)
def test_calculate_lorentz_factor(velocity, expected_gamma):
    """Test DetailedPhysics.calculate_lorentz_factor for several velocities."""

    result = DetailedPhysics.calculate_lorentz_factor(velocity=velocity)
    assert result == pytest.approx(expected_gamma, rel=1e-12)


@pytest.mark.parametrize(
    ("temp_keV", "nd", "expected"),
    [
        (1.0, 1e19, 7.433941993525029e-05),
        (10.0, 1e20, 7.433941993525029e-05),
        (0.1, 1e18, 7.433941993525029e-05),
    ],
)
def test_calculate_debye_length_parametrized(temp_keV, nd, expected):
    """Parametrized test for DetailedPhysics.calculate_debye_length."""
    result = DetailedPhysics.calculate_debye_length(temp_keV, nd)
    assert result == pytest.approx(expected, rel=1e-12)


def test_detailed_physics_run_computes_profiles(monkeypatch, physics, process_models):
    # Minimal plasma profile
    plasma = process_models.plasma_profile
    plasma.teprofile.profile_x = np.array([0.0, 0.5, 1.0])
    plasma.teprofile.profile_y = np.array([1.0, 2.0, 3.0])  # keV
    plasma.neprofile.profile_x = plasma.teprofile.profile_x
    plasma.neprofile.profile_y = np.array([1.0e19, 2.0e19, 3.0e19])  # m^-3
    plasma.tiprofile.profile_x = plasma.teprofile.profile_x
    plasma.tiprofile.profile_y = np.array([1.0, 2.0, 3.0])  # keV

    monkeypatch.setattr(
        physics.data.physics,
        "temp_plasma_electron_vol_avg_kev",
        np.mean(plasma.teprofile.profile_y),
    )
    monkeypatch.setattr(
        physics.data.physics,
        "nd_plasma_electrons_vol_avg",
        np.mean(plasma.neprofile.profile_y),
    )
    monkeypatch.setattr(
        physics.data.physics,
        "b_plasma_toroidal_profile",
        np.ones(2 * len(plasma.neprofile.profile_y)) * 5.0,
    )
    monkeypatch.setattr(physics.data.physics, "b_plasma_toroidal_on_axis", 5.0)
    monkeypatch.setattr(physics.data.physics, "f_temp_plasma_ion_electron", 1.0)
    monkeypatch.setattr(physics.data.physics, "f_plasma_fuel_deuterium", 0.5)
    monkeypatch.setattr(physics.data.physics, "f_plasma_fuel_tritium", 0.5)
    monkeypatch.setattr(
        physics.data.physics,
        "nd_plasma_fuel_ions_vol_avg",
        np.mean(plasma.neprofile.profile_y),
    )
    monkeypatch.setattr(
        physics.data.physics,
        "nd_plasma_alphas_thermal_vol_avg",
        np.mean(plasma.neprofile.profile_y) * 0.1,
    )

    # Set global physics variables required by DetailedPhysics.run
    physics.data.physics.temp_plasma_electron_vol_avg_kev = float(
        np.mean(plasma.teprofile.profile_y)
    )
    physics.data.physics.nd_plasma_electrons_vol_avg = float(
        np.mean(plasma.neprofile.profile_y)
    )
    # toroidal field profile for larmor frequency calc
    physics.data.physics.b_plasma_toroidal_profile = (
        np.ones(2 * len(plasma.neprofile.profile_y)) * 5.0
    )

    dp = process_models.physics_detailed

    # Run should complete without error and populate physics.data.physics
    dp.run()

    n = len(plasma.teprofile.profile_y)
    assert physics.data.physics.len_plasma_debye_electron_vol_avg > 0
    assert hasattr(physics.data.physics, "len_plasma_debye_electron_profile")
    assert np.shape(physics.data.physics.len_plasma_debye_electron_profile)[0] == n

    assert np.shape(physics.data.physics.vel_plasma_electron_profile)[0] == n
    assert np.all(np.isfinite(physics.data.physics.vel_plasma_electron_profile))

    assert np.shape(physics.data.physics.freq_plasma_electron_profile)[0] == n
    assert np.all(np.isfinite(physics.data.physics.freq_plasma_electron_profile))

    assert (
        np.shape(physics.data.physics.freq_plasma_larmor_toroidal_electron_profile)[0]
        == n * 2
    )
    assert np.all(
        np.isfinite(physics.data.physics.freq_plasma_larmor_toroidal_electron_profile)
    )

    assert (
        np.shape(physics.data.physics.plasma_coulomb_log_electron_electron_profile)[0]
        == n
    )
    assert np.all(
        np.isfinite(physics.data.physics.plasma_coulomb_log_electron_electron_profile)
    )

    assert (
        np.shape(physics.data.physics.t_plasma_electron_electron_collision_profile)[0]
        == n
    )
    assert np.all(
        np.isfinite(physics.data.physics.t_plasma_electron_electron_collision_profile)
    )

    assert (
        np.shape(physics.data.physics.freq_plasma_electron_electron_collision_profile)[0]
        == n
    )
    assert np.all(
        np.isfinite(physics.data.physics.freq_plasma_electron_electron_collision_profile)
    )

    assert (
        np.shape(
            physics.data.physics.len_plasma_electron_electron_mean_free_path_profile
        )[0]
        == n
    )
    assert np.all(
        np.isfinite(
            physics.data.physics.len_plasma_electron_electron_mean_free_path_profile
        )
    )

    assert (
        np.shape(physics.data.physics.t_plasma_electron_alpha_spitzer_slow_profile)[0]
        == n
    )
    assert np.all(
        np.isfinite(physics.data.physics.t_plasma_electron_alpha_spitzer_slow_profile)
    )

    assert np.shape(physics.data.physics.res_plasma_fuel_spitzer_profile)[0] == n
    assert np.all(np.isfinite(physics.data.physics.res_plasma_fuel_spitzer_profile))


@pytest.mark.parametrize(
    (
        "rmajor",
        "rminor",
        "plasma_current",
        "b_plasma_toroidal_on_axis",
        "kappa95",
        "triang95",
        "expected",
    ),
    [
        (
            8.0,
            2.6666666666666665,
            18398455.678867526,
            5.7000000000000002,
            1.6517857142857142,
            0.33333333333333331,
            2.90080289950078,
        )
    ],
)
def test_calculate_cylindrical_safety_factor_parametrized(
    rmajor,
    rminor,
    plasma_current,
    b_plasma_toroidal_on_axis,
    kappa95,
    triang95,
    expected,
):
    """Parametrized test for calculate_cylindrical_safety_factor."""
    result = calculate_cylindrical_safety_factor(
        rmajor, rminor, plasma_current, b_plasma_toroidal_on_axis, kappa95, triang95
    )
    assert result == pytest.approx(expected, rel=1e-12)
