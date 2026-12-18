import pytest

from process.core import constants
from process.models.physics import current_drive as current_drive_module


@pytest.fixture
def current_drive(process_models):
    """Fixture to get the CurrentDrive instance from process_models

    :returns current_drive: initialised CurrentDrive object
    :rtype: process.current_drive.CurrentDrive
    """
    return process_models.current_drive


def test_current_drive_primary_lower_hybrid(current_drive):
    current_drive.data.current_drive.i_hcd_primary = 1  # Lower Hybrid
    current_drive.data.current_drive.i_hcd_secondary = 0
    current_drive.data.current_drive.i_hcd_calculations = 1
    current_drive.data.current_drive.p_hcd_primary_extra_heat_mw = 0.0
    current_drive.data.current_drive.eta_cd_hcd_secondary = 0.0
    current_drive.data.physics.nd_plasma_electrons_vol_avg = 1e20
    current_drive.data.physics.temp_plasma_electron_vol_avg_kev = 10
    current_drive.data.physics.rmajor = 6.2
    current_drive.data.physics.plasma_current = 15e6
    current_drive.data.physics.f_c_plasma_auxiliary = 0.2
    current_drive.data.current_drive.eta_lowhyb_injector_wall_plug = 0.4
    current_drive.current_drive()

    assert current_drive.data.current_drive.eta_cd_hcd_primary == pytest.approx(
        0.07812311, rel=1e-6
    )
    assert current_drive.data.current_drive.eta_cd_norm_hcd_primary == pytest.approx(
        0.48436326, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_secondary == pytest.approx(
        0.0, rel=1e-6
    )
    assert current_drive.data.current_drive.p_hcd_primary_injected_mw == pytest.approx(
        38.4009309, rel=1e-6
    )
    assert current_drive.data.current_drive.c_hcd_primary_driven == pytest.approx(
        3000000.0, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_primary == pytest.approx(
        0.2, rel=1e-6
    )
    assert current_drive.data.heat_transport.p_hcd_primary_electric_mw == pytest.approx(
        96.00232726, rel=1e-6
    )
    assert (
        current_drive.data.heat_transport.p_hcd_secondary_electric_mw
        == pytest.approx(0.0, rel=1e-6)
    )
    assert current_drive.data.current_drive.p_hcd_injected_total_mw == pytest.approx(
        38.4009309, rel=1e-6
    )
    assert current_drive.data.current_drive.p_hcd_injected_electrons_mw == pytest.approx(
        38.4009309, rel=1e-6
    )


def test_current_drive_primary_lower_hybrid_with_heat(current_drive):
    current_drive.data.current_drive.i_hcd_primary = 1  # Lower Hybrid
    current_drive.data.current_drive.i_hcd_secondary = 0
    current_drive.data.current_drive.i_hcd_calculations = 1
    current_drive.data.current_drive.p_hcd_primary_extra_heat_mw = (
        5.0  # Adding primary heat
    )
    current_drive.data.current_drive.eta_cd_hcd_secondary = 0.0
    current_drive.data.physics.nd_plasma_electrons_vol_avg = 1e20
    current_drive.data.physics.temp_plasma_electron_vol_avg_kev = 10
    current_drive.data.physics.rmajor = 6.2
    current_drive.data.physics.plasma_current = 15e6
    current_drive.data.physics.f_c_plasma_auxiliary = 0.2
    current_drive.data.current_drive.eta_lowhyb_injector_wall_plug = 0.4
    current_drive.current_drive()

    assert current_drive.data.current_drive.eta_cd_hcd_primary == pytest.approx(
        0.07812311, rel=1e-6
    )
    assert current_drive.data.current_drive.eta_cd_norm_hcd_primary == pytest.approx(
        0.48436326, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_secondary == pytest.approx(
        0.0, rel=1e-6
    )
    assert current_drive.data.current_drive.p_hcd_primary_injected_mw == pytest.approx(
        38.4009309, rel=1e-6
    )  # Adjusted for extra heat
    assert current_drive.data.current_drive.c_hcd_primary_driven == pytest.approx(
        3000000.0, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_primary == pytest.approx(
        0.2, rel=1e-6
    )
    assert current_drive.data.heat_transport.p_hcd_primary_electric_mw == pytest.approx(
        108.50232725752629, rel=1e-6
    )  # Adjusted for extra heat
    assert (
        current_drive.data.heat_transport.p_hcd_secondary_electric_mw
        == pytest.approx(0.0, rel=1e-6)
    )
    assert current_drive.data.current_drive.p_hcd_injected_total_mw == pytest.approx(
        43.4009309, rel=1e-6
    )  # Adjusted for extra heat
    assert current_drive.data.current_drive.p_hcd_injected_electrons_mw == pytest.approx(
        43.4009309, rel=1e-6
    )
    assert current_drive.data.current_drive.p_hcd_injected_ions_mw == pytest.approx(
        0.0, rel=1e-6
    )


def test_sigbeam():
    assert current_drive_module._sigbeam(
        1e3, 13.07, 8.0e-1, 0.1, 1e-4, 1e-4, 1e-4
    ) == pytest.approx(2.013589662302492e-11)


def test_current_drive_primary_neutral_beam(current_drive):
    current_drive.data.current_drive.i_hcd_primary = 5  # Neutral Beam
    current_drive.data.current_drive.i_hcd_secondary = 0
    current_drive.data.current_drive.i_hcd_calculations = 1
    current_drive.data.current_drive.p_hcd_primary_extra_heat_mw = 0.0
    current_drive.data.current_drive.eta_cd_hcd_secondary = 0.0
    current_drive.data.physics.nd_plasma_electrons_vol_avg = 1e20
    current_drive.data.physics.temp_plasma_electron_vol_avg_kev = 10
    current_drive.data.physics.rmajor = 6.2
    current_drive.data.physics.plasma_current = 15e6
    current_drive.data.physics.f_c_plasma_auxiliary = 0.2
    current_drive.data.current_drive.eta_beam_injector_wall_plug = 0.3
    current_drive.data.physics.m_beam_amu = 2.0
    current_drive.data.physics.temp_plasma_electron_density_weighted_kev = 10.0
    current_drive.data.physics.n_charge_plasma_effective_vol_avg = 2.0
    current_drive.data.physics.dlamie = 1.0
    current_drive.data.physics.n_charge_plasma_effective_mass_weighted_vol_avg = 0.4
    current_drive.current_drive()

    assert current_drive.data.current_drive.eta_cd_hcd_primary == pytest.approx(
        0.050571139708731186, rel=1e-6
    )
    assert current_drive.data.current_drive.eta_cd_norm_hcd_primary == pytest.approx(
        0.31354106619413336, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_secondary == pytest.approx(
        0.0, rel=1e-6
    )
    assert current_drive.data.current_drive.p_hcd_primary_injected_mw == pytest.approx(
        59.32237274617019, rel=1e-6
    )
    assert current_drive.data.current_drive.c_hcd_primary_driven == pytest.approx(
        3000000.0, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_primary == pytest.approx(
        0.2, rel=1e-6
    )
    assert current_drive.data.heat_transport.p_hcd_primary_electric_mw == pytest.approx(
        197.74124248723396, rel=1e-6
    )
    assert (
        current_drive.data.heat_transport.p_hcd_secondary_electric_mw
        == pytest.approx(0.0, rel=1e-6)
    )
    assert current_drive.data.current_drive.p_hcd_injected_total_mw == pytest.approx(
        59.32237274617019, rel=1e-6
    )


def test_current_drive_primary_electron_cyclotron(current_drive):
    current_drive.data.current_drive.i_hcd_primary = 3  # Electron Cyclotron
    current_drive.data.current_drive.i_hcd_secondary = 0
    current_drive.data.current_drive.i_hcd_calculations = 1
    current_drive.data.current_drive.p_hcd_primary_extra_heat_mw = 0.0
    current_drive.data.current_drive.eta_cd_hcd_secondary = 0.0
    current_drive.data.physics.nd_plasma_electrons_vol_avg = 1e20
    current_drive.data.physics.temp_plasma_electron_vol_avg_kev = 10
    current_drive.data.physics.rmajor = 6.2
    current_drive.data.physics.plasma_current = 15e6
    current_drive.data.physics.f_c_plasma_auxiliary = 0.2
    current_drive.data.current_drive.eta_ecrh_injector_wall_plug = 0.5
    current_drive.data.physics.dlamee = 1.0
    current_drive.data.physics.temp_plasma_electron_density_weighted_kev = 10.0
    current_drive.current_drive()

    assert current_drive.data.current_drive.eta_cd_hcd_primary == pytest.approx(
        0.33870967741935487, rel=1e-6
    )
    assert current_drive.data.current_drive.eta_cd_norm_hcd_primary == pytest.approx(
        2.1, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_secondary == pytest.approx(
        0.0, rel=1e-6
    )
    assert current_drive.data.current_drive.p_hcd_primary_injected_mw == pytest.approx(
        8.857142857142856, rel=1e-6
    )
    assert current_drive.data.current_drive.c_hcd_primary_driven == pytest.approx(
        3000000.0, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_primary == pytest.approx(
        0.2, rel=1e-6
    )
    assert current_drive.data.heat_transport.p_hcd_primary_electric_mw == pytest.approx(
        17.71428571428571, rel=1e-6
    )
    assert (
        current_drive.data.heat_transport.p_hcd_secondary_electric_mw
        == pytest.approx(0.0, rel=1e-6)
    )
    assert current_drive.data.current_drive.p_hcd_injected_total_mw == pytest.approx(
        8.857142857142856, rel=1e-6
    )
    assert current_drive.data.current_drive.p_hcd_injected_electrons_mw == pytest.approx(
        8.857142857142856, rel=1e-6
    )


def test_current_drive_primary_ion_cyclotron(current_drive):
    current_drive.data.current_drive.i_hcd_primary = 2  # Ion Cyclotron
    current_drive.data.current_drive.i_hcd_secondary = 0
    current_drive.data.current_drive.i_hcd_calculations = 1
    current_drive.data.current_drive.p_hcd_primary_extra_heat_mw = 0.0
    current_drive.data.current_drive.eta_cd_hcd_secondary = 0.0
    current_drive.data.physics.nd_plasma_electrons_vol_avg = 1e20
    current_drive.data.physics.temp_plasma_electron_vol_avg_kev = 10
    current_drive.data.physics.rmajor = 6.2
    current_drive.data.physics.plasma_current = 15e6
    current_drive.data.physics.f_c_plasma_auxiliary = 0.2
    current_drive.data.current_drive.eta_icrh_injector_wall_plug = 0.35
    current_drive.data.physics.n_charge_plasma_effective_vol_avg = 2.0
    current_drive.data.physics.temp_plasma_electron_density_weighted_kev = 10.0
    current_drive.current_drive()

    assert current_drive.data.current_drive.eta_cd_hcd_primary == pytest.approx(
        0.025403225806451612, rel=1e-6
    )
    assert current_drive.data.current_drive.eta_cd_norm_hcd_primary == pytest.approx(
        0.1575, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_secondary == pytest.approx(
        0.0, rel=1e-6
    )
    assert current_drive.data.current_drive.p_hcd_primary_injected_mw == pytest.approx(
        118.0952380952381, rel=1e-6
    )
    assert current_drive.data.current_drive.c_hcd_primary_driven == pytest.approx(
        3000000.0, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_primary == pytest.approx(
        0.2, rel=1e-6
    )
    assert current_drive.data.heat_transport.p_hcd_primary_electric_mw == pytest.approx(
        337.4149659863946, rel=1e-6
    )
    assert (
        current_drive.data.heat_transport.p_hcd_secondary_electric_mw
        == pytest.approx(0.0, rel=1e-6)
    )
    assert current_drive.data.current_drive.p_hcd_injected_total_mw == pytest.approx(
        118.0952380952381, rel=1e-6
    )


def test_current_drive_primary_electron_bernstein(current_drive):
    current_drive.data.current_drive.i_hcd_primary = 12  # Electron Bernstein
    current_drive.data.current_drive.i_hcd_secondary = 0
    current_drive.data.current_drive.i_hcd_calculations = 1
    current_drive.data.current_drive.p_hcd_primary_extra_heat_mw = 0.0
    current_drive.data.current_drive.eta_cd_hcd_secondary = 0.0
    current_drive.data.physics.nd_plasma_electrons_vol_avg = 2e20
    current_drive.data.physics.temp_plasma_electron_vol_avg_kev = 10
    current_drive.data.physics.rmajor = 6.2
    current_drive.data.physics.plasma_current = 15e6
    current_drive.data.physics.f_c_plasma_auxiliary = 0.2
    current_drive.data.current_drive.eta_ebw_injector_wall_plug = 0.45
    current_drive.data.physics.b_plasma_toroidal_on_axis = 2.0
    current_drive.data.physics.temp_plasma_electron_density_weighted_kev = 10.0
    current_drive.data.current_drive.n_ecrh_harmonic = 2
    current_drive.data.current_drive.xi_ebw = 0.7
    constants.ELECTRON_CHARGE = constants.ELECTRON_CHARGE
    constants.ELECTRON_MASS = constants.ELECTRON_MASS
    constants.EPSILON0 = constants.EPSILON0
    current_drive.current_drive()

    assert current_drive.data.current_drive.eta_cd_hcd_primary == pytest.approx(
        0.011640447389800388, rel=1e-6
    )
    assert current_drive.data.current_drive.eta_cd_norm_hcd_primary == pytest.approx(
        0.1443415476335248, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_secondary == pytest.approx(
        0.0, rel=1e-6
    )
    assert current_drive.data.current_drive.p_hcd_primary_injected_mw == pytest.approx(
        257.72205307406523, rel=1e-6
    )
    assert current_drive.data.current_drive.c_hcd_primary_driven == pytest.approx(
        3000000.0, rel=1e-6
    )
    assert current_drive.data.current_drive.f_c_plasma_hcd_primary == pytest.approx(
        0.2, rel=1e-6
    )
    assert current_drive.data.heat_transport.p_hcd_primary_electric_mw == pytest.approx(
        572.7156734979227, rel=1e-6
    )
    assert (
        current_drive.data.heat_transport.p_hcd_secondary_electric_mw
        == pytest.approx(0.0, rel=1e-6)
    )
    assert current_drive.data.current_drive.p_hcd_injected_total_mw == pytest.approx(
        257.72205307406523, rel=1e-6
    )


@pytest.mark.parametrize(
    (
        "eta_cd_hcd",
        "nd_plasma_electrons_vol_avg",
        "rmajor",
        "temp_plasma_electron_vol_avg_kev",
    ),
    [(0.05, 1e20, 1.0, 1.0)],
)
def test_calculate_dimensionless_current_drive_efficiency_simple(
    eta_cd_hcd,
    nd_plasma_electrons_vol_avg,
    rmajor,
    temp_plasma_electron_vol_avg_kev,
    current_drive,
):
    expected = (
        (constants.ELECTRON_CHARGE**3 / constants.EPSILON0**2)
        * (
            (nd_plasma_electrons_vol_avg * rmajor)
            / (temp_plasma_electron_vol_avg_kev * constants.KILOELECTRON_VOLT)
        )
        * eta_cd_hcd
    )

    result = current_drive_module._calculate_dimensionless_current_drive_efficiency(
        eta_cd_hcd=eta_cd_hcd,
        nd_plasma_electrons_vol_avg=nd_plasma_electrons_vol_avg,
        rmajor=rmajor,
        temp_plasma_electron_vol_avg_kev=temp_plasma_electron_vol_avg_kev,
    )

    assert result == pytest.approx(expected, rel=1e-12)
