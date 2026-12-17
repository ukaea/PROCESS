import pytest

from process.models.physics import confinement_time


@pytest.mark.parametrize(
    ("func", "args", "expected"),
    [
        (confinement_time.neo_alcator_confinement_time, (1.0, 1.0, 1.0, 1.0), 0.07),
        (confinement_time.mirnov_confinement_time, (1.0, 1.0, 1.0), 0.2),
        (
            confinement_time.merezhkin_muhkovatov_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.011067971810589328,
        ),
        (confinement_time.shimomura_confinement_time, (1.0, 1.0, 1.0, 1.0, 1.0), 0.045),
        (
            confinement_time.kaye_goldston_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.04490731195102493,
        ),
        (
            confinement_time.iter_89p_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.048,
        ),
        (
            confinement_time.iter_89_0_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.104,
        ),
        (
            confinement_time.rebut_lallia_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.18434273785533292,
        ),
        (
            confinement_time.goldston_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.03021037349432586,
        ),
        (
            confinement_time.t10_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.07307692307692307,
        ),
        (
            confinement_time.jaeri_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.13187536611732242,
        ),
        (
            confinement_time.kaye_big_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.105,
        ),
        (
            confinement_time.iter_h90_p_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.064,
        ),
        (
            confinement_time.riedel_l_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.044,
        ),
        (
            confinement_time.christiansen_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.24,
        ),
        (
            confinement_time.lackner_gottardi_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.13120344887319335,
        ),
        (
            confinement_time.neo_kaye_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.063,
        ),
        (
            confinement_time.riedel_h_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.1,
        ),
        (
            confinement_time.iter_h90_p_amended_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.082,
        ),
        (confinement_time.sudo_et_al_confinement_time, (1.0, 1.0, 1.0, 1.0, 1.0), 0.17),
        (
            confinement_time.gyro_reduced_bohm_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0),
            0.25,
        ),
        (
            confinement_time.lackner_gottardi_stellarator_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.17,
        ),
        (
            confinement_time.iter_93h_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.036,
        ),
        (
            confinement_time.iter_h97p_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.031,
        ),
        (
            confinement_time.iter_h97p_elmy_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.029,
        ),
        (
            confinement_time.iter_96p_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.023,
        ),
        (
            confinement_time.valovic_elmy_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.067,
        ),
        (
            confinement_time.kaye_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.021,
        ),
        (
            confinement_time.iter_pb98py_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.0615,
        ),
        (
            confinement_time.iter_ipb98y_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.0365,
        ),
        (
            confinement_time.iter_ipb98y1_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.0503,
        ),
        (
            confinement_time.iter_ipb98y2_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.0562,
        ),
        (
            confinement_time.iter_ipb98y3_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.0564,
        ),
        (
            confinement_time.iter_ipb98y4_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.0587,
        ),
        (
            confinement_time.iss95_stellarator_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.079,
        ),
        (
            confinement_time.iss04_stellarator_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.134,
        ),
        (
            confinement_time.ds03_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.028,
        ),
        (
            confinement_time.murari_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.03669697337069055,
        ),
        (
            confinement_time.petty08_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.052,
        ),
        (
            confinement_time.lang_high_density_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            1.0970434976417428e-103,
        ),
        (confinement_time.hubbard_nominal_confinement_time, (1.0, 1.0, 1.0, 1.0), 0.014),
        (confinement_time.hubbard_lower_confinement_time, (1.0, 1.0, 1.0, 1.0), 0.014),
        (confinement_time.hubbard_upper_confinement_time, (1.0, 1.0, 1.0, 1.0), 0.014),
        (
            confinement_time.menard_nstx_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.095,
        ),
        (
            confinement_time.menard_nstx_petty08_hybrid_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.095,
        ),
        (
            confinement_time.nstx_gyro_bohm_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0),
            0.21,
        ),
        (
            confinement_time.itpa20_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.06863001842086452,
        ),
        (
            confinement_time.itpa20_il_confinement_time,
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0),
            0.09877603755850378,
        ),
        (confinement_time.ncst_confinement_time, (1.0, 1.0, 1.0, 1.0), 0.11),
        (confinement_time.paz_soldan_nt_confinement_time, (1.0, 1.0, 1.0, 1.0), 0.0821),
    ],
)
def test_confinement_time(func, args, expected):
    result = func(*args)
    assert result == pytest.approx(expected)


@pytest.mark.parametrize(
    ("func", "args", "expected"),
    [
        (
            confinement_time.calculate_double_and_triple_product,
            (7.5e19, 12.569, 3.402116961408892),
            (2.5515877210566689e20, 3.2070906065961275e21),
        )
    ],
)
def test_calculate_double_and_triple_product(func, args, expected):
    result = func(*args)
    assert result == pytest.approx(expected)
