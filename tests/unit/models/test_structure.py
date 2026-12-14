"""Unit tests for structure.py"""

import pytest

from process.data_structure.pfcoil_variables import PFConductorModel


def test_structure(process_models):
    """Tests the structure model."""

    expected_fncmass = 310716.52923547616
    expected_aintmass = 5829865.436088617
    expected_clgsmass = 2018975.3864451263
    expected_coldmass = 48937690.168336436
    expected_gsm = 1685092.6111564008

    structure = process_models.structure
    data = structure.data

    data.physics.plasma_current = 17721306.969367817
    data.physics.rmajor = 8.8901
    data.physics.rminor = 2.8677741935483869
    data.physics.kappa = 1.848
    data.physics.b_plasma_toroidal_on_axis = 5.3292
    data.tfcoil.i_tf_sup = 1
    data.pf_coil.i_pf_conductor = PFConductorModel.SUPERCONDUCTING
    data.build.dr_tf_inner_bore = 15.337464674334223
    data.build.dr_tf_outboard = 0.0
    data.build.dr_tf_inboard = 0.0
    data.build.z_tf_inside_half = 9.0730900215620327
    data.fwbs.whtshld = 2294873.8131476026
    data.divertor.m_div_plate = 43563.275828777645
    data.pf_coil.m_pf_coil_conductor_total = 5446188.2481440185
    data.pf_coil.m_pf_coil_structure_total = 0.0
    data.tfcoil.m_tf_coils_total = 21234909.756419446
    data.fwbs.m_fw_total = 224802.80270851994
    data.fwbs.m_blkt_total = 3501027.3252278985
    data.fwbs.m_fw_blkt_div_coolant_total = 1199.6389920083477
    data.fwbs.dewmkg = 16426726.727684354

    structure.run()

    assert data.structure.fncmass == pytest.approx(expected_fncmass)
    assert data.structure.aintmass == pytest.approx(expected_aintmass)
    assert data.structure.clgsmass == pytest.approx(expected_clgsmass)
    assert data.structure.coldmass == pytest.approx(expected_coldmass)
    assert data.structure.gsmass == pytest.approx(expected_gsm)
