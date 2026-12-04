"""Integration tests for plot_summary.py."""

from shutil import copy

import matplotlib.pyplot as plt
import numpy as np
import pytest

from process.core.io.mfile import MFile
from process.core.io.plot.cli import plot_summary_cli
from process.core.io.plot.summary.profiles.bootstrap import plot_sauter_bootstrap_summary
from process.models.physics.flux_surface_geometry import miller_shape_profiles


def test_input_file(temp_data, mfile_name, cli_runner):
    """Run plot_summary on an input MFILE and check for an output.

    :param temp_data: temporary data dir
    :type temp_data: Path
    :param mfile_name: name of the mfile in the data dir
    :type mfile_name: str
    """
    mfile = temp_data / mfile_name
    mfile_str = str(mfile)
    mfile_str = str(mfile)
    cli_runner(plot_summary_cli, args=["-f", mfile_str])

    # Assert the pdf has been created, named after the MFILE
    assert (temp_data / f"{mfile_name}.SUMMARY.pdf").exists()


def test_input_file_cwd(temp_data_cwd, mfile_name, cli_runner):
    """Run plot_summary on an MFILE in the cwd.

    :param temp_data_cwd: temporary data dir, which is also the cwd
    :type temp_data_cwd: Path
    :param mfile_name: name of the mfile in the data dir
    :type mfile_name: str
    """
    # Copy the mfile to its default name
    copy(temp_data_cwd / mfile_name, temp_data_cwd / "MFILE.DAT")

    # Run plot_summary with no args, which will look for the default-named mfile
    cli_runner(plot_summary_cli, args=["-f", (temp_data_cwd / "MFILE.DAT").as_posix()])

    # Assert the pdf has been created, named after the MFILE
    assert (temp_data_cwd / "MFILE.DAT.SUMMARY.pdf").exists()


def test_sauter_miller_surfaces_in_summary(temp_data, mfile_name):
    """The plotted Miller edge uses the stored edge shape and minor radius."""
    mfile = MFile(filename=str(temp_data / mfile_name))
    fig = plt.figure(figsize=(12, 9))
    try:
        plot_sauter_bootstrap_summary(fig, mfile, 1)
        geometry = next(
            ax for ax in fig.axes if ax.get_title() == "Assumed Miller flux surfaces"
        )
        major = mfile.get("rmajor", scan=1)
        minor = mfile.get("rminor", scan=1)
        surfaces = [
            line
            for line in geometry.lines
            if line.get_linestyle() == "-" and line.get_marker() == "None"
        ]
        np.testing.assert_allclose(
            [(line.get_xdata()[0] - major) / minor for line in surfaces],
            [
                0.125,
                0.25,
                0.375,
                0.5,
                0.625,
                0.75,
                0.875,
                0.9,
                0.925,
                0.95,
                0.975,
                1.0,
            ],
        )
        assert len({line.get_color() for line in surfaces}) == 1
        r, z = surfaces[-1].get_data()
        np.testing.assert_allclose(
            r[[0, 90, 180]],
            [
                major + minor,
                major - minor * mfile.get("triang", scan=1),
                major - minor,
            ],
        )
        assert z[90] == pytest.approx(minor * mfile.get("kappa", scan=1))
        assert any(
            line.get_label() == "PROCESS plasma outline" for line in geometry.lines
        )
        elongation_axis = next(
            ax for ax in fig.axes if ax.get_ylabel() == r"Elongation $\kappa$"
        )
        triangularity_axis = next(
            ax for ax in fig.axes if ax.get_ylabel() == r"Triangularity $\delta$"
        )
        (elongation,) = elongation_axis.lines
        (triangularity,) = triangularity_axis.lines
        x, plotted_kappa = elongation.get_data()
        x_delta, plotted_delta = triangularity.get_data()
        expected_kappa, _, expected_delta, _ = miller_shape_profiles(
            x,
            mfile.get("kappa", scan=1),
            mfile.get("kappa95", scan=1),
            mfile.get("triang", scan=1),
            mfile.get("triang95", scan=1),
        )
        np.testing.assert_array_equal(x_delta, x)
        np.testing.assert_allclose(plotted_kappa, expected_kappa)
        np.testing.assert_allclose(plotted_delta, expected_delta)
        np.testing.assert_allclose(
            plotted_kappa[[0, 190, 200]],
            [mfile.get("kappa95", scan=1)] * 2 + [mfile.get("kappa", scan=1)],
        )
        np.testing.assert_allclose(
            plotted_delta[[0, 190, 200]],
            [0, mfile.get("triang95", scan=1), mfile.get("triang", scan=1)],
        )
    finally:
        plt.close(fig)
