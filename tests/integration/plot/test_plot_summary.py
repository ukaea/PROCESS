"""Integration tests for plot_summary.py."""

from shutil import copy
from unittest.mock import patch

import matplotlib.pyplot as plt

from process.core.io.mfile import MFile
from process.core.io.plot.cli import plot_summary_cli
from process.core.io.plot.guazzotto_equilibrium import plot_guazzotto_equilibrium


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
    with patch(
        "process.core.io.plot.summary.plot_guazzotto_equilibrium",
        wraps=plot_guazzotto_equilibrium,
    ) as plot_guazzotto:
        cli_runner(plot_summary_cli, args=["-f", mfile_str])
    plot_guazzotto.assert_called_once()
    fig = plot_guazzotto.call_args.args[0]
    assert fig._suptitle.get_text() == "Guazzotto-Freidberg Equilibrium Analysis"
    assert any(ax.get_title() == "Safety factor" for ax in fig.axes)

    # Assert a pdf has been created
    assert list(temp_data.glob("*.pdf"))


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

    # Assert a pdf has been created
    assert list(temp_data_cwd.glob("*.pdf"))


def test_guazzotto_page_from_mfile(temp_data, mfile_name):
    """Render the new page using actual PROCESS output."""
    mfile = MFile(temp_data / mfile_name)
    fig = plt.figure(figsize=(12, 9))
    try:
        plot_guazzotto_equilibrium(fig, mfile, -1)
        assert len(fig.axes) == 8
        assert fig._suptitle.get_text() == "Guazzotto-Freidberg Equilibrium Analysis"
        assert "q95" in fig.texts[-1].get_text()
        assert any(ax.get_title() == "Safety factor" for ax in fig.axes)
        fig.canvas.draw()
    finally:
        plt.close(fig)


def test_guazzotto_page_explains_missing_inputs(temp_data, mfile_name, caplog):
    mfile = MFile(temp_data / mfile_name)
    mfile.data.pop("q0")
    fig = plt.figure()
    try:
        plot_guazzotto_equilibrium(fig, mfile, -1)
        assert "Missing MFILE inputs: q0" in fig.texts[-1].get_text()
        assert "equilibrium unavailable" in caplog.text
    finally:
        plt.close(fig)
