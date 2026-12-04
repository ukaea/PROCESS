"""Plotting utilities for bootstrap current summary plots using MFile data."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.interpolate import CubicHermiteSpline

from process.core.io.plot.summary.plasma.physics import plot_plasma
from process.core.io.plot.summary.profiles.misc import profiles_with_pedestal
from process.models.physics.bootstrap_current import SauterBootstrapCurrent
from process.models.physics.flux_surface_geometry import (
    miller_shape_profiles,
    miller_surface_geometry,
)

if TYPE_CHECKING:
    import matplotlib.pyplot as plt

    from process.core.io.mfile import MFile


def plot_sauter_bootstrap_summary(fig: plt.Figure, mfile: MFile, scan: int):
    """Plot the Sauter bootstrap current summary for a given MFile and scan."""
    rho, nd_electron_profile, temp_electron_profile_kev = profiles_with_pedestal(
        mfile=mfile, scan=scan
    )
    sauter = SauterBootstrapCurrent()
    a_plasma_poloidal = mfile.get("a_plasma_poloidal", scan=scan)
    rminor = mfile.get("rminor", scan=scan)
    rmajor = mfile.get("rmajor", scan=scan)
    kappa = mfile.get("kappa", scan=scan)
    kappa95 = mfile.get("kappa95", scan=scan)
    triang = mfile.get("triang", scan=scan)
    triang95 = mfile.get("triang95", scan=scan)

    sauter_params = sauter.bootstrap_fraction_sauter(
        a_plasma_poloidal=a_plasma_poloidal,
        rminor=rminor,
        rmajor=rmajor,
        triang=triang,
        n_charge_plasma_effective_vol_avg=mfile.get(
            "n_charge_plasma_effective_vol_avg", scan=scan
        ),
        nd_plasma_electron_profile=nd_electron_profile,
        roa=rho,
        temp_plasma_electron_profile_kev=temp_electron_profile_kev,
        temp_plasma_ion_profile_kev=temp_electron_profile_kev
        * mfile.get("f_temp_plasma_ion_electron", scan=scan),
        nd_plasma_ions_total_vol_avg=mfile.get(
            "nd_plasma_ions_total_vol_avg", scan=scan
        ),
        nd_plasma_electrons_vol_avg=mfile.get("nd_plasma_electrons_vol_avg", scan=scan),
        q0=mfile.get("q0", scan=scan),
        q95=mfile.get("q95", scan=scan),
        m_ions_total_amu=mfile.get("m_ions_total_amu", scan=scan),
        f_plasma_fuel_helium3=mfile.get("f_plasma_fuel_helium3", scan=scan),
        b_plasma_toroidal_on_axis=mfile.get("b_plasma_toroidal_on_axis", scan=scan),
        plasma_current=mfile.get("plasma_current", scan=scan),
        kappa=kappa,
        kappa95=kappa95,
        triang95=triang95,
    )
    grid = fig.add_gridspec(4, 3)
    j_profile = fig.add_subplot(grid[0, 0])

    j_profile.plot(
        rho[1:-1],
        sauter_params.j_bootstrap,
        label="Sauter Bootstrap Current Density",
    )

    axes_trapped = fig.add_subplot(grid[0, 1])

    axes_trapped.plot(
        rho[1:-1],
        sauter_params.f_trapped_particles,
        label="$f_{trapped}$",
    )

    axes_coefficients = fig.add_subplot(grid[2, 0])
    axes_coefficients.plot(
        rho[1:-1],
        sauter_params.l31_coefficient,
        label=r"$\mathcal{L}_{31}$ Coefficient",
    )
    axes_coefficients.plot(
        rho[1:-1],
        sauter_params.l32_coefficient,
        label=r"$\mathcal{L}_{32}$ Coefficient",
    )
    axes_coefficients.plot(
        rho[1:-1],
        sauter_params.l34_coefficient,
        label=r"$\mathcal{L}_{34}$ Coefficient",
    )
    axes_coefficients.plot(
        rho[1:-1],
        sauter_params.alpha,
        label="$\\alpha$ Coefficient",
    )
    axes_coefficients.plot(
        rho[1:-1],
        sauter_params.alpha_0,
        label="$\\alpha_0$ Coefficient",
    )

    axes_collisionality = fig.add_subplot(grid[1, 1])
    axes_collisionality.plot(
        rho[1:-1],
        sauter_params.normalised_electron_collisionality,
        label="$\\nu_{e}^*$",
    )
    axes_collisionality.plot(
        rho[1:-1],
        sauter_params.normalised_ion_collisionality,
        label="$\\nu_{i}^*$",
    )

    axes_aspect_ratio = fig.add_subplot(grid[1, 0])
    axes_aspect_ratio.plot(
        rho,
        sauter_params.inverse_aspect,
        label="$\\epsilon$",
    )
    axes_aspect_ratio.set_xlabel("Normalized Radius")
    axes_aspect_ratio.set_ylabel("Inverse Aspect Ratio")
    axes_aspect_ratio.grid(True)
    axes_aspect_ratio.legend()

    axes_aspect_ratio.plot(
        rho,
        sauter_params.sqrt_inverse_aspect,
        label="$\\sqrt{\\epsilon}$",
    )
    axes_aspect_ratio.legend()

    axes_collisionality.set_xlabel("Normalized Radius")
    axes_collisionality.set_ylabel("Collisionality")
    axes_collisionality.grid(True)
    axes_collisionality.legend()

    axes_coefficients.legend()
    axes_coefficients.set_xlabel("Normalized Radius")
    axes_coefficients.set_ylabel("Coefficient Value")
    axes_coefficients.grid(True)
    j_profile.set_xlabel("Normalized Radius")
    j_profile.set_ylabel("Bootstrap Current Density")
    j_profile.grid(True)
    j_profile.legend()
    axes_trapped.set_xlabel("Normalized Radius")
    axes_trapped.set_ylabel("Trapped Fraction")
    axes_trapped.grid(True)
    axes_trapped.legend()
    q_profile = fig.add_subplot(grid[2, 1])
    q_profile.plot(
        rho,
        sauter_params.q_profile,
        label="Assumed $q$ profile",
    )
    q_profile.set_xlabel("Normalized Radius")
    q_profile.set_ylabel("Safety Factor")
    q_profile.grid(True)
    q_profile.legend()

    shape_radius = np.linspace(0.0, 1.0, 201)
    elongation, _, triangularity, _ = miller_shape_profiles(
        shape_radius, kappa, kappa95, triang, triang95
    )
    elongation_profile = fig.add_subplot(grid[3, 0])
    elongation_profile.plot(shape_radius, elongation)
    elongation_profile.set_xlabel("Normalized Radius $r/a$")
    elongation_profile.set_ylabel(r"Elongation $\kappa$")
    elongation_profile.grid(True)

    triangularity_profile = fig.add_subplot(grid[3, 1])
    triangularity_profile.plot(shape_radius, triangularity)
    triangularity_profile.set_xlabel("Normalized Radius $r/a$")
    triangularity_profile.set_ylabel(r"Triangularity $\delta$")
    triangularity_profile.grid(True)

    geometry = fig.add_subplot(grid[:3, 2], aspect="equal")
    plot_plasma(geometry, mfile, scan, colour_scheme=1)
    for index, boundary in enumerate(geometry.lines):
        boundary.set_label("PROCESS plasma outline" if index == 0 else "_nolegend_")
        boundary.set_linestyle("--")
        boundary.set_zorder(1)
    for fill in (*geometry.collections, *geometry.patches):
        fill.set_alpha(0.25)
        fill.set_zorder(0)
    theta = np.linspace(0.0, 2.0 * np.pi, 361)
    radii = np.array([
        0.125,
        0.25,
        0.375,
        0.5,
        0.625,
        0.75,
        0.875,
        0.975,
        1.0,
    ])
    shift_profile = CubicHermiteSpline(
        rho, sauter_params.shafranov_shift, sauter_params.shafranov_shift_derivative
    )
    surface_r, surface_z, _, _ = miller_surface_geometry(
        radii,
        theta,
        rmajor,
        rminor,
        kappa,
        kappa95,
        triang,
        triang95,
        shift=shift_profile(radii),
        shift_derivative=shift_profile(radii, 1),
    )
    for index, (r, z) in enumerate(zip(surface_r, surface_z, strict=True)):
        geometry.plot(
            r,
            z,
            color="tab:blue",
            label="Assumed Miller surfaces" if index == 0 else "_nolegend_",
        )
    geometry.plot(
        rmajor + sauter_params.shafranov_shift[0], 0, "k+", label="Magnetic axis"
    )
    geometry.set_xlabel("$R$ [m]")
    geometry.set_ylabel("$Z$ [m]")
    geometry.set_title("Assumed Miller flux surfaces")
    geometry.grid(True)
    geometry.legend(fontsize="small", loc="best")

    shift_axis = fig.add_subplot(grid[3, 2])
    shift_axis.plot(rho, sauter_params.shafranov_shift)
    shift_axis.set_xlabel("Normalized Radius $r/a$")
    shift_axis.set_ylabel("Shift [m]")
    shift_axis.set_title("Shafranov shift")
    shift_axis.grid(True)

    fig.suptitle("Sauter Model Graphs")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for axis in (
        j_profile,
        axes_trapped,
        axes_aspect_ratio,
        axes_collisionality,
        axes_coefficients,
        q_profile,
        elongation_profile,
        triangularity_profile,
        shift_axis,
    ):
        axis.set_position(axis.get_position().translated(0, 0.015))
    geometry.set_position(geometry.get_position().translated(-0.008, 0))
