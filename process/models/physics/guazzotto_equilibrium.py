"""Analytic equilibria with vanishing edge current and pressure.

Guazzotto and Freidberg, J. Plasma Phys. 87, 905870303 (2021),
https://doi.org/10.1017/S002237782100009X.
"""

from dataclasses import dataclass

import numpy as np
import scipy.constants as const
from matplotlib.path import Path
from scipy.optimize import brentq, root
from skimage.measure import find_contours

from process.models.physics.solovev_equilibrium import ExtremalPoint


@dataclass
class EquilibriumAnalysis:
    """Numerical post-processing of the analytic equilibrium."""

    x: np.ndarray
    y: np.ndarray
    flux: np.ndarray
    plasma_mask: np.ndarray
    psi_norm: np.ndarray
    q: np.ndarray
    alpha: float
    pressure_axis_kpa: float
    beta_axis: float
    delta_b_over_b: float
    beta_toroidal: float
    beta_poloidal: float
    current_ma: float
    internal_inductance: float
    q_axis: float
    q95: float
    q_star: float
    elongation_95: float


class GuazzottoEquilibrium:
    """Part 1 equilibrium, with limiter and/or divertor extremal points.

    Unlike the Solovev model, this solution is an eigenfunction and has quadratic
    pressure and F-squared profiles. The supplied extremal point coordinates are
    actual boundary locations, not the Solovev model's 1.1-scaled X-points.

    Parameters
    ----------
    rmajor : float
        Geometric major radius [m].
    eps : float
        Inverse aspect ratio, strictly between zero and one.
    nu : float
        Paper's pressure parameter, between zero and the inboard current reversal
        limit (1 + eps**2) / (2 * eps).
    upper_point, lower_point : ExtremalPoint
        Boundary shape parameters. Squareness is not part of this model.
    psi_axis : float
        Signed physical poloidal flux at the magnetic axis [Wb/radian], with zero
        on the plasma boundary.
    b_plasma_toroidal_on_axis : float
        Signed vacuum toroidal field at the geometric major radius [T].

    Notes
    -----
    ``psi_bar`` and its derivatives use the paper's coordinates, which differ
    from those in the Solovev implementation. ``psi_norm`` follows the Solovev
    convention (zero at the axis, one at the boundary).
    """

    def __init__(
        self,
        rmajor: float,
        eps: float,
        nu: float,
        upper_point: ExtremalPoint,
        lower_point: ExtremalPoint,
        psi_axis: float,
        b_plasma_toroidal_on_axis: float,
    ):
        self.rmajor = float(rmajor)
        self.eps = float(eps)
        self.nu = float(nu)
        self.psi_axis = float(psi_axis)
        self.b_plasma_toroidal_on_axis = float(b_plasma_toroidal_on_axis)
        if not np.isfinite(self.rmajor) or self.rmajor <= 0:
            raise ValueError("rmajor must be finite and positive")
        if not np.isfinite(self.eps) or not 0 < self.eps < 1:
            raise ValueError("eps must be finite and between 0 and 1")
        self.eps_hat = 2 * self.eps / (1 + self.eps**2)
        if not np.isfinite(self.nu) or not 0 <= self.nu <= 1 / self.eps_hat:
            raise ValueError("nu must be between 0 and the current reversal limit")
        if not np.isfinite(self.psi_axis) or self.psi_axis == 0:
            raise ValueError("psi_axis must be finite and nonzero")
        if (
            not np.isfinite(self.b_plasma_toroidal_on_axis)
            or self.b_plasma_toroidal_on_axis == 0
        ):
            raise ValueError("vacuum toroidal field must be finite and nonzero")
        if not isinstance(upper_point, ExtremalPoint) or not isinstance(
            lower_point, ExtremalPoint
        ):
            raise TypeError("upper_point and lower_point must be ExtremalPoint")
        for point in (upper_point, lower_point):
            if (
                not np.isfinite(point.elongation)
                or not np.isfinite(point.triangularity)
                or point.elongation <= 0
                or abs(point.triangularity) >= 1
                or point.squareness != 0
            ):
                raise ValueError("invalid extremal point or unsupported squareness")
        self.upper_point = upper_point
        self.lower_point = lower_point
        self.symmetric = (
            upper_point.elongation == lower_point.elongation
            and upper_point.triangularity == lower_point.triangularity
            and upper_point.x_point == lower_point.x_point
        )
        self._curvatures = self._midplane_curvatures()
        self.alpha, self.coefficients, self._radial_coefficients = self._solve()
        axis = root(
            lambda xy: [self.psi_bar_dx(*xy), self.psi_bar_dy(*xy)],
            [0.0, 0.0],
            tol=1e-11,
        )
        if not axis.success or np.linalg.norm(axis.fun) > 1e-8:
            raise RuntimeError("Could not locate the magnetic axis")
        x, y = axis.x
        if not -1 < x < 1 or not -lower_point.elongation < y < upper_point.elongation:
            raise RuntimeError("Magnetic axis lies outside the plasma")
        axis_flux = self.psi_bar(x, y)
        if abs(axis_flux) < 1e-12:
            raise RuntimeError("Magnetic axis flux is zero")
        self.coefficients /= axis_flux
        xx, yy = self.psi_bar_dx2(x, y), self.psi_bar_dy2(x, y)
        xy = self._derivative(x, y, "dxdy")
        if xx >= 0 or yy >= 0 or xx * yy <= xy**2:
            raise RuntimeError("Stationary point is not a magnetic axis")
        if np.any(self.psi_bar(np.linspace(-0.999, 0.999, 101), 0) <= 0):
            raise RuntimeError("Equilibrium has a zero-flux surface inside the plasma")
        self.magnetic_axis = np.array(self._physical_coordinates(x, y))
        # Reject equilibria with an imaginary toroidal field on the axis.
        self.f_function(0.0)

    @classmethod
    def from_q0(
        cls, rmajor, eps, nu, upper_point, lower_point, b_plasma_toroidal_on_axis, q0
    ):
        """Construct an equilibrium using the positive on-axis safety factor.

        Raises
        ------
        ValueError
            If the requested safety factor cannot produce a real flux scale.
        """
        if not np.isfinite(q0) or q0 <= 0:
            raise ValueError("q0 must be finite and positive")
        seed_flux = -1e-6 * eps * rmajor**2 * abs(b_plasma_toroidal_on_axis)
        equilibrium = cls(
            rmajor,
            eps,
            nu,
            upper_point,
            lower_point,
            seed_flux,
            b_plasma_toroidal_on_axis,
        )
        r, z = equilibrium.magnetic_axis
        x, y = equilibrium._coordinates(r, z)
        dx_dr = r / (eps * rmajor**2)
        dy_dz = 1 / (eps * rmajor)
        xx = equilibrium.psi_bar_dx2(x, y) * dx_dr**2
        yy = equilibrium.psi_bar_dy2(x, y) * dy_dz**2
        xy = equilibrium._derivative(x, y, "dxdy") * dx_dr * dy_dz
        field_coefficient = (
            (1 - nu) * (1 + eps**2) * equilibrium.alpha**2 / (eps**2 * rmajor**2)
        )
        denominator = q0**2 * r**2 * (xx * yy - xy**2) - field_coefficient
        if denominator <= 0 or not np.isfinite(denominator):
            raise ValueError("q0 and nu imply an invalid physical flux scale")
        equilibrium.psi_axis = -abs(
            rmajor * b_plasma_toroidal_on_axis / np.sqrt(denominator)
        )
        equilibrium.f_function(0.0)
        return equilibrium

    def _midplane_curvatures(self):
        curvatures = []
        for point in (self.upper_point, self.lower_point):
            k, d = point.elongation, point.triangularity
            if point.x_point:
                if k <= 2 * np.sqrt(1 - d**2):
                    raise ValueError("X-point elongation violates equation (4.4)")
                xi = np.sqrt((1 - d**2) / (k**2 - (1 - d**2)))
                inner = (1 - self.eps) * (1 - d) * (1 + xi) / k**2
                outer = (1 + self.eps) * (1 + d) * (1 + xi) / k**2
            else:
                angle = np.arcsin(d)
                inner = (1 - self.eps) * (1 - angle) ** 2 / k**2
                outer = (1 + self.eps) * (1 + angle) ** 2 / k**2
            curvatures.append((inner, outer))
        return np.mean(curvatures, axis=0)

    def _series(self, alpha, max_abs_x=1.0):
        """Taylor coefficients of the regular radial solutions of equation (2.12).

        Raises
        ------
        ValueError
            If the series requires too many terms to converge.
        """
        k2 = alpha**2 * np.array([0.0, 1 / 36, 36 / 49, 1.0])
        lam2 = alpha**2 * self.eps_hat * self.nu
        # The nearest singularity is at x = -1/eps_hat. Retain sufficient
        # terms for the series to converge at both midplane boundary points.
        ratio = self.eps_hat * max_abs_x
        order = max(80, int(np.ceil(np.log(1e-15) / np.log(ratio))) + 20)
        if order > 5000:
            raise ValueError("eps is too close to 1 for the radial series to converge")
        coeff = np.zeros((order, 4, 2))
        coeff[0, :, 0] = 1
        coeff[1, :, 1] = 1
        for n in range(order - 2):
            previous = coeff[n - 1] if n else 0
            coeff[n + 2] = (
                -self.eps_hat * n * (n + 1) * coeff[n + 1]
                - k2[:, None] * coeff[n]
                - lam2 * previous
            ) / ((n + 2) * (n + 1))
        return coeff

    def _basis(self, x, y, alpha, radial, derivative="value"):
        x, y = np.broadcast_arrays(np.asarray(x), np.asarray(y))
        if np.any(~np.isfinite(x)) or np.any(~np.isfinite(y)):
            raise ValueError("Coordinates must be finite")
        if np.any(np.abs(self.eps_hat * x) >= 1):
            raise ValueError("Radial coordinate is outside the series convergence disk")
        max_abs_x = np.max(np.abs(x), initial=1.0)
        if max_abs_x > 1:
            radial = self._series(alpha, max_abs_x)
        h = alpha * np.sqrt(1 + self.eps**2) * np.sqrt([1.0, 35 / 36, 13 / 49, 0.0])
        if derivative in {"dx", "dxdy"}:
            polynomial = np.polynomial.polynomial.polyder(radial, axis=0)
        elif derivative == "dx2":
            polynomial = np.polynomial.polynomial.polyder(radial, m=2, axis=0)
        else:
            polynomial = radial
        values = np.polynomial.polynomial.polyval(x, polynomial)
        hy = h.reshape((4,) + (1,) * x.ndim) * y
        if derivative in {"dy", "dxdy"}:
            cosine = -h.reshape((4,) + (1,) * x.ndim) * np.sin(hy)
            sine = h.reshape((4,) + (1,) * x.ndim) * np.cos(hy)
        elif derivative == "dy2":
            cosine = -(h.reshape((4,) + (1,) * x.ndim) ** 2) * np.cos(hy)
            sine = -(h.reshape((4,) + (1,) * x.ndim) ** 2) * np.sin(hy)
        else:
            cosine, sine = np.cos(hy), np.sin(hy)
        terms = [values[0, 0] * cosine[0]]
        for n in range(1, 4):
            terms.extend((values[n, 0] * cosine[n], values[n, 1] * cosine[n]))
        if not self.symmetric:
            terms.append(values[0, 0] * sine[0])
            for n in (1, 2):
                terms.extend((values[n, 0] * sine[n], values[n, 1] * sine[n]))
        return np.stack(terms)

    def _constraints(self, alpha, radial):
        def basis(x, y, derivative="value"):
            return self._basis(x, y, alpha, radial, derivative)

        rows = [basis(-1, 0), basis(1, 0)]
        if not self.symmetric:
            rows.extend((basis(-1, 0, "dy"), basis(1, 0, "dy")))
        for sign, point in ((1, self.upper_point), (-1, self.lower_point)):
            if sign == -1 and self.symmetric:
                break
            d, k = point.triangularity, point.elongation
            x = -d - self.eps * (1 - d**2) / 2
            y = sign * k
            rows.extend((basis(x, y), basis(x, y, "dx")))
            if point.x_point:
                rows.append(basis(x, y, "dy"))
            else:
                curvature = sign * k / ((1 - self.eps * d) ** 2 * (1 - d**2))
                rows.append(basis(x, y, "dx2") - curvature * basis(x, y, "dy"))
        inner, outer = self._curvatures
        rows.extend((
            basis(-1, 0, "dy2") + inner * basis(-1, 0, "dx"),
            basis(1, 0, "dy2") - outer * basis(1, 0, "dx"),
        ))
        return np.asarray(rows)

    def _solve(self):
        def determinant(alpha):
            matrix = self._constraints(alpha, self._series(alpha))
            matrix /= np.linalg.norm(matrix, axis=1)[:, None]
            return np.linalg.det(matrix)

        # The fundamental eigenvalue is the first nonzero root, rather than a
        # higher-mode solution with internal zero-flux surfaces.
        upper = max(
            6.0, 4 / min(self.upper_point.elongation, self.lower_point.elongation)
        )
        grid = np.linspace(0.5, upper, int(np.ceil((upper - 0.5) / 0.05)) + 1)
        left, f_left = grid[0], determinant(grid[0])
        for right in grid[1:]:
            f_right = determinant(right)
            if f_left * f_right < 0:
                alpha = brentq(determinant, left, right, xtol=1e-12)
                radial = self._series(alpha)
                matrix = self._constraints(alpha, radial)
                matrix /= np.linalg.norm(matrix, axis=1)[:, None]
                _, singular_values, vh = np.linalg.svd(matrix)
                if singular_values[-1] < 1e-10:
                    return alpha, vh[-1], radial
            left, f_left = right, f_right
        raise RuntimeError("Could not find a fundamental equilibrium eigenvalue")

    def psi_bar(self, x, y):
        """Flux normalized to one at the magnetic axis in the paper's coordinates."""
        return np.tensordot(
            self.coefficients,
            self._basis(x, y, self.alpha, self._radial_coefficients),
            axes=1,
        )

    def _derivative(self, x, y, derivative):
        return np.tensordot(
            self.coefficients,
            self._basis(x, y, self.alpha, self._radial_coefficients, derivative),
            axes=1,
        )

    def psi_bar_dx(self, x, y):
        """First derivative with respect to the paper's radial coordinate."""
        return self._derivative(x, y, "dx")

    def psi_bar_dy(self, x, y):
        """First derivative with respect to the paper's vertical coordinate."""
        return self._derivative(x, y, "dy")

    def psi_bar_dx2(self, x, y):
        """Second derivative with respect to the paper's radial coordinate."""
        return self._derivative(x, y, "dx2")

    def psi_bar_dy2(self, x, y):
        """Second derivative with respect to the paper's vertical coordinate."""
        return self._derivative(x, y, "dy2")

    def _coordinates(self, r, z):
        r = np.asarray(r)
        if np.any(~np.isfinite(r)) or np.any(r <= 0):
            raise ValueError("r must be finite and positive")
        return (
            ((r / self.rmajor) ** 2 - 1 - self.eps**2) / (2 * self.eps),
            np.asarray(z) / (self.eps * self.rmajor),
        )

    def _physical_coordinates(self, x, y):
        return (
            self.rmajor * np.sqrt(1 + self.eps**2 + 2 * self.eps * x),
            self.eps * self.rmajor * y,
        )

    def psi(self, r, z):
        """Poloidal flux [Wb/radian], zero on the boundary."""
        return self.psi_axis * self.psi_bar(*self._coordinates(r, z))

    def psi_dr(self, r, z):
        """Radial derivative of physical poloidal flux [Wb/m]."""
        return (
            self.psi_axis
            * self.psi_bar_dx(*self._coordinates(r, z))
            * np.asarray(r)
            / (self.eps * self.rmajor**2)
        )

    def psi_dz(self, r, z):
        """Vertical derivative of physical poloidal flux [Wb/m]."""
        return (
            self.psi_axis
            * self.psi_bar_dy(*self._coordinates(r, z))
            / (self.eps * self.rmajor)
        )

    def psi_norm(self, r, z):
        """Poloidal flux coordinate, zero on axis and one at the boundary."""
        return 1 - self.psi_bar(*self._coordinates(r, z))

    def pressure_kpa(self, psi_norm):
        """Plasma pressure [kPa] as a function of normalized poloidal flux."""
        scale = (
            self.alpha**2
            * self.psi_axis**2
            / (2 * const.mu_0 * self.eps**2 * self.rmajor**4)
        )
        return 1e-3 * self.nu * scale * np.maximum(1 - np.asarray(psi_norm), 0) ** 2

    def pressure_gradient_kpa_per_m(self, r, z):
        """Radial pressure gradient [kPa/m]."""
        flux = np.maximum(1 - self.psi_norm(r, z), 0)
        return 2 * self.pressure_kpa(0) * flux * self.psi_dr(r, z) / self.psi_axis

    def f_function(self, psi_norm):
        """Toroidal field function R B_phi [T m].

        Raises
        ------
        ValueError
            If the specified field and flux give an imaginary toroidal field.
        """
        flux = np.maximum(1 - np.asarray(psi_norm), 0)
        field_squared = self.b_plasma_toroidal_on_axis**2 + (
            (1 - self.nu)
            * (1 + self.eps**2)
            * self.alpha**2
            * self.psi_axis**2
            / (self.eps**2 * self.rmajor**4)
            * flux**2
        )
        if np.any(field_squared < 0):
            raise ValueError("Parameters yield an imaginary toroidal field")
        return (
            np.sign(self.b_plasma_toroidal_on_axis)
            * self.rmajor
            * np.sqrt(field_squared)
        )

    def toroidal_current_density_ka_per_m2(self, r, z):
        """Signed toroidal current density [kA/m²] for the magnetic-field convention."""
        flux = np.maximum(1 - self.psi_norm(r, z), 0)
        r = np.asarray(r)
        return (
            -1e-3
            * self.alpha**2
            * self.psi_axis
            * flux
            / (const.mu_0 * self.eps**2 * self.rmajor**4 * r)
            * (self.nu * r**2 + (1 - self.nu) * self.rmajor**2 * (1 + self.eps**2))
        )

    def poloidal_current_density_ka_per_m2(self, r, z):
        """Magnitude of the poloidal current density [kA/m²].

        Raises
        ------
        ValueError
            If the toroidal field vanishes and its derivative is singular.
        """
        flux = np.maximum(1 - self.psi_norm(r, z), 0)
        f = self.f_function(1 - flux)
        if np.any(f == 0):
            raise ValueError("Poloidal current is singular where F is zero")
        coefficient = (
            (1 - self.nu)
            * (1 + self.eps**2)
            * self.alpha**2
            * self.psi_axis
            / (self.eps**2 * self.rmajor**2)
        )
        df_dpsi = coefficient * flux / f
        bp = np.hypot(self.psi_dr(r, z), self.psi_dz(r, z)) / np.asarray(r)
        return 1e-3 * np.abs(df_dpsi) * bp / const.mu_0

    def magnetic_field(self, r, z):
        """Return (B_r, B_phi, B_z) [T], with the Solovev sign convention."""
        return (
            self.psi_dz(r, z) / r,
            self.f_function(self.psi_norm(r, z)) / r,
            -self.psi_dr(r, z) / r,
        )

    def analyse(self, grid_size=241):
        """Calculate flux-surface profiles and the quantities in paper section 6.

        The last closed surface is approximated by the 0.1% interior flux surface.
        The safety-factor profile ends at the 99% surface; the separatrix value
        diverges for divertor equilibria.

        Raises
        ------
        ValueError
            If the grid is too small or a required closed flux surface is missing.
        """
        if grid_size < 51:
            raise ValueError("grid_size must be at least 51")
        x = np.linspace(-1, 1, grid_size)
        y = np.linspace(
            -self.lower_point.elongation, self.upper_point.elongation, grid_size
        )
        x_grid, y_grid = np.meshgrid(x, y, indexing="ij")
        flux = self.psi_bar(x_grid, y_grid)
        axis_x, axis_y = self._coordinates(*self.magnetic_axis)

        def surface(level):
            for contour in find_contours(flux, level):
                if np.linalg.norm(contour[0] - contour[-1]) > 1e-6:
                    continue
                cx = np.interp(contour[:, 0], np.arange(grid_size), x)
                cy = np.interp(contour[:, 1], np.arange(grid_size), y)
                path = Path(np.column_stack((cx, cy)))
                if path.contains_point((axis_x, axis_y)):
                    return cx, cy, path
            raise ValueError(f"No closed flux surface enclosing the axis at {level}")

        _, _, boundary = surface(0.001)
        inside = boundary.contains_points(
            np.column_stack((x_grid.ravel(), y_grid.ravel()))
        ).reshape(flux.shape)
        r, z = self._physical_coordinates(x_grid, y_grid)
        r_ratio = r / self.rmajor
        da = self.eps**2 * self.rmajor**2 / r_ratio * (x[1] - x[0]) * (y[1] - y[0])
        dv = 2 * np.pi * r * da
        pressure = self.pressure_kpa(1 - flux) * 1e3
        current_density = self.toroidal_current_density_ka_per_m2(r, z) * 1e3
        bp2 = (self.psi_dr(r, z) ** 2 + self.psi_dz(r, z) ** 2) / r**2
        volume = np.sum(dv[inside])
        pressure_integral = np.sum((pressure * dv)[inside])
        bp2_integral = np.sum((bp2 * dv)[inside])
        current = np.sum((current_density * da)[inside])
        if (
            not np.all(np.isfinite([volume, pressure_integral, bp2_integral, current]))
            or volume <= 0
            or bp2_integral <= 0
            or current == 0
        ):
            raise ValueError("Invalid plasma integrals in equilibrium post-processing")
        b0 = abs(self.b_plasma_toroidal_on_axis)
        beta_toroidal = 2 * const.mu_0 * pressure_integral / (volume * b0**2)
        beta_poloidal = 2 * const.mu_0 * pressure_integral / bp2_integral
        li = 2 * bp2_integral / (const.mu_0**2 * current**2 * self.rmajor)

        r_axis = self.magnetic_axis[0]
        dx_dr = r_axis / (self.eps * self.rmajor**2)
        dy_dz = 1 / (self.eps * self.rmajor)
        xx = self.psi_bar_dx2(axis_x, axis_y) * dx_dr**2
        yy = self.psi_bar_dy2(axis_x, axis_y) * dy_dz**2
        xy = self._derivative(axis_x, axis_y, "dxdy") * dx_dr * dy_dz
        q_axis = abs(self.f_function(0)) / (
            r_axis * abs(self.psi_axis) * np.sqrt(xx * yy - xy**2)
        )
        psi_norm = np.r_[0, np.linspace(0.02, 0.95, 30), 0.98, 0.99]
        q = [q_axis]
        elongation_95 = 0.0
        for normalized_flux in psi_norm[1:]:
            cx, cy, _ = surface(1 - normalized_flux)
            cr, cz = self._physical_coordinates(cx, cy)
            dl = np.hypot(np.diff(cr), np.diff(cz))
            rm = (cr[1:] + cr[:-1]) / 2
            zm = (cz[1:] + cz[:-1]) / 2
            gradient = np.hypot(self.psi_dr(rm, zm), self.psi_dz(rm, zm))
            if np.any(~np.isfinite(gradient)) or np.any(gradient <= 0):
                raise ValueError("Invalid magnetic field on a q-profile flux surface")
            q.append(
                abs(self.f_function(normalized_flux))
                * np.sum(dl / (rm * gradient))
                / (2 * np.pi)
            )
            if np.isclose(normalized_flux, 0.95):
                elongation_95 = (cz.max() - cz.min()) / (cr.max() - cr.min())

        minor_radius = self.eps * self.rmajor
        kappa_star = (
            elongation_95
            if self.upper_point.x_point or self.lower_point.x_point
            else (self.upper_point.elongation + self.lower_point.elongation) / 2
        )
        q_star = (
            2
            * np.pi
            * minor_radius**2
            * b0
            / (const.mu_0 * self.rmajor * abs(current))
            * (1 + kappa_star**2)
            / 2
        )
        pressure_axis = self.pressure_kpa(0)
        return EquilibriumAnalysis(
            x=x,
            y=y,
            flux=flux,
            plasma_mask=inside,
            psi_norm=psi_norm,
            q=np.asarray(q),
            alpha=self.alpha,
            pressure_axis_kpa=pressure_axis,
            beta_axis=2 * const.mu_0 * pressure_axis * 1e3 / b0**2,
            delta_b_over_b=(self.f_function(0) ** 2 / (self.rmajor * b0) ** 2 - 1) / 2,
            beta_toroidal=beta_toroidal,
            beta_poloidal=beta_poloidal,
            current_ma=current / 1e6,
            internal_inductance=li,
            q_axis=q_axis,
            q95=q[-3],
            q_star=q_star,
            elongation_95=elongation_95,
        )
