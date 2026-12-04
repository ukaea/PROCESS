# Miller flux-surface geometry

The `process.models.physics.flux_surface_geometry` module constructs the
approximate flux surfaces used by the [Sauter bootstrap current model](../plasma_current/bootstrap_current.md).
It provides radial shape profiles, an estimate of the Shafranov shift, and
the geometric quantities needed to integrate over the plasma cross-section.
These surfaces are prescribed approximations, not the result of an equilibrium
solve.

## Surface coordinates

Let $R_0$ be the centre of the plasma boundary, $a$ the horizontal minor
radius, $x=r/a$ the normalized horizontal minor radius, and $\theta$ the
poloidal angle. The Miller surfaces are

$$
R(x,\theta)=R_0+\Delta(x)
  + ax\cos[\theta+\arcsin(\delta(x))\sin\theta],
\qquad
Z(x,\theta)=ax\kappa(x)\sin\theta.
$$

Here $\kappa$ is elongation, $\delta$ is triangularity, and $\Delta$ is the
radial shift of the surface centre relative to $R_0$. With the estimated shift
described below, $\Delta(1)=0$, so the boundary stays fixed, and the magnetic
axis is at $R_0+\Delta(0)$.

At the boundary the Miller shape uses the supplied edge minor radius,
elongation and triangularity. Its full outline and area need not match
PROCESS's separately calculated plasma boundary and poloidal area. Squareness,
up-down asymmetry and vertical axis shifts are not represented.

## Elongation and triangularity profiles

`miller_shape_profiles()` evaluates the shape profiles and their derivatives
with respect to $x$. Following the profile approach used in
[D0FUS](https://d0fus.readthedocs.io/en/latest/theory/derivations/plasma/flux_surface_geometry.html),
the implementation uses piecewise cubic Hermite interpolation (PCHIP) through
these points:

| Profile | Axis $x=0$ | Approximate 95% surface $x=0.95$ | Edge $x=1$ |
|---|---:|---:|---:|
| $\kappa(x)$ | $\kappa_{95}$ | $\kappa_{95}$ | $\kappa_{\rm edge}$ |
| $\delta(x)$ | $0$ | $\delta_{95}$ | $\delta_{\rm edge}$ |

Using $x=0.95$ for the 95%-flux surface is an approximation: the mapping
between flux and horizontal radius is not calculated from an equilibrium.
The function returns $\kappa$, $d\kappa/dx$, $\delta$ and $d\delta/dx$ at
the requested radii.

## Estimated Shafranov shift

`estimate_shafranov_shift()` estimates a fixed-boundary shift using a
[large-aspect-ratio circular equilibrium equation](https://magnetohydrodynamics.physics.wisc.edu/lecture11.html),
applied here to shaped Miller surfaces. It takes the pressure and safety-factor
profiles on a grid from $x=0$ to $1$, the radii, and the total plasma current.

For the estimate only, the cylindrical poloidal field is approximated by

$$
B_{\theta,\rm cyl}(x)=\frac{\mu_0|I_p|}{2\pi a}\frac{xq(1)}{q(x)}.
$$

The current fixes its edge value and the assumed $q$ profile determines its
radial variation. This field is not the local poloidal field used in the
Miller-surface bootstrap calculation. The shift derivative is

$$
\frac{d\Delta}{dx}=-\frac{a^2}{R_0xB_{\theta,\rm cyl}^2(x)}
\left[
4\mu_0\int_0^x t[p(t)-p(x)]\,dt
+\int_0^x tB_{\theta,\rm cyl}^2(t)\,dt
\right],
\qquad
\frac{d\Delta}{dx}(0)=0,\quad\Delta(1)=0.
$$

The integrals are evaluated numerically on the supplied radial grid. The
near-axis first interval uses a quadratic pressure and linear poloidal-field
approximation. The function returns $\Delta$ and $d\Delta/dx$, both in metres
because $x$ is dimensionless.

In the Sauter calculation, $p$ is the electron plus thermal-ion pressure
derived from the existing density and temperature profiles; fast-particle
pressure is omitted. The safety-factor profile is
$q(x)=q_0+(q_{95}-q_0)x^2$, so the input $q_{95}$ sets $q(1)$ in this
approximation.

## Surface derivatives and integration

`miller_surface_geometry()` evaluates $R$, $Z$, the two-dimensional Jacobian
and $|\nabla x|^2$ at the requested radii and angles. The optional shift
and shift derivative may be scalars or arrays aligned with the radii; both
default to zero. The Sauter model supplies its estimated shift and derivative.
Each returned array has shape `(number of radii, number of angles)`.

With subscripts denoting derivatives, the returned quantities are

$$
J_2 = R_x Z_\theta-R_\theta Z_x,
\qquad
|\nabla x|^2=\frac{R_\theta^2+Z_\theta^2}{J_2^2}.
$$

In particular, $R_x$ includes $d\Delta/dx$, so a varying shift affects the
Jacobian and radial gradient as well as the surface position. These quantities
are used by the Sauter model for its flux-coordinate conversion, field
geometry and current projection. For that calculation, the area element and
flux-surface weighting are

$$
\frac{dA}{dx}=\int_0^{2\pi} J_2\,d\theta,
\qquad
\langle g\rangle=
\frac{\int_0^{2\pi}gR J_2\,d\theta}
     {\int_0^{2\pi}R J_2\,d\theta}.
$$

The Sauter calculation evaluates the angular integrals on 256 uniformly spaced
points. Its summary page plots the assumed surfaces, shape profiles and
estimated shift profile.

## Validity and limitations

- Shape-profile radii must be finite and in $[0,1]$; elongations must be
  positive and triangularities strictly between $-1$ and $1$.
- The shift estimate requires a strictly increasing radial grid including
  both endpoints, finite non-negative pressure, positive finite $q$, positive
  radii and finite nonzero plasma current.
- Surface geometry requires positive evaluation radii, finite angles,
  $0<a<R_0$, positive $R$ and positive $J_2$ at the evaluated points. It
  cannot evaluate the degenerate coordinate at $x=0$. Sampling does not prove
  that surfaces are nested between points.
- The shift estimate is not a self-consistent shaped equilibrium and can be
  unreliable at low aspect ratio, with strong shaping or for large shifts.
  The assumed fields and pressure are not required to satisfy force balance.
- The shift affects the geometry used to convert and project the bootstrap
  current, but does not recalculate the supplied pressure profile. The default
  trapped-fraction and collisionality approximations do not include the shift.

See the [Sauter bootstrap documentation](../plasma_current/bootstrap_current.md)
for the field assumptions, current integration and other model limitations.
