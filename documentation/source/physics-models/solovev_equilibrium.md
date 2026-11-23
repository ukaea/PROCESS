# Solov'ev Equilibria






$$
\bar\psi(x,y)=\psi_{\text{particular}}(x,y)+\sum_{i=1}^{12} c_i\,\psi_i(x,y)
$$

## Guazzotto–Freidberg equilibrium

The separate `GuazzottoEquilibrium` class implements the analytic equilibrium of
[Guazzotto and Freidberg (2021), Part 1](https://doi.org/10.1017/S002237782100009X).
Unlike the Solov'ev solution, its pressure and squared toroidal-field function are
quadratic in flux, so pressure and toroidal current density vanish at the boundary.
It solves the homogeneous Grad–Shafranov eigenvalue problem using the paper's seven
or twelve separated terms and its limiter and X-point boundary constraints.

```python
from process.models.physics.guazzotto_equilibrium import GuazzottoEquilibrium
from process.models.physics.solovev_equilibrium import ExtremalPoint

equilibrium = GuazzottoEquilibrium(
    rmajor=3.0, eps=0.33, nu=1.0,
    upper_point=ExtremalPoint(1.6, 0.4, False),
    lower_point=ExtremalPoint(2.0, 0.5, True),
    psi_axis=0.3, b_plasma_toroidal_on_axis=5.0,
)
flux = equilibrium.psi(3.0, 0.0)
field = equilibrium.magnetic_field(3.0, 0.0)
```

`nu` is the paper's pressure parameter, not the Solov'ev pressure parameter.
The extremal points specify the **actual** elongation and triangularity at each
boundary point; no 1.1 X-point scaling is applied. Squareness is not supported.
`ExtremalPoint.at_coordinates` applies Solov'ev's X-point scaling, so construct
X-points directly when using this model.
An X-point must satisfy the paper's condition
`elongation > 2 * sqrt(1 - triangularity**2)`. The class accepts upper and lower
limiter or X-points, including symmetric double-null and asymmetric single-null
configurations.

`psi_axis` is the signed axis flux in Wb/radian; the boundary flux is zero.
The signed field input is the *vacuum* toroidal field at `rmajor`, not the
physical field on the magnetic axis. They set the physical pressure and field
scales; plasma current and safety factor are not inputs. `psi_norm` is zero on
axis and one at the boundary, as in the Solov'ev class. By contrast, `psi_bar`
is one on axis and zero at the boundary, and its coordinates and derivatives
use the paper's variables:

$$
x = \frac{(R/R_0)^2 - 1 - \epsilon^2}{2\epsilon}, \qquad
y = \frac{Z}{\epsilon R_0}.
$$

The radial series is evaluated inside its convergence disk. Evaluation outside it,
or too close to its edge for the retained series to converge, raises an error.
The paper's post-processing quantities such as safety-factor profiles and
volume-averaged beta are not calculated by this class.