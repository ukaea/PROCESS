# Detailed Plasma Physics

It can sometimes be useful to calculate rough values for key plasma parameters that are normally used in higher fidelity codes. The `DetailedPhysics()` class stores functions that are called and the end of the run to show rough values for key plasma behavior parameters. The calculation is done at the end as no other methods currently depend on these values.

## Detailed Plasma Physics | `DetailedPhysics()`

!!! warning "Quantities calculated from volume-averaged inputs"

    Many `DetailedPhysics` outputs named `*_vol_avg` are evaluated using
    volume-averaged temperatures and densities, rather than by averaging the
    resulting profiles. The Coulomb logarithms passed to subsequent calculations
    are also evaluated at these average inputs; they are not volume averages of
    the Coulomb logarithm profiles. Some calculations additionally use the
    on-axis magnetic field. Because the formulas are nonlinear, these outputs
    generally differ from the volume averages of the corresponding local values.

    The relative difference depends on the profiles and quantity; no general
    uncertainty or error bound is established. For illustration, consider 200
    evenly spaced points in normalised radius $\rho$, with
    $T_e=T_i=(1+2\rho)$ keV, $n_e=(1+2\rho)10^{19}$ m$^{-3}$, and
    $n_D=0.5n_e$. For electron-deuteron equilibration, evaluating the formula at
    volume-averaged inputs gives 0.3649 s, while volume-averaging the local
    equilibration-time profile gives 0.3629 s: a difference of -0.56% relative
    to the average-input value. This illustrative difference is not a general
    uncertainty estimate. `DetailedPhysics` currently calculates equilibration
    time profiles, not their volume averages.

    To determine the averaging difference for a particular case, calculate the
    complete local quantity profile and integrate it with
    `calculate_vol_avg_of_profile()`.

------------------

### Debye length | `calculate_debye_length()`

Calculates the Debye length given by:

$$
\lambda_{D} = \sqrt{\frac{\epsilon_0 k_B T_e}{n e^2}}
$$

-------------------

### Relativistic particle speed | `calculate_relativistic_particle_speed()`

$$
v = c \times \sqrt{\left(1- \frac{1}{\left(1+\frac{E}{mc^2}\right)^2}\right)}
$$

------------------

### Coulomb Logarithm | `calculate_coulomb_log_from_impact()`

Calculates the Coulomb logarithm assuming a straight line Landau-Spitzer method

$$
\ln \Lambda = \ln{\left(\frac{b_{\text{max}}}{b_{\text{min}}}\right)}
$$

The maximum impact parameter is given by the Debye length calculated by [`calculate_debye_length()`](#debye-length--calculate_debye_length)
$$
b_{\text{max}} = \lambda_{\text{Debye}}
$$

The minimum impact parameter is the largest of either the classical distance of closest approach or the Debye length. 

$$
\begin{split}b_{\text{min}} ≡
\left\{
    \begin{array}{ll}
               λ_{\text{de Broglie}} & \mbox{if } λ_{\text{de Broglie}} ≥ ρ_⟂ \\
               ρ_⟂         & \mbox{if } ρ_⟂ ≥ λ_{\text{de Broglie}}
    \end{array}
\right.\end{split}
$$

$ρ_⟂$ is the classical distance of closest approach calculated by [`calculate_classical_distance_of_closest_approach()`](#classical-distance-of-closest-approach----calculate_classical_distance_of_closest_approach)

------------------

### Classical distance of closest approach |   `calculate_classical_distance_of_closest_approach()`

$$
\frac{Z_1Z_2e^2}{4\pi \epsilon_0 E_{\text{kinetic}}}
$$

---------------------

### DeBroglie Wavelength | `calculate_debroglie_wavelength()`

$$
\lambda_{\text{DeBroglie}} = \frac{h}{2\pi m v}
$$

----------------------

### Plasma Frequency | `calculate_plasma_frequency()`

$$
\omega_p = \sqrt{\frac{n_ie^2}{\epsilon_0 m_i}}
$$

---------------------

### Larmor Frequency | `calculate_larmor_frequency()`
 
$$
f_{\text{Larmor}} = \frac{Z_ieB}{2\pi m_i}
$$

--------------------

### Upper Hybrid Frequency | `calculate_upper_hybrid_frequency()`

$$
f_{\text{UH}} = \sqrt{\omega_{p}^2+ \omega_{\text{Larmor}}^2}
$$

--------------------

### Reduced mass of two particles | `calculate_reduced_mass()`

$$
m_{\text{reduced}} = \frac{m_1 m_2}{m_1+m_2}
$$

-----------------

### Relative average velocity | `calculate_average_relative_velocity()`

$$
v_{\text{rel}} = \sqrt{v_1^2+v_2^2}
$$

-----------------

### Electron-electron collision time | `calculate_electron_electron_collision_time()`

For $T_\text{e}$ in eV

$$
\tau_{\text{ee}} = \frac{12\sqrt{2}\pi^{\frac{3}{2}}\epsilon_0^2 \sqrt{m_{\text{e}}}T_{\text{e}}^{\frac{3}{2}}}{\ln \Lambda_{\text{ee}}\text{e}^4 n_{\text{e}}}
$$

-------------------

### Electron-ion collision time | `calculate_electron_ion_collision_time()`

For $T_\text{e}$ in eV.

This method takes the ion density $n_i$ (`nd_plasma_ions`). For a quasi-neutral single-species plasma,

$$
n_{\text{e}} = Z_i n_i
$$

so the standard form written in terms of electron density,

$$
\tau_{\text{ei}} = \frac{12 \pi^{\frac{3}{2}}\epsilon_0^2 \sqrt{m_{\text{e}}}T_{\text{e}}^{\frac{3}{2}}}{\sqrt{2} Z_i^2 \ln \Lambda_{\text{ei}} \text{e}^4 n_{\text{e}}}
$$

is equivalent to the form used with ion density,

$$
\tau_{\text{ei}} = \frac{12 \pi^{\frac{3}{2}}\epsilon_0^2 \sqrt{m_{\text{e}}}T_{\text{e}}^{\frac{3}{2}}}{\sqrt{2} Z_i^3 \ln \Lambda_{\text{ei}} \text{e}^4 n_i}
$$
--------------------

### Electron-ion equilibration time | `calculate_electron_ion_equilibration_time()`

The equation below uses temperatures as numerical values in eV; $e$ is the
elementary charge, so $eT$ is the thermal energy in joules. The function accepts
both temperatures in keV and converts them to joules. This expression is for a
single ion species; for an ion mixture, combine the individual species' energy
exchange rates.

$$
\tau_{\text{ei}} = \frac{3(4\pi\epsilon_0)^2m_{\text{i}} m_{\text{e}}}{8\sqrt{2\pi}n_{\text{i}} e^4 Z_{\text{i}}^2 \ln\Lambda_{\text{ei}}}\left(\frac{eT_{\text{e}}}{m_{\text{e}}}+\frac{eT_{\text{i}}}{m_{\text{i}}}\right)^\frac{3}{2}
$$

--------------------

### Electron-ion equilibration power density | `calculate_ion_electron_equilibration_power_density()`

For one ion species, the helper calculates the energy transferred from electrons
to ions per unit volume and time:

$$
p_{e\rightarrow i} =
\frac{3}{2}n_e \frac{(T_e-T_i) C_{\text{keV}}}{\tau_{ei}}
\quad [\mathrm{W\,m^{-3}}],
$$

where $n_e$ is the electron density in $\text{m}^{-3}$, $T_e$ and $T_i$ are numerical
values in keV, and $C_{\text{keV}}$ is the conversion from keV to joules.
$\tau_{ei}$ is the electron-temperature relaxation time in seconds for that ion
species, as calculated by `calculate_electron_ion_equilibration_time()`. It is
defined by $dT_e/dt=(T_i-T_e)/\tau_{ei}$ when considering this exchange alone;
it is not, in general, the relaxation time of the temperature difference when
both species evolve.

--------------------

### Spitzer ion slowing down time | `calculate_spitzer_ion_slowing_down_time()`

For $T_\text{e}$ in eV

$$
\tau_{\text{spitzer}} = \frac{3 (2\pi)^{\frac{3}{2}}\epsilon_0^2 \sqrt{m_{\text{e}}} m_{\text{i}} T_{\text{e}}^{\frac{3}{2}}}{Z_i^2 \ln \Lambda_{\text{ei}} \text{e}^4 n_{\text{e}}}
$$

--------------------

### Spitzer resistivity | `calculate_spitzer_resistivity()`

For $T_\text{e}$ in eV

$$
\eta_{\text{spitzer}} = \frac{4 \sqrt{2 \pi}}{3 }\frac{Z_i e^2 \sqrt{m_{\text{e}}} \ln \Lambda_{\text{ei}}}{\left(4 \pi \epsilon_0 \right)^2 T_{\text{e}}^{\frac{3}{2}}}
$$
