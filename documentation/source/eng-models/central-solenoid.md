# Central Solenoid

The central solenoid (CS) is a PF coil used during start-up and during the burn phase to create and 
maintain the plasma current by electromagnetic induction. Swinging (changing) the current through 
the central solenoid causes a change in the flux linked to the plasma region, inducing a current in 
it. `PROCESS` calculates the amount of flux required to produce the plasma current, and also the 
amount actually available. The code measures the magnetic flux in units of Volt.seconds (= Webers).

Switch `i_cs_use` controls whether a central solenoid is present. A value of 1 denotes that this coil 
is present, and should be assigned a non-zero thickness `dr_cs`. A value of `i_cs_use` = 0 denotes 
that no central solenoid is present, in which case the thickness `dr_cs` should be zero. No PF 
coils should be located at positions defined by `i_pf_location(j)` = 1 if no central solenoid is present.

The central solenoid can be either resistive or superconducting (controlled via switch `i_pf_conductor` as 
for the other PF coils), and if superconducting, switch `i_pf_superconductor` determines the superconducting 
material to use -  its value is used like `isumattf` and `i_pf_superconductor`. The copper fraction (by volume) 
of the superconducting strands is `fcuohsu`.

-----------

## CS Class | `CSCoil`

### CS Geoemetry | `calculate_cs_geometry()`

This method calculates the CS geometry parameters. The CS is assumed to be a perfect cylinder of uniform thickness.

1. The mean radius of the middle of the CS is given by:

    $$
    \overbrace{r_{\text{CS,middle}}}^{\texttt{r\_cs\_middle}} = dr_{\text{bore}} + \frac{dr_{\text{CS}}}{2}
    $$

2. The half height of the CS is set relative to that of the inside height of the TF and can be scaled by changing the input value of `f_z_cs_tf_internal`:

    $$
    \overbrace{z_{\text{CS,half}}}^{\texttt{z\_cs\_half}} = \overbrace{z_{\text{TF,inside-half}}}^{\texttt{z\_tf\_inside\_half}} \times \texttt{f\_z\_cs\_tf\_internal}
    $$

3. The full height of the CS is thus simply given by

    $$
    \overbrace{dz_{\text{CS}}}^{\texttt{dz\_cs\_full}} = z_{\text{CS,half}} \times 2
    $$

    Along with the upper and lower dimensions:

    $$
    z_{\text{CS,upper}} = z_{\text{CS,half}}
    $$

    $$
    z_{\text{CS,lower}} = -z_{\text{CS,upper}}
    $$


4. The outboard edge of the CS is given by:


    $$
    r_{\text{CS,outer}} = r_{\text{CS,middle}} + \frac{dr_{\text{CS}}}{2}
    $$

5. The inboard edge of the CS is given by:

    $$
    r_{\text{CS,inner}} = r_{\text{CS,outer}} - dr_{\text{CS}}
    $$

6. The full radial width of the CS is given by:

    $$
    dr_{\text{CS,full}}  = 2 \times r_{\text{CS,outer}}
    $$


7. The full poloidal cross-sectional area is given by:

    $$
    \overbrace{A_{\text{CS,poloidal}}}^{\texttt{a\_cs\_poloidal}} = dr_{\text{CS}} \times dz_{\text{CS}}
    $$

8. The full top-down toroidal cross-sectional area is given by:

    $$
    \overbrace{A_{\text{CS,toroidal}}}^{\texttt{a\_cs\_toroidal}} = \pi \left(r_{\text{CS,outer}}^2 - r_{\text{CS,inner}}^2 \right)
    $$

------------

### EU-DEMO Turn Geometry | `calculate_cs_turn_geometry_eu_demo()`

This superconducting turn structure for the CS assumes a rectangular turn shape with a "stadium"-shaped cable area[^eu_demo_turn].


![CS turn layout](../eng-models/images/cs_eu_demo_turn.PNG "CS EU-DEMO like turn")

The turn geometry is calculated as follows:

1. The vertical height of the turn is given by:

    $$
    dz_{\text{CS,turn}} = \sqrt{\frac{A_{\text{CS,turn}}}{\texttt{f\_dr\_dz\_cs\_turn}}}
    $$

    $\texttt{f\_dr\_dz\_cs\_turn}$ is the intended length to height ratio of the turn

2. The radial width or length of the turn is now given by:

    $$
    dr_{\text{CS,turn}} = \texttt{f\_dr\_dz\_cs\_turn} \times dz_{\text{CS,turn}}
    $$

3. The radius of the corners of the cable space is given by:

    $$
    r_{\text{CS,cable space corner}} = - \frac{dr_{\text{CS,turn}}-dz_{\text{CS,turn}}}{\pi}
    + \sqrt{\left(\frac{dr_{\text{CS,turn}}-dz_{\text{CS,turn}}}{\pi}\right)^2+ \frac{dr_{\text{CS,turn}}dz_{\text{CS,turn}}(4-\pi)r_{\text{CS,turn corners}}^2 - (A_{\text{CS,turn}}\times \texttt{f\_a\_cs\_turn\_steel})}{\pi}}
    $$

4. The thickness of the conduit around the cable space is given by:

    $$
    dz_{\text{CS,turn conduit}} = \frac{dz_{\text{CS,turn}}}{2} - r_{\text{CS,cable space corner}}
    $$

    In this model the vertical and radial conduit thicknesses are equal so:

    $$
    dr_{\text{CS,turn conduit}}  = dz_{\text{CS,turn conduit}}
    $$


------------

### CS Current Filaments | `place_cs_filaments()`

For the start-up PF field fit, the CS is represented by
`2 * n_cs_current_filaments` circular loops at `r_cs_middle`, equally spaced
and symmetric about the midplane. Each carries an equal share of the
beginning-of-pulse CS current. The PF currents are then fitted to cancel the
field from these fixed filaments at points along the plasma midplane; see
the [PF current calculation](pf-coil.md#start-up-cancellation).

----------

### General calculations | `ohcalc()`

Once the currents are established, `ohcalc()` calculates the CS turn count and
turn geometry, fields, stresses, conductor properties and associated masses.
It evaluates the CS self-field and the contributions of the PF coils and
plasma at the beginning of pulse and end of flat-top. These engineering
calculations do not themselves solve the PF field-matching problem.

-----------

### Current and flux swing calculation

`PFCoil.pfcoil()` determines the CS current waveform together with the PF
currents. The inputs `j_cs_flat_top_end` and
`f_j_cs_start_pulse_end_flat_top` specify the magnitude of the overall CS
current density at end of flat-top and its positive beginning-of-pulse ratio,
respectively. With the code's current sign convention, and writing
$A_{\rm CS}$ for `a_cs_poloidal`,

$$
I_{\rm EOF}=-A_{\rm CS}j_{\rm EOF}, \qquad
I_{\rm BOP}=-f_{\rm BOP}I_{\rm EOF}.
$$

The currents here are total ampere-turns. The code first estimates the
plasma-linked flux from the equilibrium PF currents:

$$
\Psi_{\rm PF,eq}=\sum_i \frac{M_{i,p}}{N_i} I_{{\rm PF,eq},i},
\qquad
\Delta\Psi_{\rm CS}=-\texttt{vs\_plasma\_ramp\_required}-\Psi_{\rm PF,eq}.
$$

The sum is over individual PF coils, $M_{i,p}$ is the coil-to-plasma mutual
inductance including coil turns, and $N_i$ is the coil's turn count. The
physics model supplies `vs_plasma_ramp_required` as the sum of the plasma
resistive and self-inductive ramp-up requirements. On the first call, before
the inductance matrix and turn counts have been calculated, `pfcoil()` uses
approximate initial values; later calls can use the matrix calculated by
`induct()` on the preceding call.

For `i_cs_use = 1`, the code estimates the CS current change during ramp-up as

$$
\Delta I_{\rm CS}=\frac{\Delta\Psi_{\rm CS}}{K_{\rm CS}},\qquad
K_{\rm CS}=\frac{4\times10^{-7}\pi^2}{dz_{\rm CS}}
\left(r_{\rm bore}^2+\frac{dr_{\rm CS}^2}{6}
+\frac{dr_{\rm CS}r_{\rm bore}}{2}\right).
$$

This is an approximate coupling coefficient used in the waveform calculation,
not the CS/plasma mutual inductance subsequently calculated by `induct()`.
The beginning-of-flat-top current and its ratio to the signed EOF current are

$$
I_{\rm BOF}=I_{\rm BOP}+\Delta I_{\rm CS}, \qquad
\texttt{f\_j\_cs\_start\_end\_flat\_top}=\frac{I_{\rm BOF}}{I_{\rm EOF}}.
$$

The code warns if the absolute value of this ratio exceeds one. When
`i_cs_use = 0`, the CS current change is set to zero and the code logs an error
to flag that the volt-second calculation needs checking.

After constructing the PF and CS waveforms, `induct()` and `vsec()` calculate
the signed available flux changes for ramp-up and burn, including contributions
from both PF coils and CS. The burn requirement is computed separately by the
physics model from the loop voltage and the fusion-ramp plus burn durations.
Thus meeting the ramp-up estimate alone does not establish that the full pulse
has sufficient volt-seconds; the relevant PROCESS constraints and engineering
limits must also be satisfied.

### Self peak bore magnetic field | `calculate_cs_bore_magnetic_field()`

The self induced peak field at the central bore of a homogenous current density rectangular cross-section solenoid is given by:

$$
B_0 = J_{\text{CS}}r_{\text{CS,inner}}F(\alpha,\beta)
$$

$$
F(\alpha,\beta) = \mu_0\beta \ln{\left[\frac{\alpha+\sqrt{\alpha^2+\beta^2}}{1+\sqrt{1+\beta^2}}\right]}
$$

where $\alpha = \frac{r_{\text{CS,outer}}}{r_{\text{CS,inner}}}$, is the ratio of the outer and inner radii of the solenoid and $\beta = \frac{z_{\text{CS,half}}}{r_{\text{CS,inner}}}$, is the ratio of the solenoid half height to its inboard radius.

This is Equation 3.13 from "Case Studies in Superconducting Magnets"[^2].

-------------

### Self peak on coil magnetic field | `calculate_cs_self_peak_magnetic_field()`

The peak self-field in a solenoid occurs at the inner radius and midplane of the coil. We need to know
the peak self-field on the conductor if we are to design a superconducting central solenoid that has enough
margin. This is calculated as a peaking factor on the bore self-field [`calculate_cs_bore_magnetic_field()`](#self-peak-bore-magnetic-field--calculate_cs_bore_magnetic_field).

A fit to data generated in BLUEMIRA using a semi-analytical formula for the field due to a circular coil of 
rectangular cross-section and uniform current density is used as a surrogate model to rapidly calculate the 
peak self-field of a finite, single-turn solenoid for  $1.003 \leq \alpha \leq 2.0$ and $1.002 \leq \beta \leq 5.0$:

$$
\begin{aligned}
B_{\text{conductor,peak}} &= kB_{0} \\

k(\alpha,\beta)&\approx1+\exp\left(\frac{
    -1.821
    +0.817\,\ln(\alpha)
    -1.872\,\ln(\beta)
    -0.542\,\ln^2(\alpha)
    +1.307\,\ln(\alpha)\ln(\beta)
    -0.231\,\ln^2(\beta)
}{
    1
    -0.278\,\ln(\alpha)
    -0.206\,\ln(\beta)
    +0.0562\,\ln^2(\alpha)
    -0.0248\,\ln(\alpha)\ln(\beta)
    +0.0482\,\ln^2(\beta)
}
\right)
\end{aligned}
$$

-----------

### Axial Stress | `calculate_cs_self_axial_stress()`

The vertical (axial) force at location $z$ for a "thin-walled" solenoid ($\alpha = 1$) with a uniform surface current density and its midplane at $z=0$ is given by Equation 3.40 in "Case studies in superconducting magnets" [^2]:

$$
F_{z}(z)=\frac{\mu_0}{2}\left(\frac{N I}{2 \times dz_{\text{half}}}\right) \times \\
 \left((dz_{\text{half}}-z) \sqrt{4r_{\text{CS,outer}}^2 + (dz_{\text{half}}-z)^2} \left[K(k_{b-}) - E(k_{b-})\right]\\
 +(dz_{\text{half}}+z) \sqrt{4r_{\text{CS,outer}}^2 + (dz_{\text{half}}+z)^2} \left[K(k_{b+}) - E(k_{b+})\right]\\
  - 2dz_{\text{half}} \sqrt{4r_{\text{CS,outer}}^2 + 4dz_{\text{half}}^2} \left[K(k_{2b}) - E(k_{2b})\right]  \right)
$$

The ellipticic integral moduli, $k_{b-}^2$, $k_{b+}^2$, $k_{2b}^2$

$$
k_{b-}^2 = \sqrt{\frac{4r_{\text{CS,outer}}^2}{4r_{\text{CS,outer}}^2+(dz_{\text{half}}-z)^2}}
$$

$$
k_{b+}^2 = \sqrt{\frac{4r_{\text{CS,outer}}^2}{4r_{\text{CS,outer}}^2+(dz_{\text{half}}+z)^2}}
$$

and $k_b$ is given by:

$$
k_{2b}^2 = \sqrt{\frac{4r_{\text{CS,outer}}^2}{4r_{\text{CS,outer}}^2+4dz_{\text{half}}^2}}
$$

Here $K(k)$ and $E(k)$ are the complete elliptic integrals, respectively of the first and second kinds.

!!! info "Non thin-walled solenoids"

    For solenoids that can be classed as "thick-walled" ($\alpha > 1$), the coil has to be divided radially into several thin-walled solenoids. This is not currently performed though more info can be found in Section 3.5.5 of "Case studies in superconducting magnets" [^2].

The axial compressive force at $z$ in an isolated solenoid increases from $0$ at $z  = dz_{\text{half}}$
to the maximum at the midplane, $F_{z}(0)$.

The axial stress in the steel is given by:

$$
\sigma_z = \frac{F_z}{f_z A_z}
$$

where $F_z$ is the axial force, $f_z$ is the fraction of the horizontal cross-section occupied by 
steel, and $A_z$ is the area of the horizontal cross-section.

The fraction of the horizontal cross-section occupied by steel is calculated assuming that the 
conductor is square and has a steel jacket with the same thickness on all four sides, giving:

$$
f_z = 0.5.
$$

--------------


#### Peak Axial Stress | `calculate_cs_self_peak_midplane_axial_stress()`


By inserting $z=0$ into the general axial stress equation above we can get an expression for the midplane force which is the peak value. This is also given as Equation 3.41 in "Case studies in superconducting magnets" [^2]:

$$
F_{z}(0)=\frac{\mu_0}{2}\left(\frac{N I}{2 \times dz_{\text{half}}}\right) \times \\
 \left(2dz_{\text{half}} \sqrt{4r_{\text{CS,outer}}^2 + dz_{\text{half}}^2} \left[K(k_b) - E(k_b)\right]\\
  - 2dz_{\text{half}} \sqrt{4r_{\text{CS,outer}}^2 + 4dz_{\text{half}}^2} \left[K(k_{2b}) - E(k_{2b})\right]  \right)
$$

where the modulus $k_{2b}$ is given by

$$
k_{2b} = \sqrt{\frac{4r_{\text{CS,outer}}^2}{4r_{\text{CS,outer}}^2+4dz_{\text{half}}^2}}
$$

and $k_b$ is given by:

$$
k_{2b} = \sqrt{\frac{4r_{\text{CS,outer}}^2}{4r_{\text{CS,outer}}^2+dz_{\text{half}}^2}}
$$


--------------------------


### Radial stress | `calculate_cs_radial_stress()`


The self induced radial stress is calculated using Equation 4.11 from "Superconducting magnets" [^1].

$$
\sigma_{r} = \frac{K(2+v)}{3(\alpha+1)}\times \left(\alpha^2+\alpha+1-\frac{\alpha^2}{\epsilon^2}-\epsilon(\alpha+1)\right) \\
- \frac{M(3+v)}{8}\left(\alpha^2+1-\frac{\alpha^2}{\epsilon^2}-\epsilon^2\right)
$$

Where:

- $\epsilon = \frac{r}{r_{\text{CS,inner}}}$
- $\alpha = \frac{r_{\text{CS,outer}}}{r_{\text{CS,inner}}}$

The terms $K$ and $M$ are given by:

$$
K = \frac{J r_{\text{CS,inner}}\left(\alpha B_{\text{CS,inner}} - B_{\text{CS,outer}}\right)}{(\alpha-1)}
$$

$$
M = \frac{J r_{\text{CS,inner}}\left(B_{\text{CS,inner}} - B_{\text{CS,outer}}\right)}{(\alpha-1)}
$$

-------------


### Hoop stress | `calculate_cs_hoop_stress()`




The hoop stress is calculated using Equation 4.10 from "Superconducting magnets" [^1]. This is divided by the fraction of the area occupied by steel to obtain the hoop 
stress in the steel, $\sigma_{\theta}$.

$$
\sigma_{\theta} = \frac{K(2+v)}{3(\alpha+1)}\times \left(\alpha^2+\alpha+1+\frac{\alpha^2}{\epsilon^2}-\epsilon \frac{(1+2v)(\alpha+1)}{(2+v)}\right) \\
- \frac{M(3+v)}{8}\left(\alpha^2+1+\frac{\alpha^2}{\epsilon^2}-\frac{(1+3v)}{(3+v)}\epsilon^2\right)
$$

Where:

- $\epsilon = \frac{r}{r_{\text{CS,inner}}}$
- $\alpha = \frac{r_{\text{CS,outer}}}{r_{\text{CS,inner}}}$

The terms $K$ and $M$ are given by:

$$
K = \frac{J r_{\text{CS,inner}}\left(\alpha B_{\text{CS,inner}} - B_{\text{CS,outer}}\right)}{(\alpha-1)}
$$

$$
M = \frac{J r_{\text{CS,inner}}\left(B_{\text{CS,inner}} - B_{\text{CS,outer}}\right)}{(\alpha-1)}
$$

!!! warning "Assumption of outer field, $B_{\text{CS,outer}}$" 

    In this case we currently assume that $B_{\text{CS,outer}} = 0$. This is the same as that for an infinite solenoid. Approximation of the outboard field is currently not performed.

--------------------------


## Fatigue

If the the reactor is assumed to be pulsed, the CS must be assessed against fatigue. 

A simple crack growth model based on Linear Elastic Fracture Mechanics is used to estimate the 
allowable hoop stress in the conduits. The model follows the method described in the ITER Magnet 
Structural Design Criteria, using the Paris law to model the growth of a planar elliptical crack 
across the thickness of a plate with the width and thickness of the conduit wall. The Paris law 
states that the crack growth rate follows a power law:

$$
\frac{da}{dN}=\rm{C}\Delta K^m
$$

where a is the size of the crack, N is the number of cycles, C and m are material constants, and 
$\Delta K$ is the stress intensity factor. The stress intensity factor is, in turn, a function of the crack 
geometry, the residual stress in the conduit, and the alternating tensile stress (i.e. hoop stress 
in the case of the CS coils).

!!! Info "Assumptions"
    1.  The initial defect is a planar half-elliptical surface crack, normal to the long axis of the conductor.  
    2.  Initial aspect ratio of ellipse (semi-major radius \(c) /semi-minor radius (a) = 3).  
    3.  Initial crack dimensions are input.  Defaults: a<sub>0</sub>=2, c<sub>0</sub>=6 mm.  
    4.  The coupled Paris equations for the crack dimensions are integrated using the "Life Cycle" 
        method, in which the crack dimension (either *a* or *c*) is the variable of integration.  
    6.  Only the hoop stress is taken into account.  
    7.  The stress is monotonic (since the hoop stress is always positive), and its minimum value 
        is the residual stress (input).  Default: 240 MPa.  
    8.  The mean stress is taken into account using the [Walker](https://en.wikipedia.org/wiki/Crack_growth_equation#Walker_equation) 
        modification of the Paris equation, with coefficient $\ejima_coeff$=0.436  
    9.  Failure occurs when the crack dimension a equals the conduit thickness, or dimension c reaches 
        the conductor width.  
    10. No safety factor is used for the number of cycles.  
    11. A safety factor of 2 is used for the crack size.   

<figure markdown>
![CS defect](../images/conductor_coordinates.png){ width="100%"}
<figcaption>Figure 2: Sketch of CS conductor with a planar defect.</figcaption>
</figure>

An example output follows.  Note that in this example the cycle life is *not* sufficient.

```text
 Residual hoop stress in CS Steel (Pa)                                    (residual_sig_hoop)       2.400E+08     
 Minimum burn time (s)                                                    (t_burn_min)                  7.200E+03     
 Initial vertical crack size (m)                                          (t_crack_vertical)        8.900E-04     
 Initial radial crack size (m)                                            (t_crack_radial)          2.670E-03     
 CS turn area (m)                                                         (a_cs_turn)               1.904E-03     
 CS turn length (m)                                                       (dr_cs_turn)              7.557E-02     
 CS turn internal cable space radius (m)                                  (radius_cs_turn_cable_space)                6.732E-03     
 CS turn width (m)                                                        (dz_cs_turn)              2.519E-02     
 CS structural vertical thickness (m)                                     (dz_cs_turn_conduit)   5.863E-03     
 CS structural radial thickness (m)                                       (dr_cs_turn_conduit)     5.863E-03     
 Allowable number of cycles till CS fracture                              (n_cycle)                 7.529E+02  OP 
 Minimum number of cycles required till CS fracture                       (n_cycle_min)             2.000E+04  OP 
```

The parameters for the Paris law are hard-coded as follows, based on the properties of stainless steel 316LN from
Sarasola et al, IEEE Transactions on Applied Superconductivity, vol. 30, no. 4, pp. 1-5, (2020):

> C = 65e-14 m
> m = 3.5  

The model has some limitations:

1. Cycle life is just an output.  There is no constraint to ensure the cycle life is sufficient.
2. The model only includes hoop stress.

The required cycle life is set in different ways depending on the following switch.

If `bkt_life_csf` = 1 then `n_cycle_min` = `bktcycles`, which is calculated using the blanket life model.
If `bkt_life_csf` = 1 then `n_cycle_min` is an input.

## Pre-compression structure

The central solenoid model in PROCESS consists of a single coil.  In practice, however, a central 
solenoid usually consists of several coils, which can have opposite currents.  This leads to vertical 
forces that tend to separate the coils.  To prevent this, ITER has "tie-plates" which hold the coil 
segments together.  PROCESS has a corresponding structure, known as the pre-compression structure, 
made up of two cylinders, one on the inside and one on the outside, of the same thickness. The 
radii of the two cylinders are `dr_cs_bore` and `dr_cs_bore` + `dr_cs`.  The thickness is derived using the 
separation force and the combined cross-sectional area:

$$
p = \frac{F}{2 \pi f \sigma (2r+t) }
$$

where:
$p$ = `dr_cs_precomp`   CS coil precompression structure thickness (m)
$F$ = `fseppc`    Separation force
$f$ = `fcspc`     Fraction of space occupied by pre-compression structure
$\sigma$ = `sigallpc`   allowable stress in pre-compression structure (Pa)  

The central solenoid pre-compression structure is included in the model if and only if `i_cs_precomp` = 1.

## Current density inputs and limits

The absolute value of the central solenoid current density at the end-of-flat-top ('EOF'), `j_cs_flat_top_end`, 
is specified by the user, and can be used as an iteration variable (no. 37). The current density at 
the beginning-of-pulse ('BOP' - See Figure 1) is specified as a (positive) fraction of `j_cs_flat_top_end` 
using `f_j_cs_start_pulse_end_flat_top` (iteration variable no. 41). The current density in the CS at all other times is 
calculated by taking into account the flux swing necessary to initiate and maintain plasma current.

The current density in the central solenoid can be limited at BOP and at EOF. To limit the current 
density at BOP, use constraint equation no. 27 (with a margin set by `fjohc0`). To 
limit the current density at the EOF, constraint equation no. 26 should be turned on (with a margin set by `fjohc`).

The critical current density *J*<sub>crit</sub> is a function of the temperature of the superconductor. 
The temperature margin $\Delta$*T* is the difference between the current sharing temperature and the 
operating temperature.  The current sharing temperature is the temperature at which *J*<sub>crit</sub> 
is equal to the operating current density *J*<sub>op</sub>. The minimum allowed $\Delta$*T* can be 
set using input parameter `temp_cs_superconductor_margin_min` together with constraint equation no. 60.

It is recommended that EITHER the temperature margin constraint (60), OR the current density 
constraints (26 and 27) are activated.

!!! tip "Recommended maximum current ratio"
    For engineering feasibility, the currents at end of flat-top and beginning of pulse (set by the `fjohc` and `fjohc0` margins, respectively) shouldn't be set above 0.7.

!!! note "Central solenoid current over time"
    A plot of how the central solenoid current varies over time can be found [here](../physics-models/pulsed-plant.md#burn-time)


[^1]: M. N. Wilson, Superconducting Magnets. Oxford University Press, USA, 1983, ISBN 13: 9780198548102
[^2]: Case Studies in Superconducting Magnets. Boston, MA: Springer US, 2009. doi: https://doi.org/10.1007/b112047.
[^eu_demo_turn]: R. Wesche et al., “Central solenoid winding pack design for DEMO,” Fusion Engineering and Design, vol. 124, pp. 82-85, Apr. 2017, doi: https://doi.org/10.1016/j.fusengdes.2017.04.052.
‌