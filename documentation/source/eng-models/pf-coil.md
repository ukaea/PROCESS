# PF Coil Model

The poloidal field (PF) coils are used initially to cancel the vertical field produced at the 
centre of the plasma by the central solenoid during start-up, and then to maintain the plasma 
position and shape during the flat-top period.

## Positioning | `PFLocationTypes(IntEnum)`

The positions and sizes of te PF coils are partly input, and partly calculated after consideration 
of the required currents and allowable current density.

The PF coil locations are controlled using a set of switches stored in array `i_pf_location[]`. The coils are (usually) organised into groups 
containing two PF coils placed symmetrically above and below the midplane, and each group `j` has 
an element `i_pf_location(j)` assigned to it. Input parameter `n_pf_coil_groups` should be set to the number of groups, 
and `n_pf_coils_in_group(j)` should be assigned the number of coils in each group - which should be 2 in each case.

The values for `dr_pf_cs_middle_offset`, `rpf2`, `zref(j)` and `dr_pf_tf_outboard_out_offset` should be adjusted by the user to locate the PF 
coils accurately.

For PF coils going to be placed outside the TF coils the key radius is defined as:

$$
\overbrace{R_{\text{PF, outside-TF}}}^{\texttt{r\_pf\_outside\_tf\_midplane}} = \overbrace{R_{\text{TF,outboard-out}}}^{\texttt{r\_tf\_outboard\_out}} + \overbrace{dR_{\text{PF,TF-offset}}}^{\texttt{dr\_tf\_outboard\_out\_offset}}
$$

The four possible values of `i_pf_location(j)` correspond to the following PF coil positions: 

### Above the central solenoid (one group only) | `place_pf_above_cs()`

- `i_pf_location(j) = 1`;

    $$
    R = \overbrace{R_{\text{CS,middle}}}^{\texttt{r\_cs\_middle}} + \overbrace{dR_{\text{offset}}}^{\texttt{dr\_pf\_cs\_middle\_offset}}
    $$

    $$
    Z = \pm \ \overbrace{Z_{\text{CS,top}}}^{\texttt{z\_cs\_coil\_upper}} + 0.1
    \\ + \frac{1}{2}\left(\left(\underbrace{Z_{\text{TF,inside}}}_{\texttt{z\_tf\_inside\_half}}-Z_{\text{CS,top}}\right)+\underbrace{dR_{\text{TF,inboard}}}_{\texttt{dr\_tf\_inboard}}+0.1\right)
    $$

-----------------------------

### Above the TF coils (one group only) | `place_pf_above_tf()`

- `i_pf_location(j) = 2`;

    $$
    R = R_0 + \texttt{rpf2} \times \delta \times a
    $$

    Due to the nature of the TF coils not being top-down symmetric for single null cases the positioning slightly differs if the coil is above or below the midplane.
    
    For above the midplane:

    $$
    Z = Z_{\text{TF,top}} + 0.86
    $$    

    For below the midplane:

    $$
    Z = - \left(Z_{\text{TF,top}} - \overbrace{dZ_{\text{TF,upper-lower-midplane}}}^{\texttt{dz\_tf\_upper\_lower\_midplane}} + 0.86  \right)
    $$

-------------------


### Outside the TF coils | `place_pf_outside_tf()`

- `i_pf_location(j) = 3`;

    The PF coils can either be stacked vertically outside the TF (ideal for a picture frame coil) or follow the TF coil curve (D-shaped):

    If the chosen value for `i_tf_shape` is that of a picture frame or `i_r_pf_outside_tf_placement == 1` then:

    $$
    R = \overbrace{R_{\text{PF, outside-TF}}}^{\texttt{r\_pf\_outside\_tf\_midplane}}
    $$

    Else, the coils follow a D-shape curve

    $$
    R =  \sqrt{\left(\overbrace{R_{\text{PF, outside-TF}}}^{\texttt{r\_pf\_outside\_tf\_midplane}}\right)^2 - Z^2}
    $$

    $$
    Z = \pm \ a \times \texttt{zref}
    $$

---------------------

### General placement | `place_pf_generally()`

- `i_pf_location(j) = 4`;

    The PF coils are placed generally in units of minor radius ($a$) relative to the mid-plane and plasma major radius ($R_0$);

    $$
    R = \pm \ a \times \texttt{rref[]} + R_0
    $$

    $$
    Z = \pm \ a \times \texttt{zref[]}
    $$    

-------------------------

## Coil currents

The peak current per turn, `c_pf_coil_turn_peak_input(i)`, and the winding pack peak current density `j_pf_coil_wp_peak(i)` in 
each PF coil `i` are inputs. The PF coil currents vary as a function of time during the tokamak 
operation as indicated in Figure 2. They contribute part of the flux swing necessary to maintain the plasma current.

<figure markdown>
![Current waveform for Plasma, PF coil and Central Solenoid](../images/current_vs_time.png){ width="100%"}
<figcaption>Figure 2: Plot showing schematically the current waveforms for the plasma, a typical PF 
coil, and the central solenoid. Note that the currents in some of the PF coils may be the opposite 
sign to that shown, and the central solenoid current may remain positive during the I<sub>p</sub> 
ramp-up period, although it will pass through zero during the burn phase.</figcaption>
</figure>

### Current calculation overview

The calculation in [`PFCoil.pfcoil()`](../../../process/models/pfcoil.py) uses the
specified coil locations and plasma parameters to determine two currents for each
PF group. These are **total currents in ampere-turns per coil**, not currents per
conductor turn. Coils within a group have the same total current.

1. The **flux-swing cancellation current** is chosen to oppose the field of the
   charged CS at plasma initiation.
2. The **equilibrium current** is chosen to provide the required vertical field
   at the plasma centre. The model then combines this current with the cancellation
   current as the CS current changes.

These are field-matching calculations for prescribed coil positions, not a
free-boundary plasma equilibrium or an optimisation of coil positions. They do
not explicitly impose a separatrix or X-point. The subsequent calculations size
the winding packs and evaluate engineering quantities; the larger PROCESS
optimisation can adjust inputs and apply constraints.

With `i_pf_current = 1`, PROCESS calculates the group currents as described
below. With `i_pf_current = 0`, the group currents used in the waveform are
instead taken from `cur_pf_group_flux_swing_cancellation_ma` and
`cur_pf_group_equilibrium_ma` in MA. The start-up field fit is still attempted
when the starting CS current density is non-zero. The input currents are copied
into the group-current arrays **after** the CS ramp flux calculation, so that
calculation does not use the newly copied input equilibrium currents on the
same call.

### Field matching | `efc()`, `fixb()`, `mtrx()`, `solv()`

These routines determine the currents in a set of circular coil groups that
best reproduce prescribed radial and vertical fields at selected points. Each
group has one unknown current, shared by every coil in that group. Other loops
may carry fixed currents: their fields contribute to the target, but their
currents are not adjusted by the solve.

The inputs are the test-point coordinates and target fields, the coordinates
and currents of the fixed loops, the coordinates and membership of the
variable coil groups, and the smoothing parameter `alfapf`. The output is one
current per variable group, in ampere-turns per coil, plus a measure of the
field residual. The sequence is:

1. `fixb()` evaluates the fixed-loop field at each point.
2. `mtrx()` builds the field-response matrix, the remaining target field and
   the current-penalty rows.
3. `solv()` uses SVD to solve for the group currents.
4. `rsid()` evaluates how closely the resulting fields match the targets.

#### Fixed field | `fixb()`

For each point $(R_i,Z_i)$, `fixb()` sums the fields produced by the fixed
loops using `calculate_b_field_at_point()`. That helper evaluates the field of
each circular loop using approximations to complete elliptic integrals and
sums the contributions, which are linear in loop current. The fixed field
vector is ordered as all radial components followed by all vertical components:

$$
\mathbf{B}_{\rm fixed} =
\begin{bmatrix}
B_{R,1}^{\rm fixed} & \cdots & B_{R,N}^{\rm fixed} &
B_{Z,1}^{\rm fixed} & \cdots & B_{Z,N}^{\rm fixed}
\end{bmatrix}^{T}.
$$

If there are no fixed loops, the vector is zero. In the start-up fit these
loops represent the CS; in the conventional equilibrium fit they represent
the groups whose currents are fixed rather than solved for.

#### Response matrix | `mtrx()`

For $N$ points and $P$ variable groups, `mtrx()` constructs a $2N$-row
field-response matrix $G$ and a right-hand side $\mathbf{b}$. For each
point and group, it calls the same field helper with **one ampere** in each
loop in that group. This gives the field per ampere-turn of group current:

$$
G_{i,j}=\sum_{k\in j} B_{R,i}^{(k)}(1\ {\rm A}), \qquad
G_{N+i,j}=\sum_{k\in j} B_{Z,i}^{(k)}(1\ {\rm A}).
$$

The formulas use one-based point and group indices; the code uses zero-based
array indices. Each loop is located at its coil centre, and $G$ has units of
tesla per ampere-turn. The required contribution from the variable groups is
the target field minus the fixed field:

$$
\mathbf{b}=\mathbf{B}_{\rm target}-\mathbf{B}_{\rm fixed}.
$$

The matrix then receives $P$ additional rows, with zeros in the corresponding
entries of the right-hand side:

$$
\begin{bmatrix}G\\D\end{bmatrix}\mathbf{I}
\simeq
\begin{bmatrix}\mathbf{b}\\0\end{bmatrix},
\qquad D_{jj}=\texttt{alfapf}\,n_j,
$$

Here $n_j$ is the number of coils in group $j$. The active system has
$2N+P$ rows and $P$ columns; the implementation stores it in larger,
zero-padded work arrays. The additional rows implement a current penalty. The
intended least-squares objective is

$$
\min_{\mathbf{I}}\left(
\lVert G\mathbf{I}-\mathbf{b}\rVert_2^2
+\sum_{j=1}^{P}(\texttt{alfapf}\,n_j I_j)^2
\right).
$$

Increasing `alfapf` favours smaller currents at the expense of field matching;
zero removes this penalty. The coefficient is multiplied by the number of
coils, so a group with more coils has a larger penalty for the same per-coil
current.

#### SVD solution | `solv()`

`solv()` delegates to `_solve_pf_group_currents()`, which applies SciPy's SVD
to the zero-padded augmented matrix $A=[G;D]$. In the usual full-rank case,
writing $A=U\Sigma V^T$ and $\mathbf{y}=[\mathbf{b};0]$, the solution is

$$
I_i=\sum_{j=1}^{P} V_{ij}
\frac{\sum_{r=1}^{2N+P}U_{rj}y_r}{\sigma_j}.
$$

In other words, the target is projected onto the left singular vectors,
divided by the corresponding singular values, and transformed back into group
currents using the right singular vectors. This avoids directly inverting the
response matrix and allows an overdetermined field fit.

The implementation only updates a singular-vector coefficient when its
singular value exceeds `1e-10`; for a smaller value it retains the preceding
coefficient rather than explicitly setting it to zero. Therefore the formula
above describes the implementation only when all active singular values
exceed that threshold. Poorly conditioned or rank-deficient solutions should
be treated with care, especially with little or no smoothing.

#### Field residual | `rsid()`

`efc()` calls `rsid()` after the solve. For each point, it recomputes the
field from the fixed contribution and the solved group contributions, then
subtracts the target. For component $q$ equal to $R$ or $Z$, let

$$
e_{q,i}=B^{\rm fixed}_{q,i}+\sum_jG_{q,i,j}I_j-B^{\rm target}_{q,i}.
$$

The reported quantity is

$$
\texttt{ssq}=
\frac{\sum_i e_{R,i}^2}{1+\sum_i(B^{\rm target}_{R,i})^2}+
\frac{\sum_i e_{Z,i}^2}{1+\sum_i(B^{\rm target}_{Z,i})^2}.
$$

The code uses field values in tesla and the literal constant `1.0` in each
denominator. This quantity excludes the current penalty, so it is not the
same as the objective minimised by the augmented system. `efc()` returns it
with the current array; the start-up caller stores it as `ssq0`, while the
equilibrium caller does not retain it. A least-squares fit need not satisfy
every target exactly.

#### Example

Suppose one test point has target $B_Z=0.40\ {\rm T}$, the fixed loops
contribute $0.30\ {\rm T}$, and a two-coil group produces
$2\times10^{-7}\ {\rm T/A}$ per ampere-turn in each coil. Assume the radial
response and target are zero. With `alfapf = 1e-8`, the augmented equation is

$$
\begin{bmatrix}2\times10^{-7}\\2\times10^{-8}\end{bmatrix} I
\simeq
\begin{bmatrix}0.10\\0\end{bmatrix}.
$$

The least-squares solution is approximately $4.95\times10^5$ ampere-turns
per coil, giving a total vertical field of about $0.399\ {\rm T}$. Without
the penalty, the required current would be $5.0\times10^5$ ampere-turns per
coil and the target would be met exactly. These values illustrate the
trade-off; actual responses are calculated from the coil geometry.

### Start-up cancellation

If `j_cs_pulse_start` is non-zero, `CSCoil.place_cs_filaments()` represents the
CS by `2 * n_cs_current_filaments` equal-current loops at the CS mean radius,
symmetrically distributed above and below the midplane. Their total current is
the CS beginning-of-pulse current.

`efc()` then varies all PF groups to target both $B_R=0$ and $B_Z=0$ at 32
equally spaced points on the plasma midplane, from $R_0-a$ to $R_0+a$.
The fixed field is that of the CS filaments; the result is
`cur_pf_group_flux_swing_cancellation`. The fit balances the specified field
residuals across the midplane against the current penalty, not field errors
throughout the plasma volume.

### Flat-top equilibrium current

For the conventional calculation, the target at $(R_0,0)$ is $B_R=0$ and

$$
B_Z=-\frac{10^{-7} I_p}{R_0}
\left[\ln(8A)+\beta_p+\frac{l_i}{2}-1.5\right],
$$

where $I_p$ is `plasma_current`, $A$ is `aspect`, $\beta_p$ is
`beta_poloidal_vol_avg`, and $l_i$ is `ind_plasma_internal_norm`. The result
is stored in `b_plasma_vertical_required`.

The group treatment depends on `i_pf_location`:

- **1, above CS:** equilibrium current is fixed to zero.
- **2, above TF:** the current per coil is fixed to
  $2I_p(1-\kappa a/|Z_{\rm coil}|)$, using the first coil's height.
- **3 and 4, outside TF or generally placed:** currents are solved by `efc()`,
  including the fields from the fixed groups. This path represents each
  variable group using its first two coil positions.

For `itart = 1` and `itartpf = 0`, an alternative spherical-tokamak scaling
bypasses the equilibrium SVD: location 2 groups use $0.3A^{1.6}I_p$ and
location 3 groups use $-0.4I_p$. Locations 1 and 4 are rejected in this
branch. The required vertical field is still calculated for reporting.

### Waveforms, sizing and flux accounting

The [CS flux calculation](central-solenoid.md#current-and-flux-swing-calculation)
sets the CS current at the beginning of flat-top. For each PF group, `pfcoil()`
combines the equilibrium current with a cancellation current scaled by the
CS current relative to its beginning-of-pulse value. Thus the group currents
are specified at the beginning of pulse, beginning of flat-top and end of
flat-top. `waveform()` constructs a six-point normalised waveform: zero,
beginning of pulse, beginning of flat-top, the same flat-top current again,
end of flat-top, and zero.

`waveform()` selects a peak from these three non-zero operating points to
normalise the waveform. In its end-of-flat-top comparison, the code compares
that current with itself rather than with the beginning-of-pulse current.
Consequently, it can select the end-of-flat-top current even when the
beginning-of-pulse magnitude is larger; quantities based on the selected
peak should be interpreted accordingly.

The calculated coil current and input peak current per turn determine the
number of turns. For coils not above the CS, the winding-pack area is based on
the peak total current, input winding-pack current density and
`pf_current_safety_factor`, assuming a square cross-section. Coils above the CS
instead use the available geometry to determine the area and resulting current
density. Peak fields, conductor properties, masses and structural requirements
are then evaluated.

After `pfcoil()`, `induct()` calculates the PF/CS/plasma self and mutual
inductances, and `vsec()` calculates the signed flux changes linked to the
plasma during ramp-up and burn from those inductances and the coil current
waveforms. The plasma is represented by a single loop for mutual inductances;
the CS is segmented. These available volt-seconds are separate from the
plasma's required volt-seconds. Constraint 12 compares the negative of the
total signed available flux change with the total required volt-seconds.

## Materials

The PF coils can be either resistive or superconducting. This is determined from the value of 
`i_pf_conductor`. If `i_pf_conductor` = 0, the PF coils and the central solenoid are assumed to be superconducting. 
If `i_pf_conductor` = 1, they are assumed to be resistive, with their resistivity given by the value of variable `rho_pf_coil`.

If `i_pf_conductor` = 0, switch `i_pf_superconductor` specifies which superconducting material is to be used for the 
PF coils. The values of `i_pf_superconductor` are used in the same way as switch `isumattf` is for the TF coils.

The fraction of copper present in the superconducting filaments if given by the value of 
variable `fcupfsu`.

If the PF coils are superconducting, a steel case is assumed to surround the current-carrying 
winding pack to take the hoop stress. Its cross-sectional area is determined by the *J* $\times$ 
*B* hoop force on the coil divided by the allowable hoop stress, given by input parameter `sigpfcalw`. 
The input parameters `sigpfcf` provides a scale factor (default is 0.666) to adjust the hoop force 
if required, to indicate what proportion of the force is supported by the case.
