# Plasma Power Balance

The plasma power balance comprises a global balance and separate ion and electron balances. Powers are in MW; power densities are in MW/m$^3$.

!!! warning "Global and species power balance"

    Do not use `icc = 2` together with both species constraints, `icc = 3` and `icc = 4`. The ion and electron balances together imply the global balance, so adding it would make the equality constraints redundant and can cause the solver Jacobian to lose rank.

    Use either the global balance alone or both species balances.

## Global plasma power balance

This constraint can be activated by stating `icc = 2` in the input file.

This constraint ensures self consistency between the the transport loss power used for the confinement scalings and the calculated confinement time in relation to the plasmas total thermal energy:

$$
P_{\text{L}} = \frac{W}{\tau_{\text{E}}}
$$

$$
\underbrace{\frac{3}{2}\frac{n_{\text{i}} \langle T_{\text{i}} \rangle_{\text{n}}}{\tau_{\text{E,i}}} + \frac{3}{2}\frac{n_{\text{e}} \langle T_{\text{e}} \rangle_{\text{n}}}{\tau_{\text{E,e}}}}_{\frac{W}{\tau_{\text{E}}}}  = \underbrace{f_{\alpha}P_{\alpha} + P_{\text{c}} + P_{\text{OH}} + P_{\text{HCD}} - P_{\text{rad}}}_{P_{\text{L}}}
$$

The $\frac{3}{2}n_{\text{i}} \langle T_{\text{i}} \rangle_{\text{n}}$ value is total ion thermal energy, calculated from volume average values where $\langle T_{\text{i}} \rangle_{\text{n}}$ is the density weighted temperature. The same goes for the $\frac{3}{2}n_{\text{e}} \langle T_{\text{e}} \rangle_{\text{e}}$ electron thermal energy density term. $\tau_{\text{E}}$ is the confinement time calculated from the chosen confinement scaling via `i_confinement_time`.

The constraint is adapted depending on the condition of `i_rad_loss` which governs the radiation contribution to the loss power definition, see the [radiation and energy confinement section](#effect-of-radiation-on-energy-confinement) for more info. The injected heating and current drive contribution $P_{\text{HCD}}$ is also included or excluded depending if the plasma is deemed to be ignited with the `i_plasma_ignited` switch.

**It is highly recommended to always have this constraint on as it is a global consistency checker**

----------

## Plasma Species Power Balance

The species balances account for alpha heating, species-specific auxiliary heating, ion-electron energy exchange, and transport losses. The equilibration power $P_{\text{ei}}$ is positive when energy transfers from electrons to ions.

!!! tip "Solving for particle power balance"

    Using `f_temp_plasma_ion_electron` (the ion-to-electron temperature ratio $T_{\text{i}}/T_{\text{e}}$) as an iteration variable gives the solver another degree of freedom to change fusion and equilibration power.

-------------------

## Ion Power Balance

Activate this constraint with `icc = 3` in the input file.

The ion heating must balance ion transport losses:

$$
\underbrace{P_{\text{HCD,i}} + f_{\text{i}} f_{\alpha,\text{dep}}P_{\alpha}
+ P_{\text{c}} + P_{\text{ei}}}_{\text{Ion heating}}
= \underbrace{P_{\text{i,tr}}}_{\text{Ion transport loss}}
$$

Here, $f_{\text{i}}$ is the fraction of deposited alpha power heating ions, and $P_{\text{HCD,i}}$ is the injected power coupled to ions for a non-ignited plasma and zero for an ignited plasma. Non-alpha charged fusion products heat the ions. Positive $P_{\text{ei}}$ adds power to the ions.

## Electron Power Balance

Activate this constraint with `icc = 4` in the input file.

Electron heating must balance electron transport, equilibration, and the radiation loss selected by `i_rad_loss`:
$$
\underbrace{P_{\Omega} + P_{\text{HCD,e}}
+ f_{\text{e}} f_{\alpha,\text{dep}}P_{\alpha}}_{\text{Electron heating}}
= \underbrace{P_{\text{e,tr}} + P_{\text{ei}} + P_{\text{rad}}}_{\text{Electron losses}}
$$

Here, $f_{\text{e}}$ is the fraction of deposited alpha power heating electrons. $P_{\text{HCD,e}}$ is the injected power coupled to electrons for a non-ignited plasma and zero for an ignited plasma. $P_{\text{rad}}$ follows the `i_rad_loss` selection described above. Non-alpha charged fusion products do not appear in the electron heating term.
