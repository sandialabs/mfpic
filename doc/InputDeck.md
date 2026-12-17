# User Input

## Units

mfpic uses SI units. When appropriate, the expected units are listed below in brackets, `[-]`.

## Electrostatic Fields

Details for the electrostatic solve are specified under the ``Fields`` key.
The only option at the top level is the basis order given with key ``Basis Order``.
This block is optional but a default electrostatic fields will be generated if left unspecified.
If this block is omitted and only neutral species are used, then the electrostatic fields will have no effect.

```yaml
Fields:
    Basis Order: int (default = 1)
```

### Electrostatic Boundary Conditions

Boundary conditions for the electrostatic solve are given under the ``Boundary Conditions`` key under ``Fields``.
Each boundary condition should be specified as a item in a list, and give the side on which the boundary is to be applied and
either the constant value of the boundary or the parameters of a pre-defined non-constant boundary.
For inline meshes the sides can be specified as "left" $x = 0$, "right" $x = L_x$, "bottom" $y = 0$, "top" $y = L_y$,
"back" $z = 0$, or "front" $z = L_z$.
For meshes loaded from files the side is an integer specifying mesh attribute or sideset index.

If a boundary condition isn't specified on a side, then that side will have natural boundary conditions.
If all boundaries are natural then pinning will be applied to keep the problem from being underdetermined.
If all natural boundary conditions are desired this block can be omitted.

```yaml
Fields:
    Boundary Conditions:
        - Side: string or integer
          Value: double #[V]
        - Side: string or integer
          Sinusoidal:
              Amplitude: double #[V]
              Frequency: double #[Hz]
```

**``Side``**: The side on which to apply the boundary condition.
    For inline meshes the side should be a string.
    The available sides are "left", "right", "top", "bottom", "front", and "back".
    For meshes loaded from files the side should be an integer.
    The integer is a mesh "attribute" in MFEM parlance or the index of the sideset in Cubit terminology.

Each boundary condition must have exactly one of ``Value`` or ``Sinusoidal``.

**``Value``**: The constant value of the boundary condition.

**``Sinusoidal``**: A boundary condition whose value at time $t$ is
$V(t) = A \sin(2 \pi f t)$, so it is zero at $t = 0$.

- **``Amplitude``**: The amplitude $A$ of the sinusoid.
- **``Frequency``**: The frequency $f$ of the sinusoid, which must be positive.

#### Example

```yaml
Fields:
    Boundary Conditions:
        - Side: left
          Value: 1.
        - Side: right
          Value: 2.
```
specifies a problem with the potential fixed at 1V on the left boundary and 2V on the right boundary.

```yaml
Fields:
    Boundary Conditions:
        - Side: left
          Sinusoidal:
              Amplitude: 450.
              Frequency: 13.56e6
        - Side: right
          Value: 0.
```
specifies a capacitive discharge with the left electrode driven at 450V amplitude and 13.56MHz, starting from 0V at $t = 0$,
and the right electrode grounded.

### Boltzmann Electrons

Boltzmann electrons can optionally be enabled by including a ``Boltzmann Electrons`` key in the fields block.
Details about Boltzmann electrons can be found [here](BoltzmannElectrons.md).

```yaml
Fields:
    Boltzmann Electrons:
        Reference Number Density: double #[m^-3]
        Temperature: double #[K]
```

**``Reference Number Density``**: The number of electrons per unit volume where the electrostatic potential is zero, $n_0$.

**``Temperature``**: The temperature of the electrons.

## Mesh

The mesh for the problem can be created in two ways.
A mesh can be created inline through user inputs or a mesh can be read in from a file.

### Inline Mesh

An inline mesh can be created from the input deck alone.
The meshes can be 1, 2, or 3 dimensional.
In 2D the domain is a rectangle given by $\Omega = [0, L_x] \times [0, L_y]$ and in 3D the domain is a box given by
$\Omega = [0, L_x] \times [0, L_y] \times [0, L_z]$.
The domain is then partitioned evenly in each dimension.
In 2D the rectangle is split into $N_x$ rectangles in the x direction and $N_y$ rectangles in the y direction.
If a `tri` mesh is specified then each rectangle is then split into two triangles.
In 3D the box is similarly partitioned with $N_z$ elements in the z direction as well.
If a `tet` mesh is specified then each box element is split into 6 tetrahedrons.

If a periodic mesh is desired, this can be set using the option ``Periodic Dimensions``.
This key is optional and can be omitted if periodicity is not required.


```yaml
Mesh:
    Type: string
    Lengths: list of doubles #[m]
    Number of Elements: list of integers
    Periodic Dimensions: list of strings
    Number of Velocity Dimensions: integer (default = 3)
```

**``Type``**: The element type of the mesh, the available options are `line`, `quad`, `tri`, `hex`, and `tet`.

**``Lengths``**: The length of the mesh in each dimension.
    The meshes always start at 0.0 and extend to the length specified.

**``Number of Elements``**: The number of tensor mesh elements in each direction.
    If `tri` or `tet` is specified, then these elements will be split.
    For `tri` meshes each quadrilateral will be split into 2 triangles, and for `tet` meshes each hexahedron will be split into 6
    tetrahedrons.

**``Periodic Dimensions``**: A list of strings describing the dimensions that should be made periodic.
    The valid strings are `x`, `y`, and `z`.

**``Number of Velocity Dimensions``**: The number of velocity components $d$ (1, 2, or 3) that carry thermal spread.
    Particle velocities are always stored as 3-vectors, but only the first $d$ components contain velocity fluctuations
    about the bulk velocity.
    Currently only read for inline meshes.

#### Example
```yaml
Mesh:
    Type: quad
    Lengths: [0.2, 0.3]
    Number of Elements: [10, 15]
    Periodic Dimensions: [y]
```
This creates a square mesh, $\Omega = [0.0, 0.2] \times [0.0, 0.3]$, of quadrilaterals with $10$ elements in the x direction and
$15$ elements in the y direction.
This mesh is periodic in the y direction, that is the nodes at $y = 0.0$ and $y = 0.3$ are the same entities.

### File Mesh

A mesh can also be read in from a file.
The read in mesh can be made periodice through the option ``Periodic Dimensions``. Note that the sides in this direction must be
parallel and at the maximum length of the mesh in that dimension.

```yaml
Mesh:
    File Name: string
    Periodic Dimensions: list of strings
```

**``File Name``**: The name of the file to be loaded in as the mesh.

**``Periodic Dimensions``**: A list of strings describing the dimensions that should be made periodic.
    The valid strings are `x`, `y`, and `z`.

## Time Stepping

A constant timestep is required for simulations. The timestep size and number of timesteps can be determined by setting two of
the following three options, ``Final Time``, ``Number of Time Steps``, and ``Time Step Size``.
``Number of Time Steps`` and ``Time Step Size`` take precedence if all three are specified.
If ``Final Time`` and ``Time Step Size`` are specified then the number of timesteps and timestep size used in the simulation are
computed in a slightly complicated way.
The number of time steps is computed as
$$
    \text{Number of Time Steps} = \left\lceil\frac{\text{Final Time}}{\text{Time Step Size}}\right\rceil,
$$
and then the time step size actually used in the simulation is
$$
    \text{Time Step Size} = \frac{\text{Final Time}}{\text{Number of Time Steps}}.
$$

Three different time integrators are available, "Verlet", "Forward Euler", and "SSPERK32".
The default is "Verlet" and should be the option used almost all of the time.
"Forward Euler" and "SSPERK32" are only to be used for problems without particles.
"Forward Euler" and "SSPERK32" have fundamental energy issues when coupling to electrostatic or electromagnetic fields, so these
integrators should only be used with charged particles for test problems to demonstrate those issues.

```yaml
Time Stepping:
    Final Time: double #[s]
    Number of Time Steps: integer
    Time Step Size: double #[s]
    Type: string # default = "Verlet"
```

**``Final Time``**: The physical time that the simulation should end in seconds.

**``Number of Time Steps``**: The number of time steps to take in the simulation.

**``Time Step Size``**: The size of each time step in seconds.

**``Type``**: The type of time integrator to use.
    The available options are "Verlet", "Forward Euler", and "SSPERK32".

Example
```yaml
Time Stepping:
    Number of Time Steps: 100
    Time Step Size: 0.12
```

## Species
Parameters for the species are added as maps under the `Species` key,
each key of which names the species internally.
```yaml
Species:
    Species Name:
        Mass: double #[kg]
        Charge: double #[C]
        Charge Over Mass: double (optional) #[C/kg]
        Specific Heat Ratio: double (default = (d + 2) / d)
```

**``Mass``**: Mass of each physical particle of the given species. Must be positive.

**``Charge``**: Charge of each physical particle of the given species.

**``Charge Over Mass``**: Override the charge-to-mass ratio used to accelerate members of this species.
If left unset, this is computed automatically from the given `Charge` and `Mass`.

**``Specific Heat Ratio``**: Specific heat ratio of the species.
Defaults to $(d + 2) / d$, the specific heat ratio of a monatomic gas with $d$ translational degrees of freedom, where $d$ is
the `Number of Velocity Dimensions` of the mesh: $5/3$ for $d = 3$, $2$ for $d = 2$, and $3$ for $d = 1$.
This keeps the Euler fluid consistent with the particle temperature, which is computed as $T = m \langle |v - u|^2 \rangle / (d k_B)$,
where $v$ is the particle velocities and $u$ is the bulk velocity.
A value that does not match $(d + 2) / d$ is used as given, but a warning is printed.

#### Example
```yaml
Species:
    electron:
        Mass: 9.11e-31
        Charge: -1.6e-19
    non-accelerated proton:
        Mass: 1.67e-27
        Charge: 1.6e-19
        Charge Over Mass: 0.0
```
This specifies two species, one of which is named `electron` and has roughly corresponding parameters,
and the other of which is named `non-accelerated proton` which contributes charge to the fields
but is not accelerated by them.

## Initial Conditions
The initial conditions for species present in the simulation are specified under ``Initial Conditions`` sub-blocks.
Each initial condition is an item in a list under ``Initial Conditions`` and can have more than one species.
```yaml
<Species Model Type>:
    Initial Conditions:
        - Species: list of strings
          Number of Macroparticles per Species: integer (only applicable to Particles)
          <Initial Condition Type>:
              <Type Subparameters>
        ...
```

**``Species``**: List of species for which particles will be loaded.
These species must be defined in the top-level `Species` block.

**``Number of Macroparticles per Species``**: Total number of particles loaded for each species.
This option is only applicable when the ``Species Model Type`` is ``Particles``.

Each entry in the ``Initial Conditions`` list can only have one ``Initial Condition Type`` key.
Valid keys and associated subparameters are described below.

### Constant
Describes a drifting Maxwellian distribution that is uniformly distributed in space.
```yaml
Constant:
    Bulk Velocity: list of doubles, length 3 (default: [0.0, 0.0, 0.0]) #[m/s]
    Temperature: double #[K]
    Number Density: double #[-/m^3]
```

**``Bulk Velocity``**: The bulk velocity of the distribution in meters per second.

**``Temperature``**: The temperature in Kelvin.
This is required to be positive.

**``Number Density``**: The number density in number per meter cubed.
This is required to be positive.

### Sod
Describes a drifting Maxwellian distribution that is piecewise constant
with a discontinuity at a prescribed $x$ coordinate.
```yaml
Sod:
    Discontinuity Location: double #[m]
    Left State:
        <Same subparameters as Constant>
    Right State:
        <Same subparameters as Constant>
```

**``Discontinuity Location``**: The $x$ location of the jump/discontinuity.

**``Left State``**: The state when $x$ is less than the discontinuity location.
Valid parameters are the same as for the [Constant](#constant) initial condition type.

**``Right State``**: The state when $x$ is greater than or equal to the discontinuity location.
Valid parameters are the same as for the [Constant](#constant) initial condition type.

### Gaussian
Describes a drifting Maxwellian distribution whose parameters are all Gaussian functions in space,
given by
$$
    n = h_n e^{-(x - c)^2 / \sigma^2} + o_n, \\
    u = h_u e^{-(x - c)^2 / \sigma^2} + o_u, \\
    P = h_P e^{-(x - c)^2 / \sigma^2} + o_P.
$$
*Note*: This condition specifies pressure instead of temprature for the fluid.
The fluid temperature will be given by the ideal gas law,
$$
    T = \frac{P}{n k}.
$$
```yaml
Gaussian:
    Center: list of doubles #[m]
    Standard Deviation: double #[m]
    Offsets:
        Bulk Velocity: list of doubles, length 3 (default: [0.0, 0.0, 0.0]) #[m/s]
        Pressure: double #[Pa]
        Number Density: double #[-/m^3]
    Heights:
        Bulk Velocity: list of doubles, length 3 (default: [0.0, 0.0, 0.0]) #[m/s]
        Pressure: double #[Pa]
        Number Density: double #[-/m^3]
```

**``Center``**: The center or mean of the Gaussian function, denoted by $c$ above.
This should be a point in space and the length of this input should match the dimension of the mesh being used.

**``Standard Deviation``**: The standard deviation of the Gaussian function, denoted as $\sigma$ above.

**``Offsets``**: The offset of the number density, pressure, and bulk velocity.
This is denoted as $o_n$, $o_P$, and $o_u$ in the equations above, respectively.

**``Heights``**: The height of the Gaussian above the offset at the peak.
This is denoted as $h_n$, $h_P$, and $h_u$ in the equations above.

**``Bulk Velocity``**: The bulk velocity of the distribution in meters per second.

**``Pressure``**: The pressure in Pascals.
This is required to be positive.

**``Number Density``**: The number density in number per meter cubed.
This is required to be positive.

### Periodic Perturbation
Describes a drifting Maxwellian distribution whose parameters are all sinusoidal functions in space,
given by
$$
    n = n_0 \left(1 + {\varepsilon}_n \cos(\mathbf{k} \cdot \mathbf{x})\right), \\
    v_i = v_{i,0} \left(1 + \varepsilon_{v_i} \cos(\mathbf{k} \cdot \mathbf{x})\right), \\
    T = T_0 \left(1 + {\varepsilon}_T \cos(\mathbf{k} \cdot \mathbf{x})\right),
$$
for a given wavevector $\mathbf{k}$.
```yaml
Periodic Perturbation:
    Wavevector: list of doubles, length 3 (default: [0.0, 0.0, 0.0]) # [1/m]
    Base Values:
        <Same subparameters as Constant>
    Perturbations:
        <Same subparameters as Constant>
```

**``Base Values``**: These entries correspond with $n_0$, $\mathbf{v}_0$, and $T_0$.
Valid parameters are the same as for the [Constant](#constant) initial condition type.

**``Perturbations``**: These entries correspond with $\varepsilon_n$, $\varepsilon_{\mathbf{v}}$, and $\varepsilon_T$.
Valid parameters are the same as for the [Constant](#constant) initial condition type,
but are interpreted as being unitless, relative perturbations in the corresponding quantity.

**``Wavevector``**: This entry is $\mathbf{k}$. To get expected behavior, it should be of the form $\left(n_x 2 \pi / L_x, n_y 2 \pi / L_y, n_z 2 \pi / L_z\right)$ where $n_i \in \mathbb{Z}$ and $\mathbf{L}$ is the spatial extents of the domain.

## Particles
Details for the (macro)particle physics are defined under the `Particles` key.

### Seed
An optional integer seed for the random number generator used by the particle-in-cell (PIC) code
is given with the `Seed` key.
This seed controls **all** PIC randomness — the initial particle load, per-timestep particle sources,
and collisions — so that runs are reproducible.
If omitted, a fixed default seed is used, so the run is deterministic.
```yaml
Particles:
    Seed: integer
```

### Particle Initial Conditions
The initial particle populations are defined under the `Initial Conditions` key.
An arbitrary number of populations may be provided as a sequence,
with parametrization options described in [Initial Conditions](#initial-conditions).
```yaml
Particles:
    Initial Conditions:
        - Species: list of strings
          Number of Macroparticles per Species: integer
          <Initial Condition Type>:
              <Type Subparameters>
        ...
```

#### Example
```yaml
Particles:
    Initial Conditions:
        - Species: [electron]
          Number of Macroparticles per Species: 100
          Constant:
              Bulk Velocity: [1.0, 20.0, 300.0]
              Temperature: 0.0
              Number Density: 1.0e15
        - Species: [proton, electron]
          Number of Macroparticles per Species: 10000
          Sod:
              Discontinuity Location: 0.7
              Left State:
                  Temperature: 20
                  Number Density: 1e22
              Right State:
                  Temperature: 320
                  Bulk Velocity: [-1., 0., 0.]
                  Number Density: 1e23
```

### Particle Sources
Particles can be dynamically loaded into the simulation with the optional `Sources` key.
The options are identical to those of the [Particle Initial Conditions](#particle-initial-conditions);
the number density and number of macroparticles are loaded each time step.

#### Example
```yaml
Particles:
    Sources:
        - Species: [proton, electron]
          Number of Macroparticles per Species: 10
          Constant:
              Temperature: 11600.0
              Number Density: 1.0e16
```

### Particle Boundary Sources
Particles can be injected through a mesh side each time step with the optional `Boundary Sources` key.
The value must be a sequence, each member of which specifies the species, the mesh side,
the number of macroparticles injected per species per time step, and the injected distribution.
```yaml
Particles:
    Boundary Sources:
        - Species: list of strings
          Side: string or integer
          Number of Macroparticles per Species per Timestep: integer
          <Boundary Source Type>:
              <Type Subparameters>
        ...
```

**``Side``**: The side through which particles are injected,
specified as in [Particle Boundary Conditions](#particle-boundary-conditions).

The injected particles are spread uniformly over the side.
Each is placed as if it crossed the side at a uniformly random time during the time step,
so it is moved inward for a random fraction of the time step without the electric field.
Particles that leave the domain through an absorbing boundary during this partial step are removed.

The boundary source types are:
- **``Maxwellian``**: Particles crossing the side from a drifting Maxwellian gas just outside it.
  With $\hat{n}$ the inward unit normal, $\mathbf{u}$ the bulk velocity, and $u_n = \mathbf{u} \cdot \hat{n}$,
  the normal velocity $v_n = \mathbf{v} \cdot \hat{n}$ follows the flux-weighted distribution
  $f(v_n) \propto v_n \exp(-(v_n - u_n)^2 / 2\sigma^2)$ for $v_n > 0$, with $\sigma = \sqrt{k_B T / m}$,
  and the tangential velocities are Maxwellian about the tangential part of $\mathbf{u}$.
  - **``Flux Density``**: Number of physical particles crossing the side inward per unit area per unit time ($\mathrm{m^{-2} s^{-1}}$).
    This is the actual injected flux, including the effect of the drift, and is the same at every point of the side.
  - **``Temperature``**: Temperature of the gas (K). This is required to be positive.
  - **``Bulk Velocity``**: Bulk velocity $\mathbf{u}$ of the gas (m/s), a list of 3 doubles (default: [0.0, 0.0, 0.0]).
    With ``Number of Velocity Dimensions`` $d < 3$, components beyond $d$ must be zero.
    A drift much faster than $\sigma$ along $\hat{n}$ gives a nearly cold beam, with every particle entering at close to $u_n$.
    A drift away from the domain ($u_n < 0$) is allowed but makes injection slow when $|u_n| \gg \sigma$.

#### Example
```yaml
Particles:
    Boundary Sources:
        - Species: [proton, electron]
          Side: left
          Number of Macroparticles per Species per Timestep: 100
          Maxwellian:
              Flux Density: 1.0e20
              Temperature: 11600.0
```
injects protons and electrons through the left side from a non-drifting Maxwellian gas.

```yaml
Particles:
    Boundary Sources:
        - Species: [electron]
          Side: left
          Number of Macroparticles per Species per Timestep: 100
          Maxwellian:
              Flux Density: 6.24e24
              Temperature: 1160.0
              Bulk Velocity: [1.87e7, 0.0, 0.0]
```
injects a nearly cold 1 keV electron beam with a temperature of 0.1 eV and a current density of 100 A/cm$^2$
through the left side.

### Particle Boundary Conditions
The particle boundary conditions are defined under the `Boundary Conditions`
and `Default Boundary Condition` keys.
The value of `Boundary Conditions` must be a sequence,
each member of which specifies the type of boundary and the mesh side to which it applies.
The `Default Boundary Condition` is the type of boundary applied to every mesh side
for which a boundary condition has not explicitly been defined.
```yaml
Particles:
    Boundary Conditions:
        - Side: string or integer
          Type: boundary condition type string (options below)
        ...
    Default Boundary Condition: boundary condition type string (options below, default = "Reflecting")
```

**``Side``**: The side on which to apply the boundary condition.
For inline meshes the side should be a string.
The available sides are "left", "right", "top", "bottom", "front", and "back".
For meshes loaded from files the side should be a positive integer.
The integer is a mesh "attribute" in MFEM parlance or the index of the sideset in Cubit terminology.

**``Type``**: The type of particle boundary.
The options are:
- **``Reflecting``**: Specularly reflects incident particles.
- **``Absorbing``**: Incident particles are instantly removed from the simulation.

Periodic boundaries are detected and applied automatically.

#### Example
```yaml
Particles:
    Boundary Conditions:
        - Side: left
          Type: Absorbing
        - Side: 3
          Type: Reflecting
    Default Boundary Condition: Reflecting
```

## Euler Fluids

Fluids that obey the Euler equations can be added under the ``Euler Fluids`` key.
The options at the top level are
- **``Basis Order``**: Specifies the discontinuous Galerkin finite element basis order that will be used for all Euler fluids.
- **``Use Particle Fields``**: Push the fluid with the particle fields (rather than those from it's own charge distribution).

This block is optional and can be omitted if no Euler fluids are desired.

```yaml
Euler Fluids:
    Basis Order: int (default = 0)
    Use Particle Fields: bool (default = False)
```

### Euler Fluids Initial Conditions
The fluids present in the simulation and their initial conditions are specied under ``Initial Conditions``.
Each initial condition is an item in a list under ``Initial Conditions`` and can have more than one species,
with parametrization options described in [Initial Conditions](#initial-conditions).

```yaml
Euler Fluids:
    Initial Conditions:
        - Species: list of strings
          <Initial Condition Type>:
              <Type Subparameters>
        ...
```

#### Example

```yaml
Euler Fluids:
    Initial Conditions:
        - Species: [electron]
          Constant:
              Bulk Velocity: [1., 2., 4.]
              Temperature: 300
              Number Density: 1e20
        - Species: [electron, proton]
          Sod:
              Discontinuity Location: 0.7
              Left State:
                  Temperature: 20
                  Number Density: 1e22
              Right State:
                  Temperature: 320
                  Bulk Velocity: [-1., 0., 0.]
                  Number Density: 1e23
```

### Euler Fluids Volumetric Sources
Fluid sources can be added with the optional `Sources` key.
The options are identical to those of the [Euler Fluids Initial Conditions](#euler-fluids-initial-conditions);
however the ``Number Density`` key is interpreted as a rate with units $[-/m^3-s]$.
Hence, the source is a pointwise injection of a Maxwellian with ``Temperature`` and ``Bulk Velocity`` at the rate specified with ``Number Density``.

#### Example
```yaml
Euler Fluids:
    Sources:
        - Species: [proton, electron]
          Constant:
              Temperature: 11600.0         # [K]
              Number Density: 1.0e24       # [-/m^3-s]
              Bulk Velocity: [-1., 2., 3.] # [m/s]
```

### Euler Fluids Boundary Conditions
The boundary conditions for the Euler fluids are specified under ```Boundary Conditions```.
The ```Boundary Conditions``` must be a sequence.
Each member of ```Boundary Conditions``` must specify the side for the boundary condition and the type of boundary condition to
apply.
The specified boundary conditions will be applied to all Euler fluids.

```yaml
Euler Fluids:
    Boundary Conditions:
        - Side: string or integer
          Type: string
```

**``Side``**: The side on which to apply the boundary condition.
For inline meshes the side should be a string.
The available sides are "left", "right", "top", "bottom", "front", and "back".
For meshes loaded from files the side should be a positive integer.
The integer is a mesh "attribute" in MFEM parlance or the index of the sideset in Cubit terminology.

**``Type``**: The type of fluid boundary.
The options are:
- **``Reflecting``**: Reflects incident fluid.
- **``Absorbing``**: The portion of the fluid VDF leaving the domain is fluxed out.
- **``Maxwellian Influx``**: The portion of the fluid VDF leaving the domain is fluxed out, as for ``Absorbing``,
and the inward half of a non-drifting Maxwellian located immediately outside the boundary is fluxed in.
This boundary condition requires two additional keys:
  - **``Number Flux Density``**: The one-way number flux density $\Gamma$ [1/(m^2 s)] of the external Maxwellian into the domain.
  It must be nonnegative.
  The external Maxwellian has number density $n = \Gamma / \sqrt{k_B T / (2 \pi m)}$.
  - **``Temperature``**: The temperature $T$ [K] of the external Maxwellian. It must be positive.

  The same flux density and temperature are applied to every Euler fluid species.

Periodic boundaries are specified under ```Mesh``` and are handled automatically without any additional input here.

#### Example

```yaml
Euler Fluids:
    Boundary Conditions:
        - Side: left
          Type: Reflecting
        - Side: right
          Type: Absorbing
        - Side: top
          Type: Maxwellian Influx
          Number Flux Density: 1.0e20   # [1/(m^2 s)]
          Temperature: 11600.0          # [K]
```

## Collisions
Collision models can optionally be added via the ``Collisions`` key.
``Collisions`` must be a sequence,
each member of which has one key that defines the type of collision model.
Model-specific parameters are provided as sub-key-value pairs.
Arbitrarily many collisions can be specified.

```yaml
Collisions:
    - <Collision Type 1>
        <Collision Type 1 Parameters>
    - <Collision Type 2>
        <Collision Type 2 Parameters>
    ...
```

Available models and their parameters are described below.

### BGK Relaxation
The Bhatnagar-Gross-Krook (BGK) operator is a simple collision operator used to approximate relaxation to a local equilibrium distribution as
$$
\left( \frac{\partial f}{\partial t} \right)_{\mathrm{BGK}} = - \nu (f - f_0),
$$
where $\nu$ is the collision frequency and $f_0$ is the equilibrium distribution.
Currently, $\nu$ is a user-provided constant
and $f_0$ is taken to be a drifting Maxwellian that is spatially
piecewise constant in each cell
with bulk velocity and temperature equal to the those of
the extant particles in that cell.
The BGK operator only applies to macroparticles of the given species.

```yaml
Collisions:
    - BGK Relaxation:
        Species: string
        Collision Frequency: positive float # [1/s]
        Distribution Function Update: string # (default = Reset)
    ...
```

**``Species``**: The species to which to apply the BGK operator.
This must be defined in the top-level ``Species`` block.

**``Collision Frequency``**: The collision frequency $\nu$.
The algorithm is strictly only appropriate when $\nu \Delta T < 1$;
that is, the timestep must resolve the collision rate.

**``Distribution Function Update``**: How a relaxed particle updates its stored distribution function value $f_i$,
which the variance reduced estimates divide by.
A relaxed particle keeps its position and draws a new velocity $v'$ from the cell Maxwellian
$n_K \hat{M}_K$, where $\hat{M}_K$ is normalized.
- `Reset`: $f_i \leftarrow n_K \hat{M}_K(v')$.
  The variance reduced estimates are biased where the number density varies within an element,
  but the spread of $f_i$ stays bounded.
- `Likelihood Ratio`: $f_i \leftarrow f_i \hat{M}_K(v') / \hat{M}_K(v)$, where $v$ is the velocity before relaxation.
  The variance reduced estimates stay unbiased,
  but the spread of $f_i$, and so the variance of the variance reduced estimates, grows with the number of collisions.

This option only affects variance reduced estimates.
Neither option currently guards against elements with a non-positive temperature.

#### Example
```yaml
Collisions:
    - BGK Relaxation:
        Species: electron
        Collision Frequency: 1.0e8 # [1/s]
```

## Variance Reduction
Particle charge and moments can optionally be computed with a control variate $f_{LF}$,
$$
\langle \phi \rangle = \sum_i w_i \phi(x_i, v_i) \left(1 - \frac{f_{LF}(x_i, v_i)}{f_i}\right) + \int \phi f_{LF} \, dv,
$$
where $f_i$ is the phase-space density carried by particle $i$.
The ``Strategy`` selects $f_{LF}$.

```yaml
Variance Reduction:
    Strategy: string # (default = Euler Fluid)
    Use VR E Field: boolean # (default = false)
    Use VR BGK Moments: boolean # (default = false)
    Cell Limiting: string # (default = None)
    Conserve VR Charge: boolean # (default = false)
    Uniform Maxwellian Moments: # (required for, and only allowed with, Strategy: Uniform Maxwellian)
        Number Density: float # [1/m^3]
        Bulk Velocity: [float, float, float] # [m/s]
        Temperature: float # [K]
        Species: [string, ...] # (optional, default = all species)
```

**``Strategy``**: One of
- `Euler Fluid`: $f_{LF}$ is the Maxwellian of the first ``Euler Fluids`` state of the particle's species.
  Particle species without one are not variance reduced. Requires ``Euler Fluids``.
- `Uniform Maxwellian`: $f_{LF}$ is a spatially uniform Maxwellian with the moments in ``Uniform Maxwellian Moments``,
  for the species listed there. Any ``Euler Fluids`` are still evolved and output, but are not used by variance reduction,
  and none are required.
- `none`: no variance reduction.

**``Use VR E Field``**: Solve for the particle electric field from the variance reduced charge.

**``Use VR BGK Moments``**: Form the equilibrium Maxwellian of any ``BGK Relaxation`` collisions from the variance reduced
number density, bulk velocity and temperature instead of the standard PIC moments.

**``Cell Limiting``**: Where the control variate is too far from the particles' distribution, fall back to standard PIC.
The test is made per species and element, with $r_i = f_{LF}(x_i, v_i)/f_i$ for the particles $i$ of that species in the element:
- `None`: never fall back.
- `Every Particle`: fall back if any particle has $|1 - r_i| \ge 1$.
  Note that this becomes stricter as the number of particles per element grows,
  since a single particle in the tail of the distribution can fail it.
- `Variance`: fall back if $\sum_i w_i^2 (1 - r_i)^2 > \sum_i w_i^2$,
  i.e. if the estimated variance of the variance reduced number density is above that of the standard estimator.
  Elements without particles of the species also fall back.

The same decision applies to the charge and to all moments.
For the charge, a degree of freedom is variance reduced only if every element it touches is.

**``Conserve VR Charge``**: Make the total variance reduced charge equal the total PIC charge.
In a single run the particles' estimate of the control variate charge, $\sum_i w_i q (f_{LF}/f_i)$, does not equal the deterministic contribution exactly as this is only satisfied in expectation.
Hence, the variance reduced total charge is not conserved.
With this option each species' estimate is scaled so that its total equals the control variate's integrated charge.
If a ``Cell Limiting`` strategy is applied, the correction is modified accordingly.
The scale is a global ratio estimator, which adds a bias of order $1/N$ for $N$ particles of the species.
This correction is only meaningful with ``Use VR E Field`` set to true, since a net variance reduced charge can be considered ghost charge that modifies the electric field.

**``Uniform Maxwellian Moments``**: The number density, bulk velocity and temperature of the uniform Maxwellian.
``Bulk Velocity`` must have 3 components, as for the initial conditions; with ``Number of Velocity Dimensions`` $d < 3$,
components beyond $d$ should match the particles' (cold) drift in those directions.
``Species`` lists the species that use it; species not listed are not variance reduced.

#### Example
```yaml
Variance Reduction:
    Strategy: Uniform Maxwellian
    Use VR E Field: true
    Uniform Maxwellian Moments:
        Number Density: 1.0e18
        Bulk Velocity: [0.0, 0.0, 0.0]
        Temperature: 116045.0
        Species: [electron]
```

## Output

Output can be controlled under the ``Output`` key.
Two forms of output are produced:

- `Mesh Output`: this contains all fields defined on the mesh (e.g., electromagnetic fields and low-fidelity states). It comes in ParaView format.
- `Particle Dumps`: this contains the particle data (e.g., locations of particles in phase space). It comes in an hdf5 format.

The following options are available. All are optional.

### Stride
By specifying a ``Stride``, the user can control how often output is saved.
The ``Stride`` is the number of time steps between output dumps.
The default is `10`.

### Particle Dump Filename
The user can specify a preferred filename for the ``Particle Dumps``.
The default is ``particles.h5part``. If the ``h5part`` extension is not present, it is added.

### Mesh Output Folder
The user can specify a location to store the ``Mesh Output``.
The default is ``MeshOutput`` in the current working directory.

#### Example

```yaml
Output:
    Stride: 5
    Particle Dump Filename: my_particles.h5part
    Mesh Output Folder: MyMeshOutputs
```
