# Finite-Volume SIMPLE Solvers in MATLAB

Educational two-dimensional incompressible-flow solvers using a staggered
finite-volume grid and the SIMPLE pressure-velocity coupling algorithm. The
repository contains five runnable cases and validates them against published
benchmark data or analytical solutions. It has no dependency on commercial
CFD software or exported comparison data.

## Included cases

| Entry point | Configuration | Validation |
| --- | --- | --- |
| `Driven_Cavity_Alternative_One.m` | Lid-driven square cavity; mirrored ghost-cell wall values | Ghia, Ghia & Shin (1982), Re = 1000 |
| `Driven_Cavity_Alternative_Two.m` | Lid-driven square cavity; wall terms in the momentum diagonal/source | Ghia, Ghia & Shin (1982), Re = 1000 |
| `Compare_Driven_Cavity_Formulations.m` | Both cavity wall formulations with identical solver controls | Formulation-to-formulation and Ghia comparisons |
| `Channel_Flow_Uniform_Inlet.m` | Developing flow between two no-slip walls | Fully developed plane-Poiseuille asymptote and mass conservation |
| `Flat_Plate_Uniform_Inlet.m` | Laminar flat-plate boundary layer with a free-slip far field | Blasius similarity profiles |
| `Streamwise_Periodic_Pressure_Gradient.m` | Pressure-driven periodic channel | Analytical plane-Poiseuille profile |
| `run_all_validations.m` | Runs every case | Consolidated metrics and plots |

Ghia et al. provide a high-resolution **numerical benchmark**, not experimental
measurements. The bundled values are transcribed from Tables I and II for
Re = 1000.

## Quick start

1. Clone or download the repository.
2. Open the repository folder in MATLAB.
3. Run one of the entry-point scripts, for example:

   ```matlab
   Compare_Driven_Cavity_Formulations
   ```

   or run all cases:

   ```matlab
   run_all_validations
   ```

Each script adds `src/` and `validation/` to the MATLAB path automatically.
The numerical fields, residual histories, validation metrics, and figure
handles remain in the base workspace in named structures.

## Calling the solver functions directly

The entry-point scripts are intentionally short. For parameter studies, call
the functions in `src/` directly:

```matlab
addpath('src','validation')

options = struct( ...
    'Nx',80, ...
    'Ny',80, ...
    'Re',1000, ...
    'verbose',true);

ghost = solve_driven_cavity('ghost-cell',options);
source = solve_driven_cavity('source-term',options);
comparison = compare_cavity_results(ghost,source);
plot_cavity_comparison(ghost,source,comparison);
```

Unknown option names raise an error, which helps prevent a misspelled field
from silently changing a verification run. The documented defaults are at the
top of each solver function.

## Numerical formulation

- Steady, incompressible, two-dimensional Navier-Stokes equations
- Cartesian staggered finite-volume grid
- First-order upwind convection
- Central-difference diffusion
- SIMPLE pressure-velocity coupling
- Iterative pressure-correction solution with under-relaxation
- Native staggered-grid values retained in every result structure

For the cavity, the two wall treatments are mathematically related but are
implemented independently:

1. **Ghost-cell formulation:** the tangential dummy value is mirrored about
   the physical wall, `phi_ghost = 2*phi_wall - phi_internal`.
2. **Source-term formulation:** the wall-neighbour coefficient is removed and
   its half-cell diffusion contribution is placed in the diagonal and source.

`Compare_Driven_Cavity_Formulations.m` applies the same grid, Reynolds number,
relaxation factors, and convergence criteria to both implementations.

## Validation details

### Lid-driven cavity

The vertical `u` centerline and horizontal `v` centerline are interpolated to
the tabulated coordinates of Ghia et al. Relative L2 and maximum absolute
errors are reported. The default 40-by-40 grid and first-order upwind scheme
are deliberately modest; refine `Nx` and `Ny` together for a grid study.

### Uniform-inlet channel

The exact fully developed profile with the computed inlet bulk velocity is

```text
u(y) = 6 Ubulk (y/H) [1 - y/H].
```

This is an asymptotic reference for the developing-flow case, not a claim that
the finite default domain is fully developed. The script also reports the
relative inlet/outlet flow imbalance.

### Flat plate

At several downstream stations the numerical velocity is compared with
`u/Uinf = f'(eta)`, where

```text
f''' + 0.5 f f'' = 0,
f(0) = f'(0) = 0,
f'(infinity) = 1,
eta = y sqrt(Uinf / (nu x)).
```

The validation helper integrates the Blasius ordinary differential equation
with `ode45` using the standard shooting value
`f''(0) = 0.332057336215196`.

### Streamwise-periodic channel

For constant `dp/dx < 0`, no-slip walls at `y = 0` and `y = H`, and
nondimensional viscosity `1/Re`, the analytical solution is

```text
u(y) = -0.5 (dp/dx) Re y (H - y).
```

The default pressure gradient is adjusted so the analytical profile sampled at
the native cell-center ordinates has the requested discrete bulk velocity.
Both the continuum pressure-gradient estimate and the applied value are saved
in the result structure.

## Tests

Run the lightweight shape/finiteness checks from the repository root:

```matlab
addpath('tests')
run_smoke_tests
```

The smoke tests are not a substitute for a grid-convergence study. They catch
array-shape, non-finite-value, helper, and basic execution regressions.

## Repository layout

```text
.
|-- five original case entry points
|-- Compare_Driven_Cavity_Formulations.m
|-- run_all_validations.m
|-- src/
|   |-- solve_driven_cavity.m
|   |-- solve_open_flow.m
|   `-- solve_periodic_channel.m
|-- validation/
|   |-- published/analytical reference data and error metrics
|   `-- plotting functions
`-- tests/
    `-- run_smoke_tests.m
```

## Requirements

- MATLAB R2019b or newer
- No add-on toolboxes are required

## References

1. U. Ghia, K. N. Ghia, and C. T. Shin, “High-Re solutions for
   incompressible flow using the Navier-Stokes equations and a multigrid
   method,” *Journal of Computational Physics*, 48(3), 387-411, 1982.
   [doi:10.1016/0021-9991(82)90058-4](https://doi.org/10.1016/0021-9991(82)90058-4)
2. H. Blasius, “The boundary layers in fluids with little friction,” English
   translation, NACA Technical Memorandum 1256.
   [NASA NTRS record](https://ntrs.nasa.gov/citations/20050028493)
3. NETL MFiX Verification and Validation Manual, “Steady, 2D Poiseuille
   flow.” [FLD01 benchmark](https://mfix.netl.doe.gov/doc/vvuq-manual/main/html/fluid/fld-01.html)
4. S. V. Patankar and D. B. Spalding, “A calculation procedure for heat,
   mass and momentum transfer in three-dimensional parabolic flows,”
   *International Journal of Heat and Mass Transfer*, 15(10), 1787-1806,
   1972. [doi:10.1016/0017-9310(72)90054-3](https://doi.org/10.1016/0017-9310(72)90054-3)

## Scope and limitations

These solvers are intended for education, verification exercises, and method
development. First-order upwind convection is robust but numerically diffusive.
For quantitative studies, perform systematic grid refinement, confirm residual
and global conservation convergence, and document domain-sensitivity checks.
No license file is included; choose an appropriate license before publishing
or redistributing the repository.
