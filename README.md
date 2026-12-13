# Hermes

[![Fortran](https://img.shields.io/badge/Fortran-734F96?logo=fortran&logoColor=white)](https://fortran-lang.org/)
[![FPM](https://img.shields.io/badge/FPM-Build-blue)](https://fpm.fortran-lang.org/)
[![Version](https://img.shields.io/badge/version-1.0.0-informational)]()
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
## Overview

Hermes is a numerical orbital dynamics and
interplanetary trajectory design program written
in Fortran, based on the Rich Purnell maneuver
from *The Martian* (2015).

The mission consists of redirecting the Hermes
spacecraft through an Earth gravity assist,
returning to Mars to rescue astronaut Mark Watney,
and subsequently returning to Earth.

The program determines a feasible trajectory
for this mission by combining numerical planetary
ephemerides, Lambert's problem, gravity-assist
maneuvers and differential trajectory correction.

Originally developed in 2022 as part of the
Computational Physics III course at the Federal
University of São João del-Rei (UFSJ), the project
was restructured in 2026 to include planetary
motion, multiple gravity assists and orbital capture.

<p align="center">
    <img src="docs/assets/mission.png" width="90%">
</p>

## Capabilities

- **Orbital dynamics**
  - Newtonian gravitational interactions
  - Restricted four-body dynamics
  - Numerical planetary ephemerides
  - Orbital element determination

- **Numerical methods**
  - Velocity Verlet integration
  - Universal-variable formulation
  - Stumpff functions
  - Newton differential correction
  - Numerical Jacobian

- **Trajectory design**
  - Hohmann transfers
  - Lambert's problem
  - Hyperbolic planetary escape
  - Powered and unpowered gravity assists
  - Patched-conic approximation
  - Parametric trajectory optimization
  - Orbital capture and circularization

- **Mission analysis**
  - Planetary encounter geometry
  - Maneuver delta-v budget
  - Heliocentric orbital energy
  - Phase-space analysis
  - Temporal convergence
  - Trajectory visualization and animation

## Mission

The reference mission comprises three interplanetary
transfers, two planetary flybys and a final orbital
capture.

```mermaid
flowchart LR
    A["Mars departure"]
    B["Earth flyby"]
    C["Mars flyby"]
    D["Earth capture"]

    A -->|193.40 days| B
    B -->|555.53 days| C
    C -->|122.19 days| D
```

### Reference trajectory

| Event | Mission day | Altitude [km] |
|---|---:|---:|
| Mars departure | 0.000 | 250.000 |
| Earth gravity assist | 193.398 | 42,473.036 |
| Mars gravity assist | 748.926 | 3,614.934 |
| Earth orbital capture | 871.113 | 300.000 |

### Gravity assists

| Parameter | Earth | Mars |
|---|---:|---:|
| Impact parameter [km] | 53,554.926 | 7,385.797 |
| Turning angle [deg] | 10.53532 | 6.07223 |
| Incoming excess velocity [km/s] | 8.98445 | 10.45612 |
| Outgoing excess velocity [km/s] | 8.98528 | 10.45621 |
| Periapsis maneuver [m/s] | 0.75291 | 0.08584 |

### Propulsive budget

| Maneuver | Delta-v [m/s] |
|---|---:|
| Mars departure | 6,055.601 |
| Trajectory corrections | 44.230 |
| Earth flyby | 0.753 |
| Mars flyby | 0.086 |
| Earth capture | 4,662.815 |
| **Total** | **10,763.484** |

### Final orbit

| Parameter | Value |
|---|---:|
| Minimum altitude [km] | 300.000 |
| Maximum altitude [km] | 300.034 |
| Final eccentricity | 3.299 × 10⁻⁷ |
| Orbital periods simulated | 5 |

## Numerical formulation

The planetary system consists of the Sun, Earth
and Mars. The spacecraft is treated as a test
particle subjected to the gravitational field
of these bodies.

$$
\ddot{\mathbf{r}}_H =
G\sum_{j=1}^{3}
m_j
\frac{\mathbf{r}_j-\mathbf{r}_H}
{\|\mathbf{r}_j-\mathbf{r}_H\|^3}
$$

The equations of motion are integrated using the
Velocity Verlet algorithm:

$$
\mathbf{r}_{n+1} =
\mathbf{r}_n+\mathbf{v}_n\Delta t+
\frac{1}{2}\mathbf{a}_n\Delta t^2
$$

$$
\mathbf{v}_{n+1} =
\mathbf{v}_n+
\frac{1}{2}
(\mathbf{a}_n+\mathbf{a}_{n+1})\Delta t
$$

The preliminary trajectory is obtained by solving
Lambert's problem for each interplanetary transfer.

The mission planner searches for feasible transfer
durations by minimizing the preliminary impulsive
maneuver cost:

$$
J =
\Delta v_{\mathrm{departure}}+
\Delta v_{\mathrm{Earth}}+
\Delta v_{\mathrm{Mars}}+
\Delta v_{\mathrm{capture}}
$$

A differential correction procedure is subsequently
applied to the integrated trajectory:

$$
\Delta\mathbf{v}_0 =
-\left(
\frac{\partial\mathbf{r}_f}
{\partial\mathbf{v}_0}
\right)^{-1}
(\mathbf{r}_f-\mathbf{r}_{\mathrm{target}})
$$

The resulting trajectory maintains position
continuity throughout the mission. Velocity
discontinuities correspond to explicitly
accounted impulsive maneuvers.

## Results

<p align="center">
    <img src="docs/assets/mission_diagnostics.png"
         width="95%">
</p>

The diagnostic routines evaluate spacecraft
velocity, planetary distances, specific
heliocentric energy, phase-space trajectories
and post-capture orbital behavior.

The scientific calculations are implemented in
Fortran. Python is used for visualization.

## Verification

The numerical methods are tested against
analytical solutions of isolated two-body
problems.

| Test | Result |
|---|:---:|
| Hohmann transfer | Pass |
| Mars hyperbolic escape | Pass |
| Earth gravity assist | Pass |
| Hyperbolic trajectory convergence | Pass |
| Circular orbit convergence | Pass |

### Temporal convergence

Position error obtained by successively reducing
the integration time step while maintaining fixed
initial conditions.

| Test | Coarse [m] | Medium [m] | Fine [m] |
|---|---:|---:|---:|
| Earth flyby | 12.429 | 3.107 | 0.777 |
| Mars flyby | 37.022 | 9.255 | 2.314 |
| Circular orbit | 1870.630 | 467.675 | 116.920 |

The observed convergence order is approximately
two for all three cases, consistent with the
Velocity Verlet formulation.

### Mission sensitivity

| Parameter | Coarse | Reference | Fine |
|---|---:|---:|---:|
| Cruise step [s] | 1800 | 900 | 450 |
| Encounter step [s] | 10 | 5 | 2.5 |
| Orbital step [s] | 5 | 2.5 | 1.25 |
| Total delta-v [m/s] | 10763.765 | 10763.484 | 10763.413 |

Trajectory corrections are recomputed for each
resolution. These results characterize mission
sensitivity to temporal discretization.

## Repository structure

```text
Hermes/
├── app/
│   └── main.f90
├── src/
│   ├── constants.f90
│   ├── bodies.f90
│   ├── gravity.f90
│   ├── integrators.f90
│   ├── initial_conditions.f90
│   ├── orbital_mechanics.f90
│   ├── ephemerides.f90
│   ├── propulsion.f90
│   ├── departure.f90
│   ├── flyby.f90
│   ├── trajectory_design.f90
│   ├── mission.f90
│   ├── simulation.f90
│   ├── diagnostics.f90
│   └── io.f90
├── input/
│   ├── bodies.dat
│   └── mission.nml
├── scripts/
│   └── plot_results.py
├── test/
│   ├── hohmann.f90
│   ├── mars_escape.f90
│   ├── earth_flyby.f90
│   └── validation.f90
├── docs/
│   └── assets/
├── output/
├── hermes_original.f90
├── fpm.toml
└── README.md
```

## Building and running

### Requirements

- GNU Fortran
- Fortran Package Manager (FPM)
- Python 3
- NumPy
- Matplotlib

### Installation

```bash
git clone https://github.com/gustavogasparalves/Hermes.git
cd Hermes
python -m pip install numpy matplotlib
```

### Build

```bash
fpm build --profile release
```

### Run

Windows:

```powershell
mkdir output -Force
fpm run --profile release
```

Linux:

```bash
mkdir -p output
fpm run --profile release
```

### Visualization

```bash
python scripts/plot_results.py
```

### Tests

```bash
fpm test --profile release
```

## Input parameters

Planetary properties and initial conditions are
defined in `input/bodies.dat`.

Mission settings are defined in `input/mission.nml`.

```fortran
&mission_settings

    tmin_days = 80
    tmax_days = 620
    grid_days = 20

    earth_alt_km = 300
    mars_alt_km = 250

    ephemeris_step = 3600
    cruise_step = 900
    local_step = 5
    orbit_step = 2.5

    final_orbits = 5

/
```

All internal calculations use SI units and
double-precision arithmetic.

## Output

| File | Description |
|---|---|
| `mission.csv` | Integrated spacecraft and planetary states |
| `mission_diagnostics.csv` | Orbital diagnostics |
| `mission.png` | Trajectory and planetary encounters |
| `mission_diagnostics.png` | Scientific plots |

## Current limitations

- Coplanar planetary motion.
- Idealized initial planetary conditions.
- Point-mass gravitational model.
- Impulsive propulsion.
- Constant spacecraft mass.
- No explicit rendezvous with the Mars ascent vehicle.
- No continuous low-thrust propulsion model.

The reference trajectory is an independent
numerical solution inspired by the Rich Purnell
maneuver, rather than an exact reconstruction
of the mission depicted in the film.

## Development

- [x] Planetary ephemerides
- [x] Lambert solver
- [x] Multiple gravity-assist trajectory
- [x] Differential trajectory correction
- [x] Earth orbital capture
- [x] Numerical verification
- [ ] Three-dimensional dynamics
- [ ] JPL ephemerides
- [ ] Continuous low-thrust propulsion
- [ ] VASIMR engine model
- [ ] Variable spacecraft mass
- [ ] Spacecraft rendezvous
- [ ] Advanced trajectory optimization

## References

- Burke, L. M. (2015). An Examination of
  "The Martian" Trajectory.
  NASA Glenn Research Center.
  [NASA Technical Reports Server](https://ntrs.nasa.gov/citations/20150019662)

- Curtis, H. D. Orbital Mechanics for
  Engineering Students. Elsevier.

- Vallado, D. A. Fundamentals of Astrodynamics
  and Applications. Microcosm Press.

- Bate, R. R., Mueller, D. D., White, J. E.
  Fundamentals of Astrodynamics.

- Hairer, E., Lubich, C., Wanner, G.
  Geometric Numerical Integration. Springer.

- Weir, A. (2014). The Martian.

- Scott, R. (2015). The Martian.
  20th Century Fox.

## Author

**Gustavo Gaspar Alves**

Federal University of São João del-Rei (UFSJ), Brazil.

[GitHub](https://github.com/gustavogasparalves)
## License

Distributed under the MIT License.
See [LICENSE](LICENSE) for details.

Copyright © 2026 Gustavo Gaspar Alves.
