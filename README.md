# Penning Trap Simulator 

A project exploring how constant electric and magnetic fields can confine charged particles (a Penning trap). 

## What this does (short)
- Simulates charged particles moving under:
  - A static electric potential that confines along one axis.
  - A uniform magnetic field that causes circular motion in the plane.
  - Optional Coulomb interactions between particles.
- Supports single- and multi-particle setups, with two time-stepping methods:
  - Forward Euler (simple baseline)
  - Runge–Kutta 4 (RK4, higher accuracy)
- Can add a time-dependent “drive” to probe resonances and measure how many particles remain trapped.

## Why it’s useful 
Think of particles as “signals” responding to steady constraints and cyclic shocks. The trap acts like a stable baseline; adding a periodic drive reveals resonance bands — analogous to stress-testing systems at different frequencies to see where they destabilize.
It’s also a clean example of building simulators for coupled, interacting agents with force models. The same patterns (state update, modular forces, integrators) show up in physics-informed ML, differentiable simulators, and agent-based modeling.

## What’s included (typical structure)
- Particle class: charge, mass, position, velocity.
- PenningTrap class:
  - Fields: magnetic strength B, electrode potential V0, trap size d.
  - Forces: external E and B, plus optional particle–particle Coulomb.
  - Integrators: Euler and RK4 time-steppers.
  - Utilities: count trapped particles, toggle interactions, random initial conditions.
- Experiments:
  - Single-particle validation vs closed-form reference.
  - Two-particle trajectories with/without interactions.
  - Many-particle resonance scans: fraction of trapped particles vs drive frequency and amplitude.

- 
## Typical workflow
- Define trap parameters (B, V0, d) and particle(s) (charge, mass, initial pos/vel).
- Choose an integrator (Euler for quick checks, RK4 for accuracy) and a time grid.
- Run the simulation; record positions/velocities over time.
- Plot:
  - z(t) for oscillations,
  - xy trajectories (use axis equal),
  - phase-space plots (x–vx, y–vy),
  - fraction of trapped particles vs drive frequency.

## Notes
- For performance in multi-particle runs, compile with optimization flags (e.g., -O2/-O3) if using C++/Armadillo, or vectorize where possible in Python.
- Resonance scans are compute-heavy; start with smaller particle counts to validate, then scale up.
- The simulator is modular: it’s straightforward to add new forces, boundaries, or logging as needed.

## Build and Run
### Running the Executable
From the root directory:
```bash
./src/main
```
### Building with make
To build the project, run `make` in the root folder

```bash
make
```

### Building Without make in the Terminal
#### As a Single Command
```bash
g++ --std=c++17 -Wall -O3 -c src/*.cpp && mv *.o objectFiles && g++ --std=c++17 -Wall -O3 -o src/main objectFiles/*.o && ./src/main
```


#### Each individual Command
1. Compile
```bash
g++ --std=c++17 -Wall -O3 -c src/*.cpp
```
2. Move object files to objectFiles folder
```bash
mv *.o objectFiles
```
3. Link object files and create executable
```bash
g++ --std=c++17 -Wall -O3 -o src/main objectFiles/*.o
```	
4. Run executable
```bash
./src/main
```