# 1D linear convection solvers in Fortran

Four small finite-difference solvers for the 1D linear convection equation,

    du/dt + a du/dx = 0,    a = 1

I wrote these in lab work on numerical methods. The problem is deliberately simple: a step is carried from left to right, so the exact answer is known and anything else you see is the scheme's own doing.

## The problem

| Setting | Value |
|---|---|
| Domain | -40 to 40 |
| Initial condition | 0 for x <= 0, 1 for x > 0 |
| Boundaries | u = 0 on the left, u = 1 on the right |
| End time | t = 20, when the exact step sits at x = 20 |

## The schemes

| File | Scheme | Points | CFL | What to expect |
|---|---|---|---|---|
| `src/upwind.f90` | First-order upwind | 1000 | 0.9 | Stays between 0 and 1, slightly smeared step |
| `src/ftcs.f90` | Forward time, central space | 100 | 0.009 | Oscillations. The scheme is unconditionally unstable for pure convection; the small time step only slows the growth |
| `src/lax_friedrichs.f90` | Lax-Friedrichs | 100 | 0.009 | No oscillations, but very diffusive at such a small CFL number |
| `src/leapfrog.f90` | Leapfrog | 100 | 0.009 | Second order, with dispersive oscillations behind the step |

The grids and CFL numbers differ, so these runs show how each scheme behaves. They are not a like-for-like accuracy comparison.

## Build and run

With gfortran:

    gfortran -O2 -fdefault-real-8 -fdefault-double-8 src/upwind.f90 -o upwind
    ./upwind

I originally built them with the Intel compiler:

    ifort -r8 -O2 -fp-model precise src/upwind.f90 -o upwind

Each program writes `initial.dat` and `final.dat` (two columns: x and u) into the current folder, overwriting any that are there. Plot them with whatever you like.

## Notes

The first commit holds the code as it was in the lab. The second fixes the central-difference factor, which multiplied by the grid spacing instead of dividing by it, and the leapfrog start-up and output step.

## Possible next steps

- Run all schemes on the same grid and CFL number, and add error norms
- Read the grid size and CFL number from an input file
- Move the schemes into one program that shares the setup and output
