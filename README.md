# 1D linear convection solvers in Fortran, serial and MPI

Finite-difference solvers for the 1D linear convection equation,

    du/dt + a du/dx = 0

I wrote these for the Numerical Methods for PDEs and HPC module of my MSc in CFD (2022). The problem is deliberately simple: a step is carried from left to right, so the exact answer is known and anything else you see is the scheme's own doing.

## What's here

| File | Scheme | What to expect |
|---|---|---|
| `src/serial/upwind.f90` | First-order upwind | Bounded, smeared step |
| `src/serial/ftcs.f90` | Forward time, central space | Oscillations: unconditionally unstable for pure convection |
| `src/serial/lax_friedrichs.f90` | Lax-Friedrichs | Bounded but very diffusive |
| `src/serial/lax_wendroff.f90` | Lax-Wendroff | Second order, with dispersive oscillations |
| `src/serial/maccormack.f90` | MacCormack predictor-corrector | Second order, with dispersive oscillations |
| `src/serial/leapfrog.f90` | Leapfrog (from lab work) | Second order, with dispersive oscillations |
| `src/parallel/ftcs_mpi.f90` | FTCS with MPI | Domain decomposition version of FTCS |

## Settings

| | Five coursework schemes | Leapfrog | MPI FTCS |
|---|---|---|---|
| Wave speed a | 1.5 | 1 | 1.5 |
| Grid points | 100 | 100 | 16,000 |
| CFL | 0.09 | 0.009 | 0.09 |
| End time | 5 | 20 | 10 |

All use the domain -40 to 40, with u = 0 on the left, u = 1 on the right and a step at x = 0. Edit the values at the top of a file to change them.

## The MPI version

The grid is split into equal blocks, one per process. At each time step neighbouring processes swap one ghost cell with `MPI_SENDRECV`, and `MPI_GATHER` collects the solution on rank 0 at the end. `MPI_WTIME` times the communication and computation separately.

I ran it on 2 to 64 processes. At 16,000 points, communication took a large share of the run time: each process had little work to do between exchanges.

Use a process count that divides 16,000 exactly, otherwise the leftover points are not gathered. Remember that FTCS itself is unstable, so this is a study of the parallel method, not a solution to trust.

## Build and run

Serial, with gfortran:

    gfortran -O2 src/serial/upwind.f90 -o upwind
    ./upwind

MPI:

    mpif90 -O2 src/parallel/ftcs_mpi.f90 -o ftcs_mpi
    mpirun -np 4 ./ftcs_mpi

The programs write `.dat` files (x and u, plus `Time.dat` for the MPI timings) into the current folder. Each run overwrites them.

## Possible next steps

- Apply the same decomposition to the stable schemes
- Use non-blocking communication and overlap it with computation
- Read the grid size and CFL number from an input file
