# TBSBIEM

TBSBIEM is an open-source Fortran code for the simulation of spontaneous 3D dynamic rupture on a
planar interface between two elastic half-spaces, which may be of the same or of different
materials. It uses a traction-based spectral boundary integral equation method
([Gupta and Ranjith, 2024](https://doi.org/10.1002/nag.3632)).

Authors: Yenike Sharath Chandra Mouli, Avinash Gupta and Ranjith Kunnath.

**Documentation:** https://ranjkunn.github.io/TBSBIEM/

## What the code does

- Linear slip-weakening friction on a planar fault, with the fault plane replicated periodically.
- The time convolution, which dominates the cost, runs on NVIDIA GPUs with OpenACC.
- The Fourier modes are divided among MPI processes, one per GPU, so that the traction history
  can be spread over several GPUs.
- Input files are provided for the SCEC-USGS benchmark problems TPV3, TPV5, TPV6 and TPV7.

## Requirements

- NVIDIA GPU(s)
- NVIDIA HPC SDK (`nvfortran`, with the MPI library and cuFFT that come with it).
  The present version was tested with 25.11; earlier versions were built with 24.5.
- `make`

Installing the HPC SDK is described in the documentation under *Installation of dependencies*.
On a cluster it is usually a module, for example `module load nvhpc/25.11`.

## Build

```
git clone https://github.com/ranjkunn/TBSBIEM.git
cd TBSBIEM/src
make
cd ..
```

This produces the executable `TBSBIEM-v2.0.0-MPI` in the top directory. cuFFT is linked through
the compiler option `-cudalib=cufft`, so no library path has to be set.

## Run a benchmark

```
./run_tpv.sh TPV5        # one GPU
./run_tpv.sh TPV6 2      # two GPUs, one MPI process per GPU
```

`run_tpv.sh` writes the problem name to `TPV_Problem.in`, creates the folders the code needs
(`./data` for the output and `./<problem>_Kernels` for the kernel tables) and starts the run.
Progress and timings are written to `./status`, messages to `./error`.

The input files are in `Input_files/`. The lines most often changed are:

| Line | Quantity |
| --- | --- |
| 15 | `nele1`, number of grid points along strike |
| 17 | `nele3`, number of grid points along dip (doubled by the code for the problems with a mirror plane, so `nele3 = nele1/2`) |
| 37 | Courant parameter |
| 43 | 0: compute the kernel tables in this run (a few seconds); 1: read tables written by an earlier run with the same grid and time step |

The memory needed on the GPUs for the traction history is `24 * N1 * N3 * Nt` bytes, where
`N1 x N3` is the grid of the computation and `Nt` the number of time steps. As a guide, TPV5 at
a grid spacing of 100 m (`nele1 = 768`) needs 17 GB and takes about a minute on one A100 GPU;
at 50 m it needs 136 GB and two 80 GB GPUs.

## Output

| File | Content |
| --- | --- |
| `data/<problem>_StationNN.dat` | time, then slip, slip rate and traction for components 1, 3 and 2, at each station, every time step |
| `data/<problem>_Fields.dat` | over the part of the fault that can slip: rupture time, final slip, peak slip rate, final tractions |
| `data/<problem>_Input.dat` | echo of the input |
| `status` | progress, number of passes of the iteration, wall-clock time by section |

`Post_Processing/` has scripts that plot these against the reference data provided there.

## Options (environment variables)

| Variable | Effect |
| --- | --- |
| `OMP_NUM_THREADS` | threads for the loops on the host and for the kernel tables |
| `TBSBIEM_ITER_TOL` | tolerance of the iteration for the current traction, relative to the initial normal traction (default 1.0e-3) |
| `TBSBIEM_NEAREST=1` | take the nearest entry of the kernel tables instead of interpolating |
| `TBSBIEM_FULL_SPECTRUM=1` | store and convolve the full spectrum instead of half of it |
| `TBSBIEM_SNAPSHOTS=1` | also write snapshots of the fields at regular intervals |

## Tests

```
tests/run_tests.sh
```

solves TPV5 and TPV6 on a small grid and checks the results; see the header of that file. It
takes under a minute on one GPU. With two GPUs it also checks that one and two processes give
identical output.

## Contributing, licence, citation

See `CONTRIBUTING.md` for how to report a problem or propose a change. The code is distributed
under the MIT licence (`LICENSE.txt`). If you use it, please cite the papers listed in the
documentation under *Citing*.
