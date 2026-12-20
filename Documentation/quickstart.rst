Quickstart
#############

TBSBIEM is written in Fortran and runs on NVIDIA GPUs. It needs the NVIDIA HPC SDK (``nvfortran``, with the MPI library and cuFFT that come with it) and ``make``. If these are not available on your system, see :doc:`installation`.

Get the code
***************
::

  git clone https://github.com/ranjkunn/TBSBIEM.git
  cd TBSBIEM

The directories are:

- ``src``: the source files and the makefile
- ``Input_files``: input files of the benchmark problems TPV3, TPV5, TPV6 and TPV7, and of a test problem
- ``tests``: a script that checks an installation
- ``Post_Processing``: reference data and plotting scripts
- ``Documentation``: the source of this documentation

Build
*******
::

  cd src
  make
  cd ..

This produces the executable ``TBSBIEM-v2.0.0-MPI`` in the top directory. cuFFT is linked through the compiler option ``-cudalib=cufft``, so that no library path has to be set.

Check the installation
*************************
::

  tests/run_tests.sh

solves TPV5 and TPV6 on a small grid, which takes under a minute on one GPU, and reports each check as PASS or FAIL. With two GPUs it also checks that one and two MPI processes give identical output.

Run a benchmark
******************
::

  ./run_tpv.sh TPV5        # one GPU
  ./run_tpv.sh TPV6 2      # two GPUs, one MPI process per GPU

The script writes the problem name to the file ``TPV_Problem.in``, creates the folders the code needs (``./data`` for the output and ``./<problem>_Kernels`` for the kernel tables) and starts the run. Progress and timings are written to ``./status`` and messages to ``./error``; the results are in ``./data``. See :doc:`Code_Usage` for the input file and the output files, and for plotting the results.

On a cluster, put the same command in a job script. For example, with Slurm, for two GPUs on one node::

  #!/bin/bash
  #SBATCH -N 1
  #SBATCH --ntasks-per-node=2
  #SBATCH --cpus-per-task=8
  #SBATCH --gres=gpu:2
  module load nvhpc/25.11
  export OMP_NUM_THREADS=16
  MPIRUN_FLAGS="--bind-to none" ./run_tpv.sh TPV6 2

Building the docs
************************
Before building the documentation locally, you need to have Python, Sphinx, and the sphinx_rtd_theme package installed on your system. Follow the commands given below to satisfy the prerequisites::

   python -m pip install --upgrade pip
   pip install sphinx sphinx_rtd_theme

To build the documentation locally, follow the commands below from the TBSBIEM folder::

   cd Documentation
   make html
   
The documentation will be built in the _build/html directory.

