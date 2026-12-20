#!/bin/bash
# Run one of the benchmark problems from the top directory of the repository.
#   ./run_tpv.sh TPV5          one GPU
#   ./run_tpv.sh TPV6 2        two GPUs (one MPI process per GPU)
# It writes the problem name to TPV_Problem.in, creates the folders the code needs
# (./data for the output, ./<problem>_Kernels for the kernel tables) and starts the run.
# Extra options for mpirun can be given in MPIRUN_FLAGS, for example
#   MPIRUN_FLAGS="--bind-to none" ./run_tpv.sh TPV5 2
set -e
PB=${1:?usage: ./run_tpv.sh TPV3|TPV5|TPV6|TPV7|TEST [number of GPUs]}
NP=${2:-1}
EXE=./TBSBIEM-v2.0.0-MPI
[ -f Input_files/$PB.in ] || { echo "Input_files/$PB.in not found"; exit 1; }
[ -x $EXE ] || { echo "$EXE not found: build it first (cd src; make)"; exit 1; }
echo "$PB" > TPV_Problem.in
mkdir -p data ${PB}_Kernels
rm -f status error
mpirun -np $NP $MPIRUN_FLAGS $EXE
echo "--- end of ./status:"; tail -4 status
[ -s error ] && { echo "--- ./error:"; cat error; }
echo "Output in ./data"
