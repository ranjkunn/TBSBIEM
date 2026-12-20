#!/bin/bash
# Tests for TBSBIEM. Run from the top directory of the repository:
#
#     tests/run_tests.sh            run the tests
#     tests/run_tests.sh --update   run them and store the results as the reference values
#
# Two small problems are solved: TPV5 (one material) and TPV6 (two materials) on a
# 256 x 128 grid. Each takes a few seconds on one GPU. The following are checked:
#   1. the run completes, with an empty ./error file and no NaN in the output;
#   2. TPV5: one pass per time step and a normal traction that stays at its initial value;
#      TPV6: the iteration for the current traction is active and converges in every step;
#   3. TPV5: the two stations placed symmetrically about the hypocentre give the same
#      rupture time and the same slip 0.3 s later (the solution is symmetric until the
#      rupture reaches the stress patches);
#   4. two MPI processes (two GPUs) give output files identical to one process;
#   5. the results agree with the stored reference values in tests/reference.
# Check 4 is made when two GPUs are visible, or when TEST_NP2=1 is set.
# Check 5 is skipped until reference values have been stored with --update.
#
# Environment: MPIRUN_FLAGS (extra options for mpirun), TEST_N1 (grid points in x1, default 256),
#              TEST_NP2 (1 or 0: force or suppress the two-process runs).
# Exit status: 0 if every check passed, 1 otherwise.

TOP=$PWD
EXE=$TOP/TBSBIEM-v2.0.0-MPI
UPDATE=0; [ "$1" = "--update" ] && UPDATE=1
N1=${TEST_N1:-256}; N3=$((N1/2))
WORK=$TOP/tests/work; REF=$TOP/tests/reference
export LC_ALL=C
nfail=0; npass=0; nskip=0
ok ()   { echo "  PASS  $1"; npass=$((npass+1)); }
bad ()  { echo "  FAIL  $1"; nfail=$((nfail+1)); }
skip () { echo "  SKIP  $1"; nskip=$((nskip+1)); }
check () { if eval "$2"; then ok "$1"; else bad "$1"; fi; }

if [ ! -x $EXE ]; then (cd src && make) || { echo "build failed"; exit 1; }; fi
if [ -z "$TEST_NP2" ]; then
  NGPU=$(nvidia-smi -L 2>/dev/null | grep -c GPU); TEST_NP2=0; [ "${NGPU:-0}" -ge 2 ] && TEST_NP2=1
fi

run () {   # run <problem> <processes>: solve in tests/work/<problem>_np<processes>
  R=$WORK/$1_np$2
  rm -rf $R; mkdir -p $R/Input_files $R/data $R/$1_Kernels
  sed 's/\r$//' $TOP/Input_files/$1.in | sed "15s/.*/$N1/; 17s/.*/$N3/; 43s/.*/0/" > $R/Input_files/$1.in
  echo "$1" > $R/TPV_Problem.in
  (cd $R && mpirun -np $2 $MPIRUN_FLAGS $EXE > run.log 2>&1)
}

summary () {   # summary <problem> <run directory>: the numbers compared with the reference
  for f in $2/data/$1_Station*.dat; do
    awk -v s=$(basename $f .dat) '{v=sqrt($3*$3+$6*$6); if(v>pv)pv=v; if(!tr && v>1e-3)tr=$1; fs=$2}
        END{printf "%s final_slip %.6e peak_slip_rate %.6e rupture_time %.6e\n", s, fs, pv, tr}' $f
  done
  awk '$1!="#" && NF>=9 {n++; if($3>=0){r++; st+=$3}; ss+=$4; if($6>mv)mv=$6}
       END{printf "fields ruptured_points %d mean_rupture_time %.6e mean_slip %.6e largest_peak_slip_rate %.6e\n", r, st/r, ss/n, mv}' $2/data/$1_Fields.dat
}

for PB in TPV5 TPV6; do
  echo "=== $PB, $N1 x $N3 grid ==="
  run $PB 1; R1=$WORK/${PB}_np1
  check "run completed"            "grep -q 'Completed' $R1/status 2>/dev/null"
  check "error file empty"         "[ ! -s $R1/error ]"
  check "no NaN in the output"     "! cat $R1/data/${PB}_Station*.dat $R1/data/${PB}_Fields.dat | grep -q -i nan"
  steps=$(grep -E '^ *ntime *:' $R1/data/${PB}_Input.dat | awk '{print $NF}')
  passes=$(grep -A1 'Iteration: total passes' $R1/status | tr -s ' \n' ' ' | awk '{print $4}')
  unconv=$(grep 'reached the pass limit' $R1/status | awk '{print $NF}')
  if [ $PB = TPV5 ]; then
    check "one pass per time step ($passes passes, $steps steps)" "[ \"$passes\" = \"$steps\" ]"
    check "normal traction stays at its initial value" "cat $R1/data/TPV5_Station*.dat | awk '{d=\$10+120; if(d<0)d=-d; if(d>m)m=d} END{exit !(m<1e-9)}'"
    # rupture time, and slip 0.3 s after it, at the two stations at -4.5 km and +4.5 km along strike
    sym () { awk '{v=sqrt($3*$3+$6*$6); if(!tr && v>1e-3)tr=$1; if(tr && !done && $1>=tr+0.3){sl=$2; done=1}} END{printf "%.9e %.9e", tr, sl}' $1; }
    s6=$(sym $R1/data/TPV5_Station06.dat); s12=$(sym $R1/data/TPV5_Station12.dat)
    check "symmetric stations 06 and 12 agree in rupture time and early slip" \
      "echo \"$s6 $s12\" | awk '{a=\$1-\$3; if(a<0)a=-a; b=\$2-\$4; if(b<0)b=-b; exit !(\$1>0 && a<=1e-9 && b<=1e-6*\$2)}'"
  else
    check "iteration active ($passes passes, $steps steps)" "[ \"$passes\" -gt \"$steps\" ]"
    check "iteration converged in every step" "[ \"$unconv\" = \"0\" ]"
  fi
  if [ "$TEST_NP2" = "1" ]; then
    run $PB 2; R2=$WORK/${PB}_np2
    nd=0; for f in $R1/data/${PB}_Station*.dat $R1/data/${PB}_Fields.dat; do cmp -s $f $R2/data/$(basename $f) || nd=$((nd+1)); done
    check "two processes give identical output files" "[ $nd -eq 0 ]"
  else
    skip "two-process run (fewer than two GPUs visible; set TEST_NP2=1 to force)"
  fi
  summary $PB $R1 > $WORK/${PB}_summary.txt
  if [ $UPDATE = 1 ]; then
    mkdir -p $REF; cp $WORK/${PB}_summary.txt $REF/${PB}_${N1}.txt; echo "  reference values stored in tests/reference/${PB}_${N1}.txt"
  elif [ -s $REF/${PB}_${N1}.txt ]; then
    nd=$(paste -d' ' $REF/${PB}_${N1}.txt $WORK/${PB}_summary.txt | awk '{n=NF/2; for(i=1;i<=n;i++) if($i+0==$i){d=$i-$(i+n); if(d<0)d=-d; a=($i<0)?-$i:$i; if(d>1e-4*a+1e-9) b++}} END{print b+0}')
    check "results agree with the reference values (relative tolerance 1e-4)" "[ $nd -eq 0 ]"
  else
    skip "comparison with reference values (none stored for this grid; run with --update)"
  fi
done
echo
echo "$npass passed, $nfail failed, $nskip skipped"
[ $nfail -eq 0 ]
