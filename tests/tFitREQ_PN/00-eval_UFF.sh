#!/usr/bin/bash

# general
cw=00-eval_UFF
fcscr=00-eval.py
file_inputs=all_nohalo.xyz
dir_inputs=8-UFF

# model
VDWs=( "LJ12" "LJ8" "LJ9" "Morse") #"Buck"
iVDWs=("1"    "2"   "3"   "4"    ) #"5"   
kMorses="1.5 1.6 1.7 1.8 -1"
iCOUL=1
iHB=0
iEP=0
epairs=0

# parallel
ncpus=${ncpus:-16}

#########################################################################

wd=`pwd`

acquire_lock() { mkdir TODO.lock 2> /dev/null ; }
release_lock() { rmdir TODO.lock 2> /dev/null ; }

### compile Firecore
cd $wd/../FireCore/cpp/Build
make FitREQ_PN_lib || exit 1
cd - 1> /dev/null
export PYTHONPATH=$wd/../FireCore:$PYTHONPATH

mkdir -p $cw
cd $cw

### count runs and make list
nruns=0
ntot=0
rm -fr TODO* CPU.*.pid
for iv in ${!VDWs[@]} ; do
    VDW=${VDWs[$iv]}
    iVDW=${iVDWs[$iv]}
    kMorses_tmp=$kMorses ; if [ $iVDW -lt 4 ] ; then kMorses_tmp=1.8 ; fi
    for kMorse in $kMorses_tmp ; do
	((ntot++))
	dir=$VDW-k$kMorse
        if [ -s $dir/model_energies.dat ] ; then continue ; fi
        ((nruns++))
        echo Building list $nruns $dir
        mkdir -p $dir
	echo "O_1 0 0.01 10.0 0.5 5.0 0.0 0.0 0.0 1.9255 1.0" > $dir/dofSelection.dat
        echo "cd $dir && python $wd/$fcscr --ivdw $iVDW --icoul $iCOUL --ihbond $iHB --epairs $epairs --iepairs $iEP --kmorse $kMorse --dof_selection dofSelection.dat --inputs_dir $wd/../REFERENCE/2-pairs_small_small/$dir_inputs/confs_wb97m --inputs $file_inputs --fetypes $wd/data/ElementTypes.dat --fatypes $wd/data/AtomTypes.dat --out_dir . > eval.log 2>&1 ; status=\$? ; if [ \$status -eq 0 ] ; then rm eval.log ; fi ; exit \$status" >> TODO
    done
done
echo "Number of evaluations to be run: $nruns"

### run
if [ $nruns -gt 0 ] ; then
    # iterate over list
    irun=0
    while [ -s TODO ] ; do
	for (( icpu=1 ; icpu <= ncpus ; icpu++ )) ; do
	    # check if the process is still alive, if yes jump to the next cpu
	    if [ -f CPU.$icpu.pid ] && kill -0 "$(cat CPU.$icpu.pid)" 2> /dev/null ; then continue ; fi
	    # if not (dead/missing), release the computation slot
	    rm -f CPU.$icpu.pid
	    # get specific of the calculation and update list
	    acquire_lock || continue
	    run_line=$(head -1 TODO 2>/dev/null) || { release_lock ; break ; }
	    [ -n "$run_line" ] || { release_lock ; break ; }
	    tail -n +2 TODO > TODO.new && mv TODO.new TODO
	    release_lock
	    # run calculation
	    bash -c "$run_line" &
	    echo $! > CPU.$icpu.pid
	    ((irun++))
	    echo "Running $irun/$nruns"
	done
    done
    # wait to finish all calculations
    for pidfile in CPU.*.pid ; do
	[ -f "$pidfile" ] || continue
	pid=$(cat "$pidfile")
	wait "$pid" 2> /dev/null
	rm -f "$pidfile"
    done
    rm -f TODO
fi
echo "All evaluations done!"

exit
