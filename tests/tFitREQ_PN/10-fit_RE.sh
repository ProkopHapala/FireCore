#!/usr/bin/bash

# general
cw=10-fit_RE
dofscr=10-dofs.sh
fcscr=10-opt.py
file_inputs=all_nohalo.xyz
atomtypesets=("UFF"   "UFFH"   "small"    "medium"    "big"    "full"   )
dirs_inputs=( "8-UFF" "9-UFFH" "10-small" "11-medium" "12-big" "13-full")

# atoms
allatoms=("H_                       N_1 N_2 N_3 N_R O_2 O_3"
	  "H_C1 H_N2 H_N3 H_NR H_O3 N_1 N_2 N_3 N_R O_2 O_3"
	  "H1 H2 H3 H4       H7    N1 N2 N3    N5       O1    O3"
	  "H1 H2 H3 H4 H5    H7 H8 N1 N2 N3    N5 N6    O1 O2 O3"
	  "H1 H2 H3 H4 H5 H6 H7 H8 N1 N2 N3 N4 N5 N6 N7 O1 O2 O3 O4"
	  "H1 H2 H3 H4 H5 H6 H7 H8 N1 N2 N3 N4 N5 N6 N7 O1 O2 O3 O4 O5 O6")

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

source $wd/$dofscr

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
for it in ${!atomtypesets[@]} ; do
    atomtypeset=${atomtypesets[$it]}
    dir_inputs=${dirs_inputs[$it]}
    atoms=${allatoms[$it]}
    for iv in ${!VDWs[@]} ; do
	VDW=${VDWs[$iv]}
	iVDW=${iVDWs[$iv]}
	kMorses_tmp=$kMorses ; if [ $iVDW -lt 4 ] ; then kMorses_tmp=1.8 ; fi
	for kMorse in $kMorses_tmp ; do
	    ((ntot++))
	    dir=$atomtypeset/$VDW-k$kMorse
            if [ -s $dir/final_dofs.dat ] ; then continue ; fi
            ((nruns++))
            echo Building list $nruns $dir
            mkdir -p $dir
            dofSelection $wd/data/AtomTypes.dat > $dir/dofSelection.dat
            echo "cd $dir && python $wd/$fcscr --ivdw $iVDW --icoul $iCOUL --ihbond $iHB --epairs $epairs --iepairs $iEP --kmorse $kMorse --dof_selection dofSelection.dat --inputs_dir $wd/../REFERENCE/2-pairs_small_small/$dir_inputs/confs_wb97m --inputs $file_inputs --fetypes $wd/data/ElementTypes.dat --fatypes $wd/data/AtomTypes.dat --out_dir . > opt.log 2>&1 ; status=\$? ; if [ \$status -eq 0 ] ; then rm opt.log ; fi ; exit \$status" >> TODO
	done
    done
done
echo "Number of fits to be run: $nruns"

### run
if [ $nruns -gt 0 ] ; then
    # iterate over list
    irun=0
    while [ -s TODO ] ; do
	for (( icpu=1 ; icpu <= ncpus ; icpu++ )) ; do
	    # check if the process is still alive, if yes jump to the next cpu
	    if [ -f CPU.$icpu.pid ] && kill -0 "$(cat CPU.$icpu.pid)" 2>/dev/null ; then continue ; fi
	    # if not (dead/missing), release the computation slot
	    rm -f CPU.$icpu.pid
	    # get specific of the calculation and update list
	    acquire_lock || continue
	    run_line=$(head -1 TODO 2>/dev/null) || { release_lock; break; }
	    [ -n "$run_line" ] || { release_lock; break; }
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
	wait "$pid" 2>/dev/null
	rm -f "$pidfile"
    done
    rm -f TODO
fi
echo "All fits done!"

exit
