#!/usr/bin/bash

# general
cw=20-fit_RH
dofscr=20-dofs.sh
fcscr=10-opt.py
file_inputs=all_nohalo.xyz
atomtypesets=("small"    "medium"    "big"    "full"   )
dirs_inputs=( "10-small" "11-medium" "12-big" "13-full")
#atomtypesets=("small")
#dirs_inputs=( "10-small")

# atoms
allatoms=("H1 H2 H3 H4       H7    N1 N2 N3    N5       O1    O3"
	  "H1 H2 H3 H4 H5    H7 H8 N1 N2 N3    N5 N6    O1 O2 O3"
	  "H1 H2 H3 H4 H5 H6 H7 H8 N1 N2 N3 N4 N5 N6 N7 O1 O2 O3 O4"
	  "H1 H2 H3 H4 H5 H6 H7 H8 N1 N2 N3 N4 N5 N6 N7 O1 O2 O3 O4 O5 O6")
#allatoms=("H1 H2 H3 H4       H7    N1 N2 N3    N5       O1    O3")

# model
#VDWs=( "LJ12" "LJ8" "LJ9" "Morse") #"Buck" 
#iVDWs=("1"    "2"   "3"   "4"    ) #"5"   
VDWs=( "Morse")
iVDWs=("4"    )
iCOUL=1
HBs=( "H1" "H2" "nil")
iHBs=("1"  "2"  "0"  )
#HBs=( "H1" "nil")
#iHBs=("1"  "0"  )
EPs=( "SR1" "SR2" "SR3" "nil")
iEPs=("1"   "2"   "3"   "0"  )
#EPs=( "SR1" "nil")
#iEPs=("1"   "0"  )
#Lepairs="0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0 1.1 1.2 1.3 1.4 1.5 1.6 1.7 1.8"
Lepairs="0.8 0.9 1.0 1.1 1.2 1.3 1.4 1.5"
#Lepairs="1.2"
#kMorses="1.5 1.6 1.7 1.8 -1"
kMorses="1.5 1.6 1.7 1.8"
#kMorses="1.6"
SRcuts="3 4 5 6 7"
#SRcuts="3"
epairsites="dummy epair"
#epairsites="dummy"

# starting values
#Hstarts_new="0.1 1.0 4.0"
#R0starts_new="0.5 1.0 1.5 2.0"
Hstarts_new="0.1 4.0"
R0starts_new="0.5 2.0"

# parallel
ncpus=16

# cleanup ADJUST IT!
#as="small medium big full" ; vs="LJ12 LJ8 LJ9 Morse" ; ks="1.5 1.6 1.7 1.8 -1" ; hs="H1 H2 nil" ; fs="dofSelection.dat model_energies.dat penalty.dat" ; for f in $fs ; do for a in $as ; do for v in $vs ; do for k in $ks ; do for h in $hs ; do echo 20-fit_RH/$a/$v-k$k-$h $f ; ssh luna-storage "rm /home/nicolpao/work/HBOND/FIT/20-fit_RH/$a/$v-k$k-$h/*/*/$f" ; done ; done ; done ; done ; done
#########################################################################

wd=`pwd`

acquire_lock() { mkdir TODO.lock 2> /dev/null ; }
release_lock() { rmdir TODO.lock 2> /dev/null ; }

source $wd/$dofscr || exit 1

### compile Firecore
cd ../FireCore/cpp/Build || exit 1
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
            for ih in ${!HBs[@]} ; do
		HB=${HBs[$ih]}
		iHB=${iHBs[$ih]}
		for ie in ${!EPs[@]} ; do
                    EP=${EPs[$ie]}
                    iEP=${iEPs[$ie]}
                    if [[ $iHB -eq 0 && $iEP -eq 0 ]] ; then continue ; fi 
                    epairs=0 ; if [ $iEP -gt 0 ] ; then epairs=1 ; fi
                    epairsites_tmp=$epairsites ; if [ $iEP -eq 0 ] ; then epairsites_tmp="none" ; fi
                    Lepairs_tmp=$Lepairs ; if [ $iEP -eq 0 ] ; then Lepairs_tmp=1.0 ; fi
                    SRcuts_tmp=$SRcuts ; if [ $iEP -eq 0 ] ; then SRcuts_tmp=3 ; fi
                    for epairsite in $epairsites_tmp ; do
                        for SRcut in $SRcuts_tmp ; do
			    for Lepair in $Lepairs_tmp ; do
				for Hstart_new in $Hstarts_new ; do
				    R0starts_new_tmp=$R0starts_new ; if [ $iEP -eq 0 ] ; then R0starts_new_tmp=0.5 ; fi
                                    for R0start_new in $R0starts_new_tmp ; do
					((ntot++))
					dir=$atomtypeset/$VDW-k$kMorse-$HB/$EP-$epairsite-SRcut$SRcut-LEp$Lepair/Hstart$Hstart_new-R0start$R0start_new
if [ ! -s $dir/dofSelection.dat ] ; then mkdir -p $dir || exit ; dofSelection > $dir/dofSelection.dat || exit 1 ; fi
					if [ -s $dir/final_dofs.dat ] ; then continue ; fi
					((nruns++))
					echo Building list $nruns $dir
					mkdir -p $dir || exit 1
					dofSelection > $dir/dofSelection.dat || exit 1
					echo "cd $dir && python $wd/$fcscr --ivdw $iVDW --icoul $iCOUL --ihbond $iHB --epairs $epairs --iepairs $iEP --lepairs $Lepair --kmorse $kMorse --srcut $SRcut --dof_selection dofSelection.dat --inputs_dir $wd/../REFERENCE/2-pairs_small_small/$dir_inputs/confs_wb97m --inputs $file_inputs --fetypes $wd/data/ElementTypes.dat --fatypes $wd/data/AtomTypes.dat --out_dir . > opt.log 2>&1 ; status=\$? ; if [ \$status -eq 0 ] && [ -s final_dofs.dat ] ; then rm opt.log ; fi ; exit \$status" >> TODO
				    done
				done
			    done
			done
		    done
		done
	    done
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
