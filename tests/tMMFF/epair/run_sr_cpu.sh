#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p out_a1

CXX=${CXX:-g++}
FITREQH=${FITREQH:-/home/prokophapala/git/FireCore-fitREQH}

echo "BUILD test_sr_cpu: direct pinned FitREQ_PN.h include from $FITREQH (34bc2664ac547926759403f627cc0b829b711adb)"
echo "CXXFLAGS: -std=c++20 -O2 -w"
"$CXX" -std=c++20 -O2 -w test_sr_cpu.cpp -o out_a1/test_sr_cpu \
    -I"$FITREQH/cpp/common/molecular" -I"$FITREQH/cpp/common/math" -I"$FITREQH/cpp/common/dataStructures" -I"$FITREQH/cpp/common" \
    -I../../../cpp/common/molecular -I../../../cpp/common/math -I../../../cpp/common

echo "RUN test_sr_cpu (full unbuffered stdout; also saved to out_a1/test_sr_cpu.log)"
./out_a1/test_sr_cpu 2>&1 | tee out_a1/test_sr_cpu.log

echo "RUN expected-failure child checks"
expect_fail(){
    name=$1; shift
    set +e
    "$@" > "out_a1/$name.log" 2>&1
    rc=$?
    set -e
    cat "out_a1/$name.log"
    if [ "$rc" -eq 0 ]; then echo "ERROR $name unexpectedly succeeded"; exit 1; fi
    echo "$name expected failure confirmed rc=$rc"
}
expect_fail checkSRparams_rejection ./out_a1/test_sr_cpu --check-params
expect_fail overlap_fail_sr1 ./out_a1/test_sr_cpu --overlap-fail 1
expect_fail overlap_fail_sr5 ./out_a1/test_sr_cpu --overlap-fail 5
expect_fail overlap_fail_sr8 ./out_a1/test_sr_cpu --overlap-fail 8

echo "PLOT sr_shapes.png"
python3 -u - <<'PY'
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

data=np.loadtxt("out_a1/sr_radial_scan.dat")
fig,(axE,axF)=plt.subplots(1,2,figsize=(13,5),sharex=True)
for m in range(1,10):
    d=data[data[:,0]==m]
    r,E,fx=d[:,1],d[:,2],d[:,3]
    line,=axE.plot(r,E,label=f"SR{m}")
    axF.plot(r,fx,color=line.get_color(),lw=1.8,label=f"SR{m} Fx")
    axF.plot(r,np.gradient(E,r),color=line.get_color(),lw=1.0,ls="--",alpha=0.55)
axE.set_xlabel("r [Å]"); axE.set_ylabel("E [eV]"); axE.set_title("SR radial energies")
axF.set_xlabel("r [Å]"); axF.set_ylabel("force on i along +x [eV/Å]"); axF.set_title("Fx solid; numerical dE/dr dashed")
axE.grid(True,alpha=0.3); axF.grid(True,alpha=0.3); axF.legend(ncol=3,fontsize=8)
fig.tight_layout()
fig.savefig("out_a1/sr_shapes.png",dpi=180)
print("WROTE out_a1/sr_shapes.png")
print("REVIEW: out_a1/sr_shapes.png")

bench=np.loadtxt("out_a1/sr_benchmark.dat")
fig,ax=plt.subplots(figsize=(7,4))
ax.bar(bench[:,0].astype(int),bench[:,4],tick_label=[f"SR{m}" for m in bench[:,0].astype(int)],color="tab:blue",alpha=0.8)
ax.set_xlabel("model"); ax.set_ylabel("throughput [million evaluations/s]"); ax.set_title("Single-thread scalar CPU energy+force throughput")
ax.grid(True,axis="y",alpha=0.3)
for x,y in zip(bench[:,0],bench[:,4]): ax.text(x,y,f"{y:.0f}",ha="center",va="bottom",fontsize=8)
fig.tight_layout()
fig.savefig("out_a1/sr_benchmark.png",dpi=180)
print("WROTE out_a1/sr_benchmark.png")
print("REVIEW: out_a1/sr_benchmark.png")
PY

echo "run_sr_cpu.sh RESULT PASS"
echo "ARTIFACTS out_a1/test_sr_cpu.log out_a1/sr_radial_scan.dat out_a1/sr_shapes.png out_a1/sr_benchmark.dat out_a1/sr_benchmark.png out_a1/checkSRparams_rejection.log out_a1/overlap_fail_sr1.log out_a1/overlap_fail_sr5.log out_a1/overlap_fail_sr8.log"
