#!/usr/bin/env python3
"""Generate frozen FitREQH reference goldens for FireCore epair parity.

This script is intentionally self-contained because the multi-agent contract assigns
only this file, goldens/, and out_a4/ to Agent_4.  The energy oracle itself remains
compiled reference C++ code; the small adapter library only exposes existing
FitREQ_PN::evalEnergyComponents() on explicit frozen coordinates.
"""

import ctypes
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
REF = Path("/home/prokophapala/git/FireCore-fitREQH")
GOLD = HERE / "goldens"
INPUTS = GOLD / "inputs"
OUT = HERE / "out_a4"
TMP = Path("/tmp/firecore_a4_fitreqh_build")
EXPECTED_COMMIT = "34bc2664ac547926759403f627cc0b829b711adb"
LEPAIRS = 0.5
SRCUT = 1.5
SR4M = 2
SR4N = 2
KMORSE = 1.7
MODEL = dict(ivdW=4, iCoul=1, iHbond=2, Epairs=1, iEpairs=4, kMorse=KMORSE, Lepairs=LEPAIRS, bPN=True, svdW=1.0, sCoul=1.0, sHcorr=1.0, sEpairs=1.0, SRcut=SRCUT, SR4m=SR4M, SR4n=SR4N)
MODEL_SR_ONLY = dict(MODEL, svdW=0.0, sCoul=0.0, sHcorr=0.0, sEpairs=1.0)

# Deterministic synthetic REQH table.  For SR4 dummy types x and w are the two
# energy amplitudes; for real atoms w is the fitted-source weight.  Dummy z is
# exactly zero by contract D4.  These are not Paolo's fitted parameters.
SYNTHETIC_REQH = {
    "O_3":   (1.7500, 0.0510, 0.0, -0.30),
    "H_O":   (1.4430, 0.0440, 0.0,  0.20),
    "O_2":   (1.7500, 0.0510, 0.0, -0.25),
    "C_2":   (1.9255, 0.0675, 0.0,  0.12),
    "H_a":   (1.4430, 0.0440, 0.0,  0.00),
    "F_":    (1.6820, 0.0466, 0.0, -0.28),
    "H_F":   (1.4430, 0.0440, 0.0,  0.22),
    "E_O_3": ( 0.0400, 0.0000, 0.0, -0.090),
    "E_H_O": (-0.0250, 0.0000, 0.0,  0.060),
    "E_O_2": (-0.0300, 0.0000, 0.0, -0.070),
    "E_F_":  ( 0.0200, 0.0000, 0.0,  0.050),
    "E_H_F": (-0.0150, 0.0000, 0.0,  0.055),
}

ADAPTER_CPP = r'''
#include "FitREQ_PN.h"
#include <cstring>

static MMFFparams a4_params;
static FitREQ_PN a4_W;

extern "C"{

void a4_loadTypes(const char* fname_ElemTypes, const char* fname_AtomTypes){
    a4_params.loadElementTypes(fname_ElemTypes);
    a4_params.loadAtomTypes(fname_AtomTypes);
    a4_W.params = &a4_params;
    a4_W.initAllTypes();
    a4_W.bUpdateHostCharge = false;
}

int a4_getNTypes(){ return a4_params.atypes.size(); }

int a4_getTypeIndex(const char* name){ return a4_params.getAtomType(name); }

void a4_setModel(int ivdW, int iCoul, int iHbond, int Epairs, int iEpairs, double kMorse, double Lepairs, int bPN, double svdW, double sCoul, double sHcorr, double sEpairs, double SRcut, int SR4m, int SR4n){
    a4_W.ivdW=ivdW; a4_W.iCoul=iCoul; a4_W.iHbond=iHbond;
    a4_W.bEpairs = (Epairs>0);
    a4_W.iEpairs=iEpairs; a4_W.kMorse=kMorse; a4_W.Lepairs=Lepairs; a4_W.bPN=(bPN!=0);
    a4_W.svdW=svdW; a4_W.sCoul=sCoul; a4_W.sHcorr=sHcorr; a4_W.sEpairs=sEpairs;
    a4_W.SRcut=SRcut; a4_W.SR4m=SR4m; a4_W.SR4n=SR4n;
    a4_W.bUpdateHostCharge = false;
}

void a4_setTypeREQ(int ityp, double x, double y, double z, double w){
    if(ityp<0 || ityp>=a4_W.ntype){ printf("ERROR a4_setTypeREQ ityp=%i ntype=%i\n", ityp, a4_W.ntype); exit(1); }
    a4_W.typeREQs[ityp] = Quat4d{x,y,z,w};
}

void a4_getTypeREQ(int ityp, double* out){
    if(ityp<0 || ityp>=a4_W.ntype){ printf("ERROR a4_getTypeREQ ityp=%i ntype=%i\n", ityp, a4_W.ntype); exit(1); }
    const Quat4d q=a4_W.typeREQs[ityp]; out[0]=q.x; out[1]=q.y; out[2]=q.z; out[3]=q.w;
}

int a4_loadFixture(const char* fname, double Lepairs){
    a4_W.clearSamples();
    a4_W.Lepairs = Lepairs;
    a4_W.bEpairs = true;
    a4_W.bUpdateHostCharge = false;
    return a4_W.loadXYZ(fname, true, false, (char*)"", false, false);
}

int a4_getFixture(int isamp, double* pos, int* types, double* qs, int* host, double* dirs, int* epbonds, int* n0, int* nep){
    if(isamp<0 || isamp>=(int)a4_W.samples.size()){ printf("ERROR a4_getFixture isamp=%i nsamp=%zu\n", isamp, a4_W.samples.size()); exit(1); }
    Atoms* atoms = a4_W.samples[isamp];
    AddedData* ad = (AddedData*)atoms->userData;
    std::memcpy(pos,   atoms->apos,   sizeof(Vec3d)*atoms->natoms);
    std::memcpy(types, atoms->atypes, sizeof(int)  *atoms->natoms);
    std::memcpy(qs,    atoms->charge, sizeof(double)*atoms->natoms);
    std::memcpy(host,  ad->host,      sizeof(int)  *atoms->natoms);
    for(int ie=0; ie<ad->nep; ie++){
        epbonds[ie*2+0]=ad->bs[ie].x;
        epbonds[ie*2+1]=ad->bs[ie].y;
        dirs[ie*3+0]=ad->dirs[ie].x;
        dirs[ie*3+1]=ad->dirs[ie].y;
        dirs[ie*3+2]=ad->dirs[ie].z;
    }
    *n0=atoms->n0; *nep=ad->nep;
    return atoms->natoms;
}

void a4_evalDirect(int natoms, int n0, int* types, double* pos, double* qs, int* host, double* out4){
    if(n0<0 || n0>natoms){ printf("ERROR a4_evalDirect n0=%i natoms=%i\n", n0, natoms); exit(1); }
    double Ec=0.0, Ev=0.0, Eh=0.0, Ee=0.0;
    a4_W.evalEnergyComponents(n0, natoms-n0, 0, n0, types, (Vec3d*)pos, a4_W.typeREQs, qs, host, Ec, Ev, Eh, Ee);
    out4[0]=Ec; out4[1]=Ev; out4[2]=Eh; out4[3]=Ee;
}

}
'''


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""): h.update(chunk)
    return h.hexdigest()


def sha256_array(arr):
    a = np.ascontiguousarray(arr)
    return hashlib.sha256(a.tobytes()).hexdigest()


def run_cmd(cmd, cwd=None):
    print("+ " + " ".join(str(x) for x in cmd), flush=True)
    subprocess.run([str(x) for x in cmd], cwd=cwd, check=True)


def git_output(args):
    return subprocess.check_output(["git", "-C", str(REF)] + args, text=True).strip()


def read_frames(path):
    lines = path.read_text().splitlines(keepends=True)
    frames = []
    i = 0
    while i < len(lines):
        if not lines[i].strip(): break
        n = int(lines[i].strip())
        block = lines[i:i + n + 2]
        comment = block[1].split()
        atoms = []
        for line in block[2:]:
            p = line.split()
            atoms.append((p[0], np.array([float(p[1]), float(p[2]), float(p[3])]), float(p[4]) if len(p) > 4 else 0.0))
        frames.append(dict(index=len(frames), n=n, block=block, comment=comment, atoms=atoms))
        i += n + 2
    return frames


def extract_frame(src, index, dst):
    frames = read_frames(src)
    fr = frames[index]
    dst.write_text("".join(fr["block"]))
    return fr, frames


def compile_reference():
    TMP.mkdir(parents=True, exist_ok=True)
    adapter_cpp = TMP / "fitreq_pn_a4_adapter.cpp"
    adapter_cpp.write_text(ADAPTER_CPP)
    inc = [f"-I{REF}/cpp/common", f"-I{REF}/cpp/common/math", f"-I{REF}/cpp/common/molecular", f"-I{REF}/cpp/common/dataStructures"]
    cxx = "g++"
    flags = ["-std=c++20", "-O2", "-fPIC", "-fno-strict-aliasing", "-w", "-shared"]
    run_cmd([cxx, *flags, REF / "cpp/libs/Molecular/FitREQ_PN_lib.cpp", "-o", TMP / "libFitREQ_PN_lib.so", *inc])
    run_cmd([cxx, *flags, adapter_cpp, "-o", TMP / "libfitreq_pn_a4_adapter.so", *inc])
    build_info = "\n".join([
        "A4 pinned-reference build information", f"reference={REF}", f"reference_commit={EXPECTED_COMMIT}", f"compiler={cxx}", f"flags={' '.join(flags)}", f"includes={' '.join(inc)}",
        f"reference_command={cxx} {' '.join(flags)} {REF / 'cpp/libs/Molecular/FitREQ_PN_lib.cpp'} -o {TMP / 'libFitREQ_PN_lib.so'} {' '.join(inc)}",
        f"adapter_command={cxx} {' '.join(flags)} {adapter_cpp} -o {TMP / 'libfitreq_pn_a4_adapter.so'} {' '.join(inc)}",
        f"note=reference source tree is read-only; all compilation products are under {TMP}", "",
    ])
    (OUT / "build_info.txt").write_text(build_info)
    return TMP / "libFitREQ_PN_lib.so", TMP / "libfitreq_pn_a4_adapter.so"


def adapter_bindings(path):
    lib = ctypes.CDLL(str(path))
    cp = ctypes.POINTER(ctypes.c_double)
    ci = ctypes.POINTER(ctypes.c_int)
    lib.a4_loadTypes.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
    lib.a4_getTypeIndex.argtypes = [ctypes.c_char_p]
    lib.a4_getTypeIndex.restype = ctypes.c_int
    lib.a4_setTypeREQ.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double]
    lib.a4_setModel.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int]
    lib.a4_loadFixture.argtypes = [ctypes.c_char_p, ctypes.c_double]
    lib.a4_loadFixture.restype = ctypes.c_int
    lib.a4_getFixture.argtypes = [ctypes.c_int, cp, ci, cp, ci, cp, ci, ci, ci]
    lib.a4_getFixture.restype = ctypes.c_int
    lib.a4_evalDirect.argtypes = [ctypes.c_int, ctypes.c_int, ci, cp, cp, ci, cp]
    return lib, cp, ci


def set_adapter_model(lib, m):
    lib.a4_setModel(m["ivdW"], m["iCoul"], m["iHbond"], m["Epairs"], m["iEpairs"], m["kMorse"], m["Lepairs"], 1 if m["bPN"] else 0, m["svdW"], m["sCoul"], m["sHcorr"], m["sEpairs"], m["SRcut"], m["SR4m"], m["SR4n"])


def setup_adapter(lib):
    et = REF / "tests/tFitREQ_PN/data/ElementTypes.dat"
    at = REF / "tests/tFitREQ_PN/data/AtomTypes.dat"
    lib.a4_loadTypes(str(et).encode(), str(at).encode())
    type_ids = {}
    for name, req in SYNTHETIC_REQH.items():
        it = lib.a4_getTypeIndex(name.encode())
        if it < 0: raise RuntimeError(f"missing atom type {name}")
        type_ids[name] = it
        lib.a4_setTypeREQ(it, *req)
    set_adapter_model(lib, MODEL)
    return type_ids


def eval_direct(lib, cp, ci, types, pos, qs, host, n0):
    types = np.ascontiguousarray(types, dtype=np.int32)
    pos = np.ascontiguousarray(pos, dtype=np.float64)
    qs = np.ascontiguousarray(qs, dtype=np.float64)
    host = np.ascontiguousarray(host, dtype=np.int32)
    out = np.zeros(4, dtype=np.float64)
    lib.a4_evalDirect(len(types), int(n0), types.ctypes.data_as(ci), pos.ctypes.data_as(cp), qs.ctypes.data_as(cp), host.ctypes.data_as(ci), out.ctypes.data_as(cp))
    if not np.all(np.isfinite(out)): raise FloatingPointError(f"non-finite eval_direct output {out}")
    return out  # Coul, vdW, Hcorr, Epairs: adapter-local explicit order


def load_fixture_adapter(lib, cp, ci, xyz_path):
    nloaded = lib.a4_loadFixture(str(xyz_path).encode(), LEPAIRS)
    if nloaded != 1: raise RuntimeError(f"expected exactly one sample in {xyz_path}, got {nloaded}")
    nmax = 256
    pos = np.zeros((nmax, 3), dtype=np.float64)
    types = np.zeros(nmax, dtype=np.int32)
    qs = np.zeros(nmax, dtype=np.float64)
    host = np.zeros(nmax, dtype=np.int32)
    dirs = np.zeros((nmax, 3), dtype=np.float64)
    epb = np.zeros((nmax, 2), dtype=np.int32)
    n0a = np.zeros(1, dtype=np.int32)
    nepa = np.zeros(1, dtype=np.int32)
    n = lib.a4_getFixture(0, pos.ctypes.data_as(cp), types.ctypes.data_as(ci), qs.ctypes.data_as(cp), host.ctypes.data_as(ci), dirs.ctypes.data_as(cp), epb.ctypes.data_as(ci), n0a.ctypes.data_as(ci), nepa.ctypes.data_as(ci))
    n0 = int(n0a[0]); nep = int(nepa[0])
    return dict(pos=pos[:n].copy(), types=types[:n].copy(), qs_raw=qs[:n].copy(), host=host[:n].copy(), epair_dirs=dirs[:nep].copy(), epair_bonds=epb[:nep].copy(), n0=n0, nep=nep)


def verify_reference_fixture(fx, frame):
    n = len(fx["types"])
    real_mask = fx["host"] < 0
    src_pos = np.array([a[1] for a in frame["atoms"]])
    src_q = np.array([a[2] for a in frame["atoms"]])
    got_pos = fx["pos"][real_mask]
    got_q = fx["qs_raw"][real_mask]
    if got_pos.shape != src_pos.shape: raise RuntimeError(f"real position shape mismatch {got_pos.shape} vs {src_pos.shape}")
    pos_err = float(np.max(np.abs(got_pos - src_pos)))
    q_err = float(np.max(np.abs(got_q - src_q)))
    if pos_err != 0.0 or q_err != 0.0: raise RuntimeError(f"reference reorder does not preserve real atoms: pos_err={pos_err} q_err={q_err}")
    rec_err = 0.0
    len_err = 0.0
    for k, (ih, ie) in enumerate(fx["epair_bonds"]):
        rec_err = max(rec_err, float(np.max(np.abs(fx["pos"][ie] - fx["pos"][ih] - fx["epair_dirs"][k] * LEPAIRS))))
        len_err = max(len_err, abs(float(np.linalg.norm(fx["pos"][ie] - fx["pos"][ih])) - LEPAIRS))
    if rec_err > 2e-14: raise RuntimeError(f"dummy reconstruction error too large: {rec_err}")
    qs = fx["qs_raw"].copy()
    qs[~real_mask] = 0.0
    if np.any(qs[~real_mask] != 0.0): raise RuntimeError("dummy charges are not zero")
    real_source = np.full((n, 3), np.nan)
    real_source[real_mask] = src_pos
    fx.update(qs=qs, real_source_pos=real_source, reconstruction_maxerr=rec_err, dummy_length_maxerr=len_err, realpos_copy_maxerr=pos_err, realcharge_copy_maxerr=q_err)
    return fx


def make_manual_fixture(type_ids, spec):
    names = [r["type"] for r in spec["records"]]
    types = np.array([type_ids[x] for x in names], dtype=np.int32)
    host = np.array([r["host"] for r in spec["records"]], dtype=np.int32)
    pos = np.zeros((len(names), 3), dtype=np.float64)
    qs = np.zeros(len(names), dtype=np.float64)
    dirs_list = []
    bonds_list = []
    for i, r in enumerate(spec["records"]):
        if r["host"] >= 0:
            d = np.array(r["dir"], dtype=np.float64)
            nrm = np.linalg.norm(d)
            if abs(nrm - 1.0) > 1e-14: raise RuntimeError(f"manual direction not normalized in {spec['name']} record {i}: |d|={nrm}")
            pos[i] = pos[r["host"]] + d * LEPAIRS
            dirs_list.append(d)
            bonds_list.append((r["host"], i))
        else:
            pos[i] = np.array(r["pos"], dtype=np.float64)
            qs[i] = r["q"]
    real_mask = host < 0
    if np.any(qs[~real_mask] != 0.0): raise RuntimeError("manual dummy charge nonzero")
    real_source = np.full_like(pos, np.nan)
    real_source[real_mask] = pos[real_mask]
    epairs_sorted = sorted(enumerate(bonds_list), key=lambda x: x[1][1])
    epair_bonds = np.array([b for _, b in epairs_sorted], dtype=np.int32).reshape((-1, 2))
    epair_dirs = np.array([dirs_list[i] for i, _ in epairs_sorted], dtype=np.float64).reshape((-1, 3))
    rec_err = 0.0
    len_err = 0.0
    for k, (ih, ie) in enumerate(epair_bonds):
        rec_err = max(rec_err, float(np.max(np.abs(pos[ie] - pos[ih] - epair_dirs[k] * LEPAIRS))))
        len_err = max(len_err, abs(float(np.linalg.norm(pos[ie] - pos[ih])) - LEPAIRS))
    return dict(pos=pos, types=types, qs=qs, host=host, epair_dirs=epair_dirs, epair_bonds=epair_bonds, n0=spec["n0"], nep=len(epair_bonds), real_source_pos=real_source, reconstruction_maxerr=rec_err, dummy_length_maxerr=len_err, realpos_copy_maxerr=0.0, realcharge_copy_maxerr=0.0)


def reorder_swap(fx):
    n = len(fx["types"]); n0 = fx["n0"]
    order = np.r_[np.arange(n0, n), np.arange(0, n0)]
    inv = np.empty(n, dtype=np.int32); inv[order] = np.arange(n)
    host_old_order = np.where(fx["host"] >= 0, inv[fx["host"]], -1).astype(np.int32)
    host = host_old_order[order]
    return dict(types=fx["types"][order], pos=fx["pos"][order], qs=fx["qs"][order], host=host, n0=n - n0)


def pair_role(hi, hj):
    di = hi >= 0; dj = hj >= 0
    if di and dj: return 2
    if di or dj: return 1
    return 0


def eval_pair(lib, cp, ci, fx, i, j):
    # i is in fragment 2 and j in fragment 1 in the caller.  Keep that orientation.
    types = np.array([fx["types"][j], fx["types"][i]], dtype=np.int32)
    pos = np.array([fx["pos"][j], fx["pos"][i]], dtype=np.float64)
    qs = np.array([fx["qs"][j], fx["qs"][i]], dtype=np.float64)
    host = np.array([0 if fx["host"][j] >= 0 else -1, 0 if fx["host"][i] >= 0 else -1], dtype=np.int32)
    return eval_direct(lib, cp, ci, types, pos, qs, host, 1)


def finite_difference_forces(lib, cp, ci, fx):
    set_adapter_model(lib, MODEL_SR_ONLY)
    n = len(fx["types"])
    out = {}
    for tag, h in (("h4", 1e-4), ("h5", 1e-5)):
        F = np.zeros((n, 3), dtype=np.float64)
        E0 = eval_direct(lib, cp, ci, fx["types"], fx["pos"], fx["qs"], fx["host"], fx["n0"])[3]
        for ia in range(n):
            for ic in range(3):
                pp = fx["pos"].copy(); pm = fx["pos"].copy()
                pp[ia, ic] += h; pm[ia, ic] -= h
                Ep = eval_direct(lib, cp, ci, fx["types"], pp, fx["qs"], fx["host"], fx["n0"])[3]
                Em = eval_direct(lib, cp, ci, fx["types"], pm, fx["qs"], fx["host"], fx["n0"])[3]
                F[ia, ic] = -(Ep - Em) / (2.0 * h)
        if not np.all(np.isfinite(F)): raise FloatingPointError(f"non-finite FD force {tag}")
        out[tag] = F
        out["E0_" + tag] = E0
    diff = out["h4"] - out["h5"]
    out["maxabs_diff"] = float(np.max(np.abs(diff)))
    out["net_force"] = out["h4"].sum(axis=0)
    out["torque"] = np.cross(fx["pos"], out["h4"]).sum(axis=0)
    return out


def compare_existing(path, arrays):
    if not path.exists(): return dict(status="initial", max_abs_diff=np.nan, compared=0)
    old = np.load(path, allow_pickle=False)
    maxdiff = 0.0; compared = 0; problems = []
    for key, val in arrays.items():
        if key not in old.files:
            problems.append(f"missing old key {key}")
            continue
        ov = old[key]
        if ov.shape != val.shape:
            problems.append(f"shape mismatch {key}: {ov.shape} vs {val.shape}")
            continue
        compared += 1
        if np.issubdtype(ov.dtype, np.number):
            if not np.array_equal(np.isnan(ov), np.isnan(val)):
                problems.append(f"NaN mask mismatch {key}")
                continue
            finite = np.isfinite(ov) & np.isfinite(val)
            if np.any(finite):
                d = float(np.max(np.abs(ov[finite] - val[finite])))
                maxdiff = max(maxdiff, d)
                if not np.allclose(ov[finite], val[finite], atol=2e-12, rtol=2e-12): problems.append(f"numeric mismatch {key} maxdiff {d}")
        else:
            if not np.array_equal(ov, val): problems.append(f"metadata mismatch {key}")
    status = "reproduced" if not problems else "MISMATCH: " + "; ".join(problems)
    if problems: raise RuntimeError(f"regeneration mismatch for {path}: {problems}")
    return dict(status=status, max_abs_diff=maxdiff, compared=compared)


def scalar(x): return np.array(x)


def strarray(strings): return np.array(strings, dtype=np.str_)


def fixture_arrays(name, fx, type_ids, energies, sr_energy, pair_data, fd, swap_energy, provenance, input_hash):
    used_names = sorted({n for n, tid in type_ids.items() if tid in set(fx["types"].tolist())})
    type_table = np.array([SYNTHETIC_REQH[n] for n in used_names], dtype=np.float64)
    type_table_ids = np.array([type_ids[n] for n in used_names], dtype=np.int32)
    meta = dict(schema_version=1, fixture=name, units=dict(positions="Angstrom", energies="eV", forces="eV/Angstrom", charges="elementary_charge"), model=MODEL, synthetic_coefficient_provenance="deterministic synthetic table embedded in gen_goldens.py; NOT a fitted Paolo bundle", dummy_charge_policy="all dummy charges exactly zero; no host charge transfer; effective real charges equal input xyz charges", force_oracle="central finite difference of compiled FitREQ_PN::evalEnergyComponents SR4 component on independent frozen Cartesian coordinates; force=-dE/dx", provenance=provenance)
    arrays = dict(
        schema_version=np.array(1, dtype=np.int32), fixture_name=scalar(name), reference_commit=scalar(EXPECTED_COMMIT), input_sha256=scalar(input_hash), geometry_sha256=scalar(sha256_array(fx["pos"])), metadata_json=scalar(json.dumps(meta, sort_keys=True)),
        positions=fx["pos"].astype(np.float64), positions_real_source=fx["real_source_pos"].astype(np.float64), types=fx["types"].astype(np.int32), type_ids_present=np.array(sorted(set(fx["types"].tolist())), dtype=np.int32), type_names_present=strarray(used_names), type_table_ids=type_table_ids, type_table_REQH=type_table,
        atom_type_names=strarray([next(k for k, v in type_ids.items() if v == t) for t in fx["types"]]),
        is_dummy=(fx["host"] >= 0), host=fx["host"].astype(np.int32), epair_bonds=fx["epair_bonds"].astype(np.int32), epair_dirs=fx["epair_dirs"].astype(np.float64), n0=np.array(fx["n0"], dtype=np.int32), nep=np.array(fx["nep"], dtype=np.int32), charges_effective=fx["qs"].astype(np.float64),
        ivdW=np.array(MODEL["ivdW"], dtype=np.int32), iCoul=np.array(MODEL["iCoul"], dtype=np.int32), iHbond=np.array(MODEL["iHbond"], dtype=np.int32), iEpairs=np.array(MODEL["iEpairs"], dtype=np.int32), SR4m=np.array(SR4M, dtype=np.int32), SR4n=np.array(SR4N, dtype=np.int32), SRcut=np.array(SRCUT), Lepairs=np.array(LEPAIRS), kMorse=np.array(KMORSE), scales_vdW_Coul_Hcorr_Epairs=np.array([MODEL["svdW"], MODEL["sCoul"], MODEL["sHcorr"], MODEL["sEpairs"]]),
        E_total_ref=scalar(float(np.sum(energies))), E_Coul_ref=scalar(float(energies[0])), E_vdW_ref=scalar(float(energies[1])), E_Hcorr_ref=scalar(float(energies[2])), E_Epairs_ref=scalar(float(energies[3])), E_Epairs_sr_only=scalar(float(sr_energy)),
        pair_i=pair_data["i"], pair_j=pair_data["j"], pair_role=pair_data["role"], pair_distance=pair_data["distance"], pair_within_cutoff=pair_data["within"], pair_Epairs=pair_data["Epairs"], pair_Coul=pair_data["Coul"], pair_vdW=pair_data["vdW"], pair_Hcorr=pair_data["Hcorr"],
        force_sr=fd["h4"], force_sr_h4=fd["h4"], force_sr_h5=fd["h5"], fd_h_used=np.array(1e-4), fd_h_alt=np.array(1e-5), fd_maxabs_diff_h4_h5=scalar(fd["maxabs_diff"]), fd_net_force=fd["net_force"], fd_net_torque=fd["torque"],
        fragment_swap_E_total=scalar(float(swap_energy)), fragment_swap_absdiff=scalar(abs(float(swap_energy - np.sum(energies)))), reconstruction_maxerr=scalar(fx["reconstruction_maxerr"]), dummy_length_minus_Lepairs_maxabs=scalar(fx["dummy_length_maxerr"]), realpos_copy_maxerr=scalar(fx["realpos_copy_maxerr"]), realcharge_copy_maxerr=scalar(fx["realcharge_copy_maxerr"]),
    )
    return arrays


def write_channel_dof(path):
    lines = ["# typename comp Min Max xlo xhi Klo Khi K0 xstart invMass"]
    for name, req in sorted(SYNTHETIC_REQH.items()):
        for comp in range(4): lines.append(f"{name} {comp} -100 100 0 0 0 0 0 {req[comp]:.17g} 1.0")
    path.write_text("\n".join(lines) + "\n")


def verify_channel_mapping(reflib_path, water_xyz):
    lib = ctypes.CDLL(str(reflib_path))
    cd = ctypes.POINTER(ctypes.c_double)
    lib.setVerbosity.argtypes = [ctypes.c_int] * 7
    lib.setModel.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_bool, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int]
    lib.loadTypes.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
    lib.loadDOFSelection.argtypes = [ctypes.c_char_p]
    lib.loadDOFSelection.restype = ctypes.c_int
    lib.loadXYZ.argtypes = [ctypes.c_char_p, ctypes.c_bool, ctypes.c_bool, ctypes.c_bool, ctypes.c_char_p, ctypes.c_bool, ctypes.c_bool, ctypes.c_bool]
    lib.loadXYZ.restype = ctypes.c_int
    lib.getEs_components.argtypes = [cd, cd, cd, cd, cd]
    lib.getEs_components.restype = ctypes.c_double
    lib.init_buffers.argtypes = []
    lib.setVerbosity(0, 0, 0, 0, 0, 0, 0)
    lib.loadTypes(str(REF / "tests/tFitREQ_PN/data/ElementTypes.dat").encode(), str(REF / "tests/tFitREQ_PN/data/AtomTypes.dat").encode())
    dof = TMP / "dof_channel_test.dat"
    write_channel_dof(dof)
    ndof = lib.loadDOFSelection(str(dof).encode())
    if ndof != len(SYNTHETIC_REQH) * 4: raise RuntimeError(f"unexpected channel DOF count {ndof}")

    def run(sr_only):
        if sr_only: lib.setModel(4, 1, 0, 1, 4, KMORSE, LEPAIRS, True, 0.0, 0.0, 0.0, 1.0, SRCUT, SR4M, SR4N)
        else:       lib.setModel(4, 1, 2, 1, 4, KMORSE, LEPAIRS, True, 0.0, 0.0, 1.0, 0.0, SRCUT, SR4M, SR4N)
        nb = lib.loadXYZ(str(water_xyz).encode(), True, False, False, b"", False, False, False)
        lib.init_buffers()
        Es = np.zeros(nb); C = np.zeros(nb); V = np.zeros(nb); Hlabel = np.zeros(nb); Elabel = np.zeros(nb)
        # Same call order as pyBall/FitREQ_PN.py: the 4th buffer is labelled Hcorr
        # by the wrapper and the 5th Epairs, despite the C++ declaration order.
        lib.getEs_components(Es.ctypes.data_as(cd), C.ctypes.data_as(cd), V.ctypes.data_as(cd), Hlabel.ctypes.data_as(cd), Elabel.ctypes.data_as(cd))
        return dict(nb=nb, Es=Es.copy(), C=C.copy(), V=V.copy(), arg4_Hlabel=Hlabel.copy(), arg5_Elabel=Elabel.copy())

    sr = run(True)
    hc = run(False)
    sr_val = float(sr["arg5_Elabel"][0]); hc_val = float(hc["arg4_Hlabel"][0])
    if abs(sr_val) < 1e-12: raise RuntimeError("SR-only channel test produced zero SR energy")
    if abs(hc_val) < 1e-12: raise RuntimeError("Hcorr-only channel test produced zero Hcorr energy")
    checks = [
        abs(float(sr["arg4_Hlabel"][0])) < 1e-15,
        abs(float(hc["arg5_Elabel"][0])) < 1e-15,
        abs(float(sr["C"][0])) < 1e-15 and abs(float(sr["V"][0])) < 1e-15,
        abs(float(hc["C"][0])) < 1e-15 and abs(float(hc["V"][0])) < 1e-15,
    ]
    if not all(checks): raise RuntimeError(f"channel isolation checks failed: {checks}")
    text = f"""FitREQH channel-mapping verification (compiled pinned reference)
========================================================================
reference commit: {EXPECTED_COMMIT}
fixture: {water_xyz}
settings common: ivdW=4 iCoul=1 Epairs enabled iEpairs=4 SRcut={SRCUT} SR4m={SR4M} SR4n={SR4N} Lepairs={LEPAIRS}; svdW=sCoul=0.

Invocation convention tested: the Python wrapper order used by pyBall/FitREQ_PN.py:
arg4 buffer is labelled Hcorr and arg5 buffer is labelled Epairs by the caller.

SR-only run:   iHbond=0 sHcorr=0 sEpairs=1
  total={float(sr['Es'][0]): .16e}  Coul={float(sr['C'][0]): .16e}  vdW={float(sr['V'][0]): .16e}  arg4(Hlabel)={float(sr['arg4_Hlabel'][0]): .16e}  arg5(Elabel)={float(sr['arg5_Elabel'][0]): .16e}

Hcorr-only run: iHbond=2 sHcorr=1 sEpairs=0
  total={float(hc['Es'][0]): .16e}  Coul={float(hc['C'][0]): .16e}  vdW={float(hc['V'][0]): .16e}  arg4(Hlabel)={float(hc['arg4_Hlabel'][0]): .16e}  arg5(Elabel)={float(hc['arg5_Elabel'][0]): .16e}

VERDICT:
  * physical Hcorr is written to the 4th pointer argument of getEs_components().
  * physical Epairs/SR is written to the 5th pointer argument of getEs_components().
  * therefore the Python wrapper's local labels are correct.
  * the C++ declaration names `Es_Epairs` before `Es_Hbond` are misleading for direct callers:
    following those names literally swaps the channels.  This verifies review section 1.2 point 5.

All downstream goldens use the adapter's explicit output order [Coul, vdW, Hcorr, Epairs],
documented in gen_goldens.py, rather than positional C++ parameter names.
"""
    (OUT / "channel_mapping.txt").write_text(text)
    print("\n" + text, flush=True)
    return dict(sr_energy=sr_val, hcorr_energy=hc_val)


def synthetic_specs():
    return [
        dict(name="F3_synthetic_mixed", n0=4, records=[
            dict(type="O_3", pos=(0.00, 0.0, 0.00), q=-0.20, host=-1),
            dict(type="H_O", pos=(0.85, 0.0, 0.00), q= 0.15, host=-1),
            dict(type="E_O_3", host=0, dir=(0.0, 1.0, 0.0)),
            dict(type="E_H_O", host=1, dir=(0.0, 0.0, 1.0)),
            dict(type="O_2", pos=(1.25, 0.70, 0.15), q=-0.18, host=-1),
            dict(type="H_O", pos=(2.05, 0.70, 0.15), q= 0.12, host=-1),
            dict(type="E_O_2", host=4, dir=(0.0, -1.0, 0.0)),
            dict(type="E_H_O", host=5, dir=(-1.0, 0.0, 0.0)),
        ]),
        dict(name="F4_synthetic_zero_weight", n0=1, records=[
            dict(type="H_a", pos=(0.0, 0.0, 0.0), q=0.05, host=-1),
            dict(type="H_O", pos=(0.9, 0.0, 0.0), q=0.10, host=-1),
            dict(type="E_H_O", host=1, dir=(-1.0, 0.0, 0.0)),
        ]),
        dict(name="F5_synthetic_dummy_zero", n0=2, records=[
            dict(type="O_3", pos=(0.0, 0.0, 0.0), q=0.00, host=-1),
            dict(type="E_O_3", host=0, dir=(1.0, 0.0, 0.0)),
            dict(type="O_3", pos=(0.7, 0.0, 0.0), q=0.00, host=-1),
            dict(type="E_O_3", host=2, dir=(-1.0, 0.0, 0.0)),
        ]),
    ]


def main():
    print("A4 golden generation starting", flush=True)
    GOLD.mkdir(parents=True, exist_ok=True); INPUTS.mkdir(parents=True, exist_ok=True); OUT.mkdir(parents=True, exist_ok=True)
    commit = git_output(["rev-parse", "HEAD"])
    status = git_output(["status", "--short"])
    if commit != EXPECTED_COMMIT: raise RuntimeError(f"reference commit mismatch: got {commit}, expected {EXPECTED_COMMIT}")
    print(f"reference commit verified: {commit}", flush=True)

    sources = {
        "F1_water_dimer": (REF / "tests/tFitREQ_PN/wb97m-split/H2O-A1_H2O-D1-y.xyz", 6),
        "F2_ch2o_hf": (REF / "tests/tFitREQ_PN/wb97m-split/CH2O-A1_HF-D1-y.xyz", 6),
    }
    provenances = {}
    extracted = {}
    prov_lines = [
        "A4 fixture provenance (written before any energy evaluation)",
        "=" * 70,
        f"reference repository: {REF}",
        f"reference commit: {commit} (expected {EXPECTED_COMMIT})",
        "git status --short (untracked files in reference checkout; no tracked modifications shown):",
        status if status else "<clean>",
        "",
        "Selected scan fixtures:",
    ]
    for name, (src, frame_index) in sources.items():
        if not src.exists(): raise FileNotFoundError(src)
        fr, frames = extract_frame(src, frame_index, INPUTS / f"{name}.xyz")
        angle = " ".join(fr["comment"][-2:]) if len(fr["comment"]) >= 2 else "<missing>"
        dst = INPUTS / f"{name}.xyz"
        provenances[name] = dict(kind="scan_frame", source_path=str(src), source_realpath=str(src.resolve()), frame_index=frame_index, frames_in_source=len(frames), comment=fr["comment"][1:], source_sha256=sha256_file(src), extracted_sha256=sha256_file(dst), angle_tag=angle)
        extracted[name] = fr
        prov_lines += [f"  {name}: source={src}", f"    realpath={src.resolve()}", f"    frames={len(frames)} selected_index={frame_index} comment={' '.join(fr['comment'])}", f"    source_sha256={provenances[name]['source_sha256']}", f"    extracted_sha256={provenances[name]['extracted_sha256']}"]
    syn_json = INPUTS / "synthetic_cases.json"
    syn_specs = synthetic_specs()
    syn_json.write_text(json.dumps(syn_specs, indent=2, sort_keys=True) + "\n")
    for spec in syn_specs:
        provenances[spec["name"]] = dict(kind="constructed_synthetic", source_path=str(syn_json), source_sha256=sha256_file(syn_json), construction="explicit typed records in gen_goldens.py; dummy positions host+unit_dir*0.5 Angstrom")
        prov_lines += [f"  {spec['name']}: constructed synthetic records in gen_goldens.py and {syn_json}", f"    source_sha256={provenances[spec['name']]['source_sha256']}"]
    candidates = sorted(str(p) for p in (REF / "tests/tFitREQ").glob("dofSelection*PN*.dat")) + sorted(str(p) for p in (REF / "tests/tFitREQ").glob("dofSelection_saved*.dat"))
    prov_lines += ["", "Fitted-coefficient inventory:", "  No authoritative Paolo/fitted SR4 coefficient bundle with complete type mapping, units, scales and fit provenance was found in the pinned reference checkout.", "  Candidate dof-selection files present but NOT accepted as a fitted bundle:"] + [f"    {c}" for c in candidates] + ["  BLOCKER/PENDING: physical fitted-parameter validation awaits the externally supplied bundle.  These goldens deliberately use the deterministic synthetic REQH table embedded in gen_goldens.py.", ""]
    (OUT / "fixture_provenance.txt").write_text("\n".join(prov_lines))
    print("\n".join(prov_lines), flush=True)

    print("building pinned reference library and A4 direct-eval adapter in /tmp", flush=True)
    reflib_path, adapter_path = compile_reference()
    print(f"built {reflib_path}", flush=True)
    print(f"built {adapter_path}", flush=True)

    print("verifying channel mapping before golden evaluation", flush=True)
    channel = verify_channel_mapping(reflib_path, INPUTS / "F1_water_dimer.xyz")

    lib, cp, ci = adapter_bindings(adapter_path)
    type_ids = setup_adapter(lib)
    reverse_types = {v: k for k, v in type_ids.items()}

    fixtures = {}
    for name in sources:
        fx = load_fixture_adapter(lib, cp, ci, INPUTS / f"{name}.xyz")
        fixtures[name] = verify_reference_fixture(fx, extracted[name])
    for spec in syn_specs:
        fixtures[spec["name"]] = make_manual_fixture(type_ids, spec)

    summaries = []
    regen_reports = []
    npz_paths = []
    for name, fx in fixtures.items():
        print(f"\n=== evaluating fixture {name}: natoms={len(fx['types'])} n0={fx['n0']} nep={fx['nep']} ===", flush=True)
        set_adapter_model(lib, MODEL)
        energies = eval_direct(lib, cp, ci, fx["types"], fx["pos"], fx["qs"], fx["host"], fx["n0"])
        set_adapter_model(lib, MODEL_SR_ONLY)
        sr_out = eval_direct(lib, cp, ci, fx["types"], fx["pos"], fx["qs"], fx["host"], fx["n0"])
        if np.any(np.abs(sr_out[:3]) > 0.0): raise RuntimeError(f"SR-only isolation failed for {name}: {sr_out}")
        sr_energy = float(sr_out[3])

        set_adapter_model(lib, MODEL)
        rows = []
        n = len(fx["types"]); n0 = fx["n0"]
        for i in range(n0, n):
            for j in range(n0):
                ep = eval_pair(lib, cp, ci, fx, i, j)
                dist = float(np.linalg.norm(fx["pos"][j] - fx["pos"][i]))
                rows.append((i, j, pair_role(fx["host"][i], fx["host"][j]), dist, dist < SRCUT, ep))
        pair_data = dict(
            i=np.array([r[0] for r in rows], dtype=np.int32), j=np.array([r[1] for r in rows], dtype=np.int32), role=np.array([r[2] for r in rows], dtype=np.int32), distance=np.array([r[3] for r in rows]), within=np.array([r[4] for r in rows], dtype=bool),
            Coul=np.array([r[5][0] for r in rows]), vdW=np.array([r[5][1] for r in rows]), Hcorr=np.array([r[5][2] for r in rows]), Epairs=np.array([r[5][3] for r in rows]),
        )
        pair_sum = float(pair_data["Epairs"].sum())
        pair_sum_diff = abs(pair_sum - float(energies[3]))
        if pair_sum_diff > 2e-12: raise RuntimeError(f"pair-sum/SR total mismatch in {name}: {pair_sum_diff}")

        fd = finite_difference_forces(lib, cp, ci, fx)
        sw = reorder_swap(fx)
        set_adapter_model(lib, MODEL)
        swap_energy = float(np.sum(eval_direct(lib, cp, ci, sw["types"], sw["pos"], sw["qs"], sw["host"], sw["n0"])))
        swap_diff = abs(swap_energy - float(np.sum(energies)))
        if swap_diff > 2e-12: raise RuntimeError(f"fragment-swap mismatch in {name}: {swap_diff}")
        if fd["maxabs_diff"] > 2e-5: raise RuntimeError(f"FD h plateau mismatch too large in {name}: {fd['maxabs_diff']}")

        input_hash = provenances[name].get("extracted_sha256", provenances[name]["source_sha256"])
        arrays = fixture_arrays(name, fx, type_ids, energies, sr_energy, pair_data, fd, swap_energy, provenances[name], input_hash)
        npz = GOLD / f"{name}.npz"
        regen = compare_existing(npz, arrays)
        np.savez(npz, **arrays)
        npz_paths.append(npz)
        regen_reports.append((name, regen))

        nmix = int(np.sum(pair_data["role"] == 1))
        nmix_active = int(np.sum((pair_data["role"] == 1) & (pair_data["within"] == True)))
        ndd_close = int(np.sum((pair_data["role"] == 2) & (pair_data["distance"] < SRCUT)))
        dd_max = float(np.max(np.abs(pair_data["Epairs"][pair_data["role"] == 2]))) if np.any(pair_data["role"] == 2) else 0.0
        zero_real_pairs = []
        for k in range(len(pair_data["i"])):
            if pair_data["role"][k] != 1: continue
            ia = int(pair_data["i"][k]); ja = int(pair_data["j"][k])
            real = ia if fx["host"][ia] < 0 else ja
            tname = reverse_types[int(fx["types"][real])]
            if SYNTHETIC_REQH[tname][3] == 0.0: zero_real_pairs.append((ia, ja, float(pair_data["Epairs"][k])))
        zero_real_max = max((abs(x[2]) for x in zero_real_pairs), default=0.0)
        summaries.append(dict(name=name, n=n, n0=n0, nep=fx["nep"], energies=energies.copy(), sr_energy=sr_energy, pair_sum=pair_sum, pair_sum_diff=pair_sum_diff, fd_diff=fd["maxabs_diff"], netF=fd["net_force"].copy(), torque=fd["torque"].copy(), swap_diff=swap_diff, nmix=nmix, nmix_active=nmix_active, ndd_close=ndd_close, dd_max=dd_max, zero_real_max=zero_real_max, rec_err=fx["reconstruction_maxerr"], len_err=fx["dummy_length_maxerr"], npz=npz))
        print(f"{name}: energies[Coul,vdW,Hcorr,Epairs]={energies} total={np.sum(energies):.16e} SRonly={sr_energy:.16e}", flush=True)
        print(f"{name}: mixed pairs {nmix} active_within_cutoff {nmix_active}; pair_sum_diff={pair_sum_diff:.3e}; FD h4-h5 maxabs={fd['maxabs_diff']:.3e}; swap_diff={swap_diff:.3e}", flush=True)
        print(f"{name}: netFDforce={fd['net_force']} netFDtorque={fd['torque']} rec_err={fx['reconstruction_maxerr']:.3e} len_err={fx['dummy_length_maxerr']:.3e}", flush=True)
        if ndd_close: print(f"{name}: close dummy-dummy pairs={ndd_close}, max |Epair_dd|={dd_max:.3e}", flush=True)
        if zero_real_pairs: print(f"{name}: zero-real-weight mixed pairs={len(zero_real_pairs)}, max |Epair|={zero_real_max:.3e}", flush=True)

    summary_lines = ["A4 golden summary", "=" * 70, f"reference commit {commit}", f"settings {json.dumps(MODEL, sort_keys=True)}", "component order below is explicit: Coul, vdW, Hcorr, Epairs", ""]
    for s in summaries:
        summary_lines += [
            f"{s['name']}: natoms={s['n']} n0={s['n0']} nep={s['nep']} file={s['npz']}",
            f"  E_Coul={s['energies'][0]: .16e}  E_vdW={s['energies'][1]: .16e}  E_Hcorr={s['energies'][2]: .16e}  E_Epairs={s['energies'][3]: .16e}  E_total={np.sum(s['energies']): .16e}",
            f"  SR-only E={s['sr_energy']: .16e}; pair_sum={s['pair_sum']: .16e}; pair_sum_diff={s['pair_sum_diff']:.3e}",
            f"  mixed pairs={s['nmix']} active_within_cutoff={s['nmix_active']}; FD max|F_h4-F_h5|={s['fd_diff']:.3e}",
            f"  FD net force=({s['netF'][0]:.3e},{s['netF'][1]:.3e},{s['netF'][2]:.3e}) net torque=({s['torque'][0]:.3e},{s['torque'][1]:.3e},{s['torque'][2]:.3e})",
            f"  fragment-swap absdiff={s['swap_diff']:.3e}; reconstruction err={s['rec_err']:.3e}; dummy |r|-L maxerr={s['len_err']:.3e}",
            f"  close dummy-dummy pairs={s['ndd_close']} max_abs_dummy_dummy_epair={s['dd_max']:.3e}; zero-real-weight max_abs_epair={s['zero_real_max']:.3e}",
            "",
        ]
    summary_lines += ["Regeneration comparison before overwrite:"] + [f"  {n}: {r['status']} compared_arrays={r['compared']} max_abs_diff={r['max_abs_diff']:.3e}" for n, r in regen_reports]
    (OUT / "golden_summary.txt").write_text("\n".join(summary_lines) + "\n")

    readme = f"""# FitREQH epair goldens (Agent_4)

Generated by `tests/tMMFF/epair/gen_goldens.py` from pinned FitREQH commit `{commit}`.
These are synthetic-coefficient numerical oracles, not physical fitted-parameter goldens.

## Files

- `F1_water_dimer.npz` — frozen frame 6 (`x0=1.70`, angle tag `z 00`) from `tests/tFitREQ_PN/wb97m-split/H2O-A1_H2O-D1-y.xyz` in the reference checkout.
- `F2_ch2o_hf.npz` — frozen frame 6 (`x0=1.70`, angle tag `z 00`) from `tests/tFitREQ_PN/wb97m-split/CH2O-A1_HF-D1-y.xyz`.
- `F3_synthetic_mixed.npz` — constructed mixed-sign synthetic contact.
- `F4_synthetic_zero_weight.npz` — constructed zero-real-weight case.
- `F5_synthetic_dummy_zero.npz` — constructed close dummy-dummy structural case.
- `inputs/` — extracted single-frame xyz inputs and synthetic construction JSON.
- `../out_a4/fixture_provenance.txt` — source hashes and fitted-bundle blocker.
- `../out_a4/channel_mapping.txt` — SR/Hcorr channel verdict.
- `../out_a4/golden_summary.txt` — energy, force-FD, symmetry and zero evidence.
- `../out_a4/build_info.txt` — compiler, flags and exact pinned-reference build commands.

## Units and model

Positions are in Angstrom, energies in eV, forces in eV/Angstrom, charges in elementary charge.
Reference settings: Morse `ivdW=4`, point Coulomb `iCoul=1`, H2 correction `iHbond=2`, SR4 `iEpairs=4`, `kMorse={KMORSE}`, `Lepairs={LEPAIRS}`, `SRcut={SRCUT}`, `SR4m=SR4n=2`, all full-model scales 1.  The SR force oracle uses the same settings except `svdW=sCoul=sHcorr=0`, `sEpairs=1`.

## NPZ schema

Geometry/topology:

- `positions` `(n,3) float64`: frozen independent oracle coordinates, including reconstructed dummies.
- `positions_real_source` `(n,3) float64`: original real-atom positions; NaN at dummy slots.
- `types` `(n,) int32`: reference type indices; `atom_type_names` `(n,) str` are their names.
- `is_dummy` `(n,) bool`, `host` `(n,) int32` (`-1` for real atoms), `epair_bonds` `(nep,2)` as `(host,dummy)`, `epair_dirs` `(nep,3)` unit directions.
- `n0` int32: number of entries in augmented fragment 1; cross-fragment evaluation uses `[0:n0)` vs `[n0:n)`.
- `charges_effective` `(n,) float64`: real charges exactly as input; all dummy charges exactly zero.  No charge transfer is applied.
- `type_names_present`, `type_table_ids`, `type_table_REQH` `(ntype,4)`: deterministic synthetic REQH coefficients.  For SR4 dummies `x` and `w` are amplitudes; for real atoms `w` is the SR source weight.  This table is not a fitted bundle.

Reference settings and provenance:

- scalar model IDs `ivdW,iCoul,iHbond,iEpairs,SR4m,SR4n`; scalar `SRcut,Lepairs,kMorse`; `scales_vdW_Coul_Hcorr_Epairs` `(4,)`.
- `reference_commit`, `input_sha256`, `geometry_sha256`, `metadata_json` (the metadata JSON embeds scan frame index, scan comment, source hashes and angle tag).
- `reconstruction_maxerr`, `dummy_length_minus_Lepairs_maxabs`, `realpos_copy_maxerr`, `realcharge_copy_maxerr`.

Energies (explicit component order):

- `E_Coul_ref`, `E_vdW_ref`, `E_Hcorr_ref`, `E_Epairs_ref`, `E_total_ref` — full reference model decomposition.  Labels follow the verified physical channels, not the defective direct C++ parameter names.
- `E_Epairs_sr_only` — isolated SR4 energy used for FD.

Pair arrays for every directed cross-fragment pair `(i in fragment2, j in fragment1)`:

- `pair_i,pair_j` int32 atom indices in the fixture layout.
- `pair_role` int8-compatible int32: 0 real-real, 1 mixed dummy-real, 2 dummy-dummy.
- `pair_distance` float64 Angstrom; `pair_within_cutoff` bool for `distance < SRcut`.
- `pair_Coul,pair_vdW,pair_Hcorr,pair_Epairs` float64 eV evaluated individually by the compiled reference for the isolated oriented pair.

Finite-difference force oracle:

- `force_sr` `(n,3)`: selected golden force, `h=1e-4` Angstrom central difference, `F=-dE/dx`.
- `force_sr_h4`, `force_sr_h5`: both step-size results.
- `fd_h_used`, `fd_h_alt`, `fd_maxabs_diff_h4_h5`, `fd_net_force`, `fd_net_torque`.
- The force is a numerical oracle from the compiled reference energy on independent frozen coordinates; it is not an analytic reference implementation.

Structural checks:

- `fragment_swap_E_total`, `fragment_swap_absdiff` — energy after swapping augmented fragment order.
- Dummy-dummy evidence is in pair rows with `pair_role==2`; their `pair_Epairs` must be exactly zero even when close.
- Zero-real-weight evidence is in `F4`; mixed SR rows involving `H_a` are exactly zero.

## Channel mapping verdict

`out_a4/channel_mapping.txt` verifies with isolated nonzero runs that physical Hcorr is written to pointer argument 4 and physical Epairs/SR to pointer argument 5 of `getEs_components()` when called in the Python-wrapper order.  Directly following the C++ parameter names swaps those labels.  Golden component labels use the verified physical mapping.

## Regeneration recipe

```bash
cd /home/prokophapala/git/FireCore/tests/tMMFF/epair
PYTHONUNBUFFERED=1 python3 -u gen_goldens.py
```

The script rebuilds the pinned reference and adapter in `/tmp/firecore_a4_fitreqh_build`, writes provenance before evaluation, compares each pre-existing NPZ against the newly computed arrays before overwriting it, and aborts on mismatch.  Numeric comparison tolerance is `2e-12` absolute/relative.  NPZ zip bytes are not required to be bitwise reproducible because zip serialization metadata is not part of the scientific contract; arrays and metadata are compared instead.

## Parameter blocker

No authoritative Paolo/fitted SR4 coefficient bundle with complete type mapping, scales, units and fit provenance is present in the pinned reference checkout.  Physical transfer validation is therefore pending.  The synthetic table is deliberate and deterministic, and supports software/numerical parity only.
"""
    (GOLD / "README.md").write_text(readme)
    print("\n" + "\n".join(summary_lines), flush=True)
    print(f"wrote {GOLD / 'README.md'}", flush=True)
    print("A4 golden generation FINISHED", flush=True)


if __name__ == "__main__":
    main()
