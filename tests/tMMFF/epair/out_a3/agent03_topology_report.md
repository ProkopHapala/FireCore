# Agent_3 C3 topology handoff report

**Status:** topology validation PASS; one production sigma-hole contract blocker documented below.  
**Validation date:** 2026-12-01  
**Owned implementation files:** `MMFFBuilder.h`, `MMFFsp3_loc.h`, `MolWorld_sp3.h` (topology/data lifetime only), `MMFF_lib.cpp` (topology exposure), `pyBall/MMFF.py`, `pyBall/OCL/MMFF.py`, `tests/tMMFF/epair/test_topology.py`, `out_a3/`.

## 1. Permutation approach and rationale

Implemented as **construct-in-final-order**, not permute-after-export.

`MM::Builder::toMMFFsp3_loc_PN()` first calls `sortConfAtomsFirstDummiesTail()`:

1. node atoms in their prior stable relative order;
2. physical caps in their prior stable relative order;
3. explicit dummy-type caps in their prior stable relative order.

The legacy exporter entry point `toMMFFsp3_loc()` is unchanged. The PN wrapper then calls that same exporter after the builder permutation, so positions, types, neighbor rows, pi tails, back-neighbors, torsions, group indices, constraints mapping and exclusions are all constructed in the final order. This avoids the much more entangled post-export remap of `pipos`, `bkneighs`, `neighCell`, `REQ`/charge copies and exclusions.

Explicit dummy-type membership is exact type-name membership in:

```text
E, E_F, E_h, E_HO, E_HN, E_O3, E_O2, E_N3, E_N2, E_NR
```

A dummy-type atom with a node configuration fails loudly.

## 2. New exported fields and ownership

Additive fields in `MMFFsp3_loc`:

```cpp
int     idum0;        // first dummy atom; dummies occupy [idum0,natoms)
int     ndum;         // number of dummies
int*    epairHost;    // capacity natoms, first ndum entries are host atom indices
int*    atom2orig;    // [natoms], exported -> original builder insertion id
int*    orig2atom;    // [natoms], original builder insertion id -> exported
Quat4d* srParams;     // [natoms], xyz=(eAmp0,eAmp1,realWeight), w=0
```

Ownership/lifetime:

- allocated in `MMFFsp3_loc::realloc()` with the MMFF data;
- initialized to identity/empty legacy-safe values (`idum0=natoms`, `ndum=0`, host/maps `-1`, `srParams=0`);
- copied in `clone()`;
- freed in `dealloc()`;
- invalidated by every MMFF realloc/export and must be re-read after rebuild;
- `epairHost` intentionally has natoms capacity to keep allocation simple, but only `[0,ndum)` is meaningful.

Synthetic exporter-generated epairs have no pre-existing builder atom. They are constructed after all explicit builder atoms, so their conceptual pre-export ordinal is exported as identity in `atom2orig`/`orig2atom`.

## 3. Exclusions and SR transport

PN exclusions are rebuilt by `makeSecondNeighsPN()` after final ordering:

- atom-stride rows of 16 integers;
- sorted unique **plain atom ids**;
- `-1` padded;
- 1-2 and 1-3 neighbors;
- both directions by construction/validation;
- loud failure on overflow.

This intentionally avoids `NBFF::makeSecondNeighs()` because its `insertSort()` boundary condition can read before a row (ASan caught this on the zero-dummy methane/benzene path). `NBFF.h` is outside Agent_3 ownership and was not edited.

`srParams` is independent of legacy REQ/charge mutation:

- dummy rows carry amplitudes in `x,y`, with `z=0,w=0`;
- real rows carry real weight in `z`, with `x=0,y=0,w=0`;
- deterministic synthetic type-keyed table per D1;
- fallback through MMFF parent type chain;
- intentionally inactive hydrogens have zero weight;
- missing type records fail loudly.

## 4. ctypes and Python accessors

Additive extern-C functions in `MMFF_lib.cpp`:

```cpp
void    setPNLayout(bool b);
int     getPN_idum0();
int     getPN_ndum();
int*    getPN_epairHost();
double* getPN_srParams();
int*    getPN_atom2orig();
int*    getPN_orig2atom();
int*    getPN_excl();
```

Python ctypes wrapper in `pyBall/MMFF.py`:

```python
mmff.setPNLayout(True)
mmff.init(..., bPNLayout=True)
pn = mmff.getPNTopology(natoms=None)
```

`getPNTopology()` returns zero-copy live views:

```python
{
  'idum0': int,
  'ndum': int,
  'epairHost': (ndum,) int32,
  'srParams': (natoms,4) float64,
  'atom2orig': (natoms,) int32,
  'orig2atom': (natoms,) int32,
  'excl': (natoms,16) int32,
}
```

The PN buffers are also registered in the existing buffer maps as `srParams`, `epairHost`, `atom2orig`, `orig2atom`, `excl`.

Important lifetime fix: `pyBall/MMFF.py::init_buffers()` no longer keeps stale numpy pointers after a MolWorld rebuild; repeated ctypes init now rebinds buffer views. ASan caught a use-after-free before this fix; the final repeated-init test passes.

Python standalone PN export:

```python
MMFF_pyocl().toMMFFsp3_loc_PN(mol, atom_types)
```

It uses monotonically increasing unique dummy slots, does not use the legacy slot-reuse `bEPairs=True` path, and uses production constants `Lepair=0.5`, `Kepair=10.0`.

## 5. Validation evidence

Main command, run synchronously from `tests/tMMFF`:

```bash
LD_PRELOAD=$(g++ -print-file-name=libasan.so):$(g++ -print-file-name=libfftw3.so) \
LSAN_OPTIONS=detect_leaks=0 python3 -u epair/test_topology.py
```

Final output:

```text
test_topology RESULT PASS
```

Validated fixtures:

| fixture | result |
|---|---|
| water | 2 O epairs, `idum0=3`, `ndum=2` |
| methanol | 2 O epairs, multi-host physical caps, `idum0=6`, `ndum=2` |
| methane | zero-dummy case, `idum0=natoms=5`, `ndum=0` |
| CO standalone | 2 O epairs + 1 carbon sigma hole, `idum0=2`, `ndum=3`, `E_h` present |

Assertions passed for:

- contiguous dummy tail `[idum0:natoms)`;
- node prefix preservation;
- dummy type membership;
- exactly one bond per dummy;
- correct `epairHost` entries;
- reciprocal neighbor rows;
- sorted/padded/bidirectional exclusions;
- dummy-host and dummy-host-neighbor exclusion coverage;
- dummy distance `0.5 Å` and host bond terms `(l0=0.5,k=10)`;
- C++ vs Python standalone layout, neighbor, host, exclusion, position and `srParams` agreement;
- opt-out methanol legacy arrays bit-identical to PN arrays for `pos/atypes/neighs/bLs/bKs` on this already-correct input;
- repeated ctypes init/rebuild cycle water→methanol→water without stale pointers.

## 6. Regression

Command:

```bash
cd tests/tMMFF
./run.sh test_diamond_phonon_bands.py --unit THz
```

Result: PASS, exit code 0. Key final evidence:

```text
Negative frequency count (signed, < -0.01 THz): 0
Data saved to: diamond_phonon_bands_THz_cluster.npz
```

The default `./run.sh` variant with `--asr` did not run because the environment lacks the optional `phonopy` Python module (`ModuleNotFoundError`). This is an environment dependency issue, not a force-field regression. The no-ASR quick CPU regression passed.

## 7. Artifacts

```text
tests/tMMFF/epair/out_a3/audit_before.txt
tests/tMMFF/epair/out_a3/agent03_topology_report.md
tests/tMMFF/epair/out_a3/test_topology.log
tests/tMMFF/epair/out_a3/layout_report.txt
tests/tMMFF/epair/out_a3/regression_diamond_phonon.log
tests/tMMFF/epair/out_a3/CH4_zero.mol2
tests/tMMFF/epair/out_a3/CO_sigma.mol2
```

## 8. Fragment ranges and indexed consumers

- `Atom.frag` and `atom2group` move with atoms through `permutAtoms()`.
- Dihedral and inversion atom indices are remapped in `permutAtoms()`.
- Neighbor/back-neighbor/exclusion data are generated only after final ordering.
- `setup_atom_permut()` runs after PN ordering, so constraint loading uses original insertion id -> final exported order.
- `Fragment::atomRange` remains an insertion-era contiguous range and is **not** a valid post-sort identity representation (this was already fragile under legacy `sortConfAtomsFirst()`). Consumers must use per-atom `frag`/`atom2group` identity after sorting. No contiguous-range remapping is claimed.

Torsion/constraint remapping is implemented by construction but the current fixtures do not contain torsions or external constraints; this is a validation gap to cover in integration tests.

## 9. Blocker / contract-change request: production sigma holes

Production legacy never called `addSigmaHoles()` in the `buildMolecule_xyz()` path. I tested opt-in insertion of sigma holes there. The topology itself was correct for CO (`E_h` on carbon), but initialization then entered the existing MMFF force check and failed on the inherent exactly-linear host–neighbor/sigma-hole angle (`NaN` in angle forces, followed by `exit(0)`).

Therefore automatic sigma-hole insertion in production was reverted. Sigma-hole topology is currently validated in the separately named standalone PN export only. A coordinator decision is needed:

1. whether production should generate sigma holes at all; and
2. how angle terms involving exactly antiparallel one-bond sigma holes should be handled (skip, zero stiffness, or a numerically safe angle law).

This is a physics/force-field contract issue, not a topology-layout issue.

## 10. Remaining limitations

- Normal production epairs are explicit typed builder caps; residual synthetic epairs are supported in metadata by conceptual identity, but no ctypes production fixture currently leaves `conf.ne` nonzero because production consumes them through `addAllEpairsByPi()`.
- Two replicas as simultaneously packed systems were not tested because the exposed ctypes production path initializes one molecule/system at a time. Repeated distinct rebuilds were tested instead.
- PBC neighbor-cell exclusion interaction was not part of these isolated fixtures; PN exclusion rows are plain atom ids by contract D3/v4.
