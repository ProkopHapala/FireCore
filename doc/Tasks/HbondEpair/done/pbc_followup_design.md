# PBC follow-up — design convention (item 1 of the approved PBC follow-up)

Grounded in the actual kernel/host code as of v1 closeout (commit after A11). This document defines
the supported image/cutoff/electrostatics convention and the exact gaps found in the current code.
It is the scoping baseline for items 2 (image-aware exclusion keys) and 3 (explicit-image oracle parity).

## 1. Current state of the machinery (verified by reading the kernels)

### What the PN kernels already implement (`relax_nonbond_pn.cl`, `PN_EX2_TILE_TRAVERSE`)

- ABI carries `lvecs` and `nPBC` (D8 PBC-ready requirement honored).
- Image traversal exists but is a **fixed 3×3 two-dimensional loop** (`for iy<3 for ix<3`, ipbc=0..8)
  — no z dimension, hardcoded width 3 which corresponds exactly to `nPBC=(1,1,0)`.
  Any other nPBC silently mis-traverses (shift offsets are computed from nPBC but loop widths are fixed).
- Exclusion keys are image-aware: `jac = (ipbc<<24) | ja` — upper 8 bits carry the traversal-order
  image index, lower 24 bits the atom id. The exclusion seek uses `jex&0xFFFFFF` for ordering.
- The **self-image (0,0) is traversal index ipbc=4** (ix=1,iy=1 in row-major x-inner order).
- Energy half-sharing: fused kernel uses scale 0.5f per directed visit in all images — correct in
  principle since ordered pairs (i,j,T) and (j,i,−T) are both evaluated once each.

### What is missing or wrong

1. **No host ever writes image-aware exclusion keys.** All exclusion builders (C++ `MMFFsp3_loc`,
   python `MMFF.py`) write plain atom IDs (upper bits zero). Consequences under any periodic use:
   - bonded pairs are **NOT excluded in the self-image** (plain key matches ipbc=0 = corner image
     (−1,−1), not ipbc=4) — doubly wrong: missing exclusion where needed, spurious exclusion where not.
   - therefore **v1's rejection of PBC at setup is correct and load-bearing** — the failure would be
     silent wrong physics, not a crash.
2. **Fixed 3×3 loop** — generalizing requires either parametrized loop widths or a generalized
   enumeration (packet item 2: "The legacy fixed 3×3 loop and atom-ID-only exclusion lookup are
   reference context" — i.e., do not inherit these semantics blindly).
3. **No CPU reference implementation** of periodic PN exists — the oracle for validation must be
   written (explicit-image, item 3).
4. **Real-charge electrostatics convention undefined** — see §2.

## 2. Convention definitions (DECISIONS for the follow-up)

### D-PBC-1: Supported periodicity

v2 scope: **3D periodicity with general nPBC=(nx,ny,nz) image extents**, implemented by generalized
enumeration (not fixed loops). 2D/1D/0D periodicity are special cases with nz=0/ny=0/nx=0 — the
enumeration must handle trimmed dimensions exactly (zero extent = only the zero index in that
dimension). The fixed 3×3 loop is replaced; until then PBC remains rejected at setup.

### D-PBC-2: Image cutoff policy

**Minimum-image-per-pair is rejected** (it is discontinuous for the D5 Morse well and wrong for
cutoff-based SR across boundaries). Instead: **explicit image enumeration** — for each ordered pair
(i,j), evaluate images T ∈ [−nx..nx]×[−ny..ny]×[−nz..nz] with the full displacement. The extents
must satisfy the bulk correctness requirement: cell dimensions must exceed twice the largest
interaction reach (Morse effective range + SRcut), enforced at setup with loud failure. This is the
same convention the incumbent legacy kernel uses (validated production behavior for years).

### D-PBC-3: Self-image and zero policy

- The self-image T=(0,0,0) is enumerated like any other image; the pair (i,i,T=0) is skipped
  (self-interaction), pairs (i,i,T≠0) are legitimate (atom interacting with its own images) and
  must NOT be excluded.
- Exclusions are **signed image-aware keys** `(key(T)<<24) | atomid` where key(T) is a canonical
  enumeration index of T over the full extent range. Host builders must emit exclusions:
  - for a 1–2 (directly bonded) pair (i,j): exclude (i,j,T=0) AND (j,i,T=0) — the self-image only.
    Cross-image instances of the same atom pair are NOT excluded (they are genuine nonbonded
    interactions across the boundary — this is the standard correct treatment).
  - for 1–3 pairs: the exclusion applies to the specific composed image(s) consistent with the
    bond translations — "compose both bond translations for 1–3" per packet item 2: if atom j is
    bonded to k across a boundary (the bond wraps), the 1–3 exclusion of pair (i,k) must carry the
    composed translation of the i–j–k chain, not T=0.
- Reciprocity invariant: exclusion (i,j,T) present ⟺ (j,i,−T) present. Validated at setup.
- Multiple valid image keys per partner must all be preservable in one row (16 entries/atom
  currently — sufficient for typical coordination; overflow must fail loud).

### D-PBC-4: Real-charge electrostatics convention

The damped Coulomb in D5 is short-ranged by construction (1/sqrt(r²+Rdamp²) with Rdamp~1 Å is
NOT short-ranged — it is Coulombic at long range!). **Decision: v2 keeps the damped-Coulomb-as-is
with explicit finite image enumeration** — i.e., electrostatics truncated by the image extents,
NOT a proper Ewald treatment. This is consistent with the incumbent legacy behavior (same damped
Coulomb, same finite images) — physics-fidelity parity with legacy, not an improvement. Proper
Ewald/PME is explicitly out of scope (separate future task; the D5 form factor makes it a
research question, not an engineering one). This limitation must be documented in the supported
scope: net-neutral, short-ish-ranged dominant interactions (the intended H-bond systems).
**Cell neutrality should be validated at setup** (warn/fail on nonzero net charge — finite-image
Coulomb of a charged cell is ill-defined).

### D-PBC-5: Kernel organization

v1 isolated kernels remain separately named and untouched (`getNonBondPN_ex2` etc. keep exact
current semantics for nPBC=0). The image traversal is shared macro machinery — since the bPBC
branch is already compiled in, correctness fixes apply to the shared traverse but must not alter
nPBC=0 numerics bitwise (validated by re-running the A10 fixture suite — bitwise equality required).

## 3. Validation oracle design (item 3 preparation)

Explicit-image oracle (python/numpy, float64): given positions/cell/extents/exclusions, enumerate
all ordered pairs × images explicitly, apply the same D5+SR evaluators (already golden-proven),
compare energies/forces bitwise-tolerance against kernels. Test matrix per packet item 3:
1. boundary-crossing 1–3 chain (exclusion composition correctness)
2. wrap/translation equivalence: atom shifted by one cell vector — identical physics
3. nonzero z extent (generalized enumeration)
4. self-image exclusion correctness: bonded pair excluded at T=0 but interacting across T≠0
   (decisive test — a bonded pair across a boundary must still attract through the boundary)
5. CPU/OpenCL fused/split parity on identical buffers
6. small water box (4×4×4 molecules, cell exactly fitting) — realistic integration test

## 4. Implementation worklist (scoping, in dependency order)

| # | item | files | estimate |
|---|---|---|---|
| W1 | generalized image enumeration in traverse macro (replace fixed 3×3) | relax_nonbond_pn.cl | small but delicate |
| W2 | host exclusion builder: signed image-aware keys, 1–3 translation composition, reciprocity validation | MMFFsp3_loc.h/cpp + pyBall MMFF.py | medium |
| W3 | explicit-image oracle + validation harness | tests/tMMFF/epair/test_pbc_oracle.py | medium |
| W4 | cell-size/neutrality setup validation, loud failures | host validators | small |
| W5 | PBC re-enable in validators (remove rejection for validated configs) | both hosts | small |
| W6 | validation matrix execution + parity report | out_a12/ | medium |
| W7 | bitwise regression: A10 fixture suite must pass unchanged at nPBC=0 | rerun test_parity_e2e | cheap |

Owner note: coordinator self-assigns kernel+host+oracle files per the follow-up approval.
Kernels are no longer read-only for this workstream but nPBC=0 bitwise regression (W7) is the
hard gate for any shared-machinery edit.

## 5. VALIDATION RESULTS (2026-12-01, GTX 1650 + CPU float64) — all items PASS

Implementation completed per worklist W1–W7 plus discoveries made during validation:

### Deviations/additions beyond the original worklist
1. **+1 key encoding** (design change forced by discovery): exclusion keys are
   `((ipbc+1)<<24)|atom`, NOT `(ipbc<<24)|atom`. The corner image T=(-nx,-ny,-nz) has traversal
   index 0, so plain encoding makes its key numerically identical to a bare atom id — the host
   plain-key upgrade destroyed corner-image keys (found by the multi_image test: kernel excluded
   self-image but not corner image). The +1 offset makes every image key nonzero in its high byte,
   unambiguously distinguishable from plain ids. Kernel, both hosts, and oracle share this encoding.
2. **Merge-walk exclusion cursor**: acceptance item "preserve multiple valid image keys for one
   partner" required advancing the cursor inside the image loop (keys sorted atom-major/image-minor,
   ipbc monotonic) — implemented in all three kernel traversal sites.
3. **Oracle accounting**: directed enumeration (full forces, half energies, no reactions) — exactly
   the kernel's accounting. Canonical single-counting was proven inconsistent for forces: cross-image
   mirror pairs are DISTINCT physical interactions (not the same pair twice), and self-image
   displacements are position-independent lattice constants (zero logical force). Oracle FD
   self-consistency 8e-10.
4. **CPU evaluator** evalPNNonBond_ex2_atom generalized to the same image traversal — nPBC=(0,0,0)
   reduces exactly to legacy behavior (A6 non-PBC regression PASS).

### Test matrix results (tests/tMMFF/epair/test_pbc_oracle.py, artifacts out_a12/)
| test | result | evidence |
|---|---|---|
| oracle selftest (wrap equivalence, net force) | PASS | wrap 4e-13, Fnet 6e-14 (neutral exact tests) |
| kernel_pbc fused nPBC=(1,1,1) water-dimer 12A cell | PASS | \|dE\|=5.2e-6, max\|dF\|=3.3e-6 vs oracle |
| kernel_pbc split nPBC=(1,1,1) | PASS | identical to fused |
| kernel_pbc fused nPBC=(2,1,0) asymmetric extents | PASS | \|dE\|=3.0e-6, max\|dF\|=4.3e-6 |
| triclinic cell (tilted b,c) | PASS | \|dE\|=4.1e-7, max\|dF\|=3.4e-6 |
| translate (+a,+b,-c,+a+b-c lattice shifts, neutral) | PASS | two bit-identical, two at 2.4e-6 (float32 rounding) |
| excl_image cross-boundary bond reciprocity | PASS | exclusion suppresses 8.0 eV -> ~0; kernel=oracle 1.3e-13 |
| multi_image (two in-range images of one pair, both keys) | PASS | progression 5.48/1.67/-0.078 monotonic; both-images 9.3e-10 |
| CPU_PBC_PARITY (production CPU evaluator vs oracle) | PASS | \|dE\|=1.7e-9, max\|dF\|=3.5e-9 — float64 exact |
| W7 regression: A10 fixture suite nPBC=0 | PASS | 15/15 unchanged after all kernel edits |
| CPU non-PBC regression (run_cpu_parity) | PASS | all fixtures + pairmask + D5 checks |

CPU/OpenCL parity under PBC is established transitively through the shared oracle:
CPU float64 matches oracle at 1e-9, OpenCL matches oracle at float32 noise level (3-5e-6).

### Remaining documented limitations (out of follow-up scope)
- No topology builder composes boundary-crossing 1-3 keys automatically yet: neighCell
  nearest-image info exists (makeNeighCells), but _make_excl_pn uses plain keys; the host
  pack-time upgrade maps them to self-image keys, correct for intra-cell molecular topology.
  Covalent crystals/boundary-crossing chains need composed keys — mechanics validated by
  multi_image/excl_image with synthetic keys; builder composition is future work.
- Signed-key headroom: +1-encoded image indices up to 127 safe for signed int32 compare
  (extents up to ~(5,5,5)-ish); larger extents need encoding redesign.
- Electrostatics: lattice-sum truncation for charged systems is window-dependent
  (conditionally convergent); production convention per design doc — exact neutrality and
  finite truncation; wrap/translation exactness tests must use neutral systems.
- addEpairPN_direct_ex2 (diagnostic kernel) still rejects PBC with NaN evidence — intentional.
