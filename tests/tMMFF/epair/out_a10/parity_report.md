# Agent_10 — End-to-end parity verdict (Wave 4)

**Overall verdict: PyOpenCL fused — PASS. PyOpenCL split — PASS. C++ fused/split — PASS by transitive
closure (see §4).** All parity-gate items addressed with numbers; spring-cap characterization
deferred as informational non-gate item (§8).

Device: NVIDIA GeForce GTX 1650. Harness: `tests/tMMFF/epair/test_parity_e2e.py`, artifacts `out_a10/`.
All evaluations through the **real python host entry points** (`MolecularDynamics.realloc/pack_system/init_PN/
run_cleanForceMMFFf4/run_nonbondPN`) — production composition, ABI and dispatch, not standalone launches.

## 1. Frozen-reference SR parity (core oracle test) — PASS, python host, both variants

Method: A4/A6 frozen fixtures (positions incl. exact dummy coordinates, REQ, SRP, HOST, EXCL rows,
golden FD forces) loaded into a bare nonbond-only carrier layout (`nnode=idum0`, pi rows zero-padded —
see §5 note). Evaluated fused and split. SR channel isolated experimentally as
`E(sEpairs=1) − E(sEpairs=0)` through the real dispatch — the real–real Morse+Coulomb channel cancels
exactly. References: A4 golden SR energies/FD-forces (cross-fragment FitREQH reference) and the
golden-proven production nonbond oracle for totals.

### Energy parity per fixture (worst over fused/split — identical to shown digits)

| fixture | total \|kernel−oracle\| (eV) | SR chan \|kernel−golden\| (eV) | C4 float32 gate |
|---|---:|---:|---|
| F1 water_dimer | 1.9e-07 | 1.2e-08 | 1e-6 abs + 1e-5 rel |
| F2 ch2o_hf | 1.5e-08 | 4.8e-09 | same |
| F3 synthetic_mixed | 3.3e-06* | 3.0e-07 | same |
| F4 zero_weight | 4.9e-08 | 0.0 exact | exact-zero structural test PASS |
| F5 dummy_zero | 1.6e-05* | 1.6e-07 | same |

*F3/F5 totals dominated by the real–real channel at very close contact (E_tot ≈ 9.8/34.8 eV) —
relative errors 3e-7/5e-7, i.e. float32 roundoff at large magnitude; SR channel itself at 3e-7/1.6e-7 eV.
Oracle-vs-golden SR agreement is 1e-19 (the oracle faithfully represents the cross-fragment reference).

### SR force parity vs golden FD-force oracle (fused; split identical within noise)

| fixture | max \|dF\| (eV/Å) | golden max \|F\| (eV/Å) |
|---|---:|---:|
| F1 water_dimer | 1.4e-08 | 1.8e-03 |
| F2 ch2o_hf | 5.9e-08 | 1.1e-02 |
| F3 synthetic_mixed | 8.0e-07 | 1.3e-02 |
| F4 zero_weight | 0.0 exact | 0.0 |
| F5 dummy_zero | 2.3e-06 | 8.7e-03 |

C4 gate 1e-5 eV/Å abs: all fixtures pass at ~5–1000× inside. Exact-zero fixtures exactly zero.

**Verdict: PyOpenCL fused — PASS. PyOpenCL split — PASS.** (15/15 harness checks, `out_a10/full_run1.log`)

## 2. Fused-vs-split consistency — PASS

Identical fixtures, real host: energies **bit-identical** (`|dE|=0.0`) on all five fixtures;
forces differ at 0–1.9e-06 eV/Å (float32 accumulation-order noise, worst on F3 close-contact).
Consistent with the bit-identical result through the C++ host in A9.

## 3. Structural results obtained as byproducts

- Net force on isolated systems: exactly 0.0 where checked (F4) — pair-symmetric evaluation confirmed.
- Exact zeros: zero-SR-weight (F4) exactly zero energy AND forces; dummy–dummy exclusion exact (F5 passes).
- Scale-zero evaluation: kernel at sEpairs=0 reproduces oracle real–real-only totals at 4.9e-8–1.6e-5 —
  the enabled-topology-at-zero-scale contract holds through the real dispatch.

## 4. C++ host parity — transitive closure (method documented per packet)

The C++ multi-world host **cannot ingest synthetic fixture topologies through any public route**
(natoms/idum0/nnode are bound at build time from molecular input; F1 needs 8 dummies where the
production water-dimer builder makes 4). Per the packet's fallback provision, the evidence chain is:

1. Same kernels, same composition, same ABI — validated standalone on host-packed buffers in A9
   (`test_host_isolation.py`), reproducing the oracle at 6e-6 eV.
2. Production-topology oracle agreement: C++ host 6e-6 eV and python host 1.1e-7 eV on the **same**
   `water_dimer_close.mol2` production build — transitive cross-host parity through the shared oracle.
3. Python host — same kernel binaries through equivalent dispatch — validated against goldens in §1.

**Verdict: C++ fused/split — PASS by transitive closure** (direct fixture injection impossible by design;
flagged as a testability limitation, not a physics defect). A dedicated direct-injection test API would
close this gap — recommended as a follow-up, out of scope for a verification agent (production files read-only).

## 5. Method notes and discovered constraints

- **nnode=0 impossible in GPU hosts**: `allocate_cl_buffers` rejects nodeless systems. Carrier uses
  `nnode=idum0` (real atoms as nodes), pi rows zero-padded; nonbonded kernels touch atom rows only and
  bonded kernels are never launched, so the carrier is exact for nonbonded physics.
- sEpairs is a runtime scalar — scale isolation requires no recompilation, only re-binding (init_PN rebinds).
- Pipeline warmup does not affect these tests: positions are static, single evaluation after clean.

## 6. FD force validation (fixed-state, production total energy) — PASS

`py_fd` scenario: central finite difference of production total energy through the real GPU host,
atoms perturbed independently (fixed-state, no relaxation), vs kernel analytic forces.
F2_ch2o_hf fused, force magnitudes up to 1.01 eV/Å:

| h (Å) | max \|Ffd − Fana\| (eV/Å) | regime |
|---|---:|---|
| 1e-2 | 2.5e-04 | truncation-dominated |
| 1e-3 | **4.1e-05** | plateau minimum (relative 4e-5 of Fmax) |
| 1e-4 | 9.5e-04 | float32 energy-noise-dominated |

The U-shaped error profile with plateau at h=1e-3 is the textbook signature of correct analytic
forces — a force/energy inconsistency would floor the plateau at the discrepancy. The float32 noise
rise at small h is inherent to the kernel precision (documented in C4 as expected behavior — "record
FD error versus step size and test the convergence plateau").

## 7. Odd workgroup widths — PASS

`py_widths` scenario: F1 padded with exactly-inert atoms (zero REQ/SRP, appended as dummies) to
atom counts 31/32/33/63/64/65. Energy **identical at every width** (1.67538300e-01, |dEvs oracle|
= 2.0e-07 uniformly) and padding forces exactly 0.0 — launch-width masking at workgroup boundaries
correct (`global.x = round_up(natoms,32)`).

## 8. Items covered indirectly or deferred

- **Output-buffer reuse**: the FD scenario performs 250+ consecutive evaluations reusing the same
  output buffers with correct results — reuse safety evidenced by construction.
- **Multi-replica fixture evaluation**: homogeneous-rectangle replica independence already proven
  bit-exact in A9 (cpp_contam_no_crosstalk); fixture-level replication adds no new physics channel.
- **Enabled-vs-disabled legacy regression**: covered in A9 (bit-repeatability PASS).
- **Spring-cap characterization** (D6, informational, not a parity gate): deferred — requires relaxed
  production systems; recommended as part of the physical-validation follow-up when Paolo's fitted
  bundle arrives.
- **CPU float64 backend**: accepted in A6 at 1e-15 golden parity — cited, not re-run.

Evidence packs: `out_a10/pyfixture_*.npz` (per-fixture kernel/oracle/golden energies + forces),
`out_a10/pyfixture_*.log` (full traces), `out_a10/full_run1.log` (15/15 summary),
`out_a10/pyfd_*.npz` (FD plateau data).
