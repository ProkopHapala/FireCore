# Agent_4 handoff report — independent FitREQH epair goldens

Packet: `doc/Tasks/HbondEpair/agent04_goldens.md`  
Reference repository: `/home/prokophapala/git/FireCore-fitREQH`  
Pinned reference commit: `34bc2664ac547926759403f627cc0b829b711adb`  
FireCore output owner: `tests/tMMFF/epair/gen_goldens.py`, `tests/tMMFF/epair/goldens/`, `tests/tMMFF/epair/out_a4/`

## 1. Executive summary

Agent_4 generated independent frozen-fixture reference goldens from the pinned FitREQH implementation. The goldens contain complete inputs, deterministic synthetic type coefficients, explicit component energies, per-pair SR records, finite-difference SR force oracles, structural symmetry checks, provenance, and regeneration instructions.

The synthetic numerical-parity acceptance gate is satisfied:

- SR/Hcorr channel mapping verified by isolated nonzero reference runs.
- Five goldens generated and documented.
- Fragment-swap agreement is at floating-point roundoff.
- Close dummy-dummy SR contributions are exactly zero.
- Zero-real-weight SR contributions are exactly zero.
- Per-pair SR sums reproduce the system SR energy to `1.084e-19 eV` or exactly zero difference.
- Regeneration comparison reproduced all 60 arrays per fixture with maximum difference `0.0`.

Physical fitted-parameter validation remains pending because no authoritative Paolo/fitted SR4 bundle with complete type mapping, scales, units and fit provenance was found in the pinned checkout.

## 2. Scope and write discipline

Files written by Agent_4 inside FireCore are confined to the packet-owned paths:

- `tests/tMMFF/epair/gen_goldens.py`
- `tests/tMMFF/epair/goldens/`
- `tests/tMMFF/epair/out_a4/`

The reference tree `/home/prokophapala/git/FireCore-fitREQH` was used read-only. No build products or generated files were written into that tree. The reference library and the small test-local adapter were compiled in `/tmp/firecore_a4_fitreqh_build`.

`task_master.md` was not edited.

## 3. Reference checkout state and build provenance

The reference commit was verified before generation:

```text
34bc2664ac547926759403f627cc0b829b711adb
```

`git status --short` in the reference checkout showed untracked files but no tracked modifications. The complete status is recorded in:

```text
tests/tMMFF/epair/out_a4/fixture_provenance.txt
```

Build information is recorded in:

```text
tests/tMMFF/epair/out_a4/build_info.txt
```

Compiler and flags:

```text
g++ -std=c++20 -O2 -fPIC -fno-strict-aliasing -w -shared
```

Include paths:

```text
-I/home/prokophapala/git/FireCore-fitREQH/cpp/common
-I/home/prokophapala/git/FireCore-fitREQH/cpp/common/math
-I/home/prokophapala/git/FireCore-fitREQH/cpp/common/molecular
-I/home/prokophapala/git/FireCore-fitREQH/cpp/common/dataStructures
```

Exact reference compile command:

```bash
g++ -std=c++20 -O2 -fPIC -fno-strict-aliasing -w -shared \
  /home/prokophapala/git/FireCore-fitREQH/cpp/libs/Molecular/FitREQ_PN_lib.cpp \
  -o /tmp/firecore_a4_fitreqh_build/libFitREQ_PN_lib.so \
  -I/home/prokophapala/git/FireCore-fitREQH/cpp/common \
  -I/home/prokophapala/git/FireCore-fitREQH/cpp/common/math \
  -I/home/prokophapala/git/FireCore-fitREQH/cpp/common/molecular \
  -I/home/prokophapala/git/FireCore-fitREQH/cpp/common/dataStructures
```

Exact adapter compile command:

```bash
g++ -std=c++20 -O2 -fPIC -fno-strict-aliasing -w -shared \
  /tmp/firecore_a4_fitreqh_build/fitreq_pn_a4_adapter.cpp \
  -o /tmp/firecore_a4_fitreqh_build/libfitreq_pn_a4_adapter.so \
  -I/home/prokophapala/git/FireCore-fitREQH/cpp/common \
  -I/home/prokophapala/git/FireCore-fitREQH/cpp/common/math \
  -I/home/prokophapala/git/FireCore-fitREQH/cpp/common/molecular \
  -I/home/prokophapala/git/FireCore-fitREQH/cpp/common/dataStructures
```

## 4. Exact model settings

The full reference model settings are:

| setting | value | meaning |
|---|---:|---|
| `ivdW` | 4 | Morse real-real vdW reference term |
| `iCoul` | 1 | point-charge Coulomb reference term |
| `iHbond` | 2 | H2 hydrogen-bond correction reference term |
| `Epairs` | 1 | epair interactions enabled |
| `iEpairs` | 4 | SR4 epair interaction |
| `kMorse` | 1.7 | Morse exponent parameter |
| `Lepairs` | 0.5 Å | frozen epair lever arm |
| `SRcut` | 1.5 Å | SR4 cutoff |
| `SR4m` | 2 | SR4 polynomial exponent |
| `SR4n` | 2 | SR4 polynomial exponent |
| `bPN` | true | recorded reference PN flag |
| `svdW` | 1.0 | full-model vdW scale |
| `sCoul` | 1.0 | full-model Coulomb scale |
| `sHcorr` | 1.0 | full-model Hcorr scale |
| `sEpairs` | 1.0 | full-model SR scale |

For the isolated SR force oracle:

```text
svdW=0, sCoul=0, sHcorr=0, sEpairs=1
```

All other settings are unchanged.

Caveat: `bPN=true` is recorded as required, but in the pinned reference the direct `evalEnergyComponents()` implementation does not appear to branch on `bPN`; the direct component evaluator itself is the oracle used here.

## 5. Charge policy

Contract D4 was enforced:

- every dummy charge is exactly zero;
- no charge is transferred between dummies and hosts;
- host/real charges are unchanged;
- exported effective real charges equal the supplied xyz charges exactly.

For scan-derived fixtures, real positions and charges copied from the source frame were verified with maximum error exactly `0.0`. For all fixtures the NPZ array `charges_effective` contains zero at every dummy slot.

The test-local adapter does not call `fillTempArrays()` when evaluating perturbed force-oracle coordinates. It passes explicit frozen positions and explicit charges directly to `FitREQ_PN::evalEnergyComponents()`.

## 6. Synthetic coefficient table

The goldens use a deterministic synthetic REQH table, not fitted physical parameters. The table is embedded in `gen_goldens.py` and exported into every NPZ as `type_names_present`, `type_table_ids`, and `type_table_REQH`.

For SR4:

- dummy `x` is SR amplitude 0;
- dummy `w` is SR amplitude 1;
- real `w` is the real source weight;
- dummy `z`/charge is exactly zero by contract D4.

| type | R/x | E/y | Q/z | H/w |
|---|---:|---:|---:|---:|
| `O_3` | 1.7500 | 0.0510 | 0.0 | -0.30 |
| `H_O` | 1.4430 | 0.0440 | 0.0 | 0.20 |
| `O_2` | 1.7500 | 0.0510 | 0.0 | -0.25 |
| `C_2` | 1.9255 | 0.0675 | 0.0 | 0.12 |
| `H_a` | 1.4430 | 0.0440 | 0.0 | 0.00 |
| `F_` | 1.6820 | 0.0466 | 0.0 | -0.28 |
| `H_F` | 1.4430 | 0.0440 | 0.0 | 0.22 |
| `E_O_3` | 0.0400 | 0.0000 | 0.0 | -0.090 |
| `E_H_O` | -0.0250 | 0.0000 | 0.0 | 0.060 |
| `E_O_2` | -0.0300 | 0.0000 | 0.0 | -0.070 |
| `E_F_` | 0.0200 | 0.0000 | 0.0 | 0.050 |
| `E_H_F` | -0.0150 | 0.0000 | 0.0 | 0.055 |

The signs intentionally produce attractive and repulsive signed SR4 contributions. `H_a` has zero real SR weight for the zero-weight test.

## 7. Fixture inventory and provenance

Fixture provenance was written before any energy evaluation.

### F1 — water dimer

- Golden: `tests/tMMFF/epair/goldens/F1_water_dimer.npz`
- Input copy: `tests/tMMFF/epair/goldens/inputs/F1_water_dimer.xyz`
- Source: `/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split/H2O-A1_H2O-D1-y.xyz`
- Real source path: `/home/prokophapala/Desktop/CARBSIS/wb97m-split/H2O-A1_H2O-D1-y.xyz`
- Frames in source scan: 703
- Selected zero-based frame index: 6
- Frame comment: `# n0 3 Etot -.11535894535129957491 x0 01.70 z 00`
- Raw scan `Etot` token: `-.11535894535129957491` — preserved as provenance, not interpreted as a model-energy target
- Source SHA256: `05dc24380c0ee509c0a71a43561cbd6ed5652eeb6ce378802fc4d882e92998e3`
- Extracted input SHA256: `e8c1b62f7e56d56335b0ae4444daea6e36a1871aec8959d7f04ad8d01f37f176`
- Layout: 6 real atoms + 8 dummies = 14 augmented atoms
- Reference split: `n0=7` augmented entries in fragment 1, 7 in fragment 2

### F2 — CH2O···HF contact

- Golden: `tests/tMMFF/epair/goldens/F2_ch2o_hf.npz`
- Input copy: `tests/tMMFF/epair/goldens/inputs/F2_ch2o_hf.xyz`
- Source: `/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split/CH2O-A1_HF-D1-y.xyz`
- Real source path: `/home/prokophapala/Desktop/CARBSIS/wb97m-split/CH2O-A1_HF-D1-y.xyz`
- Frames in source scan: 703
- Selected zero-based frame index: 6
- Frame comment: `# n0 4 Etot -.28255457193889222535 x0 01.70 z 00`
- Raw scan `Etot` token: `-.28255457193889222535` — preserved as provenance, not interpreted as a model-energy target
- Source SHA256: `f0811f7bea7ccf66ad2e4b1d4862ceb8c4bf490ea8dfa5e06bae44bbe6ef5860`
- Extracted input SHA256: `57a5d811f672b0f21c43ec8c95b9dd1e87e5cfdcb31c149ec788448f4b868074`
- Layout: 6 real atoms + 4 dummies = 10 augmented atoms
- Reference split: `n0=6` augmented entries in fragment 1, 4 in fragment 2

### F3 — synthetic mixed-sign case

- Golden: `tests/tMMFF/epair/goldens/F3_synthetic_mixed.npz`
- Construction input: `tests/tMMFF/epair/goldens/inputs/synthetic_cases.json`
- Synthetic JSON SHA256: `f53fa6d199aa6d9120473d2a456cec264340df9215e55912d74a75d63c59653b`
- Layout: 4 real atoms + 4 dummies = 8 augmented atoms
- Purpose: nonzero mixed dummy-real interactions with both positive and negative SR4 pair energies
- Active mixed rows within cutoff: 6 total; 5 positive-energy and 1 negative-energy rows

### F4 — synthetic zero-real-weight case

- Golden: `tests/tMMFF/epair/goldens/F4_synthetic_zero_weight.npz`
- Construction input: `tests/tMMFF/epair/goldens/inputs/synthetic_cases.json`
- Layout: 2 real atoms + 1 dummy = 3 augmented atoms
- Purpose: verify that a real type with zero SR weight gives exactly zero mixed SR energy even inside cutoff

### F5 — synthetic close dummy-dummy case

- Golden: `tests/tMMFF/epair/goldens/F5_synthetic_dummy_zero.npz`
- Construction input: `tests/tMMFF/epair/goldens/inputs/synthetic_cases.json`
- Layout: 2 real atoms + 2 dummies = 4 augmented atoms
- Purpose: verify exact zero dummy-dummy interaction for a close dummy-dummy contact

## 8. Channel-mapping verification

Evidence file:

```text
tests/tMMFF/epair/out_a4/channel_mapping.txt
```

The mapping was verified before downstream golden evaluation using isolated nonzero channel runs on F1.

### SR-only run

Settings isolation: `iHbond=0`, `sHcorr=0`, `sEpairs=1`, with vdW/Coulomb scales zeroed.

Result:

```text
total          = -5.5164350156595900e-04
Coul           =  0.0000000000000000e+00
vdW            =  0.0000000000000000e+00
arg4(Hlabel)   =  0.0000000000000000e+00
arg5(Elabel)   = -5.5164350156595900e-04
```

### Hcorr-only run

Settings isolation: `iHbond=2`, `sHcorr=1`, `sEpairs=0`, with vdW/Coulomb scales zeroed.

Result:

```text
total          = -4.1667968016210850e-03
Coul           =  0.0000000000000000e+00
vdW            =  0.0000000000000000e+00
arg4(Hlabel)   = -4.1667968016210850e-03
arg5(Elabel)   =  0.0000000000000000e+00
```

### Verdict

When `getEs_components()` is called in the Python-wrapper order:

- physical Hcorr is written to the 4th pointer argument;
- physical Epairs/SR is written to the 5th pointer argument.

Thus the Python wrapper's local labels are correct. The C++ declaration parameter names are misleading for direct callers; following those names literally swaps the channels. This verifies review section 1.2 point 5.

The goldens use the explicit adapter output order:

```text
[Coul, vdW, Hcorr, Epairs]
```

rather than relying on positional C++ parameter names.

## 9. Frozen-coordinate and reconstruction checks

Scan-derived epairs were reconstructed by the reference loader as:

```text
r_dummy = r_host + dir_unit * Lepairs
```

with `Lepairs=0.5 Å`.

Maximum observed errors:

| fixture | reconstruction max error | dummy length minus 0.5 Å max abs | real-position copy error | real-charge copy error |
|---|---:|---:|---:|---:|
| F1 | `1.110e-16` | `5.551e-17` | `0.0` | `0.0` |
| F2 | `0.0` | `0.0` | `0.0` | `0.0` |
| F3 | `0.0` | `0.0` | `0.0` | `0.0` |
| F4 | `0.0` | `0.0` | `0.0` | `0.0` |
| F5 | `0.0` | `0.0` | `0.0` | `0.0` |

The positions in the goldens are frozen independent oracle coordinates. No spring relaxation or MD reconstruction is part of the golden evaluation.

## 10. Energy decomposition results

The full-model component energies below use the verified explicit component order `[Coul, vdW, Hcorr, Epairs]`. Units are eV.

| fixture | `E_Coul` | `E_vdW` | `E_Hcorr` | `E_Epairs` | `E_total` |
|---|---:|---:|---:|---:|---:|
| F1 water dimer | `-2.6408905396789006e-01` | `3.1870835228629507e-01` | `-4.1667968016210850e-03` | `-5.5164350156595900e-04` | `4.9900858015217965e-02` |
| F2 CH2O···HF | `-2.2652068457843144e-01` | `3.4027606831092927e-01` | `-3.4281158775473137e-03` | `-2.7871776000000011e-03` | `1.0754009025495052e-01` |
| F3 synthetic mixed | `-8.7891898973868815e-02` | `9.8967679669660544e+00` | `-1.4204646662267541e-02` | `-3.0224937338820292e-03` | `9.7916489275960359e+00` |
| F4 zero weight | `7.9998027175000014e-02` | `1.5441385326367176e+00` | `0.0000000000000000e+00` | `0.0000000000000000e+00` | `1.6241365598117177e+00` |
| F5 dummy zero | `0.0000000000000000e+00` | `3.4843306461119802e+01` | `0.0000000000000000e+00` | `-2.2228081777777776e-02` | `3.4821078379342026e+01` |

The large positive vdW energies in F3–F5 are a consequence of deliberately small synthetic separations and are not used as physical predictions. The SR oracle values remain small and are the relevant golden target for the epair port.

## 11. Per-pair SR verification

For each fixture the golden contains every directed cross-fragment pair `(i in fragment2, j in fragment1)`, including entries outside the cutoff. Pair roles are:

- `0`: real-real
- `1`: mixed dummy-real
- `2`: dummy-dummy

The isolated SR total is compared against the sum of exported mixed and dummy-dummy pair SR rows.

| fixture | mixed rows | active rows within cutoff | SR-only total | exported pair sum | absolute pair-sum difference |
|---|---:|---:|---:|---:|---:|
| F1 | 24 | 3 | `-5.5164350156595900e-04` | `-5.5164350156595889e-04` | `1.084e-19` |
| F2 | 12 | 2 | `-2.7871776000000011e-03` | `-2.7871776000000011e-03` | `0.000e+00` |
| F3 | 8 | 6 | `-3.0224937338820292e-03` | `-3.0224937338820292e-03` | `0.000e+00` |
| F4 | 1 | 1 | `0.0000000000000000e+00` | `0.0000000000000000e+00` | `0.000e+00` |
| F5 | 2 | 2 | `-2.2228081777777776e-02` | `-2.2228081777777776e-02` | `0.000e+00` |

In F3, active mixed SR rows include both signs:

- positive rows: 5
- negative rows: 1

This covers the nonzero mixed attraction/repulsion requirement.

## 12. Finite-difference SR force oracle

The force oracle is a central finite difference of the compiled reference SR4 energy:

```text
F = -dE_SR/dx
```

Step sizes:

- primary `h=1e-4 Å`, stored as `force_sr` and `force_sr_h4`
- comparison `h=1e-5 Å`, stored as `force_sr_h5`

Every Cartesian coordinate of every atom is perturbed independently, including dummy coordinates. Positions are passed directly to the compiled energy evaluator as frozen independent coordinates. The wrapper-level reconstruction path is not re-run during perturbation.

This is a numerical oracle, not an analytic reference force implementation.

Step-size comparison:

| fixture | max abs `force_sr_h4-force_sr_h5` eV/Å | net force from h4 | largest net-torque magnitude component |
|---|---:|---|---:|
| F1 | `8.760e-10` | `(-5.421e-16, 0.000e+00, 0.000e+00)` | `5.443e-20` |
| F2 | `2.355e-10` | `(0,0,0)` | `9.156e-15` |
| F3 | `4.570e-10` | `(0.000e+00, -4.337e-15, -4.337e-15)` | `1.923e-10` |
| F4 | `0.000e+00` | `(0,0,0)` | `0.0` |
| F5 | `9.947e-11` | `(0,0,0)` | `0.0` |

The larger F3 torque residual is consistent with finite-difference noise and the measured step-size difference; it is not a hidden nonzero physical torque.

## 13. Structural symmetry and exact-zero tests

### Fragment-swap symmetry

The two augmented fragments were exchanged in ordering, with host indices remapped to the swapped layout. Total energy must be invariant.

| fixture | fragment-swap absolute energy difference |
|---|---:|
| F1 | `1.110e-16` |
| F2 | `5.551e-17` |
| F3 | `0.000e+00` |
| F4 | `0.000e+00` |
| F5 | `0.000e+00` |

### Dummy-dummy exact zero

Close dummy-dummy cross rows were explicitly checked. Their SR contribution is exactly zero:

| fixture | close dummy-dummy rows | max abs dummy-dummy `pair_Epairs` |
|---|---:|---:|
| F1 | 2 | `0.000e+00` |
| F2 | 1 | `0.000e+00` |
| F3 | 3 | `0.000e+00` |
| F4 | 0 | `0.000e+00` |
| F5 | 1 | `0.000e+00` |

### Zero-real-weight exact zero

F4 contains a mixed pair involving real type `H_a`, whose synthetic real SR weight is exactly zero. The pair is inside cutoff and its SR contribution is exactly zero. The SR total and all SR forces for F4 are exactly zero.

## 14. NPZ files and schema documentation

Golden files:

```text
tests/tMMFF/epair/goldens/F1_water_dimer.npz
tests/tMMFF/epair/goldens/F2_ch2o_hf.npz
tests/tMMFF/epair/goldens/F3_synthetic_mixed.npz
tests/tMMFF/epair/goldens/F4_synthetic_zero_weight.npz
tests/tMMFF/epair/goldens/F5_synthetic_dummy_zero.npz
```

Schema documentation:

```text
tests/tMMFF/epair/goldens/README.md
```

Each NPZ currently contains 60 arrays/scalars. Important groups are:

### Geometry and topology

- `positions` `(n,3) float64`: frozen oracle coordinates including dummies, Angstrom
- `positions_real_source` `(n,3) float64`: original real positions, NaN in dummy slots
- `types` `(n,) int32` and `atom_type_names` `(n,) str`
- `is_dummy` `(n,) bool`
- `host` `(n,) int32`, `-1` for real atoms
- `epair_bonds` `(nep,2) int32`, `(host,dummy)`
- `epair_dirs` `(nep,3) float64`, unit directions
- `n0` int32 augmented fragment-1 length
- `charges_effective` `(n,) float64`

### Type coefficients

- `type_names_present`
- `type_table_ids`
- `type_table_REQH` `(ntype,4)`

### Settings and provenance

- `ivdW`, `iCoul`, `iHbond`, `iEpairs`
- `SR4m`, `SR4n`, `SRcut`, `Lepairs`, `kMorse`
- `scales_vdW_Coul_Hcorr_Epairs`
- `reference_commit`
- `input_sha256`
- `geometry_sha256`
- `metadata_json`, including complete model dictionary and scan-frame provenance

### Energies

- `E_Coul_ref`
- `E_vdW_ref`
- `E_Hcorr_ref`
- `E_Epairs_ref`
- `E_total_ref`
- `E_Epairs_sr_only`

### Pair rows

- `pair_i`, `pair_j`
- `pair_role`
- `pair_distance`
- `pair_within_cutoff`
- `pair_Coul`, `pair_vdW`, `pair_Hcorr`, `pair_Epairs`

### Force oracle and checks

- `force_sr`
- `force_sr_h4`
- `force_sr_h5`
- `fd_h_used`, `fd_h_alt`
- `fd_maxabs_diff_h4_h5`
- `fd_net_force`, `fd_net_torque`
- `fragment_swap_E_total`, `fragment_swap_absdiff`
- `reconstruction_maxerr`
- `dummy_length_minus_Lepairs_maxabs`
- `realpos_copy_maxerr`
- `realcharge_copy_maxerr`

## 15. Regeneration reproducibility

Exact regeneration command:

```bash
cd /home/prokophapala/git/FireCore/tests/tMMFF/epair
PYTHONUNBUFFERED=1 python3 -u gen_goldens.py
```

The script:

1. verifies the pinned reference commit;
2. writes fixture provenance before energy evaluation;
3. rebuilds the pinned reference and adapter in `/tmp/firecore_a4_fitreqh_build`;
4. verifies channel mapping;
5. reconstructs and validates fixtures;
6. evaluates full components, isolated SR, pairs, FD forces, fragment swap and zero cases;
7. compares pre-existing NPZ arrays/metadata against newly computed arrays before overwrite;
8. aborts loudly on mismatch.

Final regeneration comparison:

```text
F1_water_dimer: reproduced compared_arrays=60 max_abs_diff=0.000e+00
F2_ch2o_hf: reproduced compared_arrays=60 max_abs_diff=0.000e+00
F3_synthetic_mixed: reproduced compared_arrays=60 max_abs_diff=0.000e+00
F4_synthetic_zero_weight: reproduced compared_arrays=60 max_abs_diff=0.000e+00
F5_synthetic_dummy_zero: reproduced compared_arrays=60 max_abs_diff=0.000e+00
```

Numeric comparison tolerance is `2e-12` absolute/relative. NPZ zip bytes are not required to be bitwise reproducible because zip serialization metadata is not part of the scientific contract. Arrays and metadata are the reproducibility contract.

## 16. Artifact index

Generator:

```text
tests/tMMFF/epair/gen_goldens.py
```

Goldens and inputs:

```text
tests/tMMFF/epair/goldens/README.md
tests/tMMFF/epair/goldens/F1_water_dimer.npz
tests/tMMFF/epair/goldens/F2_ch2o_hf.npz
tests/tMMFF/epair/goldens/F3_synthetic_mixed.npz
tests/tMMFF/epair/goldens/F4_synthetic_zero_weight.npz
tests/tMMFF/epair/goldens/F5_synthetic_dummy_zero.npz
tests/tMMFF/epair/goldens/inputs/F1_water_dimer.xyz
tests/tMMFF/epair/goldens/inputs/F2_ch2o_hf.xyz
tests/tMMFF/epair/goldens/inputs/synthetic_cases.json
```

Evidence artifacts:

```text
tests/tMMFF/epair/out_a4/build_info.txt
tests/tMMFF/epair/out_a4/channel_mapping.txt
tests/tMMFF/epair/out_a4/fixture_provenance.txt
tests/tMMFF/epair/out_a4/golden_summary.txt
tests/tMMFF/epair/out_a4/agent04_handoff_report.md
```

## 17. Blockers and caveats

1. **Physical fitted-parameter validation is pending.** No authoritative Paolo/fitted SR4 coefficient bundle with complete type mapping, scales, units and fit provenance was found in the pinned reference checkout. Candidate files observed but not accepted as an authoritative bundle:

   ```text
   /home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ/dofSelection_MorseSR_H2O_epairOnly-PN.dat
   /home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ/dofSelection_saved.dat
   /home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ/dofSelection_saved_Fit1.dat
   ```

2. The current goldens are valid for software/numerical parity with the embedded synthetic coefficient table. They are not physical transfer-validation goldens.

3. Scan source paths in the reference checkout are symlinks to `/home/prokophapala/Desktop/CARBSIS/wb97m-split/`; both logical and real paths plus hashes are recorded.

4. The force arrays are finite-difference numerical oracles at fixed independent coordinates. They are not analytic force references and are not a production MD reconstruction/Jacobian model.

5. The direct reference component evaluator used here computes cross-fragment interaction energies for the frozen augmented two-fragment layouts. Intramolecular production eligibility/exclusions are a separate C1/D3 integration concern.

## 18. Acceptance statement

The Agent_4 synthetic acceptance gate is satisfied:

- channel mapping verified with nonzero isolated-channel evidence;
- complete goldens and schema documentation generated;
- regeneration reproduces all arrays/metadata exactly within the stated tolerance;
- fragment-swap test passes numerically;
- dummy-dummy zero test passes exactly;
- zero-real-weight test passes exactly;
- deterministic synthetic coefficients support handoff to A6 and A10.

Physical validation remains explicitly blocked only by the missing authoritative fitted parameter bundle.
