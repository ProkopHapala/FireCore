# USER

I need to orient myself back in my monte carlo solver @hubbard.cl @HubbardSolver.py @run_Hubbard.py 

read also related documentation here
@HubbardSolver.md @HubbardSolver_new.md 

1) Make list of all kernels what wach kernel does, how they differs, explain the physical principles behind it including equations
2) tell me which kernels from @hubbard.cl are currently used in production runs from @run_Hubbard.py ?
3) tell me which is most efficient method considering performance (speed of convergence) and robustness

---

# GPG-5.1-Codex

### 1) Kernels in [pyBall/OCL/cl/hubbard.cl](cci:7://file:///home/prokop/git/FireCore/pyBall/OCL/cl/hubbard.cl:0:0-0:0), what they do, and physical model
- `eval_coupling_matrix` – Dense pairwise distance and interaction table. For each (i,j) it writes `Rij` = |ri−rj| and `Wij` via image-charge Coulomb `2*C*(1/r_rr − 1/r_ri)` with mirror plane at `zMirror`. Supports later brute-force kernels. @pyBall/OCL/cl/hubbard.cl#95-124  
  - Physics: Hubbard/Ising coupling term `Σ_{i<j} n_i n_j W_ij`.
- `eval_Oriented_Hopping` – Per tip/site tunneling amplitude with oriented orbitals. Computes rotated px/py components and exponential decay. Feeds tunneling/current estimates. @pyBall/OCL/cl/hubbard.cl#126-152  
  - Physics: tunneling weight `T ∝ e^{-decay r} (C_s + C_px·d̂_a + C_py·d̂_b)`.
- `solve_minBrute_fly` – Brute-force ground-state search (exact, on-the-fly W_ij). One work-group per tip, enumerates all 2^{nSingle} occupations, accumulates on-site + interaction energy, finds min, and computes currents for that min. No pre-stored W matrix; computes interactions on the fly. @pyBall/OCL/cl/hubbard.cl#154-269  
  - Physics: energy `E = Σ_i n_i (E_i + V_tip) + Σ_{i<j} n_i n_j W_ij`; currents `I_occ/unoc = Σ_i n_i e^{-tipDecay r_i}` / Σ_i (1−n_i) e^{-tipDecay r_i}.
- `solve_minBrute_boltzmann` – Brute-force Boltzmann averaging (single-pass). Enumerates all states, keeps running Emin, Z, and weighted currents; then reduces to group Emin and averaged currents. Uses on-the-fly W. @pyBall/OCL/cl/hubbard.cl#290-421  
  - Physics: partition function `Z = Σ_s e^{-βE_s}`, observables ⟨I⟩ = Σ_s I_s e^{-βE_s} / Z.
- `solve_local_updates` – Collaborative Monte Carlo local descent per tip. One work-group per tip; shared bitmask state. Each iteration every lane proposes a flip, best dE is chosen and applied (Metropolis/anneal hook). After nIter, writes energy/current and occ bitmask. Supports neighbor interactions via sparse W. @pyBall/OCL/cl/hubbard.cl#528-694  
  - Physics: same Hubbard energy; move set is single-site flips with greedy (or annealed) acceptance.
- `solve_MC_2phase` – Ping-pong global–local MC. For each tip, pick a starting config (best / neighbor / random per cumulative probs), run `nLocalIter` local greedy descent, evaluate total E, and keep the better of trial vs incoming (occ_in/E_in). Designed for outer Python loop swapping A/B buffers and changing seeds. @pyBall/OCL/cl/hubbard.cl#789-873  
  - Physics: stochastic basin-hopping over the same energy; exploration via random reset and neighbor inheritance.
- `solve_MC_neigh` – Single-kernel hybrid MC with neighbor sharing. For each tip, repeats global steps: choose start config from {best, random, neighbor} by probs; run `nLocalIter` greedy local flips (best dE<0); update best if improved; optional anneal hook. Also computes currents. @pyBall/OCL/cl/hubbard.cl#877-950  
  - Physics: same energy; exploration uses spatial neighbor copying to escape local minima.

Shared energy model (all kernels): `E = Σ_i n_i Esite_i + Σ_{i<j} n_i n_j W_ij` (Esite already includes tip potential; W sparse or on-the-fly). Currents typically `I_occ = Σ_{occ} T_i`, `I_unoc = Σ_{unocc} T_i`.  

### 2) Which kernels are used in `pyBall/OCL/run_Hubbard.py` “production” runs
- The current demo path in `demo_local_update` calls the **two-phase MC driver** `solver.solve_mc_2phase`, which launches the **`solve_MC_2phase`** kernel repeatedly in a Python loop (ping-pong buffers). @pyBall/OCL/run_Hubbard.py#676-686, @pyBall/OCL/HubbardSolver.py#596-695, @pyBall/OCL/HubbardSolver.py#292-336  
- The single-kernel hybrid **`solve_MC_neigh`** is used by `solver.solve_mc` (not invoked in the shown demo, but available). @pyBall/OCL/HubbardSolver.py#506-595, @pyBall/OCL/HubbardSolver.py#255-290  
- `solve_local_updates` is allocated in the demo but currently commented out in favor of the MC solvers. @pyBall/OCL/run_Hubbard.py#667-674  
- The brute-force kernels (`solve_minBrute_fly`, `solve_minBrute_boltzmann`) are not called in `demo_local_update`; they are wired via `setup_solve_minBrute_fly` for other experiments. @pyBall/OCL/HubbardSolver.py#188-203  
Summary: In the provided “production” demo, the active kernel is `solve_MC_2phase`; `solve_MC_neigh` is the alternate MC path; `solve_local_updates` and brute-force kernels are presently unused.

### 3) Efficiency vs robustness
- Fastest / best convergence for large systems: **`solve_MC_2phase`**  
  - Pros: ping-pong buffers enable coarse global moves (random/neighbor/best) plus local greedy descent; outer Python loop can adjust seeds and probabilities per phase. Good balance of exploration and exploitation; keeps best-so-far energy. Parallelism across tips and within local descent.  
  - Cons: Needs two buffers and outer-loop orchestration; still heuristic (no detailed balance).
- Second: **`solve_MC_neigh`**  
  - Pros: Single kernel, neighbor sharing, local greedy steps; simpler launch.  
  - Cons: Less exploration than 2-phase; acceptance only for dE<0 unless anneal enabled; may stall in local minima.
- Greedy only: **`solve_local_updates`**  
  - Pros: Simple, collaborative best-move-per-iter; low overhead.  
  - Cons: Pure descent (unless simulated annealing hook is enabled); easily trapped; no neighbor/best sharing.
- Exact but exponential: **`solve_minBrute_fly`** (ground state) and **`solve_minBrute_boltzmann`** (finite-T averages).  
  - Pros: Exact for small nSingle; robust and deterministic.  
  - Cons: Exponential cost (2^{nSingle}); practical only for very small site counts (≤20–24 depending on GPU).

Given the current code paths and typical lattice sizes (nSite up to 256 in MC), the most performant and robust option is the 2-phase MC (`solve_MC_2phase`) with well-chosen probabilities and enough global steps; use `solve_MC_neigh` when you want a simpler single-launch variant; fall back to `solve_local_updates` for quick greedy sweeps; brute-force kernels only for tiny systems or validation.

Let me know if you want quick recipes for probability settings or annealing hooks, or a shortlist of parameters to tweak for speed vs quality.