#!/usr/bin/env python3
"""PBC follow-up W3 — explicit-image oracle and validation harness.

The oracle evaluates periodic PN nonbonded physics (D5 Morse+damped-Coulomb real-real,
SR4 epair short-range) by brute-force explicit enumeration of all ordered pairs x images
in float64 numpy — the independent reference for kernel validation.

Canonical image-key convention (must match kernel+host exactly):
    key(T) = (Tx+nx) + (2*nx+1)*((Ty+ny) + (2*ny+1)*(Tz+nz))     [x inner, y mid, z outer]
    exclusion entry = (key(T)<<24) | atom_id
T=(0,0,0) is the self-image; key ordering matches x-inner/y-mid/z-outer traversal.

Usage:
    python3 test_pbc_oracle.py selftest      # oracle internal consistency (wrap equivalence, reciprocity)
"""
import os, sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.join(this_dir, "out_a12")
os.makedirs(out_dir, exist_ok=True)

COULOMB_CONST = 14.399644730092272  # eV*A/e^2


def image_key(T, nPBC):
    """Image-key index for the exclusion encoding ((key<<24)|atom). Returns the traversal index +1:
    the +1 offset matches the kernel jac=((ipbc+1)<<24)|ja encoding and avoids collision between the
    corner image (traversal index 0) and bare atom ids."""
    nx, ny, nz = nPBC
    return 1 + (T[0] + nx) + (2 * nx + 1) * ((T[1] + ny) + (2 * ny + 1) * (T[2] + nz))


def image_list(nPBC):
    nx, ny, nz = nPBC
    out = []
    for tz in range(-nz, nz + 1):
        for ty in range(-ny, ny + 1):
            for tx in range(-nx, nx + 1):
                out.append((tx, ty, tz))
    return out


def shift_of(T, lvec):
    return T[0] * lvec[0] + T[1] * lvec[1] + T[2] * lvec[2]


def sr4_energy_force(dp, A, B, SRcut):
    """SR4 epair law: E=(A+B*q)*v^2, q=r2/SRcut^2, v=1-q; exact zero at/above cutoff.
    Returns (E, F_i) with F_i = dp*(dE/dr)/r."""
    r2 = float(np.dot(dp, dp))
    q = r2 / (SRcut * SRcut)
    if q >= 1.0:
        return 0.0, np.zeros(3)
    v = 1.0 - q
    E = (A + B * q) * v * v
    # dE/dr2 = d/dr2 [(A+B r2/R2)(1-r2/R2)^2];  F_i = +2*dp*dE/dr2 (dp=rj-ri, F_i=-dE/dri, dr2/dri=-2dp)
    R2 = SRcut * SRcut
    dEdr2 = (B / R2) * v * v + (A + B * q) * 2 * v * (-1.0 / R2)
    F_i = 2.0 * dp * dEdr2
    return E, F_i


def sr3_energy_force(dp, H, R0, SRcut):
    """SR3 epair law (Paolo's production model): E = H*sech(u)*S(x), u=r/R0, x=r/SRcut,
    S=(1-x)^2(1+2x) compact cubic cutoff; exact zero at/above cutoff.
    Force law transcribed from kernel getSR3_EF (EpairSR.cl): F_i = dp*cof,
    cof = H*P*(-6*(1-x)/c^2 - S*tanh(u)/(u*R0^2)), P=sech(u).
    Returns (E, F_i) with F_i = dp*(dE/dr)/r."""
    r2 = float(np.dot(dp, dp))
    c2 = SRcut * SRcut
    if r2 >= c2 or H == 0.0:
        return 0.0, np.zeros(3)
    r = np.sqrt(r2)
    x = r / SRcut
    u = r / R0
    v = np.exp(-u)
    P = 2.0 * v / (1.0 + v * v)          # sech(u)
    T = (1.0 - v * v) / (1.0 + v * v)    # tanh(u)
    omx = 1.0 - x
    S = omx * omx * (1.0 + 2.0 * x)
    E = H * P * S
    tu = (1.0 - u * u / 3.0) if u < 1.0e-4 else T / u   # analytic limit tanh(u)/u at u=0
    cof = H * P * (-6.0 * omx / c2 - S * tu / (R0 * R0))
    if r == 0.0:
        return E, np.zeros(3)
    return E, dp * cof   # cof is already (dE/dr)/r, matching the kernel transcription exactly


def morse_d5_energy_force(dp, REQi, REQj, alpha, R2damp):
    """D5 real-real: E = eps*(u^2-2u*sH) + COUL*QiQj/sqrt(r2+R2damp), u=exp(-alpha*(r-(Ri+Rj))).
    eps = sqrt(eps_i)*sqrt(eps_j) — REQ.y stores sqrt(eps) so eps=REQi.y*REQj.y.
    H2 H-bond correction (Paolo production iHbond=2, reference FitREQ.h): E_Hcorr = eps*H*2*u active only for H<0;
    algebraically exactly an attractive-branch amplification sH = 1-min(H,0), H = REQi.w*REQj.w (Hb product)."""
    r2 = float(np.dot(dp, dp))
    r = np.sqrt(r2)
    u = np.exp(-alpha * (r - (REQi[0] + REQj[0])))
    eps = REQi[1] * REQj[1]
    H = REQi[3] * REQj[3]
    sH = 1.0 - min(H, 0.0)
    Ec = COULOMB_CONST * REQi[2] * REQj[2] / np.sqrt(r2 + R2damp)
    E = eps * u * (u - 2.0 * sH) + Ec
    # force on i: F_i = dp * (dE/dr)/r   [dp = rj - ri];  dEc/dr = -Ec*r/(r2+R2damp)
    dudr = -alpha * u
    dEdr = eps * (2 * u - 2.0 * sH) * dudr - Ec * r / (r2 + R2damp)
    F_i = dp * (dEdr / r) if r > 0 else np.zeros(3)
    return E, F_i


def oracle_pbc(pos, req, srp, excl_keys, lvec, nPBC, idum0, SRcut, sEpairs, alpha, Rdamp, sr_model=4):
    """Kernel-comparable accounting: each physical pair-image interaction counted once.
    Enumeration: for each unordered atom pair {i,j} with i<=j, for each image T in a half-space
    of images (lex-positive direction), evaluate once. Equivalent to the kernel's directed
    half-sharing sum. Implemented by enumerating ordered (i,j,T) with the kernel's rule and
    halving everything except self-image-already-once pairs — simplest correct: enumerate
    unordered canonical representatives directly."""
    n = len(pos)
    R2damp = Rdamp * Rdamp
    E = E_rr = E_sr = 0.0
    F = np.zeros((n, 3))
    npairs = 0
    images = image_list(nPBC)
    keys = {t: image_key(t, nPBC) for t in images}
    neg = {t: (-t[0], -t[1], -t[2]) for t in images}
    # Directed enumeration — exactly the kernel's accounting, provably correct per the lattice-sum
    # derivative: every ordered (i,j,T) entry is gathered at full force and half energy. Cross-image
    # pairs and their mirror interactions are distinct physical pairs both belonging to the per-cell
    # sum (half-weighted for cell-sharing); logical force = coherent-shift derivative = sum of forces
    # on all copies = directed gather by translation symmetry. Self-image +-T pairs cancel in force
    # automatically and their energy is correct at half weight. NO explicit reaction accounting.
    for i in range(n):
        idum_i = i >= idum0
        for j in range(n):
            idum_j = j >= idum0
            if idum_i and idum_j:
                continue
            for T in images:
                if i == j and T == (0, 0, 0):
                    continue
                key = (keys[T] << 24) | j
                if key in excl_keys.get(i, ()):
                    continue
                dp = pos[j] + shift_of(T, lvec) - pos[i]
                if idum_i != idum_j:
                    ie = i if idum_i else j
                    ir = j if idum_i else i
                    if sr_model == 3:
                        H  = sEpairs * srp[ie][1] * srp[ir][2]   # SR3: H  = w_epair*w_real
                        R0 = srp[ie][0]                          # SR3: R0 = x_epair only, unscaled
                        e, f = sr3_energy_force(dp, H, R0, SRcut)
                    else:
                        A = sEpairs * srp[ie][0] * srp[ir][2]
                        B = sEpairs * srp[ie][1] * srp[ir][2]
                        e, f = sr4_energy_force(dp, A, B, SRcut)
                    E_sr += 0.5 * e; E += 0.5 * e
                    F[i] += f
                    npairs += 1
                else:
                    e, f = morse_d5_energy_force(dp, req[i], req[j], alpha, R2damp)
                    E_rr += 0.5 * e; E += 0.5 * e
                    F[i] += f
                    npairs += 1
    return E, E_rr, E_sr, F, npairs


def scenario_selftest():
    """Oracle internal consistency tests that must hold exactly, independent of any kernel."""
    print("=== oracle selftest")
    ok = True
    # system: two atoms in a periodic cell, one near boundary
    lvec = np.array([[10.0, 0, 0], [0, 10.0, 0], [0, 0, 10.0]])
    nPBC = (1, 1, 1)
    pos = np.array([[0.5, 5.0, 5.0], [9.7, 5.0, 5.0]])  # close across x-boundary: image distance 0.8
    req = np.array([[1.4, 0.2, -0.3, 0.0], [1.4, 0.2, 0.3, 0.0]])
    srp = np.zeros((2, 4))
    idum0 = 2  # no dummies
    excl = {}
    E, Err, Esr, F, npairs = oracle_pbc(pos, req, srp, excl, lvec, nPBC, idum0, 1.5, 1.0, 1.7, 1.0)
    print(f"  boundary pair: E={E:.6f} npairs={npairs} F0={F[0]} F1={F[1]}")
    # nearest image distance 0.8 < direct 9.2 — the close image must dominate: strong repulsion or attraction present
    if abs(E) < 1e-6:
        print("FAIL: boundary-crossing interaction invisible — oracle image enumeration broken"); ok = False
    # wrap equivalence + net force: must use CHARGE-NEUTRAL atoms — Coulomb lattice sums are
    # conditionally convergent and window-dependent (see pbc_followup_design.md electrostatics
    # decision); exact wrap invariance only holds for short-ranged interactions
    req0 = req.copy(); req0[:, 2] = 0.0
    nPBC2 = (2, 2, 2)
    # large cell: window-edge Morse tails negligible (u~e^-30 at 20A) -> exact wrap/net-force tests
    lvec_big = np.array([[20.0, 0, 0], [0, 20.0, 0], [0, 0, 20.0]])
    pos_big = np.array([[0.5, 5.0, 5.0], [19.7, 5.0, 5.0]])  # same 0.8A boundary-crossing distance
    Ea, _, _, Fa, _ = oracle_pbc(pos_big, req0, srp, excl, lvec_big, nPBC2, idum0, 1.5, 1.0, 1.7, 1.0)
    pos2 = pos_big.copy(); pos2[1] += lvec_big[0]
    E2 = oracle_pbc(pos2, req0, srp, excl, lvec_big, nPBC2, idum0, 1.5, 1.0, 1.7, 1.0)[0]
    E = Ea  # compare like-for-like at the wider extents
    dE = abs(E2 - E)
    print(f"  wrap equivalence (neutral): E={E:.8f} vs wrapped={E2:.8f} diff={dE:.3e}")
    if dE > 1e-9:
        print("FAIL: wrap equivalence broken"); ok = False
    # net force conservation (neutral system)
    Fnet = np.abs(Fa.sum(axis=0)).max()
    print(f"  net force maxcomp={Fnet:.3e}")
    if Fnet > 1e-8:
        print("FAIL: net force not conserved in oracle"); ok = False
    print(f"SELFTEST {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


# ---------------------------------------------------------------------------
# Kernel-vs-oracle validation through the real python host
# ---------------------------------------------------------------------------

def load_fixture(path):
    """Same parse as test_parity_e2e.load_fixture (flat A4/A6 dump)."""
    with open(path) as f:
        tokens = f.read().split()
    it = iter(tokens)
    assert next(it) == "FIXTURE"
    fx = type("Fixture", (), {})()
    fx.name = next(it)
    fx.n = int(next(it)); fx.idum0 = int(next(it)); fx.n0 = int(next(it))
    fx.SRcut = float(next(it)); fx.sEpairs = float(next(it)); fx.alpha = float(next(it)); fx.Rdamp = float(next(it))
    fx.Egold = float(next(it))
    def rd(tag, count, ncol):
        out = np.zeros((count, ncol), dtype=np.float64)
        for i in range(count):
            assert next(it) == tag, f"missing {tag} row {i}"
            for k in range(ncol):
                out[i, k] = float(next(it))
        return out
    fx.pos    = rd("POS",    fx.n, 3)
    fx.req    = rd("REQ",    fx.n, 4)
    fx.srp    = rd("SRP",    fx.n, 4)
    fx.host   = rd("HOST",   fx.n, 1).astype(np.int32).flatten()
    fx.excl   = rd("EXCL",   fx.n, 16).astype(np.int32)
    fx.gforce = rd("GFORCE", fx.n, 3)
    assert next(it) == "END"
    return fx


def make_pbc_carrier(fx, pos, lvec, nPBC, excl_rows, srp=None, req=None):
    """Fixture carrier with periodic cell. Same nnode=idum0 convention as test_parity_e2e.
    srp optionally overrides fx.srp (SR3 validation uses SR3-meaningful radii instead of SR4 amplitudes).
    req optionally overrides fx.req (H2 validation injects nonzero Hb weights into the w channel)."""
    mm = type("FixtureMMFF", (), {})()
    n = fx.n
    nnode = fx.idum0
    nvecs = n + nnode
    mm.natoms = n; mm.nnode = nnode; mm.nvecs = nvecs; mm.ncap = 0; mm.ntors = 0
    mm.nPBC = tuple(int(v) for v in nPBC)
    mm.npbc = (2 * nPBC[0] + 1) * (2 * nPBC[1] + 1) * (2 * nPBC[2] + 1)
    mm.idum0 = fx.idum0; mm.ndum = n - fx.idum0
    mm.apos   = np.zeros((nvecs, 4), dtype=np.float32); mm.apos[:n, :3] = pos.astype(np.float32)
    mm.fapos  = np.zeros((nvecs, 4), dtype=np.float32)
    mm.REQs   = (fx.req if req is None else req).astype(np.float32)
    mm.srParams = (fx.srp if srp is None else srp).astype(np.float32)
    mm.neighs    = np.full((n, 4), -1, dtype=np.int32)
    mm.neighCell = np.full((n, 4), -1, dtype=np.int32)
    mm.back_neighs = None
    mm.excl   = np.asarray(excl_rows, dtype=np.int32)
    mm.apars = np.zeros((nnode, 4), dtype=np.float32)
    mm.bLs = np.zeros((nnode, 4), dtype=np.float32); mm.bKs = np.zeros((nnode, 4), dtype=np.float32)
    mm.Ksp = np.zeros((nnode, 4), dtype=np.float32); mm.Kpp = np.zeros((nnode, 4), dtype=np.float32)
    mm.lvec = np.asarray(lvec, dtype=np.float32)
    mm.dt = 0.1; mm.damp = 0.9
    return mm


def keys_image_aware(excl_plain, nPBC):
    """Replicates the host pack-time transform: plain atom keys -> self-image-aware keys (+1-encoded)."""
    key0 = image_key((0, 0, 0), nPBC)  # zero-shift image key, +1-encoded
    out = {}
    rows = np.asarray(excl_plain, dtype=np.int32)
    for i in range(rows.shape[0]):
        s = set()
        for v in rows[i]:
            if v == -1:
                continue
            s.add((key0 << 24) | int(v))
        if s:
            out[i] = s
    return out


def scenario_kernel_pbc(mode, nPBC=(1, 1, 1), L=12.0, sr_model=4):
    """Water-dimer fixture in a periodic cubic cell through the real python host vs explicit-image oracle.
    Validates: total energy + per-atom forces, fused or split, configurable extents.
    sr_model selects the SR law+mixing on both sides (3=SR3 sech, 4=SR4 polynomial)."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    fx = load_fixture(os.path.join(this_dir, "out_a6", "fixture_F1_water_dimer.dat"))
    n = fx.n
    lvec = np.array([[L, 0, 0], [0, L, 0], [0, 0, L]], dtype=np.float64)
    nPBC = tuple(int(v) for v in nPBC)
    # center the molecule in the cell (positions span ~4A)
    pos = fx.pos - fx.pos.min(axis=0) + 4.0
    print(f"=== kernel_pbc mode={mode} n={n} idum0={fx.idum0} cell={L}A nPBC={nPBC}")

    # SR3 validation needs SR3-meaningful parameters: x=R0 must be positive (negative SR4 amplitudes overflow exp() in float32 -> NaN),
    # and SRcut=4.0 so pairs actually interact (at 1.5 SR energy is ~1e-20, testing nothing). Same params fed to both sides.
    srp = fx.srp.copy()
    SRcut = fx.SRcut
    if sr_model == 3:
        srp[fx.idum0:, 0] = 0.9    # R0 radius [A], Paolo-like positive value, same for all epair types
        SRcut = 4.0                # Paolo's production cutoff; at 1.5 the SR term is numerically zero
        print(f"    NOTE sr_model=3: overriding dummy x->R0={0.9}A, SRcut->{SRcut}A (fixture values are SR4 amplitudes, meaningless under SR3)")
    # H2 validation needs nonzero Hb in the REQ w channel with donor/acceptor sign structure (fixture carries zeros => H2 untested).
    # Water-dimer structural assignment: oxygens (nodes) negative, hydrogens positive — Paolo-like values; dummies stay 0.
    req = fx.req.copy()
    if req.shape[1] < 4: raise RuntimeError("fixture REQ has no w channel")
    req[:, 3] = 0.0
    for ia in range(fx.idum0):
        req[ia, 3] = -0.95 if req[ia, 2] < 0.0 else 0.175   # charge sign discriminates: negative=acceptor(O-like), positive=donor(H-like)
    print(f"    NOTE H2: injecting Hb weights into REQ w channel: O-like=-0.95 H-like=+0.175 (fixture carries zeros)")
    excl_oracle = keys_image_aware(fx.excl, nPBC)
    Eo, Err, Esr, Fo, npairs = oracle_pbc(pos, req, srp, excl_oracle, lvec, nPBC, fx.idum0, SRcut, fx.sEpairs, fx.alpha, fx.Rdamp, sr_model=sr_model)
    print(f"    oracle: Etot={Eo:.10e} rr={Err:.10e} sr={Esr:.10e} npairs={npairs} Fmax={np.abs(Fo).max():.6e}")

    mm = make_pbc_carrier(fx, pos, lvec, nPBC, fx.excl, srp=srp, req=req)
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=sr_model, SRcut=SRcut, sEpairs=fx.sEpairs, mode=mode, idum0=fx.idum0, ndum=mm.ndum, Rdamp=fx.Rdamp, alphaMorse=fx.alpha, allow_synthetic=True)
    md.pack_system(0, mm)
    md.run_cleanForceMMFFf4()
    md.run_nonbondPN()
    nvecs = int(mm.nvecs)
    buf = np.empty((nvecs, 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    Ek = float(buf[:n, 3].sum())
    Fk = buf[:n, :3].astype(np.float64)
    print(f"    kernel: Esum={Ek:.10e} Fmax={np.abs(Fk).max():.6e}")

    dE = abs(Ek - Eo)
    dF = np.abs(Fk - Fo).max()
    print(f"    PARITY: |dE|={dE:.3e} (tol 2e-4)   max|dF|={dF:.3e} (tol 5e-3)")
    ok = True
    if not (np.isfinite(Ek) and np.isfinite(Fk).all()): print(f"FAIL: kernel produced non-finite values (Esum={Ek}, finite(F)={np.isfinite(Fk).all()}) — NaN/inf must never pass silently"); ok = False
    elif not (np.isfinite(dE) and np.isfinite(dF)): print("FAIL: non-finite parity difference"); ok = False
    if dE > 2e-4: print(f"FAIL: energy mismatch {dE:.3e}"); ok = False
    if dF > 5e-3: print(f"FAIL: force mismatch {dF:.3e}"); ok = False
    np.savez(os.path.join(out_dir, f"pbc_kernel_{mode}_{nPBC[0]}{nPBC[1]}{nPBC[2]}.npz"), Ek=Ek, Eo=Eo, Fk=Fk, Fo=Fo, pos=pos, dE=dE, dF=dF)
    print(f"KERNEL_PBC mode={mode} nPBC={nPBC} {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def scenario_triclinic():
    """Non-orthogonal lattice: validates the shift0/shift_a/shift_b lattice arithmetic for general cells.
    Water-dimer fixture in a triclinic cell, oracle shares the same lvec."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    fx = load_fixture(os.path.join(this_dir, "out_a6", "fixture_F1_water_dimer.dat"))
    n = fx.n
    # triclinic cell: tilted b and c vectors, large enough that molecule images are noninteracting-ish
    lvec = np.array([[12.0, 0.0, 0.0],
                     [2.5, 11.5, 0.0],
                     [1.0, 3.0, 11.0]], dtype=np.float64)
    nPBC = (1, 1, 1)
    pos = fx.pos - fx.pos.min(axis=0) + 4.0
    print(f"=== triclinic: tilted cell nPBC={nPBC}")
    excl_oracle = keys_image_aware(fx.excl, nPBC)
    Eo, Err, Esr, Fo, npairs = oracle_pbc(pos, fx.req, fx.srp, excl_oracle, lvec, nPBC, fx.idum0, fx.SRcut, fx.sEpairs, fx.alpha, fx.Rdamp)
    print(f"    oracle: Etot={Eo:.10e} rr={Err:.10e} sr={Esr:.10e} npairs={npairs}")

    mm = make_pbc_carrier(fx, pos, lvec, nPBC, fx.excl)
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=4, SRcut=fx.SRcut, sEpairs=fx.sEpairs, mode='fused', idum0=fx.idum0, ndum=mm.ndum, Rdamp=fx.Rdamp, alphaMorse=fx.alpha, allow_synthetic=True)
    md.pack_system(0, mm)
    md.run_cleanForceMMFFf4()
    md.run_nonbondPN()
    buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    Ek = float(buf[:n, 3].sum())
    Fk = buf[:n, :3].astype(np.float64)
    dE = abs(Ek - Eo)
    dF = np.abs(Fk - Fo).max()
    print(f"    kernel: E={Ek:.10e}  PARITY |dE|={dE:.3e} max|dF|={dF:.3e}")
    ok = True
    if dE > 2e-4: print(f"FAIL: energy mismatch {dE:.3e}"); ok = False
    if dF > 5e-3: print(f"FAIL: force mismatch {dF:.3e}"); ok = False
    print(f"TRICLINIC {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def scenario_multi_image():
    """Multiple valid image keys for one partner (acceptance item): tiny cell where the SAME atom pair
    is within interaction range in TWO different images. Exclusion rows carry both image keys; the
    kernel merge-walk must suppress both. Also covers the boundary-crossing 1-3 chain composition:
    exclusions at composed image translations."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    nPBC = (1, 0, 0)  # 1D periodic in x — simplest multi-image case
    L = 3.0
    lvec = np.array([[L, 0, 0], [0, 30.0, 0], [0, 0, 30.0]], dtype=np.float64)
    # atoms at x=1.0 and x=2.4: direct distance 1.4 (T=0), image T=-1 distance |2.4-3-1.0|=1.6 — both in Morse range
    pos = np.array([[1.0, 15.0, 15.0], [2.4, 15.0, 15.0]])
    req = np.array([[1.4, 0.2, 0.0, 0.0], [1.4, 0.2, 0.0, 0.0]])  # neutral pure Morse
    srp = np.zeros((2, 4))
    n = 2; idum0 = 2
    fx = type("Fx", (), {})()
    fx.n = n; fx.idum0 = idum0; fx.req = req; fx.srp = srp
    fx.SRcut = 1.5; fx.sEpairs = 1.0; fx.alpha = 1.7; fx.Rdamp = 1.0

    k0  = (image_key((0, 0, 0), nPBC) << 24) | 1   # row0: atom1 at self-image
    km1 = (image_key((-1, 0, 0), nPBC) << 24) | 1  # row0: atom1 at image (-1,0,0)
    # reciprocal keys for row1: atom0 at self-image and at (+1,0,0)
    k0r  = (image_key((0, 0, 0), nPBC) << 24) | 0
    kp1r = (image_key((+1, 0, 0), nPBC) << 24) | 0

    print(f"=== multi_image: L={L} pair in range at two images")
    ok = True
    cases = [
        ("no-exclusion",   np.full((n, 16), -1, dtype=np.int32), {}),
        ("self-image-only", None, None),  # filled below
        ("both-images",    None, None),
    ]
    rows_self = np.full((n, 16), -1, dtype=np.int32); rows_self[0, 0] = k0;  rows_self[1, 0] = k0r
    rows_both = np.full((n, 16), -1, dtype=np.int32)
    # sorted row order required: keys ascending by full value (atom-major then image-minor)
    rows_both[0, :2] = sorted([k0, km1]); rows_both[1, :2] = sorted([k0r, kp1r])
    cases[1] = ("self-image-only", rows_self, {0: {k0}, 1: {k0r}})
    cases[2] = ("both-images", rows_both, {0: {k0, km1}, 1: {k0r, kp1r}})

    Eref = {}
    for tag, rows_use, excl_or in cases:
        Eo, _, _, Fo, npairs = oracle_pbc(pos, req, srp, excl_or, lvec, nPBC, idum0, 1.5, 1.0, 1.7, 1.0)
        mm = make_pbc_carrier(fx, pos, lvec, nPBC, rows_use)
        md = MolecularDynamics(nloc=32, enable_nonbond=True)
        md.realloc(mm, nSystems=1)
        md.setup_kernels()
        md.init_PN(sr_model=4, SRcut=1.5, sEpairs=1.0, mode='fused', idum0=idum0, ndum=0, Rdamp=1.0, alphaMorse=1.7, allow_synthetic=True)
        md.pack_system(0, mm)
        md.run_cleanForceMMFFf4()
        md.run_nonbondPN()
        buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
        Ek = float(buf[:n, 3].sum())
        Fk = buf[:n, :3].astype(np.float64)
        dE = abs(Ek - Eo); dF = np.abs(Fk - Fo).max()
        Eref[tag] = Eo
        print(f"    [{tag}] oracle E={Eo:.8e} kernel E={Ek:.8e} |dE|={dE:.3e} max|dF|={dF:.3e}")
        if dE > 2e-4: print(f"FAIL[{tag}]: energy mismatch"); ok = False
        if dF > 5e-3: print(f"FAIL[{tag}]: force mismatch"); ok = False
    # physics sanity: excluding more images must reduce the interaction magnitude monotonically
    print(f"    energy progression: none={Eref['no-exclusion']:.4f} self-only={Eref['self-image-only']:.4f} both={Eref['both-images']:.4f}")
    if not (abs(Eref['both-images']) < abs(Eref['self-image-only']) and abs(Eref['self-image-only']) < abs(Eref['no-exclusion'])):
        print("FAIL: exclusion progression not monotonic — multi-image keys not effective"); ok = False
    print(f"MULTI_IMAGE {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def scenario_chain_1_3():
    """Boundary-crossing 1-3 chain (explicit acceptance item): atoms 0-1-2 where bond 0-1 crosses the
    x-boundary and bond 1-2 is intra-cell. The 1-3 exclusion (0,2) must carry the COMPOSED image
    translation T02 = T01 + T12. Validates composed-image exclusion semantics kernel-vs-oracle."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    nPBC = (1, 0, 0)
    L = 6.0
    lvec = np.array([[L, 0, 0], [0, 30.0, 0], [0, 0, 30.0]], dtype=np.float64)
    # chain: atom0 at 5.2, atom1 at 0.8 (bond crosses x-boundary, image distance 1.6 at T=+1),
    # atom2 at 2.2 (intra-cell bond to atom1, distance 1.4)
    pos = np.array([[5.2, 15.0, 15.0], [0.8, 15.0, 15.0], [2.2, 15.0, 15.0]])
    req = np.array([[1.4, 0.2, 0.0, 0.0]] * 3)  # neutral pure Morse
    srp = np.zeros((3, 4))
    n = 3; idum0 = 3
    fx = type("Fx", (), {})()
    fx.n = n; fx.idum0 = idum0; fx.req = req; fx.srp = srp
    fx.SRcut = 1.5; fx.sEpairs = 1.0; fx.alpha = 1.7; fx.Rdamp = 1.0

    def kk(T, atom):
        return (image_key(T, nPBC) << 24) | atom
    rows = np.full((n, 16), -1, dtype=np.int32)
    # 1-2 bond 0-1 crosses at T=+1 (atom1 seen from atom0); reciprocal T=-1
    # 1-2 bond 1-2 intra-cell T=0
    # 1-3 pair 0-2 at composed image T=+1 (T01 + T12); reciprocal T=-1
    rows[0, :2] = sorted([kk((1, 0, 0), 1), kk((1, 0, 0), 2)])   # atom0 excludes atom1@+1 (1-2) and atom2@+1 (1-3 composed)
    rows[1, :2] = sorted([kk((-1, 0, 0), 0), kk((0, 0, 0), 2)])  # atom1 excludes atom0@-1 and atom2@T0
    rows[2, :2] = sorted([kk((0, 0, 0), 1), kk((-1, 0, 0), 0)])  # atom2 excludes atom1@T0 and atom0@-1 (reciprocal 1-3)
    excl_or = {0: set(rows[0][:2]), 1: set(rows[1][:2]), 2: set(rows[2][:2])}
    print(f"=== chain_1_3: boundary-crossing chain with composed 1-3 exclusion keys")

    ok = True
    for tag, rows_use, eo in [("composed-keys", rows, excl_or), ("no-exclusion", np.full((n, 16), -1, dtype=np.int32), {})]:
        Eo, _, _, Fo, npairs = oracle_pbc(pos, req, srp, eo, lvec, nPBC, idum0, 1.5, 1.0, 1.7, 1.0)
        mm = make_pbc_carrier(fx, pos, lvec, nPBC, rows_use)
        md = MolecularDynamics(nloc=32, enable_nonbond=True)
        md.realloc(mm, nSystems=1)
        md.setup_kernels()
        md.init_PN(sr_model=4, SRcut=1.5, sEpairs=1.0, mode='fused', idum0=idum0, ndum=0, Rdamp=1.0, alphaMorse=1.7, allow_synthetic=True)
        md.pack_system(0, mm)
        md.run_cleanForceMMFFf4()
        md.run_nonbondPN()
        buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
        Ek = float(buf[:n, 3].sum())
        Fk = buf[:n, :3].astype(np.float64)
        dE = abs(Ek - Eo); dF = np.abs(Fk - Fo).max()
        print(f"    [{tag}] oracle E={Eo:.8e} kernel E={Ek:.8e} |dE|={dE:.3e} max|dF|={dF:.3e}")
        if dE > 2e-4: print(f"FAIL[{tag}]: energy mismatch"); ok = False
        if dF > 5e-3: print(f"FAIL[{tag}]: force mismatch"); ok = False
    print(f"CHAIN_1_3 {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def scenario_translate():
    """Translation equivalence through the kernel: shifting all positions by one lattice vector must
    leave energy/forces invariant (positions re-wrapped into cell remain identical physics)."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    fx = load_fixture(os.path.join(this_dir, "out_a6", "fixture_F1_water_dimer.dat"))
    n = fx.n
    L = 12.0
    lvec = np.array([[L, 0, 0], [0, L, 0], [0, 0, L]], dtype=np.float64)
    nPBC = (1, 1, 1)
    pos0 = fx.pos - fx.pos.min(axis=0) + 4.0
    # zero charges: exact translation invariance holds only for short-ranged interactions —
    # Coulomb lattice sums are window-dependent at enumeration edges (design doc electrostatics)
    fx.req = fx.req.copy(); fx.req[:, 2] = 0.0
    print(f"=== translate: whole-system shift by lattice vectors (neutral), nPBC={nPBC}")

    def eval_shifted(pos):
        mm = make_pbc_carrier(fx, pos, lvec, nPBC, fx.excl)
        md = MolecularDynamics(nloc=32, enable_nonbond=True)
        md.realloc(mm, nSystems=1)
        md.setup_kernels()
        md.init_PN(sr_model=4, SRcut=fx.SRcut, sEpairs=fx.sEpairs, mode='fused', idum0=fx.idum0, ndum=mm.ndum, Rdamp=fx.Rdamp, alphaMorse=fx.alpha, allow_synthetic=True)
        md.pack_system(0, mm)
        md.run_cleanForceMMFFf4()
        md.run_nonbondPN()
        buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
        return float(buf[:n, 3].sum()), buf[:n, :3].astype(np.float64)

    E0, F0 = eval_shifted(pos0)
    print(f"    base:    E={E0:.10e}")
    ok = True
    for tag, shift in [("+a", lvec[0]), ("+b", lvec[1]), ("-c", -lvec[2]), ("+a+b-c", lvec[0] + lvec[1] - lvec[2])]:
        Es, Fs = eval_shifted(pos0 + shift)
        dE = abs(Es - E0)
        dF = np.abs(Fs - F0).max()
        print(f"    [{tag}] E={Es:.10e} |dE|={dE:.3e} max|dF|={dF:.3e}")
        # NOTE: finite-extent window edge effects are negligible here (molecule compact, images far)
        if dE > 2e-4: print(f"FAIL[{tag}]: energy not translation invariant"); ok = False
        if dF > 5e-3: print(f"FAIL[{tag}]: forces not translation invariant"); ok = False
    print(f"TRANSLATE {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def scenario_excl_image():
    """Boundary-crossing exclusion semantics: two atoms bonded ACROSS the periodic boundary.
    Validates that image-aware exclusion keys actually suppress the cross-image interaction in the
    kernel, and that the oracle agrees. Fused mode."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    L = 12.0
    lvec = np.array([[L, 0, 0], [0, L, 0], [0, 0, L]], dtype=np.float64)
    nPBC = (1, 1, 1)
    # atom0 at x=5.4, atom1 at x=6.6+... construct bonded-across-boundary: atom0 near x=0 face, atom1 near x=L face
    pos = np.array([[0.6, 6.0, 6.0], [11.4, 6.0, 6.0]])  # cross-boundary image distance 1.2A
    req = np.array([[1.4, 0.2, 0.0, 0.0], [1.4, 0.2, 0.0, 0.0]])  # neutral: pure Morse
    srp = np.zeros((2, 4))
    n = 2
    idum0 = 2  # no dummies

    fx = type("Fx", (), {})()
    fx.n = n; fx.idum0 = idum0; fx.req = req; fx.srp = srp
    fx.SRcut = 1.5; fx.sEpairs = 1.0; fx.alpha = 1.7; fx.Rdamp = 1.0

    # image-aware exclusion: bond connects atom0(home) <-> atom1(image T=(-1,0,0)); reciprocal pair
    key_m1 = (image_key((-1, 0, 0), nPBC) << 24) | 1   # in row 0: exclude atom1 at image (-1,0,0)
    key_p1 = (image_key((+1, 0, 0), nPBC) << 24) | 0   # in row 1: exclude atom0 at image (+1,0,0)
    excl_rows = np.full((n, 16), -1, dtype=np.int32)
    excl_rows[0, 0] = key_m1
    excl_rows[1, 0] = key_p1
    # NOTE: host pack-time transform passes keys with high bits through unchanged (already image-aware)
    excl_oracle = {0: {key_m1}, 1: {key_p1}}
    print(f"=== excl_image: cross-boundary bond, keys row0={key_m1} row1={key_p1}")

    ok = True
    for tag, excl_rows_use, excl_or in [("with-exclusion", excl_rows, excl_oracle), ("no-exclusion", np.full((n, 16), -1, dtype=np.int32), {})]:
        Eo, Err, Esr, Fo, npairs = oracle_pbc(pos, req, srp, excl_or, lvec, nPBC, idum0, 1.5, 1.0, 1.7, 1.0)
        mm = make_pbc_carrier(fx, pos, lvec, nPBC, excl_rows_use)
        md = MolecularDynamics(nloc=32, enable_nonbond=True)
        md.realloc(mm, nSystems=1)
        md.setup_kernels()
        md.init_PN(sr_model=4, SRcut=1.5, sEpairs=1.0, mode='fused', idum0=idum0, ndum=0, Rdamp=1.0, alphaMorse=1.7, allow_synthetic=True)
        md.pack_system(0, mm)
        md.run_cleanForceMMFFf4()
        md.run_nonbondPN()
        nvecs = int(mm.nvecs)
        buf = np.empty((nvecs, 4), dtype=np.float32)
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
        Ek = float(buf[:n, 3].sum())
        Fk = buf[:n, :3].astype(np.float64)
        dE = abs(Ek - Eo)
        dF = np.abs(Fk - Fo).max()
        print(f"    [{tag}] oracle E={Eo:.8e} kernel E={Ek:.8e} |dE|={dE:.3e} max|dF|={dF:.3e} Fmax_k={np.abs(Fk).max():.3e}")
        if dE > 2e-4: print(f"FAIL[{tag}]: energy mismatch"); ok = False
        if dF > 5e-3: print(f"FAIL[{tag}]: force mismatch"); ok = False
    print(f"EXCL_IMAGE {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    args = sys.argv[1:]
    sc = args[0] if args else "selftest"
    if sc == "selftest":
        sys.exit(scenario_selftest())
    if sc == "kernel_pbc":
        mode = args[1] if len(args) > 1 else "fused"
        nPBC = tuple(int(v) for v in args[2].split(",")) if len(args) > 2 else (1, 1, 1)
        sr_model = int(args[3]) if len(args) > 3 else 4
        sys.exit(scenario_kernel_pbc(mode, nPBC, sr_model=sr_model))
    if sc == "excl_image":
        sys.exit(scenario_excl_image())
    if sc == "translate":
        sys.exit(scenario_translate())
    if sc == "triclinic":
        sys.exit(scenario_triclinic())
    if sc == "multi_image":
        sys.exit(scenario_multi_image())
    if sc == "chain_1_3":
        sys.exit(scenario_chain_1_3())
    print(f"unknown scenario {sc}"); sys.exit(2)
