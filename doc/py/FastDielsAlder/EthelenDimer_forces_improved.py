import numpy as np
import matplotlib.pyplot as plt

# =============================================================================
# 1. Slater‑Koster parameters – CORRECT SIGN CONVENTION
# =============================================================================
# Face‑to‑face pz orbitals (along z) overlap out of phase → H_ij is POSITIVE
# Side‑by‑side pz orbitals (along x) overlap in phase → H_ij is NEGATIVE
V_sigma =  6.0   # eV, ppσ (antibonding)
V_pi    = -2.7   # eV, ppπ (bonding)
alpha   =  2.0   # 1/Å
R0      =  1.4   # Å
d_CC    =  1.4   # bond length in each ethylene

def sk_hop(r1, r2, n1, n2):
    """ Hopping integral between two pz orbitals with orientation vectors n1, n2 """
    d = r2 - r1
    R = np.linalg.norm(d)
    if R < 1e-6:
        return 0.0
    d_hat = d / R
    n1_d = np.dot(n1, d_hat)
    n2_d = np.dot(n2, d_hat)
    n1_n2 = np.dot(n1, n2)
    Vσ = V_sigma * np.exp(-alpha * (R - R0))
    Vπ = V_pi    * np.exp(-alpha * (R - R0))
    return n1_d * n2_d * Vσ + (n1_n2 - n1_d * n2_d) * Vπ

# =============================================================================
# 2. Orbital‑aware energy proxy (your idea)
# =============================================================================
def proxy_energy(posA, posB, nA, nB, cA, cB):
    """
    E = Σ_μ∈A Σ_ν∈B  H_μν  cA_μ  cB_ν
    """
    E = 0.0
    for i in range(2):
        for j in range(2):
            H_ij = sk_hop(posA[i], posB[j], nA[i], nB[j])
            E += cA[i] * cB[j] * H_ij
    return E

def forces_on_fragment(posA, posB, nA, nB, cA, cB):
    """ Finite difference forces on fragment B (for visualisation) """
    f = np.zeros_like(posB)
    delta = 1e-4
    for i in range(2):
        for dim in range(3):
            pos_plus = posB.copy()
            pos_plus[i, dim] += delta
            E_plus = proxy_energy(posA, pos_plus, nA, nB, cA, cB)
            pos_minus = posB.copy()
            pos_minus[i, dim] -= delta
            E_minus = proxy_energy(posA, pos_minus, nA, nB, cA, cB)
            f[i, dim] = -(E_plus - E_minus) / (2 * delta)
    return f

# =============================================================================
# 3. Geometry builder
# =============================================================================
def build_geom(Z, shift_x, tilt):
    """ Fragment A fixed at z=0, fragment B at z=Z with optional shift & tilt """
    posA = np.array([[-d_CC/2, 0.0, 0.0],
                     [ d_CC/2, 0.0, 0.0]])
    nA = np.array([[0., 0., 1.], [0., 0., 1.]])   # both pz point +z

    # B in its own coordinate system
    posB_local = np.array([[-d_CC/2, 0.0, 0.0],
                           [ d_CC/2, 0.0, 0.0]])
    nB_local = np.array([[0., 0., 1.], [0., 0., 1.]])

    # Rotate around Y axis (tilt)
    c, s = np.cos(tilt), np.sin(tilt)
    Ry = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    posB = (Ry @ posB_local.T).T
    nB   = (Ry @ nB_local.T).T

    # Translate
    posB += np.array([shift_x, 0.0, Z])
    return posA, posB, nA, nB

# =============================================================================
# 4. Fixed MO coefficients
# =============================================================================
cA_GS = np.array([1.0, 1.0]) / np.sqrt(2)   # bonding π on A
cB_GS = np.array([1.0, 1.0]) / np.sqrt(2)   # bonding π on B
cB_EX = np.array([1.0, -1.0]) / np.sqrt(2)  # antibonding π* on B

# =============================================================================
# 5. Diagnostic print at a specific geometry
# =============================================================================
def diagnostic():
    Z_test = 3.0
    pA, pB, nA, nB = build_geom(Z_test, 0.0, 0.0)
    print("=" * 60)
    print(f"Diagnostic at Z = {Z_test} Å, symmetric approach")
    print("Atomic positions (A: atoms 0,1; B: atoms 2,3):")
    for i, p in enumerate(pA):
        print(f"  A{i}: ({p[0]:.3f}, {p[1]:.3f}, {p[2]:.3f})")
    for i, p in enumerate(pB):
        print(f"  B{i}: ({p[0]:.3f}, {p[1]:.3f}, {p[2]:.3f})")
    print("\nInter‑fragment hopping integrals (eV):")
    for i in range(2):
        for j in range(2):
            H = sk_hop(pA[i], pB[j], nA[i], nB[j])
            print(f"  A{i}–B{j}: H = {H:+.4f} eV")
    E_GS = proxy_energy(pA, pB, nA, nB, cA_GS, cB_GS)
    E_EX = proxy_energy(pA, pB, nA, nB, cA_GS, cB_EX)
    print(f"\nGS energy (proxy): {E_GS:+.4f} eV")
    print(f"EX energy (proxy): {E_EX:+.4f} eV")
    f_GS = forces_on_fragment(pA, pB, nA, nB, cA_GS, cB_GS)
    f_EX = forces_on_fragment(pA, pB, nA, nB, cA_GS, cB_EX)
    print("\nForces on fragment B (eV/Å):")
    for i in range(2):
        print(f"  B{i} (GS): ({f_GS[i,0]:+.3f}, {f_GS[i,1]:+.3f}, {f_GS[i,2]:+.3f})")
        print(f"  B{i} (EX): ({f_EX[i,0]:+.3f}, {f_EX[i,1]:+.3f}, {f_EX[i,2]:+.3f})")
    print("=" * 60)

diagnostic()

# =============================================================================
# 6. Scans: distance, tilt, lateral shift
# =============================================================================
Zs = np.linspace(2.0, 5.0, 100)
E_GS_z, E_EX_z = [], []
for Z in Zs:
    pA, pB, nA, nB = build_geom(Z, 0.0, 0.0)
    E_GS_z.append(proxy_energy(pA, pB, nA, nB, cA_GS, cB_GS))
    E_EX_z.append(proxy_energy(pA, pB, nA, nB, cA_GS, cB_EX))

thetas = np.linspace(-np.pi/4, np.pi/4, 100)
E_GS_th, E_EX_th = [], []
for th in thetas:
    pA, pB, nA, nB = build_geom(3.0, 0.0, th)
    E_GS_th.append(proxy_energy(pA, pB, nA, nB, cA_GS, cB_GS))
    E_EX_th.append(proxy_energy(pA, pB, nA, nB, cA_GS, cB_EX))

shifts = np.linspace(-2.0, 2.0, 100)
E_GS_sh, E_EX_sh = [], []
for sx in shifts:
    pA, pB, nA, nB = build_geom(3.0, sx, 0.0)
    E_GS_sh.append(proxy_energy(pA, pB, nA, nB, cA_GS, cB_GS))
    E_EX_sh.append(proxy_energy(pA, pB, nA, nB, cA_GS, cB_EX))

# =============================================================================
# 7. Plotting
# =============================================================================
fig = plt.figure(figsize=(16, 10))

# Top row: energy scans
ax1 = plt.subplot(2, 3, 1)
ax1.plot(Zs, E_GS_z, 'b', lw=3, label='Ground state (repulsive)')
ax1.plot(Zs, E_EX_z, 'r', lw=3, label='Excited state (flat=0)')
ax1.axhline(0, color='grey', ls='--')
ax1.set_xlabel('Z (Å)')
ax1.set_ylabel('Proxy energy (eV)')
ax1.set_title('Vertical approach (symmetric)')
ax1.legend(); ax1.grid(True)

ax2 = plt.subplot(2, 3, 2)
ax2.plot(np.degrees(thetas), E_GS_th, 'b', lw=3)
ax2.plot(np.degrees(thetas), E_EX_th, 'r', lw=3)
ax2.axhline(0, color='grey', ls='--')
ax2.set_xlabel('Tilt angle (deg)')
ax2.set_title('Tilting (Z=3 Å)')
ax2.grid(True)

ax3 = plt.subplot(2, 3, 3)
ax3.plot(shifts, E_GS_sh, 'b', lw=3)
ax3.plot(shifts, E_EX_sh, 'r', lw=3)
ax3.axhline(0, color='grey', ls='--')
ax3.set_xlabel('X shift (Å)')
ax3.set_title('Lateral slipping (Z=3 Å)')
ax3.grid(True)

# Bottom row: visualization of orbitals and forces
def draw_molecule_and_forces(ax, posA, posB, nA, nB, cA, cB, title):
    # Carbon bonds
    ax.plot(posA[:,0], posA[:,2], 'k-', lw=3)
    ax.plot(posB[:,0], posB[:,2], 'k-', lw=3)
    ax.plot(posA[:,0], posA[:,2], 'ko', ms=8)
    ax.plot(posB[:,0], posB[:,2], 'ko', ms=8)

    # Draw pz orbitals as colored lobes with sign
    for pos, coeffs, normals in [(posA, cA, nA), (posB, cB, nB)]:
        for i in range(2):
            L = 0.35
            color_top, color_bot = ('red', 'blue') if coeffs[i] > 0 else ('blue', 'red')
            sign_top, sign_bot = ('+', '-') if coeffs[i] > 0 else ('-', '+')
            # Top lobe
            ax.plot([pos[i,0], pos[i,0] + L*normals[i,0]],[pos[i,2], pos[i,2] + L*normals[i,2]], color=color_top, lw=8, alpha=0.6)
            ax.text(pos[i,0] + L*normals[i,0]*1.5, pos[i,2] + L*normals[i,2]*1.5, sign_top, color=color_top, weight='bold', ha='center', va='center', fontsize=16)
            # Bottom lobe
            ax.plot([pos[i,0], pos[i,0] - L*normals[i,0]], [pos[i,2], pos[i,2] - L*normals[i,2]], color=color_bot, lw=8, alpha=0.6)
            ax.text(pos[i,0] - L*normals[i,0]*1.5, pos[i,2] - L*normals[i,2]*1.5,sign_bot, color=color_bot, weight='bold', ha='center', va='center', fontsize=16)

    # Forces on fragment B
    fB = forces_on_fragment(posA, posB, nA, nB, cA, cB)
    for i in range(2):
        fx, fz = fB[i,0], fB[i,2]
        ax.arrow(posB[i,0], posB[i,2], fx*1.5, fz*1.5, head_width=0.1, head_length=0.15, fc='green', ec='green', lw=2)

    ax.set_xlim(-2.5, 2.5)
    ax.set_ylim(-1.5, 5.0)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title(title, fontsize=13, fontweight='bold')

# Example geometry: Z=2.8, tilted 15°
pA_ex, pB_ex, nA_ex, nB_ex = build_geom(2.8, 0.0, np.radians(15))
ax4 = plt.subplot(2, 2, 3)
draw_molecule_and_forces(ax4, pA_ex, pB_ex, nA_ex, nB_ex, cA_GS, cB_GS,  'Ground State\n(Pauli repulsion pushes apart)')

ax5 = plt.subplot(2, 2, 4)
draw_molecule_and_forces(ax5, pA_ex, pB_ex, nA_ex, nB_ex, cA_GS, cB_EX, 'Excited State\n(flipped orbital gives torque)')

plt.tight_layout()
plt.show()