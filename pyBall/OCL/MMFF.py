import numpy as np
import math
import os
from . import MMparams

# Constants (Define these based on your simulation requirements)
Lepair = 1.5    # Example bond length for electron pairs
Kepair = 100.0  # Example bond stiffness for electron pairs
deg2rad = np.pi / 180.0
# G.1.7 (design_axioms_and_architecture.md): C++ MMFFBuilder::Ksp_Scale=3 is INTENTIONAL production
# semantics (compensates UFF↔MMFFsp3 stiffness). Apply to Ksp AND Kpp on real bonds so python PN
# matches C++. Legacy bEPairs epair slots stay unscaled (C++ line ~3780); PN epair slots ARE scaled
# because C++ PN inserts dummies before export so they go through the scaled real-bond path.
Ksp_Scale = 3.0

verbosity = 0

PI_HINTS = {
    # Carbon families
    "C_2": 1, "C_R": 1, "C_ene": 1, "C_ald": 1, "C_COO": 1,
    "C_1": 2, "C_yne": 2,
    # Oxygen families
    "O_2": 1, "O_R": 1, "O_ald": 1, "O_pCOO": 1,
    # Nitrogen families
    "N_2": 1, "N_R": 1, "N_1": 2,
}

MOL2_ATOMTYPE_ALIASES = {
    # Common Tripos MOL2 aromatic spelling
    'C.ar': 'C_R',
    'C_ar': 'C_R',
    'N.ar': 'N_R',
    'N_ar': 'N_R',
    'O.ar': 'O_R',
    'O_ar': 'O_R',
    # Common Tripos hybridization spelling
    'C.2':  'C_2',
    'C_2':  'C_2',
    'N.2':  'N_2',
    'N_2':  'N_2',
    'O.2':  'O_2',
    'O_2':  'O_2',
    'C.1':  'C_1',
    'C_1':  'C_1',
    'N.1':  'N_1',
    'N_1':  'N_1',
    # Some exporters use these
    'C.3':  'C_3',
    'C_3':  'C_3',
    'N.3':  'N_3',
    'N_3':  'N_3',
    'O.3':  'O_3',
    'O_3':  'O_3',
}

def initAtomProperties(mol, atom_types, capping_atoms={'H'}, bPrint=True, epair_node_exemption=False):
    """Initialize atom properties (npi, nep, isNode) based on atom types.

    Args:
        mol: AtomicSystem object
        atom_types: Dictionary of AtomType objects
        capping_atoms: Set of element symbols for capping atoms (default: {'H'})
        epair_node_exemption: typing-driven node assignment (G2.1) — types declaring epair sites
            (ePairType>=0) are nodes even if their element is a capping element. Default False = legacy behavior.
    """
    natoms = mol.natoms
    npi_list = np.zeros(natoms, dtype=np.int32)
    nep_list = np.zeros(natoms, dtype=np.int32)
    isNode   = np.ones(natoms,  dtype=np.int32)  # Default to node
    for i in range(natoms):
        atom_name = mol.atom_types_mmff[i] if hasattr(mol, 'atom_types_mmff') and mol.atom_types_mmff is not None else mol.enames[i]
        atom_name = MOL2_ATOMTYPE_ALIASES.get(atom_name, atom_name)
        if atom_name in atom_types:
            at = atom_types[atom_name]
            npi_list[i] = at.npi
            nep_list[i] = at.nepair
            if npi_list[i] <= 0:
                hinted = PI_HINTS.get(atom_name, 0)
                if hinted > 0:
                    npi_list[i] = hinted
                    if bPrint: print(f"DEBUG initAtomProperties: atom {i} {atom_name} using hint npi={hinted}")
            if bPrint and (npi_list[i] > 0):
                print(f"DEBUG initAtomProperties: atom {i} {atom_name} npi={npi_list[i]} nep={nep_list[i]}")
        # Mark as capping if element is in capping set — EXCEPT types declaring epair sites when the
        # exemption is active (G2.1 typing-driven node assignment): a typed donor H (e.g. H7) must be a node
        # because the sigma-hole angular restraint acts at the H node; generic H_ (no epair declared) stays a cap.
        epair_exempt = epair_node_exemption and atom_name in atom_types and getattr(atom_types[atom_name], 'ePairType', -1) >= 0
        if atom_name in capping_atoms and not epair_exempt:
            isNode[i] = 0
        elif atom_name in atom_types:
            at = atom_types[atom_name]
            if at.element_name in capping_atoms and not epair_exempt:
                isNode[i] = 0
            elif bPrint:
                print(f"DEBUG initAtomProperties: atom {i} {atom_name} element={at.element_name} marked node")
        elif bPrint:
            print(f"DEBUG initAtomProperties: atom {i} {atom_name} not in atom_types -> treated as node")
    return npi_list, nep_list, isNode

class MMFF:
    """
    Represents the MMFF (Merck Molecular Force Field) parameters and configurations.
    """
    def __init__(self, bTorsion=False, verbosity=1, *, reorder_nodes_first: bool = True):
        """
        Initializes the MMFF instance.

        Parameters:
        - bTorsion (bool): Flag to indicate if torsions are considered.
        - verbosity (int): Level of verbosity for logging.
        """
        self.bTorsion = bTorsion
        self.natoms = 0
        self.nnode  = 0
        self.ncap   = 0
        self.nvecs  = 0
        self.ntors  = 0
        self.nDOFs  = 0

        # Load element_types and atom_types if needed for UFF calculations
        if not hasattr(self, 'element_types') or not hasattr(self, 'atom_types'):
            base_path = os.path.dirname(os.path.abspath(__file__))
            data_path = os.path.join(base_path, "../../cpp/common_resources/")
            self.element_types = MMparams.read_element_types(os.path.join(data_path, 'ElementTypes.dat'))
            self.atom_types = MMparams.read_atom_types(os.path.join(data_path, 'AtomTypes.dat'), self.element_types)

        # Initialize arrays
        self.apos      = None       # [nvecs,  4 ] Positions
        self.fapos     = None       # [nvecs,  4 ] Forces
        self.atypes    = None       # [natoms    ]  Atom types 
        self.neighs    = None       # [natoms, 4 ]  Neighbor indices 
        self.neighCell = None       # [natoms, 4 ] Neighbor cell indices
        self.REQs      = None       # [natoms, 4 ] Non-covalent parameters
        self.apars     = None       # [nnode,  4 ] Angle parameters
        self.bLs       = None       # [nnode,  4 ] Bond lengths
        self.bKs       = None       # [nnode,  4 ] Bond stiffness
        self.Ksp       = None       # [nnode,  4 ] Pi-sigma stiffness
        self.Kpp       = None       # [nnode,  4 ] Pi-pi stiffness
        self.angles    = None       # [nnode, 6, 3 ] Angles between bonds
        # self.tors2atom = None     # [ntors]        Torsion atom indices
        # self.torsParams = None    # [ntors, 4    ] Torsion parameters
        # self.constr = None        # [natoms, 4   ] Constraints
        # self.constrK = None       # [natoms, 4   ] Constraint stiffness
        self.invLvec    = None      # [nSystems, 9 ] Inverse lattice vectors
        self.pbc_shifts = None      # [nSystems, 3 ] PBC shifts
        self.nPBC       = None
        self.npbc       = None
        self.capping_atoms = {'H'}
        self.reorder_nodes_first = bool(reorder_nodes_first)
        self.dt         = 0.01
        self.damp       = 0.1
        self.Flimit     = 10.0
        # Pi-orbitals and electron pairs
        self.pipos = None         # [natoms, 3] Pi-orbital orientations

        # Optional debug hook for topology generation parity checks.
        # If set to a callable(str), it will receive line-by-line debug records.
        self.debug_topo = None

        base_path = os.path.dirname(os.path.abspath(__file__))
        data_path = os.path.join(base_path, "../../cpp/common_resources/")
        self._bond_types = MMparams.read_bond_types(os.path.join(data_path, 'BondTypes.dat'))

    def _dbg_topo(self, line: str):
        cb = getattr(self, 'debug_topo', None)
        if cb is None:
            return
        cb(str(line))

    @staticmethod
    def _getSomeOrtho(v):
        # Exact port of Vec3<T>::getSomeOrtho() from cpp/common/math/Vec3.h
        v = np.asarray(v, dtype=np.float64)
        x, y, z = float(v[0]), float(v[1]), float(v[2])
        xx = x * x
        yy = y * y
        v1 = np.zeros(3, dtype=np.float64)
        if xx < yy:
            v1[0] = -(yy + z * z)
            v1[1] = x * y
            v1[2] = x * z
        else:
            v1[0] = y * x
            v1[1] = -(z * z + xx)
            v1[2] = y * z
        v2 = np.zeros(3, dtype=np.float64)
        v2[0] = y * v1[2] - z * v1[1]
        v2[1] = z * v1[0] - x * v1[2]
        v2[2] = x * v1[1] - y * v1[0]
        return v1, v2

    def realloc(self, nnode, ncap, ntors=0, nPBC=(0,0,0) ):
        """
        Reallocates memory for MMFF parameters based on the system size.

        Parameters:
        - nnode (int): Number of nodes (configurations).
        - ncap (int): Number of capping atoms.
        - ntors (int): Number of torsions.
        """
        self.npbc   = (nPBC[0]*2+1)*(nPBC[1]*2+1)*(nPBC[2]*2+1)
        self.nPBC   = nPBC
        self.nnode  = nnode
        self.ncap   = ncap
        self.natoms = nnode + ncap
        self.nvecs  = self.natoms + nnode  # Including pi-orbitals
        self.ntors  = ntors
        self.nDOFs  = self.nvecs * 3
        if verbosity > 0:
            print(f"MMFF::realloc() natoms {self.natoms} nnode {self.nnode} ncap {self.ncap} nvecs {self.nvecs} ntors {self.ntors} nDOFs {self.nDOFs} nPBC {self.nPBC} npbc {self.npbc}")

        # Initialize arrays with default values
        self.apos       = np.full((self.nvecs, 4), 0.0, dtype=np.float32)
        self.fapos      = np.full((self.nvecs, 4), 0.0, dtype=np.float32)
        self.atypes     = np.full( self.natoms,    -1,  dtype=np.int32)
        self.neighs     = np.full((self.natoms,4), -1,  dtype=np.int32)
        # neighCell must point to the zero-shift index in the PBC shifts array.
        # Zero shift is at index: nz*(2*ny+1)*(2*nx+1) + ny*(2*nx+1) + nx
        zero_shift_idx = nPBC[2]*(2*nPBC[1]+1)*(2*nPBC[0]+1) + nPBC[1]*(2*nPBC[0]+1) + nPBC[0]
        self.neighCell  = np.full((self.natoms,4),  zero_shift_idx,  dtype=np.int32)
        self.REQs       = np.full((self.natoms,4), 0.0, dtype=np.float32)
        self.apars      = np.full((self.nnode, 4), 0.0, dtype=np.float32)
        self.bLs        = np.full((self.nnode, 4), 0.0, dtype=np.float32)
        self.bKs        = np.full((self.nnode, 4), 0.0, dtype=np.float32)
        self.Ksp        = np.full((self.nnode, 4), 0.0, dtype=np.float32)
        self.Kpp        = np.full((self.nnode, 4), 0.0, dtype=np.float32)
        self.angles     = np.full((self.nnode, 6, 3), 0.0, dtype=np.float32)
        # self.tors2atom  = np.full( self.ntors,      0.0,dtype=np.int32)
        # self.torsParams = np.full((self.ntors, 4),  0.0, dtype=np.float32)
        # self.constr     = np.full((self.natoms, 4), 0.0, dtype=np.float32)
        # self.constrK    = np.full((self.natoms, 4), 0.0, dtype=np.float32)
        self.invLvec    = np.full((3,3), 0.0,  dtype=np.float32)  # Assuming single system; modify as needed
        self.pbc_shifts = np.full((self.npbc, 3), 0.0,  dtype=np.float32)
        self.pipos = np.zeros((self.natoms, 3), dtype=np.float32)

        # Exclusion list for non-bonded kernels (packed as (ipbc<<24)|ja, EXCL_MAX entries per atom)
        self.excl = None

    @staticmethod
    def _make_excl_1_2_3(neighs, neighCell=None, npbc=1, EXCL_MAX=16):
        """Build packed sorted exclusion list for getNonBond_ex2.

        - Excludes 1-2 (bonded) and 1-3 (second neighbors) interactions.
        - Packing matches OpenCL kernel: `jac = (ipbc<<24) | ja`.
        - If neighCell is not provided, uses ipbc=0 for all exclusions.
        - If neighCell is provided but contains only a single zero-shift index, this still works.
        """
        neighs = np.asarray(neighs, dtype=np.int32)
        natoms = neighs.shape[0]
        if neighCell is None:
            neighCell = np.zeros_like(neighs, dtype=np.int32)
        else:
            neighCell = np.asarray(neighCell, dtype=np.int32)
            assert neighCell.shape == neighs.shape

        excl = np.full((natoms, EXCL_MAX), -1, dtype=np.int32)

        for ia in range(natoms):
            # Kernel logic effectively supports at most one exclusion entry per `ja`.
            # It advances the exclusion pointer only based on (jex & 0xFFFFFF) < ja.
            # Therefore we store a mapping ja -> ipbc.
            m = {}
            ng = neighs[ia]
            ngC = neighCell[ia]

            def add_excl(ja, ipbc):
                if ja < 0 or ja >= natoms: return
                if ja == ia: return
                if ipbc < 0 or ipbc >= npbc: ipbc = 0
                ja = int(ja)
                ipbc = int(ipbc)
                # Prefer already-stored ipbc (first wins). For intramolecular bonds this should typically be the zero-shift.
                if ja not in m:
                    m[ja] = ipbc

            # 1-2 exclusions
            for k in range(4):
                add_excl(int(ng[k]), int(ngC[k]))

            # 1-3 exclusions (neighbors of neighbors)
            for k in range(4):
                ja = int(ng[k])
                if ja < 0 or ja >= natoms: continue
                ng2 = neighs[ja]
                ng2C = neighCell[ja]
                for mn in range(4):
                    jb = int(ng2[mn])
                    # For 1-3 via two bonds, exact PBC cell composition is subtle.
                    # For intramolecular topology (bonds not crossing boundary) we can safely use ipbc of the second bond.
                    add_excl(jb, int(ng2C[mn]))

            if not m:
                continue
            jas = sorted(m.keys())
            if len(jas) > EXCL_MAX:
                raise ValueError(f"excl overflow ia={ia} n={len(jas)} EXCL_MAX={EXCL_MAX}")
            items = [ (m[ja] << 24) | ja for ja in jas ]
            excl[ia, :len(items)] = np.array(items, dtype=np.int32)
        return excl

    def make_back_neighs(self, b_cap_neighs=True):
        """Populate back-neighbor indices similar to `MMFFsp3_loc::makeBackNeighs()`."""
        self.back_neighs = np.full((self.nvecs, 4), -1, dtype=np.int32)
        # Node atoms contribute entries for their sigma bonds and associated pi recoils.
        pi_offset = self.nnode * 4
        for ia in range(self.nnode):
            for ib_idx in range(4):
                ja = int(self.neighs[ia, ib_idx])
                if ja < 0 or ja >= self.natoms: continue
                packed = ia * 4 + ib_idx
                empty = np.where(self.back_neighs[ja] < 0)[0]
                if empty.size == 0: raise ValueError(f"Atom {ja} has >4 back-neighbors when adding {ia}")
                self.back_neighs[ja, empty[0]] = packed
                if ja < self.nnode:
                    pi_idx = self.natoms + ja
                    empty_pi = np.where(self.back_neighs[pi_idx] < 0)[0]
                    if empty_pi.size == 0: raise ValueError(f"Pi orbital {ja} has >4 back-neighbors when adding {ia}")
                    self.back_neighs[pi_idx, empty_pi[0]] = packed + pi_offset
        if b_cap_neighs:
            for ia in range(self.nnode, self.natoms):
                if self.back_neighs[ia, 0] < 0: raise ValueError(f"Capping atom {ia} missing back-neighbor")
                # mirror CPU behavior: set first neighbor to bonded node index
                self.neighs[ia, :] = -1
                self.neighs[ia, 0] = self.back_neighs[ia, 0] // 4

    def back_neighs_as_atoms(self):
        if not hasattr(self, 'back_neighs'): return None
        arr = np.full_like(self.back_neighs, -1)
        mask = self.back_neighs >= 0
        arr[mask] = self.back_neighs[mask] // 4
        return arr

    def _ensure_node_first(self, mol, atom_types):
        natoms = mol.apos.shape[0]
        perm_existing = getattr(mol, "perm_nodes_first", None)
        if perm_existing is not None and len(perm_existing) == natoms:
            npi_list = getattr(mol, "npi_list", None)
            nep_list = getattr(mol, "nep_list", None)
            is_node  = getattr(mol, "isNode", None)
            if npi_list is None or len(npi_list) != natoms or nep_list is None or len(nep_list) != natoms or is_node is None or len(is_node) != natoms:
                npi_list, nep_list, is_node = initAtomProperties(mol, atom_types, self.capping_atoms, bPrint=False, epair_node_exemption=getattr(self, "epair_node_exemption", False))
                mol.npi_list = list(npi_list)
                mol.nep_list = list(nep_list)
                mol.isNode   = list(is_node)
            if mol.ngs is None: mol.neighs()
            return list(mol.npi_list), list(mol.nep_list), list(mol.isNode)

        npi_raw, nep_raw, is_node_raw = initAtomProperties(mol, atom_types, self.capping_atoms, bPrint=False, epair_node_exemption=getattr(self, "epair_node_exemption", False))
        node_indices = [i for i, flag in enumerate(is_node_raw) if flag > 0]
        cap_indices  = [i for i, flag in enumerate(is_node_raw) if flag <= 0]
        perm         = node_indices + cap_indices

        if perm == list(range(natoms)):
            mol.perm_nodes_first = perm
            mol.perm_inverse = list(range(natoms))
            mol.npi_list     = list(int(x) for x in npi_raw)
            mol.nep_list     = list(int(x) for x in nep_raw)
            mol.isNode       = list(int(x) for x in is_node_raw)
            if mol.ngs is None:  mol.neighs()
            return list(mol.npi_list), list(mol.nep_list), list(mol.isNode)

        perm_arr = np.array(perm, dtype=np.int32)
        inv_perm = np.empty_like(perm_arr)
        inv_perm[perm_arr] = np.arange(natoms, dtype=np.int32)

        mol.apos = mol.apos[perm_arr].copy()
        if mol.atypes is not None: mol.atypes = mol.atypes[perm_arr].copy()
        if mol.qs     is not None: mol.qs     = mol.qs[perm_arr].copy()
        if mol.Rs     is not None: mol.Rs     = mol.Rs[perm_arr].copy()
        if mol.enames is not None: mol.enames = [mol.enames[i] for i in perm_arr]
        at_mmff_perm = getattr(mol, 'atom_types_mmff', None)
        if at_mmff_perm is not None: mol.atom_types_mmff = [at_mmff_perm[int(i)] for i in perm_arr]
        if mol.bonds  is not None:
            remapped_bonds = []
            for a, b in mol.bonds: remapped_bonds.append((int(inv_perm[int(a)]), int(inv_perm[int(b)])))
            mol.bonds = remapped_bonds
        npi_list     = np.asarray(npi_raw, dtype=np.int32)[perm_arr].tolist()
        nep_list     = np.asarray(nep_raw, dtype=np.int32)[perm_arr].tolist()
        is_node      = np.asarray(is_node_raw, dtype=np.int32)[perm_arr].tolist()
        mol.npi_list = npi_list
        mol.nep_list = nep_list
        mol.isNode   = is_node
        mol.perm_nodes_first = perm_arr.tolist()
        mol.perm_inverse = inv_perm.tolist()
        mol.ngs = None
        mol.neighs()
        return npi_list, nep_list, is_node

    def toMMFFsp3_loc(self, mol, atom_types, bRealloc=True, bEPairs=False, bUFF=False, *, lone_pairs_pi=False, align_pi_vectors=False):
        """
        Converts an AtomicSystem to the MMFFsp3_loc representation.

        Parameters:
        - mol (AtomicSystem): The atomic system containing all data.
        - atom_types (dict): Dictionary mapping atom names to AtomType instances.
        - bRealloc (bool): Flag to indicate if reallocation is needed.
        - bEPairs (bool): Flag to include electron pairs.
        - bUFF (bool): Flag to use UFF parameters.
        """
        ang0s = [109.5 * np.pi / 180.0, 120.0 * np.pi / 180.0, 180.0 * np.pi / 180.0]  # in radians

        natom  = len(mol.apos)

        # Pre-resolve typed names to avoid ename fallback
        at_mmff = getattr(mol, 'atom_types_mmff', None)
        for i in range(natom):
            raw = at_mmff[i] if at_mmff is not None else mol.enames[i]
            tname = MOL2_ATOMTYPE_ALIASES.get(raw, raw)
            if tname not in atom_types:
                raise KeyError(f"Missing atom type {tname} for atom {i}")
            
        if self.reorder_nodes_first:
            npi_list, nep_list, isNode = self._ensure_node_first(mol, atom_types)
        else:
            npi_list, nep_list, isNode = initAtomProperties(mol, atom_types, self.capping_atoms, bPrint=False, epair_node_exemption=getattr(self, "epair_node_exemption", False))
            if isinstance(npi_list, np.ndarray): npi_list = npi_list.tolist()
            if isinstance(nep_list, np.ndarray): nep_list = nep_list.tolist()
            if isinstance(isNode, np.ndarray): isNode = isNode.tolist()
            mol.npi_list = list(npi_list)
            mol.nep_list = list(nep_list)
            mol.isNode_original = list(int(x) for x in isNode)
            isNode = [1] * natom
            mol.isNode = list(isNode)
        
        at_mmff = getattr(mol, 'atom_types_mmff', None)  # re-fetch: _ensure_node_first permutes in place, the capture above is a stale pre-permutation reference
        self.npi_list = mol.npi_list
        self.nep_list = mol.nep_list
        REQs     = getattr(mol, 'REQs', MMparams.generate_REQs_from_atom_types(mol, atom_types))
        #self.REQs[:,:] = REQs[:,:] # self.REQs not yet allocated

        nCmax  = len(mol.ngs)  # Assuming 'ngs' is a list of neighbor lists per atom
        ngs    = mol.ngs
        nngs   = np.zeros(len(ngs), dtype=np.int32)
        
        if isinstance(ngs[0], dict):
            if verbosity > 0:
                print( "!!!!!!!!!!! CONVERT FROM DICT TO ARRAY !!!!!!!!!!!!" )
            ngs_ = np.empty((nCmax,4), dtype=np.int32)
            ngbs = np.empty((nCmax,4), dtype=np.int32)
            ngs_[:,:]=-1
            for ia, ng in enumerate(ngs):
                i = 0
                nngs[ia] = len(ng)
                for k, v in ng.items():
                    ngbs[ia,i] = v # neigh bond
                    ngs_[ia,i] = k # neigh atom
                    i += 1
            ngs = ngs_
        else:
            for ia, row in enumerate(ngs):
                if isinstance(row, dict):
                    nngs[ia] = len(row)
                else:
                    nngs[ia] = sum(1 for nb in row if nb >= 0)

        for ia in range(natom):
            raw = at_mmff[ia] if at_mmff is not None else mol.enames[ia]
            at_name = MOL2_ATOMTYPE_ALIASES.get(raw, raw)
            at_type = atom_types.get(at_name)
            if at_type is None:
                continue
            nbond = int(nngs[ia])
            conf_ne = int(getattr(at_type, 'nepair', 0))
            # Amide/pyrrole-like planar conjugated N has its lone pair delocalized in the pi system;
            # omit the localized epair before any npi/valence bookkeeping, mirroring MMFFBuilder::autoConfEPi.
            if conf_ne > 0 and nbond == 3 and int(getattr(at_type, 'iZ', 0)) == 7 and int(getattr(at_type, 'npi', 0)) > 0: conf_ne = 0
            if at_mmff is not None:
                npi_calc = int(getattr(at_type, 'npi', 0))   # typed input: AtomTypes.dat npi is authoritative
            else:
                val_total = int(getattr(at_type, 'valence', 4)) + conf_ne
                npi_calc = val_total - nbond - conf_ne
                if npi_calc < 0:
                    npi_calc = 0
                if npi_calc > 2:
                    npi_calc = 2
            npi_list[ia] = int(npi_calc)
            nep_list[ia] = conf_ne

        if lone_pairs_pi:
            augmented = np.array(npi_list, dtype=np.int32)
            for ia in range(natom):
                if augmented[ia] > 0:
                    continue
                if int(nep_list[ia]) <= 0:
                    continue
                neigh_container = ngs[ia]
                if isinstance(neigh_container, dict):
                    neigh_ids = list(neigh_container.keys())
                else:
                    neigh_ids = [int(nb) for nb in neigh_container if int(nb) >= 0]
                for ja in neigh_ids:
                    if ja < 0 or ja >= natom:
                        continue
                    if augmented[ja] > 0:
                        augmented[ia] = 1
                        break
            npi_list = augmented.tolist()

        
        npi_total = sum(npi_list) 
        ne_total  = sum(nep_list) 
        if not bEPairs:
            ne_total = 0
        
        # count isNode > 0
        if self.reorder_nodes_first:
            nnode = isNode.count(1)
            ncap  = natom - nnode
        else:
            nnode = natom
            ncap  = 0
        nb    = len(mol.bonds)
        
        if verbosity > 0:
            print(f"MMFF::toMMFFsp3_loc() natom {natom} nnode {nnode} ncap {ncap} nb {nb} npi {npi_total} ne {ne_total}")

        ntors = 0
        if bRealloc:
            nPBC_ = getattr(self, 'nPBC', None) or (0,0,0)
            self.realloc(nnode=nnode, ncap=ncap + ne_total, ntors=ntors, nPBC=nPBC_)
            self.REQs[:,:] = REQs[:,:]

        # Assign atom types and positions
        etyp = atom_types.get("E", None)
        if etyp is None:
            raise ValueError("atom_types does not contain key 'E'.")


        # Initialize neighbors
        self.neighs[:] = -1  # Set all neighbors to -1
        self.bLs[:] = 0.0
        self.bKs[:] = 0.0
        self.Ksp[:] = 0.0
        self.Kpp[:] = 0.0

        # Assign positions and types
        for ia in range(natom):
            A_pos        = mol.apos[ia]
            A_type_index = mol.atypes[ia]
            
            raw = at_mmff[ia] if at_mmff is not None else mol.enames[ia]
            tname = MOL2_ATOMTYPE_ALIASES.get(raw, raw)
            atom_type = atom_types.get(tname, None)
            if atom_type is None:
                raise ValueError(f"Atom type '{tname}' not found in atom_types for ia={ia}.")

            self.apos  [ia,:3] = A_pos.astype(np.float32)
            self.atypes[ia]    = A_type_index

            ngi   = ngs[ia]
            nbond = nngs[ia]

            if isNode[ia] <= 0:
                self.neighs[ia,:] =  ngi
            else:
                # Assign parameters
                conf_index = 0  # Default configuration index, no longer using iconf
                # Try to get neighbors for this atom, if available
                # CONJUGATION RULE (user directive 2026-12-03, design_axioms_and_architecture.md axiom 3):
                # O_3/N_3 adjacent to pi-systems (carbonyl, aromatic) MUST carry pi-orbitals in MMFFsp3
                # although strictly they have none — pi-pi alignment is what keeps carboxylic -OH etc. planar.
                # npi in the type table is therefore a deliberate forcefield-design choice, not chemistry.
                conf_npi = max(int(getattr(atom_type, 'npi', 0)), int(npi_list[ia]))
                conf_ne  = int(nep_list[ia])
                if conf_npi <= 0:
                    val_total = int(getattr(atom_type, 'valence', 4)) + conf_ne
                    npi_calc = val_total - nbond - conf_ne
                    if npi_calc < 0:
                        npi_calc = 0
                    if npi_calc > 2:
                        npi_calc = 2
                    conf_npi = npi_calc

                if conf_npi > 2:
                    print(f"ERROR in MM::Builder::toMMFFsp3_loc(): atom[{ia}].conf.npi({conf_npi}) > 2 => exit()")
                    self.printAtomConf(ia, mol)
                    exit(0)

                # Angle parameters
                ang0 = atom_type.Ass * deg2rad
                ang0 *= 0.5
                self.apars[ia, 0] = np.cos(ang0)    # ssC0
                self.apars[ia, 1] = np.sin(ang0)    # ssC1
                self.apars[ia, 2] = atom_type.Kss * 4.0  # ssK
                self.apars[ia, 3] = np.sin(atom_type.Asp * deg2rad)  # piC0
                # CONJUGATION RULE (design_axioms_and_architecture.md axiom 3, fix D3/D4): an atom without own pi (npi=0,
                # e.g. carboxylic -OH O_3, amine N_3) adjacent to a pi-system conjugates into it — its pi-vector must be a
                # TRUE pi (orthogonal to its sigma bonds, piC0=0) so Kpp alignment with the neighbor pi keeps the group planar.
                # With the table sp3 Asp (O_3: -37.745 deg) Kpp drags the pseudo-pi toward the neighbor pi and twists
                # HCOOH to -41.7 deg (measured). Epairs of npi=0 hosts carry no Ksp, so the fitted sp3 epair geometry is untouched.
                # Mirrors the C++ intent in MMFFBuilder::assignSp3Params (npi_neigh>0 && npi==0).
                npi_neigh = sum(1 for k in range(nbond) if 0 <= int(ngi[k]) < natom and int(npi_list[int(ngi[k])]) > 0)
                if conf_npi == 0 and npi_neigh > 0:
                    self.apars[ia, 3] = 0.0


                if verbosity > 0: print( "nbond", nbond )
                # Setup neighbors - ngs is already populated above
                hs = np.zeros((4, 3), dtype=np.float64)
                print(f"DEBUG MMFF: ia={ia} {tname} nbond={nbond} conf_npi={conf_npi} conf_ne={conf_ne}")
                for k in range(nbond):
                    ja = ngi[k]  # ja is the atom index of the neighbor
                    if verbosity > 2: print( "ia,ja", ia,ja )
                    if ja < 0 or ja >= natom:
                        continue
                        
                    # Find the bond between atoms ia and ja
                    bond_index = ngbs[ia][k]

                    bond = mol.bonds[bond_index]
                    Aj = mol.apos[ja]
                    jraw = at_mmff[ja] if at_mmff is not None else mol.enames[ja]
                    jtname = MOL2_ATOMTYPE_ALIASES.get(jraw, jraw)
                    jtyp = atom_types.get(jtname, None)
                    if jtyp is None:
                        raise ValueError(f"Atom type '{jtname}' not found in atom_types for ja={ja}.")

                    hs_k = Aj - A_pos
                    norm = np.linalg.norm(hs_k)
                    if norm != 0:
                        hs_k /= norm
                    else:
                        hs_k = np.array([0.0, 0.0, 0.0], dtype=np.float32)
                    hs[k] = hs_k.astype(np.float64)

                    # Assign neighbor
                    self.neighs[ia, k] = ja

                    if bUFF:
                        # Assign bond parameters using UFF
                        rij, kij = self.assignBondParamsUFF(ibond_index, ia, ja, mol, atom_types)
                        self.bLs[ia, k] = rij
                        self.bKs[ia, k] = kij
                    else:
                        rij, kij = self.assignBondParamsTable(ia, ja, mol, atom_types, npi_list)
                        self.bLs[ia, k] = np.float32(rij)
                        self.bKs[ia, k] = np.float32(kij)

                    # Assign Ksp / Kpp (×Ksp_Scale = C++ production; see module Ksp_Scale comment)
                    if conf_npi > 0 or conf_ne > 0:
                        self.Ksp[ia, k] = atom_type.Ksp * Ksp_Scale
                    else:
                        self.Ksp[ia, k] = 0.0
                    if atom_type.Kpp > 0 and jtyp.Kpp > 0:
                        kppv = np.sqrt(atom_type.Kpp * jtyp.Kpp) * Ksp_Scale
                        # third review 2026-12-22 (mirror of the C++ MMFFBuilder guard): pi-pi terms are meaningful only
                        # when BOTH endpoints can conjugate (npi>0 or lone pairs ne>0); nonzero otherwise is a type-table
                        # data error (Paolo C_3 Kpp=1.3 copied from C_R — false 3.9 eV terms on saturated C-C bonds).
                        ne_i = int(getattr(atom_type, 'nepair', 0)); ne_j = int(getattr(jtyp, 'nepair', 0))
                        npi_j = max(int(getattr(jtyp, 'npi', 0)), int(npi_list[int(ngi[k])]) if 0 <= int(ngi[k]) < len(npi_list) else 0)
                        oki = (conf_npi > 0) or (ne_i > 0); okj = (npi_j > 0) or (ne_j > 0)
                        if not (oki and okj):
                            raise ValueError(f"Kpp guard: bond {ia}-{int(ngi[k])} ({atom_type.name}-{jtyp.name}) nonzero pi-pi {kppv} but an endpoint cannot conjugate (npi/ne: i={conf_npi}/{ne_i} j={npi_j}/{ne_j}) — type-table data error")
                        self.Kpp[ia, k] = kppv
                    else:
                        self.Kpp[ia, k] = 0.0

                # Setup configuration geometry based on bonds
                if nbond <= 1:
                    self.pipos[ia] = np.array([0.0, 0.0, 0.0], dtype=np.float32)
                
                # Complete configuration geometry from sigma bond directions (C++ makeConfGeom)
                self.makeConfGeom(hs, nbond, conf_npi)
                self.pipos[ia] = hs[3].astype(np.float32)

                if conf_npi > 0:
                    neigh_ids = [int(x) for x in self.neighs[ia] if int(x) >= 0]
                    hs_raw = hs[3]
                    self._dbg_topo(
                        f"PI_INIT ia={ia:4d} nb={int(nbond)} npi={int(conf_npi)} neigh={neigh_ids} "
                        f"raw=({hs_raw[0]: .6f},{hs_raw[1]: .6f},{hs_raw[2]: .6f}) "
                        f"pi=({self.pipos[ia][0]: .6f},{self.pipos[ia][1]: .6f},{self.pipos[ia][2]: .6f})"
                    )

                if bEPairs:
                    # Generate electron pairs
                    for k in range(nbond, nbond + conf_ne):
                        if k >= 4:
                            print(f"ERROR: Atom {ia} has more than 4 neighbors; additional electron pairs are ignored.")
                            exit(0)
                        ie = nnode + ncap + k - nbond
                        if ie >= self.nvecs:
                            print(f"ERROR: Electron pair index {ie} exceeds nvecs {self.nvecs}.")
                            exit(0)
                        self.neighs[ia, k] = ie
                        self.apos[ie] = self.apos[ia] + hs_filled[k - nbond] * Lepair
                        self.atypes[ie] = atom_types["E"].name  # Assuming 'E' is the type index for electron pairs
                        self.bKs[ia, k] = Kepair
                        self.bLs[ia, k] = Lepair
                        if conf_npi > 0:
                            self.Ksp[ia, k] = atom_type.Ksp
                        else:
                            self.Ksp[ia, k] = 0.0

        mol.npi_list = [int(x) for x in npi_list]
        mol.nep_list = [int(x) for x in nep_list]

        # Copy lattice vectors if present
        if mol.lvec is not None:
            self.lvec = mol.lvec.astype(np.float32)
        else:
            self.lvec = None

        # For parity with C++: do not propagate/flip pi directions here; C++ uses hs[3] from makeConfGeom directly.

        # C++ normalizes pi vectors before use in evaluation/upload (normalizePis); do the same here.
        if self.pipos is not None:
            for ia in range(min(self.nnode, self.pipos.shape[0])):
                v = self.pipos[ia]
                n = float(np.linalg.norm(v))
                if n > 1e-16:
                    self.pipos[ia] = (v / n).astype(np.float32)

        # Match C++ ffl.flipPis(Vec3dOne): enforce consistent sign of pi vectors
        if self.pipos is not None:
            ref = np.array([1.0, 1.0, 1.0], dtype=np.float32)
            for ia in range(min(self.nnode, self.pipos.shape[0])):
                if float(np.dot(self.pipos[ia], ref)) < 0.0:
                    self.pipos[ia] *= -1.0

        # Write pi-orbital unit vectors into the tail of apos (indices natoms : natoms+nnode)
        # This matches kernels expecting apos[iav + nAtoms] to hold pi orientation for each node atom
        if self.pipos is not None and self.pipos.shape[0] >= self.nnode:
            self.apos[self.natoms:self.natoms + self.nnode, :3] = self.pipos[:self.nnode, :]
            self.apos[self.natoms:self.natoms + self.nnode,  3] = 0.0

        # Prepare simple back-neighbor placeholder (atom indices). GPU expects indices into fneigh; left for future mapping.
        self.make_back_neighs()

    @staticmethod
    def _make_excl_pn(neighs, EXCL_MAX=16):
        """PN exclusion rows: sorted unique plain atom ids, 1-2+1-3, both directions, -1 padded."""
        neighs = np.asarray(neighs, dtype=np.int32)
        natoms = neighs.shape[0]
        excl = np.full((natoms, EXCL_MAX), -1, dtype=np.int32)
        for ia in range(natoms):
            inc = set()
            for ja in neighs[ia]:
                ja = int(ja)
                if 0 <= ja < natoms and ja != ia: inc.add(ja)
            for ja in list(inc):
                for jb in neighs[ja]:
                    jb = int(jb)
                    if 0 <= jb < natoms and jb != ia: inc.add(jb)
            if len(inc) > EXCL_MAX: raise ValueError(f"PN exclusion overflow ia={ia} n={len(inc)} EXCL_MAX={EXCL_MAX}")
            vals = sorted(inc)
            excl[ia,:len(vals)] = np.array(vals, dtype=np.int32)
        return excl

    @staticmethod
    def _pn_sr_type_table():
        t = {
            'E':(0.80,0.15,0.0), 'E_F':(0.70,0.12,0.0), 'E_h':(0.60,0.20,0.0),
            'E_HO':(0.75,0.10,0.0), 'E_HN':(0.75,0.10,0.0), 'E_O3':(0.80,0.15,0.0),
            'E_O2':(0.78,0.14,0.0), 'E_N3':(0.76,0.13,0.0), 'E_N2':(0.74,0.12,0.0), 'E_NR':(0.72,0.11,0.0),
        }
        for nm in ('C','N','O','F','P','S','Cl','Br'): t[nm]=(0.0,0.0,1.0)
        for nm in ('H','H_F','H_O','H_N','H_a','H_OH','H_NH2','H_CH3','H_ene','H_yne','H_ald','H_COO'): t[nm]=(0.0,0.0,0.0)
        return t

    def _pn_sr_record(self, tname, atom_types):
        table = self._pn_sr_type_table()
        cur = tname
        for _ in range(32):
            if cur in table: return table[cur]
            at = atom_types.get(cur)
            if at is None or at.parent_name in (None,'*',cur): break
            cur = at.parent_name
        raise KeyError(f"Missing synthetic SR record for atom type {tname}")

    def _pn_atom_type_name(self, mol, ia, atom_types):
        at_mmff = getattr(mol, 'atom_types_mmff', None)
        raw = at_mmff[ia] if at_mmff is not None else mol.enames[ia]
        return MOL2_ATOMTYPE_ALIASES.get(raw, raw)

    def toMMFFsp3_loc_PN(self, mol, atom_types, bUFF=False, *, lone_pairs_pi=False, align_pi_vectors=False, bSigmaHoles=True, Lepair=1.2, Kepair=10.0):
        """Separately named PN standalone export. Keeps all dummies in a contiguous tail with unique slots.

        This intentionally does not use the legacy bEPairs=True path (which reuses epair slots across hosts).
        Lepair default 1.2 Ang = Paolo's production fit value (email 2025-12, --lepairs 1.2); earlier campaign
        fixtures used 0.5 (the stale serial-fit script value). Kepair=10.0 production spring stiffness.
        """
        LepairPN = Lepair
        KepairPN = Kepair
        # G2.1 typing-driven node/cap: types declaring epair sites (e.g. donor H7) are nodes even in capping elements; generic H_ stays a cap — the capping_atoms=set() force-node-all hack is NOT needed in this path.
        # Save/restore: the flag must not leak into later legacy builds of this instance (review hardening).
        epair_node_exemption_prev = getattr(self, 'epair_node_exemption', False)
        self.epair_node_exemption = True
        try:
            self.toMMFFsp3_loc(mol, atom_types, bRealloc=True, bEPairs=False, bUFF=bUFF, lone_pairs_pi=lone_pairs_pi, align_pi_vectors=align_pi_vectors)
        finally:
            self.epair_node_exemption = epair_node_exemption_prev

        natom0   = int(self.natoms)
        nnode    = int(self.nnode)
        ncap0    = int(self.ncap)
        apos0    = self.apos.copy()
        atypes0  = self.atypes.copy()
        neighs0  = self.neighs.copy()
        reqs0    = self.REQs.copy()
        pipos0   = self.pipos.copy() if self.pipos is not None else None
        type_names = list(atom_types.keys())

        # First pass: configuration geometry per host from real bonded neighbors.
        # Reference: FireCore-fitREQH MMFFBuilder.h autoConfEPi/setPiLoop/addEpairsByPi — atoms with nb>=2
        # derive pi-directions from their own bond frame; terminal nb==1 pi atoms (carbonyl O) INHERIT the
        # pi-direction by iterative neighbor propagation, and their lone pairs are constructed in the local
        # pi frame (makeConfGeomPi), NOT in the arbitrary global-axis frame of _getSomeOrtho.
        hs_by_host = {}
        for ia in range(nnode):
            ng = [int(x) for x in neighs0[ia] if int(x) >= 0]
            nb = len(ng)
            hs = np.zeros((4,3), dtype=np.float64)
            for k,ja in enumerate(ng[:4]):
                v = apos0[ja,:3].astype(np.float64) - apos0[ia,:3].astype(np.float64)
                n = np.linalg.norm(v)
                if n <= 0.0: raise ValueError(f"PN epair geometry: zero bond vector {ia}->{ja}")
                hs[k] = v/n
            tname = self._pn_atom_type_name(mol, ia, atom_types)
            at = atom_types[tname]
            npi = int(self.npi_list[ia]) if hasattr(self, 'npi_list') else int(getattr(at,'npi',0))
            self.makeConfGeom(hs, nb, npi)
            hs_by_host[ia] = (hs, nb, at, npi, ng)

        # Pi-direction propagation (reference setPiLoop/setPiByNeigh): seeds = npi>0 hosts with nb>=2
        # (hs[3] is determined by the bond frame there); terminal nb==1 pi atoms average their neighbors'
        # pi directions iteratively until no new direction is set.
        pi_dirs = {}
        for ia, (hs, nb, at, npi, ng) in hs_by_host.items():
            if npi > 0 and nb >= 2:
                n = np.linalg.norm(hs[3])
                if n > 1e-9: pi_dirs[ia] = hs[3] / n
        for itr in range(10):
            nnew = 0
            for ia, (hs, nb, at, npi, ng) in hs_by_host.items():
                if npi <= 0 or nb != 1 or ia in pi_dirs: continue
                ja = ng[0]
                if ja in pi_dirs:
                    pi_dirs[ia] = pi_dirs[ja].copy()   # nb==1: single neighbor, sign irrelevant (epair pair is +/- symmetric)
                    nnew += 1
            if nnew == 0: break

        # Second pass: epair jobs. nb==1 npi==1 hosts (carbonyl O) get the local-pi-frame construction
        # (reference makeConfGeomPi): lone pairs at -u/2 +/- (sqrt(3)/2)*l, l = normalize(pi_dir x u).
        ep_jobs = []
        pi1_hosts = []   # hosts whose pipos entry must be overwritten with the propagated pi_dir
        for ia in range(nnode):
            if ia not in hs_by_host: continue
            hs, nb, at, npi, ng = hs_by_host[ia]
            ne = int(self.nep_list[ia]) if hasattr(self, 'nep_list') else int(getattr(at,'nepair',0))
            # Amide/pyrrole-like planar conjugated N (3 sigma bonds, npi>0) has no localized lone pair;
            # its electron pair is part of the delocalized pi system and must not become an epair dummy.
            if ne > 0 and nb == 3 and int(getattr(at, 'iZ', 0)) == 7 and int(getattr(at, 'npi', 0)) > 0: ne = 0
            if ne > 0 and nb == 1 and npi == 1:
                if ia not in pi_dirs: raise ValueError(f"PN epair geometry: host {ia} (nb=1,npi=1) has no propagated pi_dir — cannot build local-frame lone pairs")
                u  = hs[0]
                lf = np.cross(pi_dirs[ia], u)
                nlf = np.linalg.norm(lf)
                if nlf < 1e-9: raise ValueError(f"PN epair geometry: host {ia} pi_dir parallel to bond — degenerate local frame")
                lf /= nlf
                hs[1] = u*(-0.5) + lf*(+0.86602540378)
                hs[2] = u*(-0.5) + lf*(-0.86602540378)
                pi1_hosts.append(ia)
            tname = self._pn_atom_type_name(mol, ia, atom_types)
            for j in range(ne):
                k = nb + j
                if k >= 4: raise ValueError(f"PN epair overflow host={ia} nb={nb} ne={ne}")
                ityp = int(getattr(at, 'ePairType', -1))
                if ityp < 0: raise ValueError(f"PN epair host {ia} type {tname} has no ePairType")
                ep_jobs.append((ia, hs[k].copy(), ityp))

        # Second pass: sigma holes. This mirrors production ordering (epairs are inserted first;
        # hosts with epairs no longer satisfy the one-bond eligibility test).
        sg_jobs = []
        if bSigmaHoles:
            # ityp_sh = type_names.index('E_h') if 'E_h' in type_names else type_names.index('E')   # OLD: generic sigma-hole type
            for ia in range(nnode):
                ng = [int(x) for x in neighs0[ia] if int(x) >= 0]
                if len(ng) != 1: continue
                tname = self._pn_atom_type_name(mol, ia, atom_types)
                at = atom_types[tname]
                if int(getattr(at, 'ePairType', -1)) < 1: continue
                ne = int(self.nep_list[ia]) if hasattr(self, 'nep_list') else int(getattr(at,'nepair',0))
                if ne > 0: continue
                ja = ng[0]
                h = apos0[ia,:3].astype(np.float64) - apos0[ja,:3].astype(np.float64)
                n = np.linalg.norm(h)
                if n <= 0.0: raise ValueError(f"PN sigma-hole geometry: zero bond vector {ia}->{ja}")
                # typed sigma hole: the host type's own epair type (Paolo's H7 -> E_H7, carries the
                # sigma-hole SR radius/amplitude). Guard above guarantees ePairType >= 1.
                sg_jobs.append((ia, h/n, int(at.ePairType)))

        jobs = ep_jobs + sg_jobs
        ndum = len(jobs)
        self.idum0 = natom0
        self.ndum  = ndum
        natoms1  = natom0 + ndum
        nvecs1   = natoms1 + nnode

        apos1   = np.zeros((nvecs1,4), dtype=np.float32)
        neighs1 = np.full((natoms1,4), -1, dtype=np.int32)
        atypes1 = np.full(natoms1, -1, dtype=np.int32)
        reqs1   = np.zeros((natoms1,4), dtype=np.float32)
        apos1[:natom0] = apos0[:natom0]
        apos1[natoms1:natoms1+nnode] = apos0[natom0:natom0+nnode]  # pi orientations remain vector-tail stride
        for ia in pi1_hosts:
            apos1[natoms1+ia,:3] = pi_dirs[ia].astype(np.float32)   # nb==1 npi==1: replace arbitrary _getSomeOrtho pi with the propagated local pi_dir
        neighs1[:natom0] = neighs0
        atypes1[:natom0] = atypes0
        # PN uses canonical AtomTypes.dat indices, not AtomicSystem's element-like mol2 type ids.
        for ia in range(natom0):
            tname = self._pn_atom_type_name(mol, ia, atom_types)
            if tname not in type_names: raise KeyError(f"PN atom type {tname} missing from AtomTypes.dat map")
            atypes1[ia] = type_names.index(tname)
        reqs1[:natom0] = reqs0

        epair_host = np.full(ndum, -1, dtype=np.int32)
        for idum,(host,h,ityp) in enumerate(jobs):
            ia = natom0 + idum
            epair_host[idum] = host
            hn = np.linalg.norm(h)
            if hn <= 0.0: raise ValueError(f"PN epair geometry: zero direction host={host}")
            h = h / hn   # reference normalizes directions before placement (FitREQ_PN.h addAndReorderEpairs: dirs[i].normalize()) — the nb==1 construction branch uses raw non-normalized ortho vectors, without this epairs sit at 1.2*|h| instead of Lepairs (direction unchanged — the raw-construction direction IS what the fit used)
            apos1[ia,:3] = apos1[host,:3] + h.astype(np.float32)*np.float32(LepairPN)
            atypes1[ia] = ityp
            slots = np.where(neighs1[host] < 0)[0]
            if slots.size == 0: raise ValueError(f"PN dummy host {host} has no free neighbor slot")
            k = int(slots[0])
            neighs1[host,k] = ia
            neighs1[ia,0]   = host
            self.bLs[host,k] = LepairPN
            self.bKs[host,k] = KepairPN
            # D1 (design_axioms_and_architecture.md): epairs MUST be pi-coupled like real bonds — the kernel
            # evaluates evalAngCos(hpi,h,Ksp,par.w) for ANY slot with Ksp>0, so lone pairs of pi-bearing hosts
            # (carbonyl O) are held in the sigma plane and cannot rotate freely around the bond axis. Hosts
            # without pi (npi=0: water/hydroxyl O, amine N) rely on sigma-sigma angles, which is correct for sp3.
            # G.1.7: ×Ksp_Scale — C++ PN inserts dummies before toMMFFsp3_loc so epair slots take the scaled real-bond path.
            if int(self.npi_list[host]) > 0:
                htname = self._pn_atom_type_name(mol, host, atom_types)
                self.Ksp[host,k] = atom_types[htname].Ksp * Ksp_Scale

        # Validate reciprocal connectivity before exposing the export.
        for ia in range(natoms1):
            for ja in neighs1[ia]:
                ja = int(ja)
                if ja < 0: continue
                if ia not in neighs1[ja]: raise ValueError(f"PN topology non-reciprocal edge {ia}->{ja}")

        self.apos    = apos1
        self.fapos   = np.zeros((nvecs1,4), dtype=np.float32)
        self.atypes  = atypes1
        self.neighs  = neighs1
        self.REQs    = reqs1
        self.natoms  = natoms1
        self.ncap    = ncap0 + ndum
        self.nvecs   = nvecs1
        self.nDOFs   = self.nvecs*3
        self.epairHost = epair_host

        perm = getattr(mol, 'perm_nodes_first', None)
        if perm is None or len(perm) != natom0:
            perm = list(range(natom0))
        atom2orig = np.full(natoms1, -1, dtype=np.int32)
        atom2orig[:natom0] = np.array(perm, dtype=np.int32)
        atom2orig[natom0:] = np.arange(natom0, natoms1, dtype=np.int32)  # synthetic dummies have no input-atom identity
        orig2atom = np.full(natoms1, -1, dtype=np.int32)
        for ia,io in enumerate(atom2orig[:natom0]): orig2atom[int(io)] = ia
        self.atom2orig = atom2orig
        self.orig2atom = orig2atom

        self.srParams = np.zeros((natoms1,4), dtype=np.float32)
        # Provenance flag: these are SYNTHETIC placeholder records (uniform per-element amplitudes, no
        # donor/acceptor sign structure) — valid for synthetic kernel tests only. apply_epair_bundle()
        # overwrites them with the fitted production parameters and flips srParams_origin to 'fitted'.
        # pack_system refuses synthetic provenance unless init_PN(allow_synthetic=True).
        self.srParams_origin = 'synthetic'
        for ia in range(natom0):
            rec = self._pn_sr_record(self._pn_atom_type_name(mol, ia, atom_types), atom_types)
            self.srParams[ia,:3] = rec
        for idum,(host,h,ityp) in enumerate(jobs):
            tname = type_names[ityp]
            rec = self._pn_sr_record(tname, atom_types)
            self.srParams[natom0+idum,:3] = rec

        self.make_back_neighs()
        self.excl = self._make_excl_pn(self.neighs)
        # pipos must match the vector-tail DOFs (apos[natoms:natoms+nnode]); pi1_hosts overwrite was only
        # applied to apos1 — copying stale pipos0 left self.pipos out of sync (G.1.4 parity trap).
        self.pipos = apos1[natoms1:natoms1+nnode, :3].copy()
        print(f"MMFF::toMMFFsp3_loc_PN() DONE natoms={self.natoms} nnode={self.nnode} idum0={self.idum0} ndum={self.ndum}", flush=True)

    def _propagate_pi_dirs(self, mol, npi_list, *, min_norm=0.7, max_iter=4):
        if self.pipos is None:
            return
        ngs = getattr(mol, 'ngs', None)
        if ngs is None:
            return
        nnode = min(self.nnode, len(npi_list))
        for _ in range(max_iter):
            updated = False
            for ia in range(nnode):
                if npi_list[ia] <= 0:
                    continue
                v_host = self.pipos[ia]
                host_norm = np.linalg.norm(v_host)
                if host_norm >= min_norm:
                    continue
                acc = np.zeros(3, dtype=np.float32)
                neigh_container = ngs[ia] if ia < len(ngs) else []
                if isinstance(neigh_container, dict):
                    neigh_ids = list(neigh_container.keys())
                else:
                    neigh_ids = [int(nb) for nb in neigh_container if int(nb) >= 0]
                for ja in neigh_ids:
                    if ja < 0 or ja >= nnode:
                        continue
                    vj = self.pipos[ja]
                    norm_j = np.linalg.norm(vj)
                    if norm_j < 1e-6:
                        continue
                    vj_unit = (vj / norm_j).astype(np.float32)
                    if host_norm > 1e-6 and np.dot(v_host, vj_unit) < 0.0:
                        vj_unit = -vj_unit
                    elif np.linalg.norm(acc) > 1e-6 and np.dot(acc, vj_unit) < 0.0:
                        vj_unit = -vj_unit
                    acc += vj_unit
                acc_norm = np.linalg.norm(acc)
                if acc_norm >= min_norm:
                    self.pipos[ia] = (acc / acc_norm).astype(np.float32)
                    print(f"DEBUG MMFF: propagate pi_vec ia={ia} -> {self.pipos[ia]} using neighbors {neigh_ids}")
                    self._dbg_topo(
                        f"PI_PROP ia={ia:4d} neigh={neigh_ids} "
                        f"acc=({acc[0]: .6f},{acc[1]: .6f},{acc[2]: .6f}) acc_norm={float(acc_norm): .6f} "
                        f"pi=({self.pipos[ia][0]: .6f},{self.pipos[ia][1]: .6f},{self.pipos[ia][2]: .6f})"
                    )
                    updated = True
            if not updated:
                break


    def _align_pi_signs(self, mol, npi_list, *, max_iter=6):
        if self.pipos is None:
            return
        ngs = getattr(mol, 'ngs', None)
        if ngs is None:
            return
        nnode = min(self.nnode, len(npi_list))
        for _ in range(max_iter):
            flipped = False
            for ia in range(nnode):
                if npi_list[ia] <= 0:
                    continue
                v_host = self.pipos[ia]
                host_norm = np.linalg.norm(v_host)
                if host_norm < 1e-6:
                    continue
                neigh_container = ngs[ia] if ia < len(ngs) else []
                if isinstance(neigh_container, dict):
                    neigh_ids = list(neigh_container.keys())
                else:
                    neigh_ids = [int(nb) for nb in neigh_container if int(nb) >= 0]
                baseline = None
                for ja in neigh_ids:
                    if ja < 0 or ja >= nnode or npi_list[ja] <= 0:
                        continue
                    vj = self.pipos[ja]
                    norm_j = np.linalg.norm(vj)
                    if norm_j < 1e-6:
                        continue
                    baseline = (vj / norm_j).astype(np.float32)
                    if np.dot(v_host, baseline) < 0.0:
                        self.pipos[ia] = -v_host
                        flipped = True
                        self._dbg_topo(
                            f"PI_FLIP ia={ia:4d} ja={int(ja):4d} "
                            f"dot={float(np.dot(v_host, baseline)): .6f} "
                            f"pi=({self.pipos[ia][0]: .6f},{self.pipos[ia][1]: .6f},{self.pipos[ia][2]: .6f})"
                        )
                    break
            if not flipped:
                break


    def assignBondParamsTable(self, ia, ja, mol, atom_types, npi_list):
        ti = atom_types[mol.enames[ia]]
        tj = atom_types[mol.enames[ja]]
        order = 1 + min(int(npi_list[ia]), int(npi_list[ja]))
        # Try exact atom-type names first, then parents, then elements (mirrors MMFFparams::getBondType fallbacks)
        def _try(a, b):
            return MMparams.get_bond_params(self._bond_types, a, b, order)
        a0 = ti.name; b0 = tj.name
        try:
            return _try(a0, b0)
        except KeyError:
            pass
        ap = ti.parent_name if ti.parent_name and ti.parent_name != '*' else a0
        bp = tj.parent_name if tj.parent_name and tj.parent_name != '*' else b0
        for a1, b1 in ((ap, b0), (a0, bp), (ap, bp)):
            try:
                return _try(a1, b1)
            except KeyError:
                pass
        ae = ti.element_name if ti.element_name else a0
        be = tj.element_name if tj.element_name else b0
        return _try(ae, be)
        

    def assignBondParamsUFF(self, ib, ai, aj, mol, atom_types):
        """
        Calculate bond parameters for a bond in the molecule using UFF.

        Args:
        - ib (int): Bond index.
        - ai (int): Index of the first atom in the bond.
        - aj (int): Index of the second atom in the bond.
        - mol (AtomicSystem): Molecular system.
        - atom_types (dict): Dictionary of atom types.

        Returns:
        - (float, float): Tuple of bond length (rij) and bond stiffness (kij).
        """
        bond = mol.bonds[ib]
        
        # Load element types if not already loaded
        if not hasattr(self, 'element_types'):
            base_path = os.path.dirname(os.path.abspath(__file__))
            data_path = os.path.join(base_path, "../../cpp/common_resources/")
            self.element_types = MMparams.read_element_types(os.path.join(data_path, 'ElementTypes.dat'))
        
        # Use getattr to get isNode or create it if not exist
        capping_atoms = ['H', 'F', 'Cl', 'Br', 'I']
        isNode = getattr(mol, 'isNode', 
                         np.array([0 if atom_types[e].element_name in capping_atoms else 1 
                                  for e in mol.enames]))
        
        # Use getattr to get npi_list or create it if not exist
        npi_list = getattr(mol, 'npi_list', 
                          np.array([atom_types[e].npi for e in mol.enames]))
        
        # Get the number of pi electrons for each atom in the bond
        if isNode[ai]:
            npi = npi_list[ai]
        else:
            npi = 0
        if isNode[aj]:
            npj = npi_list[aj]
        else:
            npj = 0

        # Get atom types for both atoms
        ti = atom_types[mol.enames[ai]]
        tj = atom_types[mol.enames[aj]]
        
        # Get element properties
        element_i = self.element_types[ti.element_name]
        element_j = self.element_types[tj.element_name]
        
        # Get electronegativities from ElementType
        Ei = element_i.Eaff  # Electronegativity
        Ej = element_j.Eaff  # Electronegativity
        
        # Use Qbase from AtomType for charges
        Qi = ti.Qbase
        Qj = tj.Qbase

        # Bond order calculation
        BO = 1 + min(npi, npj)
        
        # UFF natural bond radius from AtomType
        ri = ti.Ruff
        rj = tj.Ruff

        # Compute rBO (bond order correction) and rEN (electronegativity correction)
        if BO > 0:
            rBO = -0.1332 * (ri + rj) * np.log(BO)
        else:
            rBO = 0.0
            
        denominator = Ei * ri + Ej * rj
        if denominator != 0.0 and Ei >= 0 and Ej >= 0:
            rEN = ri * rj * ((np.sqrt(Ei) - np.sqrt(Ej))**2) / denominator
        else:
            # Default to zero if we can't calculate properly
            rEN = 0.0

        # Calculate the natural bond length
        rij = ri + rj + rBO - rEN

        # Calculate force constant in kcal/(mol*Angstrom^2)
        Zi = Qi  # Formal charge
        Zj = Qj  # Formal charge
        kij = 664.12 * ((Zi * Zj) / (rij**3)) * ri * rj

        # Debug information (commented out)
        # print(f"bondUFF[{ti.name},{tj.name},{BO}] kij={kij} rij={rij}({ri},{rj}|{rBO},{rEN}) k={kij}({Qi},{Qj}) E=({Ei},{Ej}) {ti.name} {tj.name}")

        return (rij, kij)

    def makeConfGeom(self, hs, nb, npi):
        """
        Sets up the configuration geometry based on bond vectors.

        Parameters:
        - nb (int): Number of bonds.
        - npi (int): Number of pi-orbitals.
        - hs (np.ndarray): Preallocated array with shape (4, 3) to store bond direction vectors.

        Returns:
        - np.ndarray: The filled hs array with shape (4, 3).
        """
        hs = np.asarray(hs, dtype=np.float64)
        assert hs.shape == (4, 3)
        if nb == 3:
            # Defined by 3 sigma bonds
            cross_prod = np.cross(hs[1] - hs[0], hs[2] - hs[0])
            norm = np.linalg.norm(cross_prod)
            if norm != 0:
                cross_prod *= (-1.0 / norm)
            else:
                cross_prod = np.array([0.0, 0.0, 0.0], dtype=np.float64)

            if npi == 0:
                # sp3 no-pi
                dot_product = np.dot(cross_prod, hs[0] + hs[1] + hs[2])
                if dot_product > 0:
                    cross_prod *= -1
                hs[3] = cross_prod
            else:
                hs[3] = cross_prod

        elif nb == 2:
            # Defined by 2 sigma bonds
            v1 = hs[0]
            v2 = hs[1]
            b = np.cross(v1, v2)
            nb2 = float(np.dot(b, b))
            if nb2 > 0.0:
                b *= (1.0 / np.sqrt(nb2))
            else:
                b[:] = 0.0
            a = (v2 - v1)
            na2 = float(np.dot(a, a))
            if na2 > 0.0:
                a *= (1.0 / np.sqrt(na2))
            else:
                # fallback: pick any ortho to v1
                ax = np.array([1.0, 0.0, 0.0], dtype=np.float64)
                if abs(float(v1[0])) > 0.9:
                    ax[:] = (0.0, 1.0, 0.0)
                a = np.cross(v1, ax)
                na2 = float(np.dot(a, a))
                if na2 > 0.0:
                    a *= (1.0 / np.sqrt(na2))
                else:
                    a[:] = 0.0
            c = np.cross(b, a)

            if npi == 0:
                # -CH2- like sp3 no-pi => 109.5 degrees
                cb = 0.81649658092  # sqrt(2/3)
                cc = 0.57735026919  # sqrt(1/3)
                hs[2] = c * cc + b * cb
                hs[3] = c * cc - b * cb
            elif npi == 1:
                hs[2] = c
                hs[3] = b
            else:
                hs[2] = c
                hs[3] = b

        elif nb == 1:
            # Defined by 1 sigma bond
            norm_c = np.linalg.norm(hs[0])
            if norm_c != 0:
                c = hs[0] / norm_c
            else:
                c = np.array([0.0, 0.0, 0.0], dtype=np.float64)

            # C++: c.getSomeOrtho(m.b,m.a);
            b, a = self._getSomeOrtho(c)   # C++ uses raw (non-normalized) vectors

            if npi == 0:
                # -CH3 like sp3 no-pi => 109.5 degrees
                ca = 0.81649658092  # sqrt(2/3)
                cb = 0.47140452079  # sqrt(2/9)
                cc = -0.33333333333  # 1/3
                hs[1] = c * cc + b * (cb * 2)
                hs[2] = c * cc - b * cb + a * ca
                hs[3] = c * cc - b * cb - a * ca
            elif npi == 1:
                # =CH2 like sp2 1-pi => 60 degrees
                ca = 0.86602540378  # cos(30 degrees)
                cc = -0.5           # sqrt(1/8)
                hs[1] = c * cc + a * ca
                hs[2] = c * cc - a * ca
                hs[3] = b
            else:
                # #CH like sp2-pi
                hs[1] = c * -1
                hs[2] = b
                hs[3] = a

        elif nb == 0:
            # Defined by 0 sigma bonds
            # Assume hs[0] is already defined
            norm_c = np.linalg.norm(hs[0])
            if norm_c != 0:
                c = hs[0] / norm_c
            else:
                c = np.array([0.0, 0.0, 0.0], dtype=np.float64)

            # C++: c.getSomeOrtho(m.b,m.a);
            b, a = self._getSomeOrtho(c)   # C++ uses raw (non-normalized) vectors

            if npi == 0:
                # CH4 like sp3 no-pi => 109.5 degrees
                ca = 0.81649658092  # sqrt(2/3)
                cb = 0.47140452079  # sqrt(2/9)
                cc = -0.33333333333  # 1/3
                hs[1] = c * cc + b * (cb * 2)
                hs[2] = c * cc - b * cb + a * ca
                hs[3] = c * cc - b * cb - a * ca
                hs[0] = c  # Assuming hs[0] is the original bond direction
        return hs

        # After parameters and orientations are prepared, populate the pi-orbital vectors in the apos buffer


    def printAtomConf(self, ia, mol):
        """
        Prints the configuration of a specific atom for debugging.

        Parameters:
        - ia (int): Index of the atom.
        - mol (AtomicSystem): The atomic system containing all data.
        """
        print(f"printAtomConf({ia}) neighs: {self.neighs[ia]}", end="")
        if ia < self.nnode:
            print(f" apars: {self.apars[ia]} bLs: {self.bLs[ia]} bKs: {self.bKs[ia]} Ksp: {self.Ksp[ia]} Kpp: {self.Kpp[ia]} pipos: {self.pipos[ia]}")
        else:
            print()

    def printArrays(self):
        print("MMFF::printArrays(): natoms: {self.natoms}  nvecs: {self.nvecs}  nnode: {self.nnode}  ncap: {self.ncap}  ntors: {self.ntors}")
        print("apos",   self.apos )
        print("REQs",   self.REQs )
        print("neighs", self.neighs )
        print("bLs",    self.bLs )
        print("bKs",    self.bKs )
        print("apars",  self.apars )
        print("Ksp",    self.Ksp )
        print("Kpp",    self.Kpp )

# IF MAIN
if __name__ == "__main__":

    from ..atomicUtils import AtomicSystem

    # Define AtomType instances with npi and ne
    atom_types = {
        "C": AtomType(name="C", Kss=300.0, Asp=109.5, Ksp=100.0, Kpp=150.0, npi=0, ne=0),
        "H": AtomType(name="H", Kss=200.0, Asp=109.5, Ksp=50.0,  Kpp=75.0,  npi=0, ne=0),
        "O": AtomType(name="O", Kss=350.0, Asp=109.5, Ksp=120.0, Kpp=180.0, npi=0, ne=0),
        "E": AtomType(name="E", Kss=0.0,   Asp=0.0,   Ksp=0.0,   Kpp=0.0,   npi=0, ne=1)  # Electron pairs
    }

    mol = AtomicSystem(
        apos=np.array([[0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0]], dtype=np.float32),
        atypes=np.array([0, 1, 1, 1], dtype=np.int32),  # Example type indices
        enames=["C", "H", "H", "H"],
        lvec=np.identity(3, dtype=np.float32),
        qs=np.array([0.0, 0.0, 0.0, 0.0], dtype=np.float32),
        Rs=np.array([[1.5, 0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0, 0.0]], dtype=np.float32),
        bonds=[
            Bond(i=0, j=1, l0=1.0, k=300.0),
            Bond(i=0, j=2, l0=1.0, k=300.0),
            Bond(i=0, j=3, l0=1.0, k=300.0)
        ],
        ngs=[[1, 2, 3, -1]],  # Neighbor lists for each atom
        dihedrals=[],          # No dihedrals in this simple example
        iconf=[0, -1, -1, -1], # Atom 0 is in configuration 0, others are not
        npi_list=[0, 0, 0, 0],
        nep_list=[0, 0, 0, 0]
    )

    # Initialize MMFF instance
    mmff = MMFF(bTorsion=True, verbosity=1)

    # Convert AtomicSystem to MMFFsp3_loc representation
    mmff.toMMFFsp3_loc(
        mol=mol,
        atom_types=atom_types,
        bRealloc=True,
        bEPairs=True,
        bUFF=False
    )

    # Optionally, print atom configurations for debugging
    mmff.printAtomConf(0, mol)  # Replace 0 with desired atom index
