# Draw3D_Molecular.h

3D drawing utilities specialized for molecular visualization using OpenGL. Provides helpers to render atoms, bonds, labels, neighbors, bond metrics, torsions, electrostatic shells, and PBC-aware connections.

## Includes

- SDL/OpenGL: `<SDL2/SDL.h>`, `<SDL2/SDL_opengl.h>`
- C std: `<math.h>`, `<cstdlib>`, `<stdio.h>`, `<stdint.h>`
- Math: `fastmath.h`, `Vec2.h`, `Vec3.h`, `Mat3.h`, `quaternion.h`
- Drawing base: `Draw.h`, `Draw3D.h`
- Molecular data: `Forces.h`, `MMFFparams.h`

---

## Namespace `Draw3D`

### Geometry and helpers

- `void plotSurfPlane(Vec3d normal, double c0, Vec2d d, Vec2i n)` — Draw a grid of a plane defined by normal and offset.
- `void torsion(Quat4i t, const Vec3d* apos)` — Draw three connected bond arrows for torsion quadruplet.
- `void makeSphereOgl(int& ogl, int nsub, float sz)` — Compile a sphere display list with `nsub` subdivisions and radius `sz`.

### Atoms and labels

- `void atomsREQ(int n, Vec3d* ps, Quat4d* REQs, int ogl_sph, float qsc=1, float Rsc=1, float Rsub=0, bool bPointCross=false, Vec3d pos0=Vec3dZero)` — Render atoms as spheres (or crosses) with colors from charge and radii from REQ.
- `void atomLabels(int n, const Vec3d* apos, int fontTex, float sz=7)` — Draw per-atom index labels.
- `void atomTypes(int n, const Vec3d* apos, const int* itypes, const AtomType* types, int fontTex, float sz=0.02)` — Draw per-atom type names.
- `void atomPropertyLabel(int n, double* data, Vec3d* ps, int pitch, int offset, int fontTex, float sz=0.02, const char* format="%4.2f\0")` — Label atoms by a numeric property from a strided array.

### Bonds and bond properties

- `void bonds(int n, const Vec2i* b2a, const Vec3d* apos)` — Draw simple bond line segments.
- `void bondLabels(int n, const Vec2i* b2a, const Vec3d* apos, int fontTex, float sz=0.02)` — Label bonds by index at midpoints.
- `void bondsLengths(int n, const Vec2i* b2a, const Vec3d* apos, int fontTex, float sz=0.01, const char* format="%4.2f\0")` — Label bonds by measured length.
- `void bondPropertyLabel(int n, double* data, const Vec2i* b2a, Vec3d* ps, int pitch, int offset, int fontTex, float sz=0.01, const char* format="%4.2f\0")` — Label bonds by a numeric property.
- `void bondLengthColorMap(int n, const Vec2i* b2a, const Vec3d* apos, double* bL0s, double dLmax)` — Color bonds by deviation from reference length per-bond.
- `void bondLengthColorMap(int n, const Vec2i* b2a, const Vec3d* apos, Vec2d lrange)` — Color bonds by deviation from a global length range.
- `void bondLengthColorMap(int n, const Vec2i* b2a, const Vec3d* apos, double* clr)` — Color bonds directly from a scalar map in [-1,1].

### Periodic boundary conditions (PBC)

- `void pbcBondNeighLabels(int n, const Vec2i* b2a, const Vec3d* apos, const Vec3d* pbcShifts, int fontTex, float sz=0.01)` — Label atom indices for bonds crossing PBC, shifted to image positions.
- `void bondsPBC(int n, const Vec2i* b2a, const Vec3d* apos, const Vec3d* pbc_shifts)` — Draw bonds with explicit shift vectors per bond.
- `void bondsPBC(int n, const Vec2i* b2a, const Vec3d* apos, const Vec3i* pbc, const Mat3d& lvec)` — Draw bonds using integer cell offsets and lattice vectors.

### Neighbors and angles

- `void atomNeighs(int ia, int perAtom, int* neighs, int* neighCell, Vec3d* apos, Vec3d* shifts=0)` — Draw neighbor lines from one atom; optional cell shifts.
- `void atomNeighs(int ia, int perAtom, int* neighs, int* neighCell, Quat4f* apos, Vec3d* shifts=0)` — Same for packed float positions.
- `void neighs(int na, int perAtom, int* neighs, int* neighCell, Vec3d* apos, Vec3d* shifts=0)` — Draw neighbor graph for all atoms.
- `void neighs_multi(int na, int perAtom, int* neighs, int* neighCell, Quat4f* apos, Vec3d* shifts=0, int isys=0, int nvec=-1)` — Neighbor lines for a selected system in a packed multi-system buffer.
- `void angle(const Vec3i& ang, const Vec2d& cs0, const Vec3d* apos, int fontTex)` — Draw angle triangle and label with angle value.

### Vectors and fields

- `void vecsInPos(int n, const Vec3d* vecs, const Vec3d* pos, double sz=1.0)` — Draw vectors as line segments at positions.
- `int drawESP(int na, Vec3d* apos, Quat4d* REQs, Quat4d REQ)` — Sample points on atom-centered shells, filter by overlap, color by potential; returns point count.

### Conditional helpers (compiled when headers present)

- `void atoms(int n, Vec3d* ps, int* atypes, const MMFFparams& params, int ogl_sph, float qsc=1, float Rsc=1, float Rsub=0)` — Color atoms by type and draw spheres (requires `MMFFparams.h`).
- `void drawBonds(const MM::Builder& builder)` — Draw bonds from a molecular builder (requires `MMFFBuilder.h`).
- `void drawNeighs(const MM::Builder& builder)` — Draw neighbor links from a molecular builder (requires `MMFFBuilder.h`).
- `void drawBonds(const MMFFsp3& ff, double Fsc=0.0)` — Draw bonds from an sp3 force field (requires `MMFFsp3.h`).
- `void drawNeighs(const MMFFsp3& ff, double Fsc=0.0)` — Draw neighbors and optionally forces (requires `MMFFsp3.h`).

---

## Notes

- Functions use immediate-mode OpenGL for simplicity; for performance, prefer compiled display lists for repeated geometry.
- Many functions assume arrays are valid and sized as specified; PBC helpers take either explicit shift vectors or lattice integer offsets.
- `drawESP` uses Fibonacci sampling on a sphere and a simple overlap filter to visualize accessible ESP shells.

---

## See also

- Source header: `cpp/common_SDL/SDL2OGL/Draw3D_Molecular.h`
- Related docs: [MolGUI.h.md](MolGUI.h.md), [EditorGizmo.h.md](EditorGizmo.h.md), [MolecularDraw.h.md](MolecularDraw.h.md)
