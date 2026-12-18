# SDL2OGL Molecular GUI Docs Index

This directory documents the molecular editor GUI components built on SDL2/OpenGL. Each entry links to the Markdown documentation and the corresponding C++ header under `cpp/common_SDL/SDL2OGL/`.

- MolGUI — main application and GUI
  - Doc: [MolGUI.h.md](MolGUI.h.md)
  - Source: `cpp/common_SDL/SDL2OGL/MolGUI.h`
  - Notes: Event modes (base/edit/scan), view toggles, non-bonded workflow, AFM/ESP rendering.

- EditorGizmo — interactive transform gizmo
  - Doc: [EditorGizmo.h.md](EditorGizmo.h.md)
  - Source: `cpp/common_SDL/SDL2OGL/EditorGizmo.h`
  - Notes: Keybindings (t/e/r, o/i/p, g/h/j), mouse controls, pick logic, axis filtering.

- MolecularDraw — molecular visualization helpers
  - Doc: [MolecularDraw.h.md](MolecularDraw.h.md)
  - Source: `cpp/common_SDL/SDL2OGL/MolecularDraw.h`
  - Notes: color helpers, neighbors, trajectories, substrates/isosurfaces.

- Draw3D_Molecular — 3D drawing utilities
  - Doc: [Draw3D_Molecular.h.md](Draw3D_Molecular.h.md)
  - Source: `cpp/common_SDL/SDL2OGL/Draw3D_Molecular.h`
  - Notes: atoms/bonds/labels, neighbor graphs, angles/torsions, ESP shells, PBC bonds.

---

## Conventions

- Minimal, one-line descriptions per function/member.
- Sections: Includes, Free functions, Classes/Types, Notes, See also.
- Cross-links between related docs are provided; prefer immediate-mode OpenGL for clarity.
