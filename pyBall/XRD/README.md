# pyBall/XRD — powder Debye + strain/PDF maps

Finite-cluster powder XRD via pair-distance histogram + Debye transform (OpenCL or numpy). Strain-gradient product for Kusová: bond \(\delta\), Si–Si PDF, \(I(Q)\), Scherrer size on chem-atlas Wulff Si.

**SSOT:** [`doc/topical_audit/XRD.md`](../../doc/topical_audit/XRD.md) · **Report:** [`doc/Topics/FTIR_Nanocrystals/Atlas_Strain_PDF_XRD.md`](../../doc/Topics/FTIR_Nanocrystals/Atlas_Strain_PDF_XRD.md) · **Driver:** [`tests/tXRD/run_atlas_strain_xrd.py`](../../tests/tXRD/run_atlas_strain_xrd.py) · **HTML:** [`tests/tSiNCs/OUT_XRD/atlas_strain/index.html`](../../tests/tSiNCs/OUT_XRD/atlas_strain/index.html) · **Passivation:** [`OUT_passivation_strain/`](../../tests/tSiNCs/OUT_passivation_strain/index.html)

| File | Role |
|------|------|
| **`debye_histogram.py`** | `XRDDebye` OpenCL host — histogram, Gaussian smear, Debye, ensemble, Hessian σ |
| **`form_factors.py`** | Cromer–Mann \(f(Q)\) for H, C, Si |
| **`strain_pdf.py`** | Bond strain vs bulk nn, Si–Si PDF, Debye wrapper, 2×2 plot + multi-crystal overlays (`silyl111` styles) |
| **`__init__.py`** | Re-exports engine + strain helpers |

Kernel SSOT: `cpp/common_resources/cl/XRDDebye.cl`.
