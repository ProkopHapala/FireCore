"""XRD simulation utilities: pair-distance histogram + Debye transform on GPU."""
from .form_factors import get_form_factor_table, cromer_mann
from .debye_histogram import (
    XRDDebye, load_xyz_atoms,
    compute_sigma_from_sparse_blocks, compute_sigma_exact,
)
from .strain_pdf import (
    BULK_NN, BULK_Q, bond_strain, pair_histogram_XX, debye_I, debye_I_numpy,
    fwhm_near, plot_strain_pdf_xrd, plot_pdf_xrd_overlay, plot_pdf_xrd_overlay_split, overlay_line_style, heavy_bonds,
)
