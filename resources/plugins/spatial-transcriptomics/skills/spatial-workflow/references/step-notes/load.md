Purpose: read the spatial input and make its platform, analysis unit and state
explicit before any analysis. Principle: a Visium Space Ranger directory/.h5, a
Stereo-seq GEF/GEM, a Visium HD bin table, an imaging single-cell spatial
directory (10x Xenium, NanoString CosMx, Vizgen MERSCOPE), or an .h5ad becomes
AnnData with raw counts in the counts layer (separating negative-control/blank
probes into obs totals) and tissue coordinates in obsm['spatial']; for Stereo-seq
the square bin aggregates N×N DNBs (bin_x = (x//N)*N) and cellbin reads the
cells SAW segmented upstream. Interpretation: read the platform/bin report and
the genes-per-unit distribution — it gates a min_genes value that would delete
every unit. Choosing a bin is a biological decision (large bins for tissue
domains, cellbin/small bins or imaging platforms for cellular questions), not a
default. Pitfalls: an object without obsm['spatial'] supports only non-spatial
steps; a filtered matrix, Ensembl IDs instead of symbols, or a too-small bin all
look like "bad quality" here. Segmentation is never done in this cell — cellbin
and imaging directories consume upstream segmentation output.