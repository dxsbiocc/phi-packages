---
name: seurat-workflow
description: >-
  Run a Seurat v5/v6 single-cell RNA-seq workflow on .rds or 10x matrices:
  QC (with optional scDblFinder when installed), normalization, HVG, PCA,
  native IntegrateLayers batch correction (RPCA/CCA/JPCA), clustering, UMAP,
  markers, panel annotation, pseudobulk DE handoff, propeller-style replicate
  composition DA (sc_composition), AddModuleScore gene set scoring (sc_geneset),
  Diffusion Map/DPT/PAGA trajectory inference (sc_trajectory), heteromeric L-R
  cell communication (sc_communication), AUCell/ULM TF regulons (sc_regulon),
  and on-demand MSigDB/OmniPath fetching (sc_fetch_genesets). Use for 单细胞分析,
  scRNA-seq, Seurat, 质控, 降维聚类, 批次整合, 细胞比例差异, 基因集评分, marker,
  细胞类型注释, 轨迹推断, 细胞通讯, 转录因子活性, regulon, pseudobulk, scNotebooks.
  Not for spatial transcriptomics or scATAC-seq.
phi:
  environment: plugin:single-cell-seurat
  attachTo:
    - SingleCell
  scripts:
    - name: inspect
      description: >-
        Read a Seurat .rds, a 10x Cell Ranger matrix directory, or a
        .csv/.tsv count table and report its shape, assays, layers, reductions,
        and the metadata columns worth using. Lists which follow-up steps the
        object is ready for. Call this first on an unfamiliar input. With
        output, saves the loaded object as .rds so later steps can chain.
      run: [Rscript, ./scripts/project_inspect.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: A Seurat .rds, a 10x matrix directory, or a .csv/.tsv count table.
          output:
            type: string
            format: project-path
            description: Where to save the loaded Seurat object as .rds, inside the project.
          project:
            type: string
            description: Project name recorded on a newly created Seurat object.
          min_cells:
            type: integer
            minimum: 0
            description: Drop genes detected in fewer cells (CreateSeuratObject min.cells).
          min_features:
            type: integer
            minimum: 0
            description: Drop cells with fewer genes (CreateSeuratObject min.features).
      approval: read
      output: ./schemas/step-result.json
      timeoutSeconds: 600
    - name: qc
      description: >-
        Compute mitochondrial, ribosomal, and hemoglobin fractions, detect
        doublets when scDblFinder is available, apply the given thresholds, and
        report how many cells each threshold removed plus the metric
        distributions behind a sensible choice. Writes before/after violin
        plots. Start from raw counts.
      run: [Rscript, ./scripts/qc_filter.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: Seurat object saved as .rds, with a counts layer.
          output:
            type: string
            format: project-path
            description: Where to save the filtered object as .rds.
          figures_dir:
            type: string
            format: project-path
            description: Directory for QC plots; omit to skip figures.
          feature_low:
            type: number
            description: Minimum genes per cell (nFeature_RNA).
          feature_high:
            type: number
            description: Maximum genes per cell (nFeature_RNA).
          count_low:
            type: number
            description: Minimum UMI counts per cell (nCount_RNA).
          count_high:
            type: number
            description: Maximum UMI counts per cell (nCount_RNA).
          mt_max:
            type: number
            description: Maximum mitochondrial percent per cell (default 10).
          mt_pattern:
            type: string
            description: Regex for mitochondrial genes (default ^MT- for human; use ^mt- for mouse).
          detect_doublets:
            type: boolean
            description: Run scDblFinder and drop cells called doublets.
          doublet_expected_rate:
            type: number
            description: Expected doublet rate; default scales with cell number.
          quantiles:
            type: array
            items:
              type: number
            description: Quantiles to report per metric (default 0.01 and 0.99).
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 1800
    - name: preprocess
      description: >-
        Normalize (LogNormalize or SCTransform), select variable features,
        scale, run PCA, build the neighbor graph, cluster at one or more
        resolutions, and embed with UMAP and/or t-SNE. Reports variance
        explained, cluster sizes, and the top variable genes. Writes a UMAP and
        an elbow plot.
      run: [Rscript, ./scripts/preprocess_cluster.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: Seurat object saved as .rds.
          output:
            type: string
            format: project-path
            description: Where to save the processed object as .rds.
          figures_dir:
            type: string
            format: project-path
            description: Directory for the UMAP and elbow plots.
          normalization:
            type: string
            enum: [lognormalize, sct]
            description: Normalization method (default lognormalize).
          scale_factor:
            type: number
            description: LogNormalize scale factor (default 10000).
          n_variable_features:
            type: integer
            description: Number of variable features (default 2000).
          selection_method:
            type: string
            description: Variable-feature method, for example vst or mean.var.plot.
          n_pcs:
            type: integer
            description: Principal components to compute (default 30).
          dims_use:
            type: integer
            description: Dimensions used for neighbors and embedding (default n_pcs).
          resolution:
            type: array
            items:
              type: number
            description: One or more clustering resolutions, for example 0.3 0.8.
          regress_vars:
            type: array
            items:
              type: string
            description: Metadata columns to regress out while scaling.
          umap:
            type: boolean
            description: Run UMAP (default true).
          tsne:
            type: boolean
            description: Also run t-SNE.
          seed:
            type: integer
            description: Random seed (default 42).
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 3600
    - name: markers
      description: >-
        Rank marker genes per group with FindAllMarkers, write one CSV per
        group, and draw a marker heatmap. The full table is stored on the
        object so the annotate step can reuse it. Reports the top genes and
        log2 fold changes per group.
      run: [Rscript, ./scripts/find_markers.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: Seurat object saved as .rds, after clustering.
          output:
            type: string
            format: project-path
            description: Where to save the object with markers attached.
          tables_dir:
            type: string
            format: project-path
            description: Directory for one markers-<group>.csv per cluster.
          figures_dir:
            type: string
            format: project-path
            description: Directory for the marker heatmap.
          group_by:
            type: string
            description: Metadata column to group by (default seurat_clusters).
          test:
            type: string
            description: Test passed to FindAllMarkers (default wilcox).
          logfc_threshold:
            type: number
            description: Minimum log2 fold change (default 0.25).
          min_pct:
            type: number
            description: Minimum fraction of cells expressing the gene (default 0.1).
          only_positive:
            type: boolean
            description: Report positive markers only (default true).
          top_n:
            type: integer
            description: Top genes to report per group (default 10).
          assay:
            type: string
            description: Assay name; default the object's active assay.
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 3600
    - name: annotate
      description: >-
        Score every cluster against a JSON marker panel (cell type -> gene
        symbols) and label clusters either from the highest score or from an
        explicit mapping JSON (cluster -> label). Writes the label column into
        the object and draws a marker dot plot. Reports per-cluster scores and
        which panel genes were absent. Optionally runs SingleR when it is
        installed.
      run: [Rscript, ./scripts/annotate_clusters.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: Seurat object saved as .rds, after clustering.
          output:
            type: string
            format: project-path
            description: Where to save the annotated object as .rds.
          panel:
            type: string
            format: input-path
            description: JSON object mapping cell type to an array of gene symbols.
          mapping:
            type: string
            format: input-path
            description: JSON object mapping every cluster to a label; overrides panel scoring.
          figures_dir:
            type: string
            format: project-path
            description: Directory for the marker dot plot.
          group_by:
            type: string
            description: Cluster column (default seurat_clusters).
          label_column:
            type: string
            description: Metadata column to write labels into (default cell_type).
          method:
            type: string
            enum: [panel, singler]
            description: Annotation method; singler needs SingleR and celldex installed.
          min_score:
            type: number
            description: Minimum panel score to accept a label (default 0).
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 3600
    - name: pseudobulk
      description: >-
        Sum counts per sample (optionally per sample x group) into a pseudobulk
        counts table plus a sample sheet, in the exact column layout the
        repository's differential-expression wrappers read (gene_id first,
        sample-named columns, a sheet whose sample column matches them). The
        result carries wrapper_hint: pass those values to the DESeq2/limma/edgeR
        wrapper to test the contrast. Reports the design, dropped genes, and
        whether enough biological replicates exist.
      run: [Rscript, ./scripts/pseudobulk.R]
      args:
        type: object
        additionalProperties: false
        required: [input, sample_column]
        properties:
          input:
            type: string
            format: input-path
            description: Seurat object saved as .rds, with a counts layer.
          sample_column:
            type: string
            description: Metadata column naming the sample of each cell.
          group_column:
            type: string
            description: Metadata column naming the condition, for a sample-level comparison.
          counts_output:
            type: string
            format: project-path
            description: Path for the tab-separated pseudobulk counts table.
          samples_output:
            type: string
            format: project-path
            description: Path for the tab-separated sample sheet.
          min_cells:
            type: integer
            description: Minimum cells per sample to keep it (default 10).
          min_count:
            type: number
            description: Count a gene as expressed at or above this value (default 1).
          min_cells_expressing:
            type: integer
            description: Keep genes expressed in at least this many units (default 3).
          min_samples_per_group:
            type: integer
            description: Replicates expected per group for a valid comparison (default 2).
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 1800
    - name: communication
      description: >-
        Screen heteromeric ligand-receptor cell-cell communication across
        clusters/cell types using a pure-R CellPhoneDB subunit-minimum
        permutation test (with BH FDR) on the unscaled RNA data layer, writing
        interactions.tsv plus sender-receiver heatmap and dotplot PNGs.
      run: [Rscript, ./scripts/communication.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: Clustered or annotated Seurat object saved as .rds.
          interactions_output:
            type: string
            format: project-path
            description: Output TSV path for tested interactions (default communication/interactions.tsv).
          figures_dir:
            type: string
            format: project-path
            description: Directory for communication heatmap and dotplot PNGs; omit to skip figures.
          group_by:
            type: string
            description: Metadata column defining sender/receiver cell populations (default cell_type).
          interactions_path:
            type: string
            format: input-path
            description: Optional custom ligand-receptor TSV/CSV (ligand, receptor); omit for curated starter pairs.
          assay:
            type: string
            description: Assay name to read normalized expression from (default active assay).
          min_pct:
            type: number
            description: Minimum expressed cell fraction per subunit (default 0.10).
          n_perms:
            type: integer
            minimum: 50
            description: Cell-label permutations for empirical p-values (default 200).
          fdr:
            type: number
            description: BH FDR cutoff for significant interactions (default 0.05).
          seed:
            type: integer
            description: Random seed (default 42).
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 1800
    - name: notebook
      description: >-
        Render a runnable analysis notebook into the project from the fragment
        library, then open it with Phi's notebook tools and run cells on demand.
        The template is rendered, not copied: placeholders are filled from the
        input data and the requested steps, and every tunable value lands in one
        config cell at the top that the analysis cells reference. Pick a preset
        with module (4 QC-to-pseudobulk, 5 plus batch comparison, 8 plus protein
        assay, 9 plus clonotype join, 10 plus cell-cell communication) or name steps directly; dependencies are
        added automatically. inject adds an external R or Python script as a
        code cell; merge splices in another notebook, whole or a cell range.
        All sources must match the notebook language (one kernel per notebook).
        Starts from a count matrix or a saved .rds: raw-read processing
        (alignment, Cell Ranger) is the wrapper tree's job, not a notebook cell.
        Use self_check to execute every cell in the output directory now and
        fail loudly if one breaks.
      run: [python, ./scripts/build_notebook.py]
      args:
        type: object
        additionalProperties: false
        required: [output, data]
        properties:
          module:
            type: integer
            enum: [4, 5, 6, 8, 9, 10, 11]
            description: scNotebooks/extended module preset. Pass module or steps, not both.
          steps:
            type: array
            items:
              type: string
              enum: [setup, load, qc-metrics, qc-plots, doublets, filter, normalize, hvg, scale, pca, integrate, cluster, markers, annotate, assign-labels, pseudobulk, composition, geneset, trajectory, communication, regulon, save, batch-compare, adt-assay, clonotypes]
            description: >-
              Steps to render instead of a preset; declared dependencies are
              added automatically. Pass module or steps, not both.
          output:
            type: string
            format: project-path
            description: Path of the .ipynb to write inside the project.
          data:
            type: string
            format: input-path
            description: A 10x matrix directory or a Seurat .rds the notebook starts from.
          language:
            type: string
            enum: [r, python]
            description: >-
              Notebook language and kernel (default r). The R fragment library
              backs module/steps; a python notebook is assembled from inject and
              merge sources only.
          inject:
            type: array
            items:
              type: string
              format: input-path
            description: R (.R) or Python (.py) scripts to add verbatim as code cells, in order.
          merge:
            type: array
            items:
              type: string
            description: >-
              Notebooks to splice in after the rendered steps, in order. Whole
              notebook (path.ipynb) or a cell range (path.ipynb[0:6], indices
              over all cells). Must match the notebook language.
          config:
            type: string
            format: input-path
            description: JSON file of parameter overrides; keys mirror the parameter names below.
          project:
            type: string
            description: Seurat project name; defaults to the data folder name.
          output_object:
            type: string
            description: Where the notebook saves its final object, relative to the notebook folder (default analyzed.rds).
          sample_column:
            type: string
            description: Metadata column naming each cell's sample (default sample).
          clonotype:
            type: string
            description: Module 9 only - the Cell Ranger contig annotations CSV.
          min_genes:
            type: integer
            description: Initial minimum genes per cell (default 200; lower it for shallow data).
          max_counts:
            type: integer
            description: Initial maximum UMI counts per cell (default 25000).
          mt_max:
            type: number
            description: Initial maximum mitochondrial percent (default 10).
          mt_pattern:
            type: string
            description: Mitochondrial gene regex (default ^MT- for human; use ^mt- for mouse).
          n_hvg:
            type: integer
            description: Number of variable genes (default 2000).
          n_pcs:
            type: integer
            description: Principal components to compute (default 30).
          dims:
            type: integer
            description: Dimensions used for neighbours and UMAP (default 30).
          resolution:
            type: number
            description: Clustering resolution (default 0.8).
          seed:
            type: integer
            description: Random seed for reproducible clustering and embedding (default 42).
          kernel:
            type: string
            description: Kernel name written to the notebook (default plugin-single-cell-seurat / phi-python).
          self_check:
            type: boolean
            description: Execute every cell once in the output directory and fail if one breaks.
      approval: write
      output: ./schemas/notebook-result.json
      timeoutSeconds: 1800
    - name: integrate
      description: >-
        Integrate multi-batch Seurat objects natively with Seurat v5/v6
        IntegrateLayers (RPCAIntegration, CCAIntegration, or
        JointPCAIntegration) without external Harmony packages: splits RNA
        layers by batch_column, aligns embeddings, joins layers, re-clusters,
        computes UMAP and k-NN batch entropy before vs after, and writes a
        before/after comparison PNG.
      run: [Rscript, ./scripts/integrate_batches.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: Seurat object (.rds) with counts and batch_column metadata.
          output:
            type: string
            format: project-path
            description: Output integrated Seurat object (.rds).
          batch_column:
            type: string
            description: Metadata column defining batches/donors (default sample).
          method:
            type: string
            enum: [rpca, cca, jpca]
            description: Seurat IntegrateLayers method (default rpca).
          n_pcs:
            type: integer
            description: Principal components to compute (default 30).
          dims_use:
            type: integer
            description: Dimensions used for integration and UMAP (default 30).
          resolution:
            type: array
            items:
              type: number
            description: Clustering resolutions on the integrated graph (default [0.8]).
          n_variable_features:
            type: integer
            description: Highly variable features count (default 2000).
          scale_factor:
            type: number
            description: LogNormalize target scale factor (default 10000).
          selection_method:
            type: string
            description: Variable feature selection method (default vst).
          cluster_algorithm:
            type: integer
            description: Graph clustering algorithm (1=Louvain, 4=Leiden; default 1).
          assay:
            type: string
            description: Assay name to integrate (default DefaultAssay).
          figures_dir:
            type: string
            format: project-path
            description: Directory for before/after integration UMAP PNG.
          seed:
            type: integer
            description: Random seed (default 42).
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 1800
    - name: composition
      description: >-
        Replicate-aware differential cell-type composition analysis
        (propeller-style logit / arcsin-sqrt transformed proportions across
        biological replicates with Empirical Bayes variance moderation and BH FDR;
        requires >=2 replicates in >=2 conditions). Writes proportions, stats
        TSV, stacked barplot, and replicate proportion plot.
      run: [Rscript, ./scripts/composition.R]
      args:
        type: object
        additionalProperties: false
        required: [input, group_column]
        properties:
          input:
            type: string
            format: input-path
            description: Clustered/annotated Seurat object (.rds).
          sample_column:
            type: string
            description: Metadata column identifying biological replicates (default sample).
          group_column:
            type: string
            description: Metadata condition column for differential abundance testing.
          cluster_column:
            type: string
            description: Metadata cell-type / cluster column (default cell_type).
          case:
            type: string
            description: Optional case condition label for explicit two-group contrast.
          control:
            type: string
            description: Optional control condition label for explicit two-group contrast.
          transform:
            type: string
            enum: [logit, asin]
            description: Proportion variance-stabilizing transform (default logit).
          min_cells:
            type: integer
            minimum: 1
            description: Minimum total cells for a replicate sample to be included (default 10).
          comp_output:
            type: string
            format: project-path
            description: Output TSV path for composition statistics (default composition/composition_da_stats.tsv).
          figures_dir:
            type: string
            format: project-path
            description: Directory for stacked bar and replicate composition PNG plots.
          seed:
            type: integer
            description: Random seed (default 42).
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 600
    - name: geneset
      description: >-
        Score single cells for functional gene sets (Seurat::AddModuleScore on
        RNA data layer) from a .gmt/.json/TSV signature file or the curated
        starter panel, test cluster-level differences via Wilcoxon + BH FDR, and
        draw a summary heatmap PNG.
      run: [Rscript, ./scripts/geneset.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: Normalized/clustered Seurat object (.rds).
          output:
            type: string
            format: project-path
            description: Optional output .rds storing score_* metadata columns.
          group_by:
            type: string
            description: Metadata column defining groups/clusters (default seurat_clusters).
          genesets_path:
            type: string
            format: input-path
            description: Optional gene sets (.gmt, .json, or 2-col TSV); omit to use curated starter panel.
          n_bins:
            type: integer
            minimum: 2
            description: Expression bins for AddModuleScore control sampling (default 25).
          ctrl_size:
            type: integer
            minimum: 5
            description: Control genes sampled per bin (default 50).
          geneset_output:
            type: string
            format: project-path
            description: Output TSV path for cluster summary scores (default geneset/cluster_geneset_scores.tsv).
          figures_dir:
            type: string
            format: project-path
            description: Directory for the gene set score heatmap PNG.
          assay:
            type: string
            description: Assay name to score (default DefaultAssay).
          seed:
            type: integer
            description: Random seed (default 42).
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 600
    - name: trajectory
      description: >-
        Compute a transition-normalized PCA diffusion map, Diffusion Pseudotime
        (DPT) from a root cluster medoid, and a PAGA-style cluster connectivity
        graph in native R (Matrix, igraph, RSpectra). Saves 'diffmap' reduction
        and 'dpt_pseudotime' metadata when output is set, plus TSVs and PNGs.
      run: [Rscript, ./scripts/trajectory.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: Input clustered Seurat .rds (must carry 'pca' reduction).
          output:
            type: string
            format: project-path
            description: Save updated .rds containing 'diffmap' reduction and dpt_pseudotime.
          project:
            type: string
            description: Project label (default phi).
          group_by:
            type: string
            description: Cluster/cell-type metadata column (default seurat_clusters).
          root_cluster:
            type: string
            description: Biological root cluster label for DPT (defaults to first sorted level).
          n_dcs:
            type: integer
            description: Number of diffusion components to keep (default 10).
          dims:
            type: integer
            description: Number of PCA dimensions for k-NN graph (default 30).
          trajectory_output:
            type: string
            format: project-path
            description: Output TSV for cell pseudotime and DC coordinates.
          figures_dir:
            type: string
            format: project-path
            description: Directory for trajectory PAGA and DPT PNG plots.
          assay:
            type: string
            description: Assay name (default DefaultAssay).
          seed:
            type: integer
            description: Random seed (default 42).
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 600
    - name: regulon
      description: >-
        Infer single-cell transcription factor regulon activity on the unscaled
        RNA log-normalized layer via AUCell rank recovery or weighted ULM
        t-statistic. Writes a 'Regulon' assay plus per-cluster Wilcoxon FDR
        summaries and heatmap. Uses an 18-TF curated human panel by default or
        custom TSV/CSV/GMT from sc_fetch_genesets.
      run: [Rscript, ./scripts/regulon.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: Input normalized/clustered Seurat .rds.
          output:
            type: string
            format: project-path
            description: Save updated .rds containing the 'Regulon' assay.
          project:
            type: string
            description: Project label (default phi).
          group_by:
            type: string
            description: Metadata column for per-group differential activity (default seurat_clusters).
          regulons_path:
            type: string
            format: input-path
            description: Optional TF regulon table (source/tf, target, weight) or .gmt file.
          regulon_method:
            type: string
            enum: [aucell, ulm]
            description: Scoring method (default aucell).
          top_frac:
            type: number
            description: Top expressed gene fraction per cell for AUCell (default 0.05).
          min_targets:
            type: integer
            description: Minimum detected target genes per TF (default 5).
          regulon_output:
            type: string
            format: project-path
            description: Output TSV for per-cell regulon scores.
          figures_dir:
            type: string
            format: project-path
            description: Directory for regulon activity heatmap PNG.
          assay:
            type: string
            description: Assay name to score (default DefaultAssay).
          seed:
            type: integer
            description: Random seed (default 42).
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 600
    - name: fetch_genesets
      description: >-
        Download and cache MSigDB gene sets (GMT for hallmark, reactome, go_bp,
        celltype) or OmniPath CollecTRI regulons / ligrecextra L-R pairs (TSV)
        into the project directory for sc_geneset, sc_regulon, and
        sc_communication. Pure stdlib with SHA-256 caching.
      run: [python, ./scripts/fetch_genesets.py]
      args:
        type: object
        additionalProperties: false
        required: [output_dir]
        properties:
          collection:
            type: string
            enum: [hallmark, reactome, go_bp, celltype, collectri, ligrec]
            description: Resource collection to fetch (default hallmark).
          species:
            type: string
            enum: [human, mouse]
            description: Target organism (default human).
          source_url:
            type: string
            description: Optional custom or mirror URL override (supports file://).
          force:
            type: boolean
            description: Re-download even when matching SHA-256 cache exists.
          output_dir:
            type: string
            format: project-path
            description: Directory to store the downloaded GMT/TSV and manifest JSON.
      approval: write
      output: ./schemas/fetch-genesets-result.json
      timeoutSeconds: 300
    - name: env_probe
      description: >-
        Report which single-cell R packages the current environment provides,
        list the packages each scNotebooks module needs, and say which module
        cores can run here and which optional sections cannot. Call this before
        promising a workflow such as trajectory or cell-cell communication. The
        plugin environment is read-only and prebuilt, so a missing package needs
        a project environment, not an in-environment install.
      run: [Rscript, ./scripts/env_probe.R]
      args:
        type: object
        additionalProperties: false
        properties:
          module:
            type: array
            items:
              type: integer
            description: Restrict the report to these module numbers (1-13).
          write_panel:
            type: string
            format: project-path
            description: Write a starter marker-panel JSON here for the annotate step.
      approval: read
      output: ./schemas/env-probe.json
      timeoutSeconds: 300
    - name: run_chain
      description: >-
        Execute multiple Seurat fragments in a single R process in memory
        (zero repeated Rscript cold starts or intermediate .rds serialization).
        Accepts a preset module (4/5/6/8/9/10/11) or explicit steps array with
        automatic dependency resolution from assets/steps.json, optional JSON
        config overrides, optional intermediate checkpoints, and dry_run mode.
      run: [Rscript, ./scripts/run_chain.R]
      args:
        type: object
        additionalProperties: false
        required: [input]
        properties:
          input:
            type: string
            format: input-path
            description: Seurat .rds, 10x matrix directory, or count table.
          output:
            type: string
            format: project-path
            description: Final output .rds path (written once at end of chain).
          module:
            type: integer
            enum: [4, 5, 6, 8, 9, 10, 11]
            description: Preset module number (mutually exclusive with steps).
          steps:
            type: array
            items:
              type: string
            description: Explicit fragment step IDs (dependencies auto-resolved; mutually exclusive with module).
          config:
            type: string
            format: input-path
            description: Optional JSON file of parameter overrides matching steps.json keys.
          figures_dir:
            type: string
            format: project-path
            description: Directory for generated PNG plots.
          tables_dir:
            type: string
            format: project-path
            description: Directory for marker/summary TSV/CSV tables.
          checkpoint_after:
            type: array
            items:
              type: string
            description: Optional step IDs after which to save an intermediate checkpoint_<step>.rds.
          seed:
            type: integer
            description: Random seed (default 42).
          dry_run:
            type: boolean
            description: Resolve step order and skipped cold starts without running Seurat.
      approval: write
      output: ./schemas/step-result.json
      timeoutSeconds: 3600
---

# Seurat single-cell workflow

Run a reproducible Seurat analysis chain on one object at a time. Every step
reads an `.rds` and writes one, so steps chain, can be re-run in isolation, and
record the parameters they used.

## Before the first step

Call `sc_env_probe` on an unfamiliar machine, or whenever a requested
workflow is spatial transcriptomics or scATAC-seq (or requires optional
packages not in the base image). It
reports what the environment actually provides. The plugin environment
(`plugin:single-cell-seurat`, R 4.5 + Seurat 6) ships `Seurat`, `SeuratObject`,
`SingleCellExperiment`, `jsonlite`, `ggplot2`, `patchwork`, `Matrix`, `igraph`,
`RANN`, `RSpectra`, and `ComplexHeatmap`. It does **not** ship
`monocle3`, `liana`, `semla`, `ArchR`, `scDblFinder`, `harmony`, or `pheatmap`;
trajectory (`sc_trajectory`: Diffusion Map/DPT/PAGA), L-R communication
(`sc_communication`), and AUCell/ULM regulons (`sc_regulon`) run natively in
pure R + `Matrix`/`igraph`/`RSpectra`. Report external package gaps as facts
and never install packages inside the read-only environment.

- **Compute resource preflight**: Before loading large `.rds`/10x datasets (>500 MB on disk or >50,000 cells) or launching `sc_run_chain`, call `sys_check_resources` (`compute-preflight`) to verify RAM and disk headroom and cap threads to avoid OOM.
- **No silent species assumptions**: Never silently assume `Homo sapiens` (`mt_pattern: ^MT-`) or human MSigDB/OmniPath collections (`sc_fetch_genesets`). Verify gene symbol casing from `sc_inspect` or confirm organism with the user before running QC or enrichment.
- **Read references before complex parameters**: Read [analysis-playbook.md](references/analysis-playbook.md) before setting QC thresholds or invoking multi-parameter integration, trajectory, communication, or regulon tools.

## The chain

1. `sc_inspect` — what is in the file? Which steps is it ready for?
2. `sc_qc` — mitochondrial/ribosomal fraction, thresholds, distributions (plus optional `scDblFinder` when installed in a project environment; `plugin:single-cell-seurat` omits `scDblFinder`).
3. `sc_preprocess` — normalize, variable features, PCA, clusters, UMAP.
4. `sc_integrate` — native Seurat `IntegrateLayers` (RPCA/CCA/JPCA) batch correction, `JoinLayers`, and before/after batch UMAP.
5. `sc_markers` — marker genes per cluster, as tables.
6. `sc_annotate` — labels from a marker panel or an explicit mapping.
7. `sc_pseudobulk` — sample-level counts for differential expression.
8. `sc_composition` — replicate-level differential cell-type abundance (propeller logit/asin + EB FDR).
9. `sc_geneset` — `AddModuleScore` gene-set activity scoring + Wilcoxon cluster summary.
10. `sc_trajectory` — PCA diffusion map, Diffusion Pseudotime (DPT), and PAGA cluster connectivity.
11. `sc_communication` — heteromeric ligand-receptor permutation screening across cell types.
12. `sc_regulon` — AUCell or weighted ULM TF regulon activity scoring on the unscaled RNA data layer.
13. `sc_fetch_genesets` — on-demand download & SHA-256 caching of MSigDB GMTs, CollecTRI regulons, and OmniPath L-R pairs.

Skip a step only when the object already contains its result; `sc_inspect`
says which results are present.

## Rendering a notebook

`sc_notebook` renders the fragment library (`assets/fragments/`) into one
finished notebook in the project directory. It is a deterministic renderer:
steps, parameter values, and extra sources arrive as arguments, and placeholders
are filled from them and from the data path. It does not choose steps or
thresholds and does not interpret the user's request — those decisions are
yours (see Rules).

- `module` renders a preset; `steps` renders the listed steps plus their
  declared dependencies (`assets/steps.json`).
- Every tunable value lands in the first code cell (the config cell) with a
  source tag; the analysis cells reference those variables.
- `inject` adds a script verbatim as a code cell; `merge` splices in another
  notebook whole or in part (`path.ipynb[0:6]`). All sources must match
  `language` — one kernel per notebook.
- `self_check: true` executes every cell in the output directory before
  delivery, with the same relative paths the user will run with.

## Rules

- **R or Python is the user's route, not yours.** This skill is the R/Seurat
  half of the plugin; `scanpy-workflow` (`sc_py_*`, `plugin:single-cell-scanpy`) is the
  Python half. Follow the user's stated preference; default to R for `.rds`
  input and ask when only a 10x matrix is given. Never mix routes in one
  analysis — hand off only through pseudobulk tables or the 10x-style exchange
  in scanpy-workflow's `references/cross-route-handoff.md`.
- **The renderer fills; the agent decides.** Which steps to render, which
  thresholds to pass, how to edit the marker panel — these are judgements you
  make from the user's question and the data, then pass as arguments. The
  renderer never infers a threshold or picks a step from the data; a default
  that reached the notebook untouched is a decision you did not make.
- **One reading, both paths.** Pass the same thresholds read from `sc_qc`
  to the script chain (as flags) and to `sc_notebook` (as flags or a
  `config` JSON), so the two paths agree by construction, not by luck.
- **Thresholds are arguments, not guesses.** The notebooks hard-code cutoffs
  chosen by eye. Read `distribution` from `sc_qc` and pass a value that the
  data supports; say which number you chose and why.
- **A threshold that removes most cells is a warning, not a result.** The QC
  result reports `kept_fraction`; below half, stop and reconsider.
- **Counts come first.** QC and pseudobulk need a `counts` layer. If
  `counts_present` is false, re-import the raw matrix rather than normalizing
  normalized values twice.
- **Report the design, not just the label.** After annotation, say how many
  clusters got each label and how many scored below `min_score`; an unassigned
  cluster is information.
- **`avg_log2FC` is not a biological effect size.** Pass marker tables to
  downstream interpretation; do not claim a fold change without the test and the
  comparison it came from.

## Reading the results

The JSON each tool returns is the audit record: shapes before and after, the
filters that fired with their cell counts, cluster sizes, variance explained,
and every note about what could not run. Quote those numbers in your answer
instead of re-deriving them.

See [implementation notes](references/maintainers/implementation-notes.md) for
what each step computes and how the scNotebooks module maps onto it, and
[scnotebooks-porting.md](references/maintainers/scnotebooks-porting.md) for the
decisions behind this port. The teaching curriculum itself is indexed in
[scnotebooks-curriculum.md](references/maintainers/scnotebooks-curriculum.md)
with per-module package facts in
[scnotebooks-module-map.md](references/maintainers/scnotebooks-module-map.md).
For the per-stage decision procedure — which tool to call, which JSON fields
and figures to read, how to set thresholds, and the red lines — read
[analysis-playbook.md](references/analysis-playbook.md).
[references/README.md](references/README.md) indexes which document serves
which audience; [references/step-notes/](references/step-notes/) carries the
per-step learner-facing short version (the notebook's teaching cells).
