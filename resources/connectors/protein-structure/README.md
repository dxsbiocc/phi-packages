Protein Structure connects to the UniProtKB REST API and the EMBL-EBI AlphaFold Protein Structure Database to retrieve reviewed protein sequences, functional domains, post-translational sites, PDB cross-references, and predicted 3D structural models with pLDDT confidence summaries.

### Capabilities

- Search UniProtKB entries by gene symbol, protein name, organism, or keyword, and inspect full sequence/feature records.
- Resolve AlphaFold DB predictions by UniProt accession, including per-residue pLDDT confidence metrics and PAE summaries.
- List downloadable mmCIF, PDB, BinaryCIF, and PAE JSON asset URLs for downstream structural modeling and docking workflows.

### Tools

| Tool | Description |
| --- | --- |
| `usage_terms` | Return usage terms and CC-BY 4.0 attribution for UniProtKB and AlphaFold DB. |
| `uniprot_search_proteins` | Search UniProtKB reviewed and unreviewed entries by gene, organism, or free-text query. |
| `uniprot_get_protein` | Retrieve protein sequence, domains, active sites, disease links, and PDB cross-references. |
| `alphafold_get_prediction` | Retrieve AlphaFold DB structure metadata, pLDDT summary, and model file links for a UniProt ID. |
| `alphafold_list_files` | List available AlphaFold DB coordinate and PAE matrix download URLs. |
| `alphafold_get_summary` | Retrieve global confidence distribution and structural summary statistics for an AlphaFold entry. |

### Usage Notes

- No sign-in or API key is required. Hosted read-only by [Phi Packages](https://github.com/dxsbiocc/phi-packages).
- Pairs naturally with the `protein-design`, `proteomics`, and `drug-discovery` plugins and structural wrappers (`fpocket`, `autodock_vina`, `gnina`, `boltz2`).
