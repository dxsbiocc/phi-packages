# bulk-rna-seq Script Tests

Covers all 19 scripts in `resources/plugins/bulk-rna-seq/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/bulk-rna-seq/tests/generate_fixtures.py
python3 resources/plugins/bulk-rna-seq/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/bulk-rna-seq/tests/test_scripts.py
```
