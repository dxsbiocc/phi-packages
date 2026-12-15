# single-cell-atac Script Tests

Covers all 11 scripts in `resources/plugins/single-cell-atac/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/single-cell-atac/tests/generate_fixtures.py
python3 resources/plugins/single-cell-atac/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/single-cell-atac/tests/test_scripts.py
```
