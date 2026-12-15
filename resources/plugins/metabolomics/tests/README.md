# metabolomics Script Tests

Covers all 13 scripts in `resources/plugins/metabolomics/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/metabolomics/tests/generate_fixtures.py
python3 resources/plugins/metabolomics/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/metabolomics/tests/test_scripts.py
```
