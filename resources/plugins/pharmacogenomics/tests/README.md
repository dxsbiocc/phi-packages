# pharmacogenomics Script Tests

Covers all 8 scripts in `resources/plugins/pharmacogenomics/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/pharmacogenomics/tests/generate_fixtures.py
python3 resources/plugins/pharmacogenomics/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/pharmacogenomics/tests/test_scripts.py
```
