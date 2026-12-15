# wetlab-assay Script Tests

Covers all 8 scripts in `resources/plugins/wetlab-assay/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/wetlab-assay/tests/generate_fixtures.py
python3 resources/plugins/wetlab-assay/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/wetlab-assay/tests/test_scripts.py
```
