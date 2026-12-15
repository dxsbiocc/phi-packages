# single-cell Script Tests

Covers all 16 scripts in `resources/plugins/single-cell/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/single-cell/tests/generate_fixtures.py
python3 resources/plugins/single-cell/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/single-cell/tests/test_scripts.py
```
