# clinical Script Tests

Covers all 17 scripts in `resources/plugins/clinical/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/clinical/tests/generate_fixtures.py
python3 resources/plugins/clinical/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/clinical/tests/test_scripts.py
```
