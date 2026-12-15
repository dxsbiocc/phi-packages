# statistical-genetics Script Tests

Covers all 9 scripts in `resources/plugins/statistical-genetics/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/statistical-genetics/tests/generate_fixtures.py
python3 resources/plugins/statistical-genetics/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/statistical-genetics/tests/test_scripts.py
```
