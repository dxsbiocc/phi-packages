# computational-pathology Script Tests

Covers all 10 scripts in `resources/plugins/computational-pathology/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/computational-pathology/tests/generate_fixtures.py
python3 resources/plugins/computational-pathology/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/computational-pathology/tests/test_scripts.py
```
