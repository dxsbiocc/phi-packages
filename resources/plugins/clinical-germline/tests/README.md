# clinical-germline Script Tests

Covers all 9 scripts in `resources/plugins/clinical-germline/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/clinical-germline/tests/generate_fixtures.py
python3 resources/plugins/clinical-germline/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/clinical-germline/tests/test_scripts.py
```
