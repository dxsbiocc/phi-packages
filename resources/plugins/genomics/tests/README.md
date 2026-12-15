# genomics Script Tests

Covers all 11 scripts in `resources/plugins/genomics/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/genomics/tests/generate_fixtures.py
python3 resources/plugins/genomics/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/genomics/tests/test_scripts.py
```
