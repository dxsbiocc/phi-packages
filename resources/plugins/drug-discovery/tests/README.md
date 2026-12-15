# drug-discovery Script Tests

Covers all 8 scripts in `resources/plugins/drug-discovery/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/drug-discovery/tests/generate_fixtures.py
python3 resources/plugins/drug-discovery/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/drug-discovery/tests/test_scripts.py
```
