# methylation Script Tests

Covers all 9 scripts in `resources/plugins/methylation/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/methylation/tests/generate_fixtures.py
python3 resources/plugins/methylation/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/methylation/tests/test_scripts.py
```
