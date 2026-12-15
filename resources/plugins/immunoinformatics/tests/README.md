# immunoinformatics Script Tests

Covers all 8 scripts in `resources/plugins/immunoinformatics/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/immunoinformatics/tests/generate_fixtures.py
python3 resources/plugins/immunoinformatics/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/immunoinformatics/tests/test_scripts.py
```
