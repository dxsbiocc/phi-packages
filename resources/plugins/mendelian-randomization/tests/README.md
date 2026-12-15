# mendelian-randomization Script Tests

Covers all 8 scripts in `resources/plugins/mendelian-randomization/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/mendelian-randomization/tests/generate_fixtures.py
python3 resources/plugins/mendelian-randomization/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/mendelian-randomization/tests/test_scripts.py
```
