# crispr Script Tests

Covers all 9 scripts in `resources/plugins/crispr/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/crispr/tests/generate_fixtures.py
python3 resources/plugins/crispr/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/crispr/tests/test_scripts.py
```
