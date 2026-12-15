# multi-omics Script Tests

Covers all 9 scripts in `resources/plugins/multi-omics/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/multi-omics/tests/generate_fixtures.py
python3 resources/plugins/multi-omics/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/multi-omics/tests/test_scripts.py
```
