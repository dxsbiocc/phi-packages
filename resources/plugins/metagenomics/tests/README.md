# metagenomics Script Tests

Covers all 16 scripts in `resources/plugins/metagenomics/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/metagenomics/tests/generate_fixtures.py
python3 resources/plugins/metagenomics/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/metagenomics/tests/test_scripts.py
```
