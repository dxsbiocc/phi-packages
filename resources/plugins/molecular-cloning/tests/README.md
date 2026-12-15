# molecular-cloning Script Tests

Covers all 8 scripts in `resources/plugins/molecular-cloning/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/molecular-cloning/tests/generate_fixtures.py
python3 resources/plugins/molecular-cloning/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/molecular-cloning/tests/test_scripts.py
```
