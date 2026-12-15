# spatial-transcriptomics Script Tests

Covers all 11 scripts in `resources/plugins/spatial-transcriptomics/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/spatial-transcriptomics/tests/generate_fixtures.py
python3 resources/plugins/spatial-transcriptomics/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/spatial-transcriptomics/tests/test_scripts.py
```
