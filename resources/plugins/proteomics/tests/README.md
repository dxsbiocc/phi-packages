# proteomics Script Tests

Covers all 9 scripts in `resources/plugins/proteomics/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/proteomics/tests/generate_fixtures.py
python3 resources/plugins/proteomics/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/proteomics/tests/test_scripts.py
```
