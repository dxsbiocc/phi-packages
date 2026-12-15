# chromatin-profiling Script Tests

Covers all 10 scripts in `resources/plugins/chromatin-profiling/skills/*/scripts/`.

## Run
```bash
python3 resources/plugins/chromatin-profiling/tests/generate_fixtures.py
python3 resources/plugins/chromatin-profiling/tests/test_scripts.py --python /path/to/env/bin/python --rscript /path/to/Rscript
pytest resources/plugins/chromatin-profiling/tests/test_scripts.py
```
