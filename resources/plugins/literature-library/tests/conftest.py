"""Make the tool scripts and their internal modules importable for every test."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for path in (
    ROOT / "lib",
    ROOT / "skills" / "manage-library" / "scripts",
    ROOT / "skills" / "compile-wiki" / "scripts",
):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))
