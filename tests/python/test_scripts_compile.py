"""Every Python file in the repository must at least be valid Python."""

import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SEARCHED = ("utils", "tests", "ci", "analytical", "deltaf_coeff_generator", "qvdw_table_generator")


def python_files():
    files = []
    for folder in SEARCHED:
        files += sorted((ROOT / folder).rglob("*.py"))
    return files


@pytest.mark.parametrize("path", python_files(), ids=lambda p: str(p.relative_to(ROOT)))
def test_compiles(path):
    compile(path.read_text(encoding="utf-8"), str(path), "exec")
