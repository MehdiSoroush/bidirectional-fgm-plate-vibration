"""Numerical inventory comparison regression tests."""
import importlib.util
from pathlib import Path
import pytest

spec=importlib.util.spec_from_file_location("qualify",Path(__file__).resolve().parents[1]/"scripts/qualify_generated_results.py")
qualify=importlib.util.module_from_spec(spec)
spec.loader.exec_module(qualify)


def test_comparison_detects_change(tmp_path):
    a,b=tmp_path/"a.csv",tmp_path/"b.csv"
    a.write_text("x,y\n1,2\n")
    b.write_text("x,y\n1,2.000000001\n")
    assert not qualify.compare_csv(a,b)["flags"]
    b.write_text("x,y\n1,2.1\n")
    assert qualify.compare_csv(a,b)["flags"]
    b.write_text("x,z\n1,2\n")
    with pytest.raises(ValueError,match="schema"):
        qualify.compare_csv(a,b)


def test_rejects_nonfinite_data(tmp_path):
    a=tmp_path/"a.csv"
    a.write_text("x,y\n1,nan\n")
    with pytest.raises(ValueError,match="nonfinite"):
        qualify.rows(a)


def test_expected_inventory():
    assert len(qualify.EXPECTED)==25
