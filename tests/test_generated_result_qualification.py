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


def test_scoped_history_absolute_floor(tmp_path):
    a,b=tmp_path/"a.csv",tmp_path/"b.csv"
    a.write_text("time_s,s10_q_m,s10_velocity_m_per_s\n0,0.0002201777817446935,0.4394350829126381\n")
    b.write_text("time_s,s10_q_m,s10_velocity_m_per_s\n0,0.00022017780097784677,0.43943499055737334\n")
    assert qualify.compare_csv(a,b)["flags"]
    limits={"s10_q_m":1e-10,"s10_velocity_m_per_s":1e-6}
    assert not qualify.compare_csv(a,b,absolute_by_column=limits)["flags"]
    b.write_text("time_s,s10_q_m,s10_velocity_m_per_s\n0,0.0003,0.43943499055737334\n")
    assert qualify.compare_csv(a,b,absolute_by_column=limits)["flags"]


def test_svg_coordinate_roundoff_contract(tmp_path,monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules,"qualify_generated_results",qualify)
    spec=importlib.util.spec_from_file_location("tracked",Path(__file__).resolve().parents[1]/"scripts/compare_tracked_results.py")
    tracked=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tracked)
    a,b=tmp_path/"a.svg",tmp_path/"b.svg"
    def write(path,coord,color="black"):
        path.write_text('<svg xmlns="http://www.w3.org/2000/svg"><path d="M 0 '+coord+' L 3 4" stroke="'+color+'"/></svg>')
    write(a,"303.155313")
    write(b,"303.155312")
    assert tracked.svg_coordinate_roundoff(a,b)
    write(b,"303.15")
    assert not tracked.svg_coordinate_roundoff(a,b)
    write(b,"303.155312","red")
    assert not tracked.svg_coordinate_roundoff(a,b)
