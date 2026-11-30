import numpy as np
import pandas as pd
import pytest

from closedloop import audit_conservation
from closedloop.audit import main
from closedloop.sim import Reaction, System, constant, first_order


def run(open_system: bool):
    s = System()
    s.set_stock("cabin", "CH2O", 30.0)
    s.set_stock("cabin", "O2", 100.0)
    s.add_reaction(Reaction(
        "respiration",
        {("cabin", "CH2O"): -1, ("cabin", "O2"): -1, ("cabin", "CO2"): 1, ("cabin", "H2O"): 1},
        first_order(0.1, ("cabin", "CH2O"))))
    if open_system:
        s.add_import("food", "cabin", "CH2O", constant(0.5))
        s.add_export("vent", "cabin", "CO2", first_order(0.05, ("cabin", "CO2")))
    return s.simulate(20.0, 41)


def long_stocks(res) -> pd.DataFrame:
    df = res.stocks.stack(["compartment", "species"], future_stack=True).rename("amount").reset_index()
    return df


def long_boundary(res) -> pd.DataFrame:
    ext = res.reaction_extents
    return pd.concat([
        pd.DataFrame({"time": ext.index, "species": "CH2O", "cumulative": ext["food"].to_numpy()}),
        pd.DataFrame({"time": ext.index, "species": "CO2", "cumulative": -ext["vent"].to_numpy()}),
    ])


def test_closed_run_passes():
    result = audit_conservation(long_stocks(run(False)))
    assert result.passed
    assert set(result.summary.index) == {"C", "H", "O"}
    assert result.summary["relative_residual"].max() < 1e-10


def test_open_run_passes_with_boundary_table():
    res = run(True)
    result = audit_conservation(long_stocks(res), long_boundary(res))
    assert result.passed
    assert result.summary.loc["C", "boundary_net"] == pytest.approx(
        res.reaction_extents["food"].iloc[-1] - res.reaction_extents["vent"].iloc[-1])


def test_open_run_fails_without_boundary_table():
    result = audit_conservation(long_stocks(run(True)))
    assert not result.passed
    assert not result.summary.loc["C", "passed"]


def test_injected_leak_is_detected_and_sized():
    stocks = long_stocks(run(False))
    last = stocks["time"].max()
    mask = (stocks["time"] == last) & (stocks["species"] == "CO2")
    stocks.loc[mask, "amount"] -= 0.25
    result = audit_conservation(stocks)
    assert not result.passed
    assert result.summary.loc["C", "max_abs_residual"] == pytest.approx(0.25, rel=1e-6)
    assert result.summary.loc["O", "max_abs_residual"] == pytest.approx(0.50, rel=1e-6)
    assert result.summary.loc["H", "passed"]


def test_mass_units_and_named_species():
    stocks = pd.DataFrame({
        "time": [0, 0, 1, 1],
        "species": ["sugar", "carbon_dioxide", "sugar", "carbon_dioxide"],
        "amount": [30.026, 0.0, 0.0, 44.009],
    })
    result = audit_conservation(stocks, unit="g", formulas={"sugar": "CH2O", "carbon_dioxide": "CO2"})
    # One mole of CH2O became one mole of CO2: carbon is conserved, H and O are not.
    assert result.summary.loc["C", "passed"]
    assert result.summary.loc["H", "max_abs_residual"] == pytest.approx(2 * 1.008)
    assert result.summary.loc["O", "max_abs_residual"] == pytest.approx(15.999)


def test_cli(tmp_path, capsys):
    res = run(True)
    sp, bp = tmp_path / "s.csv", tmp_path / "b.csv"
    long_stocks(res).to_csv(sp, index=False)
    long_boundary(res).to_csv(bp, index=False)
    assert main([str(sp), "--boundary", str(bp)]) == 0
    assert "PASS" in capsys.readouterr().out
    assert main([str(sp)]) == 1


def test_input_validation():
    with pytest.raises(ValueError):
        audit_conservation(pd.DataFrame({"time": [0], "species": ["CO2"]}))
    with pytest.raises(ValueError):
        audit_conservation(pd.DataFrame({"time": [0], "species": ["CO2"], "amount": [1.0]}))
