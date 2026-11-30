"""Cross-check the browser closure calculator against the Python package."""
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import closedloop as cl

JS = Path(__file__).resolve().parent.parent / "web" / "closure.js"
pytestmark = pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")

LEDGER = pd.DataFrame(
    [("external", "crew", "H2O", 1.0), ("water", "crew", "H2O", 24.0), ("crew", "water", "H2O", 24.5),
     ("plants", "crew", "O2", 5.6), ("external", "crew", "O2", 0.4), ("crew", "plants", "CO2", 7.0),
     ("crew", "external", "CO2", 0.9), ("plants", "crew", "CH1.8O0.5N0.2", 3.0), ("external", "plants", "Ca(NO3)2", 0.2)],
    columns=["source", "sink", "species", "mass"])


def js(expr, *args):
    script = "const C=require(process.argv[1]);const a=JSON.parse(process.argv[2]);console.log(JSON.stringify(" + expr + "))"
    out = subprocess.run(["node", "-e", script, str(JS), json.dumps(args)], capture_output=True, text=True)
    if out.returncode != 0:
        errors = [line for line in out.stderr.splitlines() if line.startswith("Error:")]
        raise RuntimeError(errors[0] if errors else out.stderr)
    return json.loads(out.stdout)


@pytest.mark.parametrize("formula", ["H2O", "CH1.8O0.5N0.2", "Ca(NO3)2", "MgSO4(H2O)7", "NH4+", "SO4^2-", "C6H12O6"])
def test_molar_mass_matches_python(formula):
    assert js("C.molarMass(a[0])", formula) == pytest.approx(cl.molar_mass(formula), rel=1e-12)


def test_atomic_masses_match_python():
    assert js("C.ATOMIC_MASS") == cl.chem.ATOMIC_MASS


def test_element_budget_matches_python():
    got = js("C.elementBudget(C.readLedger(C.parseCSV(a[0])), 'external')", LEDGER.to_csv(index=False))
    want = cl.element_budget(LEDGER)
    assert sorted(got) == list(want.index)
    for el, row in want.iterrows():
        for col in ("imports", "exports", "internal", "net_accumulation", "cycling_fraction"):
            assert got[el][col] == pytest.approx(row[col], rel=1e-12, abs=1e-12)


def test_element_closure_matches_python():
    got = js("C.elementClosure(C.readLedger(C.parseCSV(a[0])), ['crew'], 'external')", LEDGER.to_csv(index=False))
    want = cl.element_closure(LEDGER, ["crew"])
    assert sorted(got) == list(want.index)
    for el, row in want.iterrows():
        for col in ("demand", "resupplied", "closure"):
            assert got[el][col] == pytest.approx(row[col], rel=1e-12, abs=1e-12)


def test_leak_fit_matches_python():
    rng = np.random.default_rng(3)
    t = np.linspace(0, 48, 25)
    c = 420 + 1600 * np.exp(-0.031 * t) * (1 + rng.normal(0, 0.01, t.size))
    got = js("C.fitLeakRate(a[0], a[1], a[2])", t.tolist(), c.tolist(), 420)
    want = cl.fit_leak_rate(t, c, ambient=420)
    for key in ("rate", "rate_stderr", "half_life", "r_squared"):
        assert got[key] == pytest.approx(getattr(want, key), rel=1e-9)
    assert got["n"] == want.n


def test_csv_parser_handles_quotes_tabs_and_blank_lines():
    text = 'Source\tSink\tSpecies\tMass\r\n"external"\t"tank, A"\tH2O\t2\n\n'
    assert js("C.readLedger(C.parseCSV(a[0]))", text) == [{"source": "external", "sink": "tank, A", "species": "H2O", "mass": 2}]


@pytest.mark.parametrize("text, message", [
    ("source,sink,species\na,b,H2O", "missing column"),
    ("source,sink,species,mass\na,b,H2O,-1", "non-negative"),
    ("source,sink,species,mass\na,a,H2O,1", "different compartments"),
    ("source,sink,species,mass\na,b,H2O,x", "not a number"),
])
def test_bad_ledgers_are_rejected(text, message):
    with pytest.raises(RuntimeError, match=message):
        js("C.readLedger(C.parseCSV(a[0]))", text)


def test_unknown_element_is_rejected():
    with pytest.raises(RuntimeError, match="unknown element"):
        js("C.molarMass(a[0])", "Xx2")
