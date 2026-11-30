import pandas as pd
import pytest

import closedloop as cl
from closedloop.chem import ATOMIC_MASS, molar_mass


def ledger():
    return pd.DataFrame(
        [
            ("external", "crew", "CH2O", 30.0),
            ("crop", "crew", "CH2O", 70.0),
            ("crew", "crop", "CO2", 100.0),
            ("crew", "external", "CO2", 10.0),
        ],
        columns=["source", "sink", "species", "mass"],
    )


def test_material_closure():
    assert cl.material_closure(5.0, 100.0) == pytest.approx(0.95)
    with pytest.raises(ValueError):
        cl.material_closure(1.0, 0.0)


def test_residence_and_depletion():
    assert cl.residence_time(100.0, 4.0) == 25.0
    assert cl.time_to_depletion(100.0, 4.0) == 25.0
    assert cl.time_to_depletion(100.0, 0.0) == float("inf")


def test_element_budget_carbon():
    b = cl.element_budget(ledger())
    fc_food = ATOMIC_MASS["C"] / molar_mass("CH2O")
    fc_co2 = ATOMIC_MASS["C"] / molar_mass("CO2")
    assert b.loc["C", "imports"] == pytest.approx(30 * fc_food)
    assert b.loc["C", "exports"] == pytest.approx(10 * fc_co2)
    assert b.loc["C", "internal"] == pytest.approx(70 * fc_food + 100 * fc_co2)
    assert b.loc["C", "net_accumulation"] == pytest.approx(30 * fc_food - 10 * fc_co2)


def test_element_closure_matches_mass_ratio():
    c = cl.element_closure(ledger(), consumers=["crew"])
    # All crew carbon arrives as CH2O, so carbon closure equals the mass ratio.
    assert c.loc["C", "closure"] == pytest.approx(0.70)
    assert c.loc["H", "closure"] == pytest.approx(0.70)


def test_ledger_mass_is_conserved_by_expansion():
    led = ledger()
    assert cl.element_ledger(led)["mass"].sum() == pytest.approx(led["mass"].sum())


def test_ledger_validation():
    with pytest.raises(ValueError):
        cl.element_budget(pd.DataFrame({"source": ["a"], "sink": ["a"], "species": ["CO2"], "mass": [1.0]}))
    with pytest.raises(ValueError):
        cl.element_budget(pd.DataFrame({"source": ["a"], "sink": ["b"], "species": ["CO2"]}))
