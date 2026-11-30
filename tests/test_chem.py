import pytest
from closedloop.chem import element_mass, element_moles, molar_mass, parse_formula


@pytest.mark.parametrize("formula, expected", [
    ("CO2", 12.011 + 2 * 15.999),
    ("H2O", 2 * 1.008 + 15.999),
    ("C6H12O6", 6 * 12.011 + 12 * 1.008 + 6 * 15.999),
    ("Ca(OH)2", 40.078 + 2 * (15.999 + 1.008)),
    ("(NH4)2SO4", 2 * (14.007 + 4 * 1.008) + 32.06 + 4 * 15.999),
    ("CH1.8O0.5N0.2", 12.011 + 1.8 * 1.008 + 0.5 * 15.999 + 0.2 * 14.007),
])
def test_molar_mass(formula, expected):
    assert molar_mass(formula) == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize("formula, charge", [
    ("NH4+", 1), ("NO3-", -1), ("SO4^2-", -2), ("Ca^2+", 2), ("PO4^3-", -3), ("CO2", 0),
])
def test_charge(formula, charge):
    assert parse_formula(formula)[1] == charge


def test_element_counts():
    assert parse_formula("Ca(H2PO4)2")[0] == {"Ca": 1, "H": 4, "P": 2, "O": 8}


def test_element_mass_sums_to_total():
    parts = element_mass("C6H12O6", 1000.0)
    assert sum(parts.values()) == pytest.approx(1000.0)
    assert parts["C"] == pytest.approx(1000.0 * 6 * 12.011 / molar_mass("C6H12O6"))


def test_element_moles():
    assert element_moles("CO2", molar_mass("CO2"))["O"] == pytest.approx(2.0)


@pytest.mark.parametrize("bad", ["", "Xx2", "H2O)", "(H2O", "2H2O", "h2o"])
def test_bad_formulas(bad):
    with pytest.raises(ValueError):
        parse_formula(bad)
