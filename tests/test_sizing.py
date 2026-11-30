import numpy as np
import pytest

from closedloop import biomass_stoichiometry, molar_mass, size_crop_area
from closedloop.sim import System


def formula(h, o, n):
    return f"CH{h:g}O{o:g}" + (f"N{n:g}" if n else "")


@pytest.mark.parametrize("h, o, n", [(2.0, 1.0, 0.0), (1.8, 0.5, 0.2), (1.6, 0.6, 0.05), (1.44, 0.66, 0.0), (2.0, 0.5, 0.25)])
@pytest.mark.parametrize("source", ["ammonium", "nitrate"])
def test_synthesis_reaction_balances(h, o, n, source):
    st = biomass_stoichiometry(h, o, n, source)
    nitrogen = "NH3" if source == "ammonium" else "HNO3"
    stoich = {("x", "CO2"): -1, ("x", "H2O"): -st.water_consumed, ("x", formula(h, o, n)): 1, ("x", "O2"): st.o2_released}
    if n:
        stoich[("x", nitrogen)] = -n
    net = System().imbalance(stoich)
    assert all(abs(v) < 1e-12 for v in net.values()), net
    assert st.molar_mass == pytest.approx(molar_mass(formula(h, o, n)))


def test_carbohydrate_default():
    st = biomass_stoichiometry()
    assert st.o2_released == 1
    assert st.assimilation_quotient == 1
    assert st.o2_per_gram == pytest.approx(molar_mass("O2") / molar_mass("CH2O"))


def test_nitrate_nutrition_releases_more_oxygen_than_ammonium():
    a = biomass_stoichiometry(1.8, 0.5, 0.2, "ammonium")
    b = biomass_stoichiometry(1.8, 0.5, 0.2, "nitrate")
    assert b.o2_released - a.o2_released == pytest.approx(2 * 0.2)  # 2 mol O2 per mol N reduced from nitrate


def test_areas():
    r = size_crop_area(crew=4, o2_demand_kg=0.818, co2_output_kg=1.04, biomass_g_m2=23.0, harvest_index=0.4, food_demand_kg=0.6)
    assert r.area_for_o2_m2 == pytest.approx(4 * 818 / (23 * molar_mass("O2") / molar_mass("CH2O")))
    assert r.area_for_food_m2 == pytest.approx(4 * 600 / (23 * 0.4))


def test_invalid_inputs():
    with pytest.raises(ValueError):
        biomass_stoichiometry(nitrogen_source="urea")
    with pytest.raises(ValueError):
        biomass_stoichiometry(0.0, 3.0, 0.0)
    with pytest.raises(ValueError):
        size_crop_area(crew=0, o2_demand_kg=1, co2_output_kg=1, biomass_g_m2=10)
