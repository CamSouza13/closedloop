"""Cross-check the browser calculator against the Python element accounting."""
import json
import shutil
import subprocess
from pathlib import Path

import pytest

from closedloop.chem import molar_mass

WEB = Path(__file__).resolve().parent.parent / "web"
pytestmark = pytest.mark.skipif(shutil.which("node") is None, reason="node is not installed")


def size(**kwargs):
    script = "const s=require(process.argv[1]);console.log(JSON.stringify(s.size(JSON.parse(process.argv[2]))))"
    out = subprocess.run(["node", "-e", script, str(WEB / "sizing.js"), json.dumps(kwargs)],
                         capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(out.stderr)
    return json.loads(out.stdout)


def test_stoichiometric_factors_match_python():
    r = size(crew=1, o2_demand_kg=1.0, co2_output_kg=1.0, biomass_g_m2=10.0)
    assert r["o2_per_m2_g"] == pytest.approx(10.0 * molar_mass("O2") / molar_mass("CH2O"), rel=1e-12)
    assert r["co2_per_m2_g"] == pytest.approx(10.0 * molar_mass("CO2") / molar_mass("CH2O"), rel=1e-12)


def test_required_areas():
    r = size(crew=4, o2_demand_kg=0.818, co2_output_kg=1.04, biomass_g_m2=23.0,
             harvest_index=0.4, food_demand_kg=0.6)
    o2_per_m2 = 23.0 * molar_mass("O2") / molar_mass("CH2O")
    co2_per_m2 = 23.0 * molar_mass("CO2") / molar_mass("CH2O")
    assert r["area_for_o2_m2"] == pytest.approx(4 * 818.0 / o2_per_m2, rel=1e-12)
    assert r["area_for_co2_m2"] == pytest.approx(4 * 1040.0 / co2_per_m2, rel=1e-12)
    assert r["area_for_food_m2"] == pytest.approx(4 * 600.0 / (23.0 * 0.4), rel=1e-12)


def test_available_area_closure_and_depletion():
    r = size(crew=2, o2_demand_kg=1.0, co2_output_kg=1.0, biomass_g_m2=20.0, area_m2=50.0, o2_buffer_kg=30.0)
    supply = 50.0 * 20.0 * molar_mass("O2") / molar_mass("CH2O") / 1000.0
    assert r["o2_supply_kg"] == pytest.approx(supply, rel=1e-12)
    assert r["o2_closure"] == pytest.approx(supply / 2.0, rel=1e-12)
    assert r["o2_deficit_kg"] == pytest.approx(2.0 - supply, rel=1e-12)
    assert r["o2_days_to_depletion"] == pytest.approx(30.0 / (2.0 - supply), rel=1e-12)


def test_surplus_area_caps_closure_and_never_depletes():
    r = size(crew=1, o2_demand_kg=0.5, co2_output_kg=0.5, biomass_g_m2=30.0, area_m2=500.0, o2_buffer_kg=10.0)
    assert r["o2_closure"] == 1
    assert r["o2_deficit_kg"] == 0
    assert r["o2_days_to_depletion"] is None


def test_invalid_input_is_rejected():
    with pytest.raises(RuntimeError):
        size(crew=0, o2_demand_kg=1.0, co2_output_kg=1.0, biomass_g_m2=10.0)
    with pytest.raises(RuntimeError):
        size(crew=1, o2_demand_kg=1.0, co2_output_kg=1.0, biomass_g_m2=10.0, harvest_index=1.5)


@pytest.mark.parametrize("h, o, n, source", [(1.8, 0.5, 0.2, "ammonium"), (1.8, 0.5, 0.2, "nitrate"), (1.6, 0.6, 0.05, "nitrate")])
def test_general_biomass_composition_matches_python(h, o, n, source):
    from closedloop import size_crop_area
    kwargs = dict(crew=3, o2_demand_kg=0.9, co2_output_kg=1.1, biomass_g_m2=27.0, biomass_h=h, biomass_o=o, biomass_n=n, nitrogen_source=source)
    js, py = size(**kwargs), size_crop_area(**kwargs)
    for key in ("o2_per_m2_g", "co2_per_m2_g", "area_for_o2_m2", "area_for_co2_m2", "assimilation_quotient"):
        assert js[key] == pytest.approx(getattr(py, key), rel=1e-12), key
