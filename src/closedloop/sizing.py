"""Steady-state sizing of a crop area against crew gas and food demand.

Biomass is written per mole of carbon as CH_xO_yN_z. Its synthesis from
carbon dioxide, water, and a nitrogen source fixes the oxygen released per
unit of biomass:

    ammonium source:  CO2 + (x - 3z)/2 H2O + z NH3  -> CH_xO_yN_z + b O2,
                      b = 1 + (x - 3z)/4 - y/2
    nitrate source:   CO2 + (x - z)/2 H2O + z HNO3 -> CH_xO_yN_z + b O2,
                      b = 1 + x/4 + 5z/4 - y/2

The default composition, CH2O with no nitrogen, is carbohydrate (b = 1).
Mineral content and elements other than C, H, O, and N are ignored.
"""
from __future__ import annotations

from dataclasses import dataclass

from .chem import ATOMIC_MASS

__all__ = ["BiomassStoichiometry", "biomass_stoichiometry", "CropAreaResult", "size_crop_area"]

_M_O2 = 2 * ATOMIC_MASS["O"]
_M_CO2 = ATOMIC_MASS["C"] + 2 * ATOMIC_MASS["O"]


@dataclass(frozen=True)
class BiomassStoichiometry:
    """Per mole of biomass carbon."""

    molar_mass: float       # g per C-mol
    o2_released: float      # mol O2 per C-mol
    water_consumed: float   # mol H2O per C-mol
    nitrogen_consumed: float  # mol N per C-mol
    o2_per_gram: float      # g O2 released per g dry biomass
    co2_per_gram: float     # g CO2 taken up per g dry biomass
    assimilation_quotient: float  # mol CO2 taken up per mol O2 released


def biomass_stoichiometry(h: float = 2.0, o: float = 1.0, n: float = 0.0, nitrogen_source: str = "ammonium") -> BiomassStoichiometry:
    """Stoichiometry of forming CH_hO_oN_n from CO2, water, and a nitrogen source."""
    if h < 0 or o < 0 or n < 0:
        raise ValueError("composition coefficients must be non-negative")
    if nitrogen_source == "ammonium":
        water = (h - 3 * n) / 2
        o2 = 1 + (h - 3 * n) / 4 - o / 2
    elif nitrogen_source == "nitrate":
        water = (h - n) / 2
        o2 = 1 + h / 4 + 5 * n / 4 - o / 2
    else:
        raise ValueError("nitrogen_source must be 'ammonium' or 'nitrate'")
    if o2 <= 0:
        raise ValueError("this composition releases no oxygen on synthesis")
    mm = ATOMIC_MASS["C"] + h * ATOMIC_MASS["H"] + o * ATOMIC_MASS["O"] + n * ATOMIC_MASS["N"]
    return BiomassStoichiometry(mm, o2, water, n, o2 * _M_O2 / mm, _M_CO2 / mm, 1.0 / o2)


@dataclass(frozen=True)
class CropAreaResult:
    o2_per_m2_g: float
    co2_per_m2_g: float
    edible_per_m2_g: float | None
    crew_o2_demand_kg: float
    crew_co2_output_kg: float
    area_for_o2_m2: float
    area_for_co2_m2: float
    area_for_food_m2: float | None
    assimilation_quotient: float


def size_crop_area(
    *,
    crew: float,
    o2_demand_kg: float,
    co2_output_kg: float,
    biomass_g_m2: float,
    harvest_index: float | None = None,
    food_demand_kg: float | None = None,
    biomass_h: float = 2.0,
    biomass_o: float = 1.0,
    biomass_n: float = 0.0,
    nitrogen_source: str = "ammonium",
) -> CropAreaResult:
    """Growing area that balances crew demand at steady state. Rates are per day."""
    for name, value in (("crew", crew), ("o2_demand_kg", o2_demand_kg), ("co2_output_kg", co2_output_kg), ("biomass_g_m2", biomass_g_m2)):
        if value <= 0:
            raise ValueError(f"{name} must be positive")
    if harvest_index is not None and not 0 <= harvest_index <= 1:
        raise ValueError("harvest_index must be between 0 and 1")
    st = biomass_stoichiometry(biomass_h, biomass_o, biomass_n, nitrogen_source)
    o2_m2 = biomass_g_m2 * st.o2_per_gram
    co2_m2 = biomass_g_m2 * st.co2_per_gram
    food_area = None
    if food_demand_kg is not None and harvest_index:
        food_area = crew * food_demand_kg * 1000 / (biomass_g_m2 * harvest_index)
    return CropAreaResult(
        o2_per_m2_g=o2_m2, co2_per_m2_g=co2_m2,
        edible_per_m2_g=None if harvest_index is None else biomass_g_m2 * harvest_index,
        crew_o2_demand_kg=crew * o2_demand_kg, crew_co2_output_kg=crew * co2_output_kg,
        area_for_o2_m2=crew * o2_demand_kg * 1000 / o2_m2, area_for_co2_m2=crew * co2_output_kg * 1000 / co2_m2,
        area_for_food_m2=food_area, assimilation_quotient=st.assimilation_quotient,
    )
