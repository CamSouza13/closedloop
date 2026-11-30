/* Steady-state sizing of a crop area against crew gas and food demand.
 *
 * Biomass is written per mole of carbon as CH_xO_yN_z. Synthesis from CO2,
 * water, and a nitrogen source releases b mol O2 per mol of biomass carbon:
 *   ammonium source: b = 1 + (x - 3z)/4 - y/2
 *   nitrate source:  b = 1 + x/4 + 5z/4 - y/2
 * The default, CH2O with no nitrogen, is carbohydrate (b = 1). Mineral content
 * is ignored, so results are first estimates.
 */
(function (root) {
  "use strict";
  var M_C = 12.011, M_H = 1.008, M_O = 15.999, M_N = 14.007;
  var M_O2 = 2 * M_O, M_CO2 = M_C + 2 * M_O, M_CH2O = M_C + 2 * M_H + M_O;

  function stoichiometry(h, o, n, source) {
    if (h < 0 || o < 0 || n < 0) throw new Error("composition coefficients must be non-negative");
    var o2;
    if (source === "ammonium") o2 = 1 + (h - 3 * n) / 4 - o / 2;
    else if (source === "nitrate") o2 = 1 + h / 4 + 5 * n / 4 - o / 2;
    else throw new Error("nitrogen_source must be ammonium or nitrate");
    if (!(o2 > 0)) throw new Error("this composition releases no oxygen on synthesis");
    var mm = M_C + h * M_H + o * M_O + n * M_N;
    return { molar_mass: mm, o2_released: o2, o2_per_gram: o2 * M_O2 / mm, co2_per_gram: M_CO2 / mm, assimilation_quotient: 1 / o2 };
  }

  function need(x, name) {
    if (typeof x !== "number" || !isFinite(x) || x <= 0) throw new Error(name + " must be a positive number");
    return x;
  }
  function optional(x, name, max) {
    if (x === undefined || x === null || x === "") return null;
    if (typeof x !== "number" || !isFinite(x) || x < 0) throw new Error(name + " must be a non-negative number");
    if (max !== undefined && x > max) throw new Error(name + " must be at most " + max);
    return x;
  }

  /* Inputs (all per day):
   *   crew                    number of crew members
   *   o2_demand_kg            oxygen consumed per crew member, kg
   *   co2_output_kg           carbon dioxide produced per crew member, kg
   *   biomass_g_m2            total dry biomass productivity of the crop, g per m2
   *   harvest_index           edible fraction of dry biomass, 0 to 1 (optional)
   *   food_demand_kg          dry food needed per crew member, kg (optional)
   *   area_m2                 available growing area, m2 (optional)
   *   o2_buffer_kg            stored oxygen, kg (optional)
   *   biomass_h, biomass_o, biomass_n   H, O, N per carbon in dry biomass (default 2, 1, 0)
   *   nitrogen_source         "ammonium" (default) or "nitrate"
   */
  function size(input) {
    var crew = need(input.crew, "crew");
    var o2 = need(input.o2_demand_kg, "o2_demand_kg");
    var co2 = need(input.co2_output_kg, "co2_output_kg");
    var b = need(input.biomass_g_m2, "biomass_g_m2");
    var hi = optional(input.harvest_index, "harvest_index", 1);
    var food = optional(input.food_demand_kg, "food_demand_kg");
    var area = optional(input.area_m2, "area_m2");
    var buffer = optional(input.o2_buffer_kg, "o2_buffer_kg");

    var dflt = function (v, d) { return (v === undefined || v === null || v === "") ? d : v; };
    var st = stoichiometry(dflt(input.biomass_h, 2), dflt(input.biomass_o, 1), dflt(input.biomass_n, 0), dflt(input.nitrogen_source, "ammonium"));

    var out = {
      o2_per_m2_g: b * st.o2_per_gram,
      co2_per_m2_g: b * st.co2_per_gram,
      assimilation_quotient: st.assimilation_quotient,
      edible_per_m2_g: hi === null ? null : b * hi,
      crew_o2_demand_kg: crew * o2,
      crew_co2_output_kg: crew * co2
    };
    out.area_for_o2_m2 = out.crew_o2_demand_kg * 1000 / out.o2_per_m2_g;
    out.area_for_co2_m2 = out.crew_co2_output_kg * 1000 / out.co2_per_m2_g;
    out.area_for_food_m2 = (food !== null && hi !== null && hi > 0) ? crew * food * 1000 / (b * hi) : null;

    if (area !== null) {
      var o2Supply = area * out.o2_per_m2_g / 1000;
      var co2Uptake = area * out.co2_per_m2_g / 1000;
      out.o2_supply_kg = o2Supply;
      out.co2_uptake_kg = co2Uptake;
      out.o2_closure = Math.min(1, o2Supply / out.crew_o2_demand_kg);
      out.co2_removal_fraction = Math.min(1, co2Uptake / out.crew_co2_output_kg);
      out.o2_deficit_kg = Math.max(0, out.crew_o2_demand_kg - o2Supply);
      out.food_closure = out.area_for_food_m2 === null ? null : Math.min(1, area / out.area_for_food_m2);
      out.o2_days_to_depletion = (buffer === null) ? null : (out.o2_deficit_kg > 0 ? buffer / out.o2_deficit_kg : null);
    }
    return out;
  }

  var api = { size: size, stoichiometry: stoichiometry, M_O2: M_O2, M_CO2: M_CO2, M_CH2O: M_CH2O };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else root.Sizing = api;
})(typeof self !== "undefined" ? self : this);
