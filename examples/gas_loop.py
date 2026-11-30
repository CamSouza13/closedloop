"""Two-compartment carbon and oxygen loop.

A consumer compartment oxidizes carbohydrate and a producer compartment fixes
CO2 under a fixed light-limited ceiling. All parameter values are arbitrary
demonstration inputs chosen to make the dynamics visible. They are not
physiological or engineering data.
"""
from closedloop.sim import System, Reaction, available, constant, first_order

s = System()
for sp in ("O2", "CO2", "H2O", "CH2O"):
    s.add_species(sp)

s.set_stock("cabin", "O2", 100.0)
s.set_stock("cabin", "CO2", 1.0)
s.set_stock("cabin", "H2O", 50.0)
s.set_stock("cabin", "CH2O", 30.0)
s.set_stock("crop", "CO2", 1.0)
s.set_stock("crop", "H2O", 50.0)

RESP = {("cabin", "CH2O"): -1, ("cabin", "O2"): -1, ("cabin", "CO2"): 1, ("cabin", "H2O"): 1}
PHOTO = {("crop", "CO2"): -1, ("crop", "H2O"): -1, ("crop", "CH2O"): 1, ("crop", "O2"): 1}

s.add_reaction(Reaction("respiration", RESP,
                        available(constant(1.0), ("cabin", "CH2O"), ("cabin", "O2"))))
s.add_reaction(Reaction("photosynthesis", PHOTO,
                        available(constant(0.8), ("crop", "CO2"), ("crop", "H2O"), half_saturation=0.5)))
s.add_transfer("co2_to_crop", "CO2", "cabin", "crop", first_order(2.0, ("cabin", "CO2")))
s.add_transfer("o2_to_cabin", "O2", "crop", "cabin", first_order(2.0, ("crop", "O2")))
s.add_transfer("harvest", "CH2O", "crop", "cabin", first_order(0.5, ("crop", "CH2O")))
s.add_import("food_resupply", "cabin", "CH2O", constant(0.2))

res = s.simulate(t_end=40.0, n_points=81)
print(res.stocks.iloc[[0, 40, 80]].round(3).T)
print("\nElement inventory (mol):")
print(res.element_inventory().iloc[[0, -1]].round(6))
print("\nCumulative boundary flux (mol):")
print(res.boundary_flux().iloc[-1].round(6))
print("\nLargest conservation error (mol):")
print(res.conservation_error())

carbon_demand = res.element_throughput("respiration", "C")
carbon_import = res.boundary_flux()["C"].iloc[-1]
print(f"\nCarbon closure for respiration: {1 - carbon_import / carbon_demand:.3f}")
