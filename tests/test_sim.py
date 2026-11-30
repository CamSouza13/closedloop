import numpy as np
import pytest

from closedloop.sim import (Reaction, System, UnbalancedReactionError, available,
                            constant, first_order, michaelis_menten)


def test_unbalanced_reaction_rejected():
    s = System()
    with pytest.raises(UnbalancedReactionError):
        s.add_reaction(Reaction("bad", {("a", "CO2"): -1, ("a", "CH2O"): 1}, constant(1.0)))


def test_charge_imbalance_rejected():
    s = System()
    with pytest.raises(UnbalancedReactionError):
        s.add_reaction(Reaction("bad", {("a", "NH4+"): -1, ("a", "NH3"): 1, ("a", "H2"): 0.5},
                                constant(1.0)))


def test_nitrification_balances_with_charge():
    s = System()
    s.add_reaction(Reaction(
        "nitrification",
        {("w", "NH4+"): -1, ("w", "O2"): -2, ("w", "NO3-"): 1, ("w", "H+"): 2, ("w", "H2O"): 1},
        constant(0.0)))
    assert len(s.reactions) == 1


def test_first_order_decay_matches_analytic_solution():
    s = System()
    s.add_species("A", "CO2")
    s.add_species("B", "CO2")
    s.set_stock("x", "A", 10.0)
    s.add_reaction(Reaction("a_to_b", {("x", "A"): -1, ("x", "B"): 1}, first_order(0.3, ("x", "A"))))
    res = s.simulate(10.0, 51)
    expected = 10.0 * np.exp(-0.3 * res.time)
    np.testing.assert_allclose(res.stocks[("x", "A")].to_numpy(), expected, rtol=1e-6, atol=1e-8)
    np.testing.assert_allclose(res.stocks[("x", "B")].to_numpy(), 10.0 - expected, rtol=1e-6, atol=1e-7)


def closed_loop() -> System:
    s = System()
    s.set_stock("cabin", "O2", 100.0)
    s.set_stock("cabin", "CH2O", 30.0)
    s.set_stock("cabin", "CO2", 1.0)
    s.set_stock("cabin", "H2O", 50.0)
    s.set_stock("crop", "CO2", 1.0)
    s.set_stock("crop", "H2O", 50.0)
    s.add_reaction(Reaction(
        "respiration",
        {("cabin", "CH2O"): -1, ("cabin", "O2"): -1, ("cabin", "CO2"): 1, ("cabin", "H2O"): 1},
        available(constant(1.0), ("cabin", "CH2O"), ("cabin", "O2"))))
    s.add_reaction(Reaction(
        "photosynthesis",
        {("crop", "CO2"): -1, ("crop", "H2O"): -1, ("crop", "CH2O"): 1, ("crop", "O2"): 1},
        michaelis_menten(0.8, 0.5, ("crop", "CO2"))))
    s.add_transfer("co2", "CO2", "cabin", "crop", first_order(2.0, ("cabin", "CO2")))
    s.add_transfer("o2", "O2", "crop", "cabin", first_order(2.0, ("crop", "O2")))
    s.add_transfer("harvest", "CH2O", "crop", "cabin", first_order(0.5, ("crop", "CH2O")))
    return s


def test_closed_system_conserves_every_element():
    res = closed_loop().simulate(50.0, 101)
    inv = res.element_inventory()
    for el in ("C", "H", "O"):
        assert np.ptp(inv[el].to_numpy()) < 1e-9 * inv[el].iloc[0]
    assert (res.boundary_flux().abs().to_numpy() == 0).all()
    assert (res.stocks.to_numpy() > -1e-9).all()


def test_open_system_inventory_tracks_boundary_flux():
    s = closed_loop()
    s.add_import("food", "cabin", "CH2O", constant(0.2))
    s.add_export("vent", "cabin", "CO2", first_order(0.05, ("cabin", "CO2")))
    res = s.simulate(50.0, 101)
    assert res.conservation_error().max() < 1e-9
    # Food import is exactly 0.2 mol per unit time of C.
    food_c = res.reaction_extents["food"].iloc[-1]
    assert food_c == pytest.approx(0.2 * 50.0, rel=1e-8)
    vent_c = res.reaction_extents["vent"].iloc[-1]
    assert res.boundary_flux()["C"].iloc[-1] == pytest.approx(food_c - vent_c, rel=1e-10)


def test_mass_inventory_and_compartment_split():
    res = closed_loop().simulate(5.0, 11)
    total = res.element_inventory(mass=True)
    split = res.element_inventory(by_compartment=True, mass=True)
    np.testing.assert_allclose(split.T.groupby(level="element").sum().T[total.columns].to_numpy(),
                               total.to_numpy(), rtol=1e-12)


def test_element_throughput():
    s = closed_loop()
    res = s.simulate(10.0, 21)
    extent = res.reaction_extents["respiration"].iloc[-1]
    assert res.element_throughput("respiration", "C") == pytest.approx(extent)
    assert res.element_throughput("respiration", "O") == pytest.approx(3 * extent)
