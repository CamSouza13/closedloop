"""Stoichiometric compartment simulator with exact element accounting.

Stocks are tracked in moles per (compartment, species). Every internal
reaction must balance for each element and for charge, which is verified when
the reaction is added. Only flows declared as boundary flows may create or
remove material. The integrator advances reaction extents, and stocks are
reconstructed as ``x0 + S @ extent``, so element totals change only through
boundary flows, to floating-point precision.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Mapping

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from .chem import ATOMIC_MASS, parse_formula

__all__ = [
    "Key",
    "State",
    "Reaction",
    "System",
    "SimulationResult",
    "UnbalancedReactionError",
    "constant",
    "first_order",
    "michaelis_menten",
    "available",
]

Key = tuple[str, str]  # (compartment, species name)
RateFn = Callable[[float, "State"], float]


class UnbalancedReactionError(ValueError):
    """Raised when an internal reaction does not conserve elements or charge."""


class State:
    """Read-only view of stocks at one instant, indexed by (compartment, species)."""

    __slots__ = ("_index", "_values")

    def __init__(self, index: Mapping[Key, int], values: np.ndarray) -> None:
        self._index = index
        self._values = values

    def __getitem__(self, key: Key) -> float:
        return float(self._values[self._index[key]])


# ------------------------------------------------------------------ rate laws
def constant(rate: float) -> RateFn:
    """Constant rate in mol per unit time."""
    return lambda t, s: rate


def first_order(k: float, key: Key) -> RateFn:
    """Rate proportional to one stock, ``k * x``."""
    return lambda t, s: k * max(s[key], 0.0)


def michaelis_menten(vmax: float, km: float, key: Key) -> RateFn:
    """Saturating rate, ``vmax * x / (km + x)``."""
    def rate(t: float, s: State) -> float:
        x = max(s[key], 0.0)
        return vmax * x / (km + x)
    return rate


def available(rate: RateFn, *keys: Key, half_saturation: float = 1e-6) -> RateFn:
    """Scale a rate toward zero as any listed reactant stock runs out.

    Each reactant contributes a factor ``x / (x + half_saturation)``, which
    keeps stocks from being driven negative by zero-order rate laws.
    """
    def limited(t: float, s: State) -> float:
        factor = 1.0
        for key in keys:
            x = max(s[key], 0.0)
            factor *= x / (x + half_saturation)
        return rate(t, s) * factor
    return limited


# ------------------------------------------------------------------ model
@dataclass(frozen=True)
class Reaction:
    """A transformation or transfer.

    stoich : mapping of (compartment, species) to stoichiometric coefficient;
        negative for reactants and positive for products.
    rate : callable ``(t, state) -> extent rate`` in mol per unit time.
    boundary : True for imports, exports, and leaks, which need not balance.
    """

    name: str
    stoich: Mapping[Key, float]
    rate: RateFn
    boundary: bool = False


@dataclass
class System:
    """A set of compartments, species, stocks, and reactions."""

    species: dict[str, str] = field(default_factory=dict)
    stocks: dict[Key, float] = field(default_factory=dict)
    reactions: list[Reaction] = field(default_factory=list)

    def add_species(self, name: str, formula: str | None = None) -> None:
        """Register a species. The formula defaults to the name."""
        formula = formula or name
        parse_formula(formula)  # validates
        self.species[name] = formula

    def set_stock(self, compartment: str, species: str, moles: float) -> None:
        if species not in self.species:
            self.add_species(species)
        if moles < 0:
            raise ValueError("stocks must be non-negative")
        self.stocks[(compartment, species)] = float(moles)

    def _composition(self, species: str) -> tuple[dict[str, float], int]:
        if species not in self.species:
            self.add_species(species)
        return parse_formula(self.species[species])

    def imbalance(self, stoich: Mapping[Key, float]) -> dict[str, float]:
        """Net element and charge change per unit extent of a reaction."""
        net: dict[str, float] = {}
        charge = 0.0
        for (_, sp), coef in stoich.items():
            elements, q = self._composition(sp)
            for el, cnt in elements.items():
                net[el] = net.get(el, 0.0) + coef * cnt
            charge += coef * q
        net["charge"] = charge
        return net

    def add_reaction(self, reaction: Reaction, tol: float = 1e-9) -> None:
        if not reaction.stoich:
            raise ValueError("a reaction needs at least one participant")
        if any(r.name == reaction.name for r in self.reactions):
            raise ValueError(f"duplicate reaction name {reaction.name!r}")
        net = self.imbalance(reaction.stoich)
        if not reaction.boundary:
            bad = {k: v for k, v in net.items() if abs(v) > tol}
            if bad:
                raise UnbalancedReactionError(
                    f"reaction {reaction.name!r} is not balanced: {bad}"
                )
        for key in reaction.stoich:
            self.stocks.setdefault(key, 0.0)
        self.reactions.append(reaction)

    def add_transfer(self, name: str, species: str, source: str, sink: str, rate: RateFn) -> None:
        """Move a species between two compartments."""
        self.add_reaction(Reaction(name, {(source, species): -1.0, (sink, species): 1.0}, rate))

    def add_import(self, name: str, compartment: str, species: str, rate: RateFn) -> None:
        """Bring a species across the system boundary into a compartment."""
        self.add_reaction(Reaction(name, {(compartment, species): 1.0}, rate, boundary=True))

    def add_export(self, name: str, compartment: str, species: str, rate: RateFn) -> None:
        """Remove a species from a compartment across the system boundary."""
        self.add_reaction(Reaction(name, {(compartment, species): -1.0}, rate, boundary=True))

    # -------------------------------------------------------------- solve
    def simulate(
        self,
        t_end: float,
        n_points: int = 201,
        *,
        method: str = "LSODA",
        rtol: float = 1e-8,
        atol: float = 1e-10,
    ) -> "SimulationResult":
        if not self.reactions:
            raise ValueError("system has no reactions")
        keys = sorted(self.stocks)
        index = {k: i for i, k in enumerate(keys)}
        x0 = np.array([self.stocks[k] for k in keys])
        S = np.zeros((len(keys), len(self.reactions)))
        for j, rxn in enumerate(self.reactions):
            for key, coef in rxn.stoich.items():
                S[index[key], j] = coef
        rates = [r.rate for r in self.reactions]

        def rhs(t: float, xi: np.ndarray) -> np.ndarray:
            state = State(index, x0 + S @ xi)
            return np.array([fn(t, state) for fn in rates], dtype=float)

        t_eval = np.linspace(0.0, t_end, n_points)
        sol = solve_ivp(rhs, (0.0, t_end), np.zeros(len(rates)), method=method,
                        t_eval=t_eval, rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(f"integration failed: {sol.message}")
        return SimulationResult(self, keys, sol.t, sol.y.T, x0, S)


@dataclass(frozen=True)
class SimulationResult:
    """Output of :meth:`System.simulate`."""

    system: System
    keys: list[Key]
    time: np.ndarray
    extents: np.ndarray  # (n_times, n_reactions), cumulative mol
    x0: np.ndarray
    S: np.ndarray

    @property
    def stocks(self) -> pd.DataFrame:
        """Stocks in mol, indexed by time, with (compartment, species) columns."""
        data = self.x0[None, :] + self.extents @ self.S.T
        cols = pd.MultiIndex.from_tuples(self.keys, names=["compartment", "species"])
        return pd.DataFrame(data, index=pd.Index(self.time, name="time"), columns=cols)

    @property
    def reaction_extents(self) -> pd.DataFrame:
        """Cumulative extent of each reaction in mol."""
        names = [r.name for r in self.system.reactions]
        return pd.DataFrame(self.extents, index=pd.Index(self.time, name="time"), columns=names)

    def _element_matrix(self, elements: list[str]) -> np.ndarray:
        E = np.zeros((len(elements), len(self.keys)))
        for j, (_, sp) in enumerate(self.keys):
            comp, _ = parse_formula(self.system.species[sp])
            for i, el in enumerate(elements):
                E[i, j] = comp.get(el, 0.0)
        return E

    def elements(self) -> list[str]:
        found: set[str] = set()
        for _, sp in self.keys:
            found.update(parse_formula(self.system.species[sp])[0])
        return sorted(found)

    def element_inventory(self, by_compartment: bool = False, mass: bool = False) -> pd.DataFrame:
        """Element totals over time, in mol or (with ``mass=True``) grams."""
        elements = self.elements()
        E = self._element_matrix(elements)
        stocks = self.stocks.to_numpy()
        scale = np.array([ATOMIC_MASS[e] for e in elements]) if mass else np.ones(len(elements))
        idx = pd.Index(self.time, name="time")
        if not by_compartment:
            return pd.DataFrame(stocks @ E.T * scale, index=idx, columns=elements)
        frames = {}
        compartments = sorted({c for c, _ in self.keys})
        for comp in compartments:
            mask = np.array([c == comp for c, _ in self.keys])
            frames[comp] = pd.DataFrame(stocks[:, mask] @ E[:, mask].T * scale, index=idx, columns=elements)
        return pd.concat(frames, axis=1, names=["compartment", "element"])

    def boundary_flux(self, mass: bool = False) -> pd.DataFrame:
        """Cumulative net element import (positive) or export (negative)."""
        elements = self.elements()
        E = self._element_matrix(elements)
        bmask = np.array([r.boundary for r in self.system.reactions])
        net = self.extents[:, bmask] @ (E @ self.S[:, bmask]).T
        scale = np.array([ATOMIC_MASS[e] for e in elements]) if mass else np.ones(len(elements))
        return pd.DataFrame(net * scale, index=pd.Index(self.time, name="time"), columns=elements)

    def conservation_error(self) -> pd.Series:
        """Largest absolute element imbalance over the run, in mol.

        Defined as the change in inventory minus cumulative net boundary flux.
        """
        inv = self.element_inventory()
        err = (inv - inv.iloc[0]) - self.boundary_flux()
        return err.abs().max()

    def element_throughput(self, reaction: str, element: str) -> float:
        """Moles of an element consumed by one reaction over the whole run."""
        names = [r.name for r in self.system.reactions]
        j = names.index(reaction)
        rxn = self.system.reactions[j]
        per_extent = 0.0
        for (_, sp), coef in rxn.stoich.items():
            if coef < 0:
                per_extent += -coef * parse_formula(self.system.species[sp])[0].get(element, 0.0)
        return float(per_extent * self.extents[-1, j])
