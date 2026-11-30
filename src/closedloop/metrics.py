"""Closure, cycling, and residence-time metrics from mass-transfer records.

The ledger format is a table with one row per transfer over the accounting
period and the columns ``source``, ``sink``, ``species`` (chemical formula),
and ``mass`` (any consistent mass unit). One compartment name, ``"external"``
by default, represents everything outside the system boundary.
"""
from __future__ import annotations

from typing import Iterable

import pandas as pd

from .chem import element_mass

__all__ = [
    "material_closure",
    "residence_time",
    "time_to_depletion",
    "element_ledger",
    "element_budget",
    "element_closure",
]

_REQUIRED = ("source", "sink", "species", "mass")


def material_closure(resupplied: float, required: float) -> float:
    """Closure as ``1 - resupplied / required``.

    ``required`` is the total mass a consumer needs over the period and
    ``resupplied`` is the part that crossed the system boundary. Compare this
    definition with the one used in any study before comparing values.
    """
    if required <= 0:
        raise ValueError("required must be positive")
    if resupplied < 0:
        raise ValueError("resupplied must be non-negative")
    return 1.0 - resupplied / required


def residence_time(stock: float, throughflow: float) -> float:
    """Mean residence time, ``stock / throughflow``."""
    if throughflow <= 0:
        raise ValueError("throughflow must be positive")
    if stock < 0:
        raise ValueError("stock must be non-negative")
    return stock / throughflow


def time_to_depletion(stock: float, net_loss_rate: float) -> float:
    """Time until a buffer empties at a constant net loss rate.

    Returns ``inf`` when the stock is not declining.
    """
    if stock < 0:
        raise ValueError("stock must be non-negative")
    return float("inf") if net_loss_rate <= 0 else stock / net_loss_rate


def _check(ledger: pd.DataFrame) -> pd.DataFrame:
    missing = [c for c in _REQUIRED if c not in ledger.columns]
    if missing:
        raise ValueError(f"ledger is missing columns: {missing}")
    if (ledger["mass"] < 0).any():
        raise ValueError("ledger masses must be non-negative; reverse source and sink instead")
    if (ledger["source"] == ledger["sink"]).any():
        raise ValueError("ledger rows must connect two different compartments")
    return ledger


def element_ledger(ledger: pd.DataFrame) -> pd.DataFrame:
    """Expand a compound ledger into one row per (transfer, element)."""
    _check(ledger)
    rows = []
    for rec in ledger.itertuples(index=False):
        for el, m in element_mass(rec.species, rec.mass).items():
            rows.append((rec.source, rec.sink, rec.species, el, m))
    return pd.DataFrame(rows, columns=["source", "sink", "species", "element", "mass"])


def element_budget(ledger: pd.DataFrame, boundary: str = "external") -> pd.DataFrame:
    """Per-element boundary and internal totals.

    Columns: ``imports``, ``exports``, ``internal`` (mass moved between
    internal compartments), ``net_accumulation`` (imports minus exports), and
    ``cycling_fraction`` (internal / (internal + imports)).
    """
    el = element_ledger(ledger)
    imp = el[el["source"] == boundary].groupby("element")["mass"].sum()
    exp = el[el["sink"] == boundary].groupby("element")["mass"].sum()
    internal = el[(el["source"] != boundary) & (el["sink"] != boundary)]
    inn = internal.groupby("element")["mass"].sum()
    out = pd.DataFrame({"imports": imp, "exports": exp, "internal": inn}).fillna(0.0)
    out["net_accumulation"] = out["imports"] - out["exports"]
    denom = out["internal"] + out["imports"]
    out["cycling_fraction"] = (out["internal"] / denom).where(denom > 0)
    return out.sort_index()


def element_closure(
    ledger: pd.DataFrame,
    consumers: Iterable[str],
    boundary: str = "external",
) -> pd.DataFrame:
    """Per-element closure for a set of consumer compartments.

    ``demand`` is the element mass delivered to the consumers from any source.
    ``resupplied`` is the element mass imported across the boundary into any
    internal compartment. ``closure = 1 - resupplied / demand``. Values below
    zero mean imports exceeded consumer demand during the period, for example
    while stocks were being built up.
    """
    consumers = set(consumers)
    if not consumers:
        raise ValueError("at least one consumer compartment is required")
    el = element_ledger(ledger)
    demand = el[el["sink"].isin(consumers)].groupby("element")["mass"].sum()
    resupplied = el[el["source"] == boundary].groupby("element")["mass"].sum()
    out = pd.DataFrame({"demand": demand, "resupplied": resupplied}).fillna(0.0)
    out = out[out["demand"] > 0]
    out["closure"] = 1.0 - out["resupplied"] / out["demand"]
    return out.sort_index()
