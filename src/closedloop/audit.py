"""Element-conservation audit for the output of any mass-balance model.

Input is a long table of stocks over time. Each row gives the amount of one
species in one compartment at one time. An optional second table gives the
cumulative net import of each species across the system boundary. The audit
converts both to element totals and reports, per element, how far the change
in inventory departs from the cumulative boundary flux.

Command line::

    python -m closedloop.audit stocks.csv --boundary boundary.csv --unit mol
    python -m closedloop.audit stocks.csv --report audit.html --subject "Model X"
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from typing import Mapping

import pandas as pd

from .chem import ATOMIC_MASS, molar_mass, parse_formula

__all__ = ["AuditResult", "audit_conservation", "main"]

_STOCK_COLS = ("time", "species", "amount")
_BOUNDARY_COLS = ("time", "species", "cumulative")


@dataclass(frozen=True)
class AuditResult:
    """Outcome of :func:`audit_conservation`.

    summary : one row per element with ``initial``, ``final``,
        ``boundary_net`` (cumulative net import over the run),
        ``max_abs_residual``, ``relative_residual``, and ``passed``.
    residuals : residual per element over time.
    passed : True when every element passes.
    """

    summary: pd.DataFrame
    residuals: pd.DataFrame
    passed: bool


def _element_table(df: pd.DataFrame, value: str, unit: str, formulas: Mapping[str, str]) -> pd.DataFrame:
    rows = []
    totals = df.groupby(["time", "species"], sort=True)[value].sum().reset_index()
    for time, species, amount in totals.itertuples(index=False):
        formula = formulas.get(species, species)
        counts, _ = parse_formula(formula)
        if unit == "mol":
            for el, n in counts.items():
                rows.append((time, el, amount * n))
        else:
            mm = molar_mass(formula)
            for el, n in counts.items():
                rows.append((time, el, amount * n * ATOMIC_MASS[el] / mm))
    out = pd.DataFrame(rows, columns=["time", "element", "amount"])
    return out.pivot_table(index="time", columns="element", values="amount", aggfunc="sum").fillna(0.0)


def audit_conservation(
    stocks: pd.DataFrame,
    boundary: pd.DataFrame | None = None,
    *,
    unit: str = "mol",
    formulas: Mapping[str, str] | None = None,
    rtol: float = 1e-6,
    atol: float = 1e-9,
) -> AuditResult:
    """Audit element conservation in model output.

    Parameters
    ----------
    stocks : columns ``time``, ``species``, ``amount``; an optional
        ``compartment`` column is summed over.
    boundary : columns ``time``, ``species``, ``cumulative``, the cumulative
        net import of each species (exports negative). Times must match the
        stock times. Omit for a closed system.
    unit : ``"mol"`` or a mass unit label such as ``"g"`` or ``"kg"``. Any
        value other than ``"mol"`` is treated as mass.
    formulas : chemical formula for each species name that is not itself a
        formula.
    rtol, atol : an element passes when its largest absolute residual is at
        most ``atol + rtol * max(|inventory|)``.
    """
    formulas = dict(formulas or {})
    missing = [c for c in _STOCK_COLS if c not in stocks.columns]
    if missing:
        raise ValueError(f"stocks is missing columns: {missing}")
    inv = _element_table(stocks, "amount", unit, formulas)
    if len(inv) < 2:
        raise ValueError("at least two time points are required")
    if boundary is not None:
        missing = [c for c in _BOUNDARY_COLS if c not in boundary.columns]
        if missing:
            raise ValueError(f"boundary is missing columns: {missing}")
        bnd = _element_table(boundary, "cumulative", unit, formulas)
        if not bnd.index.equals(inv.index):
            raise ValueError("boundary times must match stock times")
        bnd = bnd.reindex(columns=inv.columns.union(bnd.columns), fill_value=0.0)
        inv = inv.reindex(columns=bnd.columns, fill_value=0.0)
    else:
        bnd = inv * 0.0
    residuals = (inv - inv.iloc[0]) - (bnd - bnd.iloc[0])
    scale = inv.abs().max()
    max_abs = residuals.abs().max()
    summary = pd.DataFrame({
        "initial": inv.iloc[0],
        "final": inv.iloc[-1],
        "boundary_net": bnd.iloc[-1] - bnd.iloc[0],
        "max_abs_residual": max_abs,
        "relative_residual": (max_abs / scale).where(scale > 0, 0.0),
        "passed": max_abs <= atol + rtol * scale,
    })
    summary.index.name = "element"
    return AuditResult(summary, residuals, bool(summary["passed"].all()))


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="closedloop.audit", description="Audit element conservation in model output.")
    p.add_argument("stocks", help="CSV with columns time, species, amount (and optionally compartment)")
    p.add_argument("--boundary", help="CSV with columns time, species, cumulative")
    p.add_argument("--unit", default="mol", help="mol (default) or a mass unit")
    p.add_argument("--rtol", type=float, default=1e-6)
    p.add_argument("--atol", type=float, default=1e-9)
    p.add_argument("--report", help="write an HTML audit report to this path")
    p.add_argument("--subject", help="what was audited; required with --report")
    p.add_argument("--prepared-for")
    p.add_argument("--prepared-by")
    a = p.parse_args(argv)
    if a.report and not a.subject:
        p.error("--report requires --subject")
    stocks = pd.read_csv(a.stocks)
    boundary = pd.read_csv(a.boundary) if a.boundary else None
    result = audit_conservation(stocks, boundary, unit=a.unit, rtol=a.rtol, atol=a.atol)
    with pd.option_context("display.width", 200, "display.float_format", "{:.6g}".format):
        print(result.summary)
    print("PASS" if result.passed else "FAIL")
    if a.report:
        from pathlib import Path

        from .audit_report import file_digest, render_report

        inputs = {Path(a.stocks).name: file_digest(a.stocks)}
        if a.boundary:
            inputs[Path(a.boundary).name] = file_digest(a.boundary)
        Path(a.report).write_text(render_report(
            result, subject=a.subject, unit=a.unit, rtol=a.rtol, atol=a.atol,
            prepared_for=a.prepared_for, prepared_by=a.prepared_by, inputs=inputs), encoding="utf-8")
        print(f"report written to {a.report}")
    return 0 if result.passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
