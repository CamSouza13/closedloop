"""Written report for an element-conservation audit.

:func:`render_report` turns an :class:`~closedloop.audit.AuditResult` into a
self-contained HTML document: verdict, per-element table, residual plots,
method, tolerances, and the SHA-256 digest of each input file so the audited
data can be identified later.

Command line::

    python -m closedloop.audit stocks.csv --boundary boundary.csv \\
        --report audit.html --subject "Model X, run 12" --prepared-for "Client"
"""
from __future__ import annotations

import datetime as _dt
import hashlib
from html import escape
from pathlib import Path
from typing import Mapping

import numpy as np

from .audit import AuditResult

__all__ = ["file_digest", "render_report"]

_CSS = """:root{--fg:#1a1a1a;--mut:#5c5c5c;--line:#d0d0d0;--bg:#fff;--soft:#f4f4f2;--bad:#8a1c1c;--ok:#1d5b2e}
*{box-sizing:border-box}body{font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif;color:var(--fg);background:var(--bg);margin:0}
main{max-width:960px;margin:0 auto;padding:24px 20px 60px}h1{font-size:24px;margin:0 0 4px}h2{font-size:17px;margin:28px 0 8px}
p.lead{color:var(--mut);margin:0 0 18px}label{display:block;font-size:13px;color:var(--mut);margin:10px 0 3px}
input,select,textarea{font:inherit;padding:6px 8px;border:1px solid var(--line);border-radius:4px;width:100%;background:#fff;color:var(--fg)}
textarea{font:13px/1.4 ui-monospace,Menlo,Consolas,monospace;min-height:150px}
button{font:inherit;padding:7px 14px;border:1px solid var(--fg);border-radius:4px;background:var(--fg);color:#fff;cursor:pointer;margin:10px 8px 0 0}
button.alt{background:#fff;color:var(--fg)}table{border-collapse:collapse;width:100%;margin:8px 0;font-variant-numeric:tabular-nums}
th,td{text-align:left;padding:5px 10px;border-bottom:1px solid var(--line);font-size:14px}th{font-weight:600;background:var(--soft)}
td.num,th.num{text-align:right}.error{color:var(--bad);margin:10px 0;font-weight:600}.note{color:var(--mut);font-size:13px}
.warn{color:var(--bad)}.pass{color:var(--ok);font-weight:600}.fail{color:var(--bad);font-weight:600}
nav.tabs button{background:#fff;color:var(--fg);margin:0 6px 12px 0}nav.tabs button.on{background:var(--fg);color:#fff}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:0 16px}.hide{display:none}
@media print{button,nav.tabs,.noprint{display:none!important}main{padding:0}textarea{display:none}}
"""


def file_digest(path) -> str:
    """SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _num(v: float) -> str:
    return "0" if v == 0 else f"{v:.6g}"


def _plot(times: np.ndarray, values: np.ndarray, limit: float, width: int = 420, height: int = 110) -> str:
    pad_l, pad_r, pad_t, pad_b = 8, 8, 8, 8
    span = max(float(np.max(np.abs(values))), limit, 1e-300) * 1.1
    t0, t1 = float(times[0]), float(times[-1])
    dt = (t1 - t0) or 1.0

    def x(t: float) -> float:
        return pad_l + (t - t0) / dt * (width - pad_l - pad_r)

    def y(v: float) -> float:
        return pad_t + (span - v) / (2 * span) * (height - pad_t - pad_b)

    pts = " ".join(f"{x(t):.1f},{y(v):.1f}" for t, v in zip(times, values))
    band = (f'<rect x="{pad_l}" y="{y(limit):.1f}" width="{width - pad_l - pad_r}" '
            f'height="{max(y(-limit) - y(limit), 0.5):.1f}" fill="#e9e9e4"/>')
    zero = f'<line x1="{pad_l}" x2="{width - pad_r}" y1="{y(0):.1f}" y2="{y(0):.1f}" stroke="#9a9a9a" stroke-width="0.6"/>'
    line = f'<polyline points="{pts}" fill="none" stroke="#1a1a1a" stroke-width="1.3"/>'
    return (f'<svg viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" '
            f'aria-label="residual over time">{band}{zero}{line}</svg>')


def render_report(
    result: AuditResult,
    *,
    subject: str,
    unit: str = "mol",
    rtol: float = 1e-6,
    atol: float = 1e-9,
    prepared_for: str | None = None,
    prepared_by: str | None = None,
    inputs: Mapping[str, str] | None = None,
    date: _dt.date | None = None,
) -> str:
    """Render an audit as an HTML document.

    subject : what was audited (model name, version, run).
    unit, rtol, atol : the values passed to ``audit_conservation``.
    prepared_for, prepared_by : names printed in the header when given.
    inputs : mapping of input file name to SHA-256 digest.
    date : report date (today when omitted).
    """
    if not subject.strip():
        raise ValueError("subject is required")
    date = date or _dt.date.today()
    s = result.summary
    times = result.residuals.index.to_numpy(dtype=float)
    failed = [el for el in s.index if not s.loc[el, "passed"]]
    verdict = ("All elements conserve within tolerance." if result.passed else
               f"{len(failed)} of {len(s)} elements fail: {', '.join(failed)}.")
    rows = []
    for el in s.index:
        r = s.loc[el]
        ok = bool(r["passed"])
        rows.append(
            f"<tr><td>{escape(str(el))}</td><td class=num>{_num(r['initial'])}</td><td class=num>{_num(r['final'])}</td>"
            f"<td class=num>{_num(r['boundary_net'])}</td><td class=num>{_num(r['max_abs_residual'])}</td>"
            f"<td class=num>{_num(r['relative_residual'])}</td>"
            f"<td class=\"{'pass' if ok else 'fail'}\">{'pass' if ok else 'FAIL'}</td></tr>")
    plots = []
    for el in s.index:
        scale = max(abs(float(s.loc[el, "initial"])), abs(float(s.loc[el, "final"])))
        inv_scale = float(s.loc[el, "max_abs_residual"] / s.loc[el, "relative_residual"]) if s.loc[el, "relative_residual"] > 0 else scale
        limit = atol + rtol * inv_scale
        plots.append(f"<div><h3 style=\"font-size:14px;margin:14px 0 2px\">{escape(str(el))}</h3>"
                     f"{_plot(times, result.residuals[el].to_numpy(dtype=float), limit)}</div>")
    head = [f"<tr><th>Subject</th><td>{escape(subject)}</td></tr>"]
    if prepared_for:
        head.append(f"<tr><th>Prepared for</th><td>{escape(prepared_for)}</td></tr>")
    if prepared_by:
        head.append(f"<tr><th>Prepared by</th><td>{escape(prepared_by)}</td></tr>")
    head.append(f"<tr><th>Date</th><td>{date.isoformat()}</td></tr>")
    head.append(f"<tr><th>Time points</th><td>{len(times)} (from {_num(times[0])} to {_num(times[-1])})</td></tr>")
    files = ""
    if inputs:
        files = "<h2>Audited files</h2><table><thead><tr><th>File</th><th>SHA-256</th></tr></thead><tbody>" + "".join(
            f"<tr><td>{escape(name)}</td><td><code>{escape(digest)}</code></td></tr>" for name, digest in inputs.items()
        ) + "</tbody></table>"
    from . import __version__

    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>Element conservation audit: {escape(subject)}</title>
<style>{_CSS}th{{width:auto}}</style></head><body><main>
<h1>Element conservation audit</h1>
<table><tbody>{''.join(head)}</tbody></table>
<h2>Result</h2>
<p class="{'pass' if result.passed else 'fail'}">{'PASS' if result.passed else 'FAIL'}. {escape(verdict)}</p>
<table><thead><tr><th>Element</th><th class=num>Initial</th><th class=num>Final</th><th class=num>Net boundary import</th>
<th class=num>Largest residual</th><th class=num>Relative residual</th><th>Result</th></tr></thead><tbody>{''.join(rows)}</tbody></table>
<p class="note">Amounts are in {escape(unit)} of each element.</p>
<h2>Residual over time</h2>
<p class="note">Each plot shows the residual for one element. The shaded band is the tolerance. The vertical scale differs between plots.</p>
<div class="grid">{''.join(plots)}</div>
<h2>Method</h2>
<p>Every species amount at every reported time was converted to element amounts from its chemical formula and summed over species and
compartments. The same conversion was applied to the cumulative net import of each species across the system boundary. For each element,
the residual at time t is the change in inventory since the first time point minus the change in cumulative net import over the same
interval. A model that conserves the element has a residual of zero at every time.</p>
<p>An element passes when its largest absolute residual is at most atol + rtol x (largest absolute inventory), with rtol = {_num(rtol)}
and atol = {_num(atol)}.</p>
<h2>Scope</h2>
<p>The audit tests conservation of elements in the supplied output. It does not test whether rates, parameters, or predictions are
correct, and it cannot detect an error that conserves every element. A species missing from both tables is outside the audit.</p>
{files}
<p class="note">Generated with closedloop {__version__} (https://github.com/CamSouza13/closedloop).</p>
</main></body></html>
"""
