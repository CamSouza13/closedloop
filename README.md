# closedloop

Element accounting, closure metrics, and mass-balance simulation for closed ecological systems.

Status: version 0.1.0. Not yet published to PyPI. No distribution named `closedloop` existed on PyPI on 2026-11-29.

## Install

```
pip install -e ".[test]"
pytest
```

Requires Python 3.10 or later, NumPy, SciPy, and pandas.

## Modules

### `closedloop.chem`

Parses chemical formulas into element counts and charge. Supports decimal subscripts (`CH1.8O0.5N0.2`), parentheses (`Ca(OH)2`), and charges (`NH4+`, `SO4^2-`).

```python
from closedloop import molar_mass, element_mass
molar_mass("C6H12O6")            # g/mol
element_mass("CO2", 1000.0)      # mass of C and O in 1000 units of CO2
```

### `closedloop.metrics`

Computes per-element budgets and closure from a transfer ledger. The ledger has one row per transfer with the columns `source`, `sink`, `species`, and `mass`. The compartment named `external` is the outside of the system boundary.

```python
import pandas as pd, closedloop as cl

ledger = pd.DataFrame(
    [("external", "crew", "CH2O", 30.0),
     ("crop", "crew", "CH2O", 70.0),
     ("crew", "crop", "CO2", 100.0)],
    columns=["source", "sink", "species", "mass"],
)
cl.element_budget(ledger)                       # imports, exports, internal, cycling fraction
cl.element_closure(ledger, consumers=["crew"])  # 1 - resupplied / demand, per element
```

Closure is defined here as `1 - resupplied / required`. Check this against the definition used in any study before comparing values.

Also included: `material_closure`, `residence_time`, and `time_to_depletion`.

For a season or a multi-week run, add a `period` column to the ledger. `cl.period_budget(ledger)` returns the element budget of each period with a running net accumulation. `cl.element_transfers(ledger, "N")` returns the total transfer of one element between each pair of compartments, in the form `enaflow.from_transfers` accepts.

### `closedloop.leak`

Fits the air exchange rate of a sealed volume from a tracer decay record. The model is a well-mixed volume with a constant exchange rate and no internal tracer source.

```python
fit = cl.fit_leak_rate(hours, co2_ppm, ambient=420.0)
fit.rate, fit.half_life, fit.r_squared
```

### `closedloop.sim`

A stoichiometric compartment simulator. Stocks are held in moles per (compartment, species). Each internal reaction is checked for element and charge balance when it is added, and an unbalanced reaction raises `UnbalancedReactionError`. Only declared imports and exports can change element totals.

```python
from closedloop.sim import System, Reaction, constant, first_order, available

s = System()
s.set_stock("cabin", "O2", 100.0)
s.set_stock("cabin", "CH2O", 30.0)
s.add_reaction(Reaction(
    "respiration",
    {("cabin", "CH2O"): -1, ("cabin", "O2"): -1, ("cabin", "CO2"): 1, ("cabin", "H2O"): 1},
    available(constant(1.0), ("cabin", "CH2O"), ("cabin", "O2")),
))
res = s.simulate(t_end=10.0)
res.stocks                  # mol over time
res.element_inventory()     # element totals over time
res.boundary_flux()         # cumulative net imports per element
res.conservation_error()    # inventory change minus boundary flux
```

`examples/gas_loop.py` runs a two-compartment carbon and oxygen loop. Its parameter values are arbitrary demonstration inputs and are not physiological data.

### `closedloop.audit`

Audits element conservation in the output of any mass-balance model. Input is a long table of stocks (`time`, `species`, `amount`, optionally `compartment`) and, for open systems, a table of cumulative net imports (`time`, `species`, `cumulative`).

```python
result = cl.audit_conservation(stocks, boundary, unit="mol")
result.summary     # per element: initial, final, boundary_net, max_abs_residual, passed
result.passed
```

```
python -m closedloop.audit stocks.csv --boundary boundary.csv
```

The command exits with status 1 when any element fails, so it can gate a model's test suite.

### Sizing calculator

`closedloop.sizing` and the browser page `web/index.html` compute the crop area needed to balance crew oxygen demand, carbon dioxide output, and food demand at steady state. Biomass composition is an input, written per carbon as CH_xO_yN_z with an ammonium or nitrate nitrogen source. The default is carbohydrate. Mineral content is ignored, and the result is a steady-state estimate. `tests/test_sizing.py` confirms that the synthesis reaction balances for every composition tested, and `tests/test_web_sizing.py` checks the browser arithmetic against the Python function.

## Closure calculator (browser)

`web/closure.html` computes the element budget and closure of a pasted or uploaded ledger, and fits an exchange rate to a tracer decay record. It runs in the browser, sends no data anywhere, and prints as a report. `web/closure.js` is a port of `closedloop.chem`, `closedloop.metrics`, and `closedloop.leak`. `tests/test_web_closure.py` runs it under Node and compares molar masses, budgets, closure, and the leak fit with the Python functions.

## Audit report

```
python -m closedloop.audit stocks.csv --boundary boundary.csv \
    --report audit.html --subject "Model X, run 12" --prepared-for "Client"
```

After installation the same command is available as `closedloop-audit`, which avoids a harmless runpy warning that the `python -m` form prints.

The report states the verdict, lists each element with its residual and tolerance, plots residual against time, describes the method and its scope, and records the SHA-256 digest of each input file. `cl.render_report(result, subject=...)` does the same from Python.

## Verification

- Molar masses are tested against sums of standard atomic weights.
- The simulator reproduces the analytic solution for first-order decay.
- A closed two-compartment loop holds C, H, and O totals constant to within 1e-9 relative over the run.
- With imports and exports, inventory change equals cumulative boundary flux to within 1e-9 mol.
- The leak fit recovers a known exchange rate from synthetic data.
- The audit detects an injected 0.25 mol carbon loss and reports its size.

No comparison against measured chamber or facility data has been made.

## Scope and limits

The simulator has no built-in crop, crew, or waste-processor models and ships no physiological parameters. Rate laws and their parameters are user inputs. Stocks are well mixed within each compartment. There is no energy balance, gas-phase pressure model, or pH equilibrium.

Relation to SIMOC: SIMOC (https://github.com/overthesun/simoc, commit 95f8c60 inspected on 2026-11-29) tracks named currencies such as `o2`, `co2`, `fertilizer`, `biomass`, and individual food crops in `data_files/currency_desc.json`. A keyword search of that repository found no element-level budget or stoichiometric balance check. This package addresses that narrower problem and does not replace SIMOC's habitat model.

## License

MIT.
