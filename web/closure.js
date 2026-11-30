/* Closure calculator. JavaScript port of closedloop.chem, closedloop.metrics,
   and closedloop.leak. Tested against the Python package (tests/test_web_closure.py). */
(function (root) {
  "use strict";
  var ATOMIC_MASS = { H: 1.008, He: 4.0026, B: 10.81, C: 12.011, N: 14.007, O: 15.999, Ne: 20.180, Na: 22.990,
    Mg: 24.305, Al: 26.982, Si: 28.085, P: 30.974, S: 32.06, Cl: 35.45, Ar: 39.95, K: 39.098, Ca: 40.078,
    Mn: 54.938, Fe: 55.845, Cu: 63.546, Zn: 65.38, Mo: 95.95 };

  function parseFormula(formula) {
    var text = String(formula).trim();
    if (!text) throw new Error("empty formula");
    var m = /(?:\^(\d*)([+-])|([+-]))$/.exec(text);
    if (m) text = text.slice(0, m.index);
    var stack = [{}], last = null, re = /([A-Z][a-z]?)|(\d+(?:\.\d+)?)|([()])/y, pos = 0;
    while (pos < text.length) {
      re.lastIndex = pos;
      var tok = re.exec(text);
      if (!tok) throw new Error("cannot parse formula '" + formula + "' at position " + pos);
      pos = re.lastIndex;
      var top = stack[stack.length - 1];
      if (tok[1]) {
        if (!(tok[1] in ATOMIC_MASS)) throw new Error("unknown element '" + tok[1] + "' in '" + formula + "'");
        top[tok[1]] = (top[tok[1]] || 0) + 1; last = ["element", tok[1]];
      } else if (tok[3] === "(") { stack.push({}); last = null; }
      else if (tok[3] === ")") {
        if (stack.length === 1) throw new Error("unbalanced parentheses in '" + formula + "'");
        var group = stack.pop(), parent = stack[stack.length - 1];
        Object.keys(group).forEach(function (el) { parent[el] = (parent[el] || 0) + group[el]; });
        last = ["group", group];
      } else {
        var mult = parseFloat(tok[2]);
        if (last === null) throw new Error("misplaced number in '" + formula + "'");
        if (last[0] === "element") top[last[1]] += mult - 1;
        else Object.keys(last[1]).forEach(function (el) { top[el] += last[1][el] * (mult - 1); });
        last = null;
      }
    }
    if (stack.length !== 1) throw new Error("unbalanced parentheses in '" + formula + "'");
    return stack[0];
  }

  function molarMass(formula) {
    var c = parseFormula(formula), s = 0;
    Object.keys(c).forEach(function (el) { s += ATOMIC_MASS[el] * c[el]; });
    return s;
  }

  function elementMass(formula, mass) {
    var c = parseFormula(formula), mm = molarMass(formula), out = {};
    Object.keys(c).forEach(function (el) { out[el] = mass * c[el] * ATOMIC_MASS[el] / mm; });
    return out;
  }

  function parseCSV(text) {
    var rows = [], row = [], field = "", quoted = false, i, ch;
    text = String(text).replace(/\r\n?/g, "\n");
    for (i = 0; i < text.length; i++) {
      ch = text[i];
      if (quoted) {
        if (ch === '"' && text[i + 1] === '"') { field += '"'; i++; }
        else if (ch === '"') quoted = false;
        else field += ch;
      } else if (ch === '"') quoted = true;
      else if (ch === "," || ch === "\t") { row.push(field); field = ""; }
      else if (ch === "\n") { row.push(field); rows.push(row); row = []; field = ""; }
      else field += ch;
    }
    if (field !== "" || row.length) { row.push(field); rows.push(row); }
    rows = rows.filter(function (r) { return r.some(function (c) { return c.trim() !== ""; }); });
    if (rows.length < 2) throw new Error("the table needs a header row and at least one data row");
    var header = rows[0].map(function (h) { return h.trim().toLowerCase(); });
    return rows.slice(1).map(function (r, n) {
      var o = {};
      header.forEach(function (h, k) { o[h] = (r[k] === undefined ? "" : r[k]).trim(); });
      o._line = n + 2;
      return o;
    });
  }

  function readLedger(records) {
    ["source", "sink", "species", "mass"].forEach(function (c) {
      if (!(c in records[0])) throw new Error("ledger is missing column: " + c);
    });
    return records.map(function (r) {
      var mass = Number(r.mass);
      if (r.mass === "" || !isFinite(mass)) throw new Error("line " + r._line + ": mass is not a number");
      if (mass < 0) throw new Error("line " + r._line + ": masses must be non-negative; reverse source and sink instead");
      if (r.source === r.sink) throw new Error("line " + r._line + ": a row must connect two different compartments");
      return { source: r.source, sink: r.sink, species: r.species, mass: mass };
    });
  }

  function elementLedger(ledger) {
    var out = [];
    ledger.forEach(function (r) {
      var em = elementMass(r.species, r.mass);
      Object.keys(em).forEach(function (el) { out.push({ source: r.source, sink: r.sink, element: el, mass: em[el] }); });
    });
    return out;
  }

  function elementBudget(ledger, boundary) {
    boundary = boundary || "external";
    var out = {};
    elementLedger(ledger).forEach(function (r) {
      var b = out[r.element] || (out[r.element] = { imports: 0, exports: 0, internal: 0 });
      if (r.source === boundary) b.imports += r.mass;
      else if (r.sink === boundary) b.exports += r.mass;
      else b.internal += r.mass;
    });
    Object.keys(out).forEach(function (el) {
      var b = out[el], denom = b.internal + b.imports;
      b.net_accumulation = b.imports - b.exports;
      b.cycling_fraction = denom > 0 ? b.internal / denom : null;
    });
    return out;
  }

  function elementClosure(ledger, consumers, boundary) {
    boundary = boundary || "external";
    if (!consumers || !consumers.length) throw new Error("at least one consumer compartment is required");
    var demand = {}, resupplied = {}, out = {};
    elementLedger(ledger).forEach(function (r) {
      if (consumers.indexOf(r.sink) >= 0) demand[r.element] = (demand[r.element] || 0) + r.mass;
      if (r.source === boundary) resupplied[r.element] = (resupplied[r.element] || 0) + r.mass;
    });
    Object.keys(demand).forEach(function (el) {
      if (demand[el] > 0) {
        var rs = resupplied[el] || 0;
        out[el] = { demand: demand[el], resupplied: rs, closure: 1 - rs / demand[el] };
      }
    });
    return out;
  }

  function compartments(ledger) {
    var seen = {};
    ledger.forEach(function (r) { seen[r.source] = 1; seen[r.sink] = 1; });
    return Object.keys(seen).sort();
  }

  function fitLeakRate(time, concentration, ambient) {
    ambient = ambient || 0;
    if (time.length !== concentration.length) throw new Error("time and concentration must have equal length");
    var x = [], y = [], i;
    for (i = 0; i < time.length; i++) {
      var e = concentration[i] - ambient;
      if (isFinite(time[i]) && isFinite(e) && e > 0) { x.push(time[i]); y.push(Math.log(e)); }
    }
    var n = x.length;
    if (n < 3) throw new Error("need at least three points above the ambient concentration");
    var mx = 0, my = 0;
    for (i = 0; i < n; i++) { mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    var sxx = 0, sxy = 0, syy = 0;
    for (i = 0; i < n; i++) { sxx += (x[i] - mx) * (x[i] - mx); sxy += (x[i] - mx) * (y[i] - my); syy += (y[i] - my) * (y[i] - my); }
    if (sxx === 0) throw new Error("all time values are identical");
    var slope = sxy / sxx, r2 = syy > 0 ? (sxy * sxy) / (sxx * syy) : 0;
    var sse = Math.max(syy - slope * sxy, 0), k = -slope;
    return { rate: k, rate_stderr: Math.sqrt(sse / (n - 2) / sxx), half_life: k > 0 ? Math.LN2 / k : Infinity, r_squared: r2, n: n };
  }

  var api = { ATOMIC_MASS: ATOMIC_MASS, parseFormula: parseFormula, molarMass: molarMass, elementMass: elementMass,
    parseCSV: parseCSV, readLedger: readLedger, elementBudget: elementBudget, elementClosure: elementClosure,
    compartments: compartments, fitLeakRate: fitLeakRate, version: "0.1.0" };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else root.Closure = api;
})(typeof self !== "undefined" ? self : this);
