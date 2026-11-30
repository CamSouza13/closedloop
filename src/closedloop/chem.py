"""Chemical formula parsing and element accounting."""
from __future__ import annotations

import re
from collections import defaultdict
from functools import lru_cache

__all__ = ["ATOMIC_MASS", "parse_formula", "molar_mass", "element_moles", "element_mass"]

# Abridged standard atomic weights, g/mol (IUPAC Commission on Isotopic
# Abundances and Atomic Weights, https://ciaaw.org/abridged-atomic-weights.htm).
ATOMIC_MASS: dict[str, float] = {
    "H": 1.008, "He": 4.0026, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999,
    "Ne": 20.180, "Na": 22.990, "Mg": 24.305, "Al": 26.982, "Si": 28.085,
    "P": 30.974, "S": 32.06, "Cl": 35.45, "Ar": 39.95, "K": 39.098, "Ca": 40.078,
    "Mn": 54.938, "Fe": 55.845, "Cu": 63.546, "Zn": 65.38, "Mo": 95.95,
}

_TOKEN = re.compile(r"([A-Z][a-z]?)|(\d+(?:\.\d+)?)|([()])")
_CHARGE = re.compile(r"(?:\^(\d*)([+-])|([+-]))$")


@lru_cache(maxsize=1024)
def _parse(formula: str) -> tuple[tuple[tuple[str, float], ...], int]:
    text = formula.strip()
    if not text:
        raise ValueError("empty formula")
    charge = 0
    m = _CHARGE.search(text)
    if m:
        if m.group(3):
            charge = 1 if m.group(3) == "+" else -1
        else:
            magnitude = int(m.group(1)) if m.group(1) else 1
            charge = magnitude if m.group(2) == "+" else -magnitude
        text = text[: m.start()]
    stack: list[defaultdict[str, float]] = [defaultdict(float)]
    pos = 0
    last: tuple[str, object] | None = None
    while pos < len(text):
        tok = _TOKEN.match(text, pos)
        if not tok:
            raise ValueError(f"cannot parse formula {formula!r} at position {pos}")
        pos = tok.end()
        element, number, paren = tok.groups()
        if element:
            if element not in ATOMIC_MASS:
                raise ValueError(f"unknown element {element!r} in {formula!r}")
            stack[-1][element] += 1.0
            last = ("element", element)
        elif paren == "(":
            stack.append(defaultdict(float))
            last = None
        elif paren == ")":
            if len(stack) == 1:
                raise ValueError(f"unbalanced parentheses in {formula!r}")
            group = stack.pop()
            for el, cnt in group.items():
                stack[-1][el] += cnt
            last = ("group", dict(group))
        else:
            mult = float(number)
            if last is None:
                raise ValueError(f"misplaced number in {formula!r}")
            kind, payload = last
            if kind == "element":
                stack[-1][payload] += mult - 1.0  # type: ignore[index]
            else:
                for el, cnt in payload.items():  # type: ignore[union-attr]
                    stack[-1][el] += cnt * (mult - 1.0)
            last = None
    if len(stack) != 1:
        raise ValueError(f"unbalanced parentheses in {formula!r}")
    return tuple(sorted(stack[0].items())), charge


def parse_formula(formula: str) -> tuple[dict[str, float], int]:
    """Parse a formula into element counts and net charge.

    Supports decimal subscripts (``CH1.8O0.5N0.2``), parentheses
    (``Ca(OH)2``), and charges written as ``NH4+``, ``NO3-``, ``SO4^2-``.
    """
    elements, charge = _parse(formula)
    return dict(elements), charge


def molar_mass(formula: str) -> float:
    """Molar mass in g/mol."""
    elements, _ = parse_formula(formula)
    return sum(ATOMIC_MASS[el] * cnt for el, cnt in elements.items())


def element_moles(formula: str, mass_g: float) -> dict[str, float]:
    """Moles of each element contained in ``mass_g`` grams of a compound."""
    elements, _ = parse_formula(formula)
    mol = mass_g / molar_mass(formula)
    return {el: cnt * mol for el, cnt in elements.items()}


def element_mass(formula: str, mass: float) -> dict[str, float]:
    """Mass of each element contained in ``mass`` of a compound (same unit)."""
    elements, _ = parse_formula(formula)
    mm = molar_mass(formula)
    return {el: mass * ATOMIC_MASS[el] * cnt / mm for el, cnt in elements.items()}
