"""closedloop: element accounting, closure metrics, and mass-balance simulation
for closed ecological systems."""
from . import audit, chem, leak, metrics, sim, sizing
from .audit import AuditResult, audit_conservation
from .audit_report import file_digest, render_report
from .chem import element_mass, element_moles, molar_mass, parse_formula
from .leak import LeakFit, fit_leak_rate
from .metrics import (
    element_budget,
    element_closure,
    element_ledger,
    element_transfers,
    material_closure,
    period_budget,
    residence_time,
    time_to_depletion,
)
from .sim import Reaction, System, UnbalancedReactionError
from .sizing import biomass_stoichiometry, size_crop_area

__version__ = "0.1.0"
__all__ = [
    "audit", "chem", "leak", "metrics", "sim",
    "AuditResult", "audit_conservation", "file_digest", "render_report",
    "parse_formula", "molar_mass", "element_moles", "element_mass",
    "LeakFit", "fit_leak_rate",
    "material_closure", "residence_time", "time_to_depletion",
    "element_ledger", "element_budget", "element_closure", "period_budget", "element_transfers",
    "System", "Reaction", "UnbalancedReactionError",
    "sizing", "biomass_stoichiometry", "size_crop_area",
]
