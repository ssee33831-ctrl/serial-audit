"""Patient-level audits for two-visit gene-expression studies."""
__version__ = "1.5.0"

from .legacy import audit, LEGACY
from .matrix import audit as decompose_matrix
from .records import Audit as IncompleteLogAudit
from .budget import Budget as FixedBudgetSolver
from .rank import bounds as interval_rank_bounds
from .visits import parse_visit_log
from .measured import audit_from_visits, audit_from_measured_anndata
from .references import pooled_vs_matched_reference, reference_from_moments
from .interop import verify_statistical_targets, audit_from_anndata

__all__ = [
    "__version__", "audit", "LEGACY", "decompose_matrix", "IncompleteLogAudit",
    "FixedBudgetSolver", "interval_rank_bounds", "parse_visit_log",
    "verify_statistical_targets", "reference_from_moments",
    "pooled_vs_matched_reference", "audit_from_anndata",
    "audit_from_visits", "audit_from_measured_anndata",
]
