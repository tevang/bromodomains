"""Offline, evidence-isolated validation of the canonical eight-hit workflow."""
from .coordinator import DEFAULT_REGRESSION_FIXTURE, ValidationExecutionError, run_validation
from .execution import FIVE_R4Z_SELECTOR, HoldoutError, prepare_holdout, run_baseline, run_holdout
from .result import WrittenValidation, read_validation_result

__all__ = [
    "DEFAULT_REGRESSION_FIXTURE", "FIVE_R4Z_SELECTOR", "HoldoutError",
    "ValidationExecutionError", "WrittenValidation", "prepare_holdout",
    "read_validation_result", "run_baseline", "run_holdout", "run_validation",
]
