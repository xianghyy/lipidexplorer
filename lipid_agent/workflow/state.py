"""State contract for the deterministic single-MS2 workflow."""
from typing import Any, TypedDict


class RunState(TypedDict, total=False):
    run_id: str
    request: dict
    intent: str
    input_type: str
    phase: str
    phase_trace: list[str]
    normalized_record: dict
    config: dict
    identification_result: dict
    identification_view: dict
    plot: dict
    evidence_snapshot: dict
    audit_result: dict
    final_answer: str
    pending_question: str
    error: dict
