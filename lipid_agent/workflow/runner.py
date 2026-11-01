"""Explicit bounded workflow for one deterministic MS2 identification."""
from __future__ import annotations

from ..errors import AgentError
from ..schemas import normalize_payload
from .state import RunState


class WorkflowRunner:
    """Run validation, deterministic identification, and overview rendering."""

    def __init__(self, service):
        self.service = service

    def run(self, request: dict) -> RunState:
        state: RunState = {
            "request": request,
            "intent": "identify_ms2",
            "input_type": "single_ms2",
            "phase": "received",
            "phase_trace": ["received"],
        }
        try:
            state["phase"] = "validate_input"
            state["phase_trace"].append("validate_input")
            record, config = normalize_payload(request)
            state["normalized_record"] = record.model_dump()
            state["config"] = config.model_dump()

            state["phase"] = "identify"
            state["phase_trace"].append("identify")
            tool_result = self.service.identify_ms2(request)
            state["run_id"] = tool_result["run_id"]
            state["identification_view"] = tool_result["identification_view"]

            state["phase"] = "render_overview"
            state["phase_trace"].append("render_overview")
            state["plot"] = self.service.plot_ms2(tool_result["run_id"], plot_type="overview")

            state["phase"] = "completed"
            state["phase_trace"].append("completed")
            return {
                "run_id": state["run_id"],
                "status": "completed",
                "phase": state["phase"],
                "phase_trace": state["phase_trace"],
                "tool_result": tool_result,
                "identification_view": state["identification_view"],
                "plot": state["plot"],
            }
        except AgentError as exc:
            state["phase"] = "failed"
            state["phase_trace"].append("failed")
            state["error"] = exc.as_dict()
            return {
                "status": "failed",
                "phase": state["phase"],
                "phase_trace": state["phase_trace"],
                "error": state["error"],
            }
        except Exception as exc:
            state["phase"] = "failed"
            state["phase_trace"].append("failed")
            state["error"] = AgentError("WORKFLOW_FAILED", str(exc)).as_dict()
            return {
                "status": "failed",
                "phase": state["phase"],
                "phase_trace": state["phase_trace"],
                "error": state["error"],
            }
