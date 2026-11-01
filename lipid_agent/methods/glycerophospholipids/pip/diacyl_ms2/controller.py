"""Controller state machine for PIP diacyl MS2 candidate review."""
from __future__ import annotations

from typing import Any, Dict, List, Optional
from lipid_agent.methods.glycerophospholipids.pip.diacyl_ms2.review import evaluate_pip_diacyl_review


class PipDiacylController:
    """State machine controller for PIP, PIP2, PIP3 diacyl MS2 review."""

    def __init__(self, profile: Dict[str, Any], verify_native: bool = True):
        self.profile = profile
        self.verify_native = verify_native
        self.candidates = profile.get("candidates", [])
        self.step = 0
        self.max_steps = 6
        self.history: List[str] = []

    def plan_next_action(self, executed_actions: Optional[List[str]] = None, step: Optional[int] = None) -> Dict[str, Any]:
        if step is not None:
            self.step = step
        if executed_actions is not None:
            self.history = list(executed_actions)

        if self.step > self.max_steps:
            raise ValueError(f"Step {self.step} exceeds max allowed steps {self.max_steps}")

        if not self.candidates:
            return {
                "status": "ready_to_submit",
                "step": self.step,
                "next_action": {"action_id": "submit_review", "description": "No candidates to evaluate; submit empty review."},
                "available_actions": [],
            }

        if self.step >= self.max_steps:
            return {
                "status": "ready_to_submit",
                "step": self.step,
                "next_action": {"action_id": "submit_review", "description": "Max steps reached; submit review findings."},
                "available_actions": [{"action_id": "submit_review", "description": "Submit review"}],
            }

        available = [
            {"action_id": "pip_diacyl_review", "description": "Perform PIP diacyl structural evidence evaluation and level assignment."},
            {"action_id": "pip_diacyl_native_check", "description": "Perform exact XML library match replay for PIP diacyl candidates."},
            {"action_id": "candidate_comparison", "description": "Compare candidate confidence scores and pairwise rank."},
            {"action_id": "competitor_review", "description": "Verify competitor evidence and validate rerank recommendations."},
            {"action_id": "submit_review", "description": "Finalize and submit PIP diacyl candidate review."},
        ]

        if "pip_diacyl_review" not in self.history:
            next_act = {"action_id": "pip_diacyl_review", "description": "Execute decision graph over identity-verified evidence."}
        elif self.verify_native and "pip_diacyl_native_check" not in self.history:
            next_act = {"action_id": "pip_diacyl_native_check", "description": "Run native XML rule engine replay check."}
        elif "candidate_comparison" not in self.history:
            next_act = {"action_id": "candidate_comparison", "description": "Perform pairwise candidate preference checks."}
        else:
            return {
                "status": "ready_to_submit",
                "step": self.step,
                "next_action": {"action_id": "submit_review", "description": "Submit final review evaluation."},
                "available_actions": available,
            }

        return {
            "status": "in_progress",
            "step": self.step,
            "next_action": next_act,
            "available_actions": available,
        }


def plan_pip_diacyl_actions(profile: Dict[str, Any], executed_actions: Optional[List[str]] = None, step: int = 0, verify_native: bool = True) -> Dict[str, Any]:
    ctl = PipDiacylController(profile, verify_native=verify_native)
    return ctl.plan_next_action(executed_actions=executed_actions, step=step)
