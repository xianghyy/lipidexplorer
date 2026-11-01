"""Controller for Ganglioside review method."""
from __future__ import annotations

from pathlib import Path
from .review import evaluate_ganglioside_review
from .library import load_ganglioside_rule


class GangliosideController:
    """Review and arbitration controller for Gangliosides."""

    def __init__(self, library_path: str | Path | None = None):
        self.library_path = Path(library_path) if library_path else None

    def evaluate(self, profile: dict) -> dict:
        return evaluate_ganglioside_review(profile)

    def load_rule(self, class_key: str | None = None, subclass_key: str | None = None) -> dict:
        if not self.library_path:
            raise ValueError("Library path must be specified to load rules")
        return load_ganglioside_rule(self.library_path, class_key, subclass_key)
