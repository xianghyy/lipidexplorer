"""Controller for Lysosphingolipid review method."""
from __future__ import annotations

from pathlib import Path
from .review import evaluate_lyso_sphingolipid_review
from .library import load_lyso_sphingolipid_rule


class LysoSphingolipidController:
    """Review and arbitration controller for Lysosphingolipids."""

    def __init__(self, library_path: str | Path | None = None):
        self.library_path = Path(library_path) if library_path else None

    def evaluate(self, profile: dict) -> dict:
        return evaluate_lyso_sphingolipid_review(profile)

    def load_rule(self, class_key: str | None = None, subclass_key: str | None = None) -> dict:
        if not self.library_path:
            raise ValueError("Library path must be specified to load rules")
        return load_lyso_sphingolipid_rule(self.library_path, class_key, subclass_key)
