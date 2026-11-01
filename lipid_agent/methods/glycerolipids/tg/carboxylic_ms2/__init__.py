"""carboxylic-Triradylglycerols (TG carboxylic / TG(COOH)) MS2 identification package."""
from .review import evaluate_tg_carboxylic_review
from .controller import plan_tg_carboxylic_actions

__all__ = ["evaluate_tg_carboxylic_review", "plan_tg_carboxylic_actions"]
