"""Fatty Acyls (脂肪酰大类)."""
try:
    from .fa import evaluate_fa_review, plan_fa_actions
except ImportError:
    evaluate_fa_review = None
    plan_fa_actions = None

from .oxfa import evaluate_oxfa_review, plan_oxfa_actions, load_oxfa_rule

__all__ = ["evaluate_fa_review", "plan_fa_actions", "evaluate_oxfa_review", "plan_oxfa_actions", "load_oxfa_rule"]
