"""Native semantic checks for Specialized Ceramides and Sphingomyelins."""
from __future__ import annotations

import re

SPECIAL_CER_CLASSES = {"cer", "sm", "ahexcer", "asm"}

SPECIAL_SUBCLASSES = {
    "acylsphingosines_d7lcb", "1-deoxyceramides", "acylsphingosines_d9lcb",
    "sphingomyelin_d7lcb", "acyl", "oxidized", "acylsphinganines_beta_hydroxy",
    "acylsphingosines_beta_hydroxy", "cer-ebds", "cer-eods", "cer-eos",
    "cer_bs", "cer_bds", "cer_ebds", "cer_eods", "cer_eos"
}

NAME_KEYWORDS = {
    "1-deoxy", "d7", "d9", "cer_bs", "cer_bds", "cer-ebds", "cer-eods",
    "cer-eos", "ahexcer", "asm", "sm+o", "oxsm", "bds", "ebds", "eods", "eos"
}


def is_special_cer(candidate: dict) -> bool:
    ck = (candidate.get("class_key") or "").lower()
    subk = (candidate.get("subclass_key") or "").lower()
    name = (candidate.get("name") or "").lower()

    if ck in ("ahexcer", "asm"):
        return True
    if ck in ("cer", "sm"):
        if subk in SPECIAL_SUBCLASSES:
            return True
        if any(kw in name for kw in NAME_KEYWORDS):
            return True
    return False


def is_three_chain_sphingo(candidate: dict) -> bool:
    ck = (candidate.get("class_key") or "").lower()
    subk = (candidate.get("subclass_key") or "").lower()
    name = (candidate.get("name") or "").lower()
    if ck in ("ahexcer", "asm"):
        return True
    if any(k in subk or k in name for k in ("ebds", "eods", "eos")):
        return True
    return False


def check_precursor_consistency(candidate: dict, adduct: str | None = None) -> bool:
    status = candidate.get("precursor_agreement", {}).get("status")
    if status and status != "consistent":
        return False
    if adduct and candidate.get("adduct"):
        cand_add = str(candidate["adduct"]).replace("[", "").replace("]", "").replace("+", "").replace("-", "")
        req_add = str(adduct).replace("[", "").replace("]", "").replace("+", "").replace("-", "")
        if cand_add and req_add and cand_add != req_add:
            return False
    return True
