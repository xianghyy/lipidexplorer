"""Reference supervision at its documented structural resolution."""
from dataclasses import dataclass
import re
from .chain_chemistry import parse_chain_string


@dataclass(frozen=True)
class ReferenceLabel:
    csa: tuple[str, str, str]
    chains: tuple[str, ...] = ()
    resolution: str = "csa"
    provenance: str = ""


def chain_identity(chain):
    d = parse_chain_string(chain)
    if not d["parse_valid"]:
        return None
    return tuple(d[k] for k in ("carbon", "double_bonds", "is_acyl", "is_sphingoid",
                               "is_ether_alkyl", "is_ether_alkenyl", "is_dicarboxyl",
                               "is_aldehyde", "hydroxyl_count"))


def molecular_identity(chains):
    if not chains:
        return None
    identities = [chain_identity(c) for c in chains]
    return tuple(sorted(identities)) if all(c is not None for c in identities) else None


def chains_from_annotation(name):
    """Parse composition only; no sn positions or unresolved sums are inferred."""
    m = re.fullmatch(r"[^()]+\(([^()]+)\)", str(name).strip())
    if not m:
        return ()
    chains = tuple(re.split(r"[_/]", m.group(1)))
    return chains if molecular_identity(chains) is not None else ()


def candidate_molecular_identity(candidate):
    bindings = candidate.chain_bindings
    keys = [k for k in bindings if re.fullmatch(r"R\d+", k)]
    return molecular_identity(tuple(str(bindings[k]) for k in sorted(keys)))
