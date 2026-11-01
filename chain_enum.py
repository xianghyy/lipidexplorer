from __future__ import annotations

"""Chain enumeration utilities.

This module provides a minimal, pragmatic implementation of ${R1}/${R2}/${R3}
variables for LipidSearch-like rule expressions.

Scope (v1):
- Enumerate carbon/unsaturation splits across N chains (bounded).
- Convert a chain composition (C:u) into a formula string.

Notes on chemistry assumptions:
- We implement the most common fatty-acyl neutral formula: Cn H(2n-2u) O2.
- We also provide a residue form for acyl substituents used in many expressions
  as "${R1}O" etc. For those, the library's expression usually adds O explicitly,
  so ms2_match uses residue formula: Cn H(2n-1-2u) (no O), and then expression adds O.
  This matches common LipidSearch conventions for acyl residue symbols.
"""


def fa_neutral_formula(c: int, u: int) -> str:

    """Neutral fatty acid formula: Cn H(2n-2u) O2."""

    if c <= 0 or u < 0:
        raise ValueError("invalid FA composition")
    h = 2 * c - 2 * u
    if h < 0:
        raise ValueError("invalid FA composition (negative H)")
    return f"C{c} H{h} O2"


def fa_residue_formula(c: int, u: int) -> str:

    """Acyl residue formula without the carbonyl oxygen.

	We represent R as Cn H(2n-1-2u). Many library rules use patterns like `${R1}O`
	to form R-COO- fragments by adding oxygen explicitly.
	"""

    if c <= 0 or u < 0:
        raise ValueError("invalid residue composition")
    h = 2 * c - 1 - 2 * u
    if h < 0:
        raise ValueError("invalid residue composition (negative H)")
    return f"C{c} H{h}"


def enumerate_chain_compositions(

    n_chains: int,
    sum_c: int,
    sum_u: int,
    *,
    min_c_per_chain: int = 2,
    max_u_per_chain: int | None = None,
    max_db_by_c: dict[int, int] | None = None,
    max_combinations: int = 2000,
) -> list[tuple[tuple[int, int], ...]]:

    """Enumerate all splits of (sum_c,sum_u) across n chains.

	Returns a list of tuples: ((c1,u1),(c2,u2),...).
	Enumeration is ordered and bounded by max_combinations.
	"""

    if n_chains <= 0:
        return []
    if sum_c < n_chains * min_c_per_chain or sum_u < 0:
        return []

    results: list[tuple[tuple[int, int], ...]] = []
    cur: list[tuple[int, int]] = []

    def rec(i: int, rem_c: int, rem_u: int) -> None:
        if len(results) >= max_combinations:
            return
        if i == n_chains:
            if rem_c == 0 and rem_u == 0:
                results.append(tuple(cur))
            return

        min_c = min_c_per_chain
        max_c = rem_c - (n_chains - i - 1) * min_c_per_chain
        if max_c < min_c:
            return

        for c in range(min_c, max_c + 1):
            max_u_here = rem_u
            if max_u_per_chain is not None:
                max_u_here = min(max_u_here, max_u_per_chain)

            # Apply per-carbon double bond constraint if provided.
            # If a chain has carbon count `c` that appears in the table, then
            # its unsaturation must satisfy u <= max_db_by_c[c].
            if max_db_by_c is not None and c in max_db_by_c:
                max_u_here = min(max_u_here, int(max_db_by_c[c]))

            for u in range(0, max_u_here + 1):
                # quick H feasibility check for residue
                if 2 * c - 1 - 2 * u < 0:
                    continue
                cur.append((c, u))
                rec(i + 1, rem_c - c, rem_u - u)
                cur.pop()
                if len(results) >= max_combinations:
                    return

    rec(0, sum_c, sum_u)
    return results

