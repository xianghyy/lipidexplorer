"""Materialize a spectrum-key allowlist for pretraining ablations.

Defines, at the spectrum level, the only data-level "arbitration" axis that
exists for theoretical spectra: a spectrum is *identity-clean* when every
record sharing its ``spectrum_key`` resolves to exactly one molecule identity
and none of those records is flagged ``old_duplicate_label_conflict``.

Output: parquet with columns (spectrum_key, split), one row per admitted
spectrum. Used by ``TheorySpectrumDataset(allowlist_path=...)``.

This does NOT re-derive pretraining eligibility; eligibility itself is the
unchanged peak-quality gate in ``master.parquet``.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import duckdb


def build(
    master_path: Path,
    out_path: Path,
    origin: str = "theoretical",
) -> dict[str, int]:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    con.execute("SET threads=8")

    tmp = str(out_path) + ".tmp"
    con.execute(
        f"""
        COPY (
          WITH agg AS (
            SELECT
              spectrum_key,
              any_value(split)                                   AS split,
              any_value(spectrum_pretrain_eligible)               AS elig,
              count(DISTINCT coalesce(molecule_id, lipid_id))     AS n_id,
              bool_or(coalesce(old_duplicate_label_conflict,false)) AS confl
            FROM read_parquet('{master_path}')
            WHERE spectrum_origin = '{origin}' AND status = 'valid'
            GROUP BY spectrum_key
          )
          SELECT spectrum_key, split
          FROM agg
          WHERE elig AND n_id = 1 AND NOT confl
          ORDER BY split, spectrum_key
        ) TO '{tmp}' (FORMAT PARQUET, COMPRESSION ZSTD)
        """
    )
    Path(tmp).replace(out_path)

    rows = con.execute(
        f"SELECT split, count(*) FROM read_parquet('{out_path}') GROUP BY split ORDER BY split"
    ).fetchall()
    return {s: int(n) for s, n in rows}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--master",
        default="graph/data_cleaned_v2/manifests/master.parquet",
    )
    ap.add_argument(
        "--out",
        default="graph/artifacts/v2_training/allowlists/theory_identity_clean.parquet",
    )
    args = ap.parse_args()

    counts = build(Path(args.master), Path(args.out))
    print(f"[ok] wrote {args.out}")
    for split, n in counts.items():
        print(f"  {split}: {n}")


if __name__ == "__main__":
    main()
