"""CLI entrypoint for Candidate Relation Reranker (Step 13 & Section 40)."""
from __future__ import annotations

import argparse
import json
import os
import random
import sys
from pathlib import Path
from typing import Any

import torch
from torch.optim import AdamW

from .audit import audit_evidence_snapshot
from .baseline_scaler import BaselineScaler
from .config import BudgetConfig, RerankConfig
from .dataset import EvidenceDataset, collate_evidence_batch
from .doctor import run_doctor
from .evidence import EvidenceSnapshot
from .loss import ListwiseRankingLoss
from .metrics import RankingMetricsAccumulator
from .model import CandidateRelationReranker
from .train import compute_batch_loss, evaluate_dataset, load_checkpoint, save_checkpoint


def _cmd_doctor(args: argparse.Namespace) -> int:
    """Run environment and library health checks."""
    lib_path = Path(args.library) if args.library else Path("libraryadd.xml")
    status = run_doctor(lib_path)
    print("\n[Rerank Doctor Report]")
    print(f"  Python: {status.get('python_version')}")
    print(f"  PyTorch: {status.get('torch_version')}")
    print(f"  CUDA Available: {status.get('cuda_available')}")
    print(f"  CUDA Device: {status.get('device_name')}")
    print(f"  Library SHA256: {status.get('library_sha256')}")
    print(f"  Overall Health: {'OK' if status.get('overall_ok') else 'FAIL'}")
    return 0 if status.get("overall_ok") else 1


def _cmd_smoke(args: argparse.Namespace) -> int:
    """Run a source-labelled integration study with disjoint validation."""
    from graph.training.research import reference_smoke
    reference_smoke(args.device or "cpu")
    return 0


def _cmd_snapshot_baseline(args: argparse.Namespace) -> int:
    """Export evidence snapshots for baseline data."""
    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)
    input_path = Path(args.input) if args.input else None

    if input_path is None or str(input_path).lower() == "synthetic":
        raise ValueError("Provide actual evidence snapshots; synthetic labels are not a reference benchmark")

    if not input_path.exists():
        print(f"Error: input path {input_path} does not exist", file=sys.stderr)
        return 1

    import shutil
    from .provenance import validate_evidence_contract
    sources = sorted(input_path.glob("*.json")) if input_path.is_dir() else [input_path]
    if not sources:
        raise ValueError("No evidence snapshots to archive")
    for source in sources:
        snapshot = EvidenceSnapshot.load_json(source)
        validate_evidence_contract(snapshot)
        report = audit_evidence_snapshot(snapshot)
        if not report["ok"]:
            raise ValueError(f"Invalid evidence {source.name}: {report['errors']}")
        destination = out_dir / source.name
        if source.resolve() != destination.resolve():
            shutil.copyfile(source, destination)
    print(f"Validated and archived {len(sources)} evidence snapshots to {out_dir}")
    return 0


def _cmd_audit_evidence(args: argparse.Namespace) -> int:
    """Audit all evidence snapshots in directory."""
    input_path = Path(args.input)
    if not input_path.exists():
        print(f"Error: input path {input_path} does not exist", file=sys.stderr)
        return 1

    files = list(input_path.glob("*.json")) if input_path.is_dir() else [input_path]
    print(f"Auditing {len(files)} evidence snapshot(s)...")

    total_errors = 0
    total_warnings = 0

    for p in files:
        with open(p, "r", encoding="utf-8") as f:
            data = json.load(f)
        snapshot = EvidenceSnapshot.from_dict(data)
        res = audit_evidence_snapshot(snapshot)
        if not res["ok"]:
            total_errors += len(res["errors"])
            print(f"FAIL: {p.name}")
            for err in res["errors"]:
                print(f"  ERROR: {err}")
        if res["warnings"]:
            total_warnings += len(res["warnings"])

    print(f"\nAudit complete: {len(files)} files checked, {total_errors} errors, {total_warnings} warnings.")
    return 0 if total_errors == 0 else 1


def _cmd_make_splits(args: argparse.Namespace) -> int:
    """Create grouped K-fold train/val/test splits."""
    evidence_dir = Path(args.evidence)
    output_path = Path(args.output)
    n_folds = int(args.n_folds)
    val_ratio = float(args.val_ratio)
    seed = int(args.seed)

    random.seed(seed)

    files = sorted(list(evidence_dir.glob("*.json")))
    if not files:
        print(f"Error: No evidence JSON files found in {evidence_dir}", file=sys.stderr)
        return 1

    if not args.groups:
        raise ValueError("An explicit compound/leakage group manifest is required; record-wise random splits are unsafe")
    # Group by verified leakage identities; missing entries cannot become new groups.
    groups: dict[str, list[str]] = {}
    if args.groups and Path(args.groups).exists():
        with open(args.groups, "r", encoding="utf-8") as f:
            manifest = json.load(f)
        for p in files:
            g = manifest.get(p.name, manifest.get(p.stem))
            if g is None:
                raise ValueError(f"Missing leakage group for {p.name}")
            groups.setdefault(g, []).append(str(p))
    else:
        # Default: group by file stem
        for p in files:
            groups.setdefault(p.stem, []).append(str(p))

    group_keys = sorted(list(groups.keys()))
    if n_folds < 2 or n_folds > len(group_keys) or not 0 < val_ratio < 1:
        raise ValueError("Invalid grouped split configuration")
    random.shuffle(group_keys)

    # Simple K-fold split
    folds = [[] for _ in range(n_folds)]
    fold_groups = [[] for _ in range(n_folds)]
    for i, g in enumerate(group_keys):
        folds[i % n_folds].extend(groups[g])
        fold_groups[i % n_folds].append(g)

    splits_data: dict[str, Any] = {
        "metadata": {
            "n_folds": n_folds,
            "seed": seed,
            "total_files": len(files),
            "total_groups": len(group_keys),
        },
        "folds": {},
    }

    for fold_idx in range(n_folds):
        test_files = folds[fold_idx]
        train_val_groups = [g for i, gs in enumerate(fold_groups) if i != fold_idx for g in gs]
        random.shuffle(train_val_groups)
        if len(train_val_groups) < 2:
            raise ValueError("Insufficient independent groups for disjoint train and validation")
        n_val = min(len(train_val_groups)-1, max(1, int(len(train_val_groups)*val_ratio)))
        val_files = [f for g in train_val_groups[:n_val] for f in groups[g]]
        train_files = [f for g in train_val_groups[n_val:] for f in groups[g]]

        splits_data["folds"][str(fold_idx)] = {
            "train": train_files,
            "val": val_files,
            "test": test_files,
        }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as f:
        json.dump(splits_data, f, indent=2)

    print(f"Created {n_folds} grouped folds in {output_path}")
    return 0


def _cmd_train(args: argparse.Namespace) -> int:
    """Train candidate relation reranker."""
    cfg_path = Path(args.config) if args.config else None
    if cfg_path and cfg_path.exists():
        cfg = RerankConfig.load_json(cfg_path)
    else:
        cfg = RerankConfig()

    seed = int(args.seed or cfg.training.seed)
    torch.manual_seed(seed)
    random.seed(seed)

    device_str = args.device or cfg.training.device
    if device_str == "cuda" and not torch.cuda.is_available():
        device_str = "cpu"
    device = torch.device(device_str)

    # Load splits
    split_path = Path(args.split)
    with open(split_path, "r", encoding="utf-8") as f:
        split_data = json.load(f)

    fold_key = str(args.fold)
    fold_info = split_data["folds"][fold_key]
    train_files = fold_info["train"]
    val_files = fold_info["val"]

    from .labels import ReferenceLabel
    reference = json.loads(Path(args.labels).read_text())
    labels = {}
    for uid, label in reference.items():
        if isinstance(label, dict):
            labels[uid] = ReferenceLabel(tuple(label["csa"]), tuple(label.get("chains", ())),
                                         label.get("resolution", "csa"), label.get("provenance", "external_reference"))
        else:
            labels[uid] = tuple(label)
    train_dataset = EvidenceDataset(train_files, labels=labels, budget=cfg.budget, require_semantics=True)
    val_dataset = EvidenceDataset(val_files, labels=labels, budget=cfg.budget, require_semantics=True)

    print(f"Starting training on fold {fold_key}: {len(train_dataset)} train, {len(val_dataset)} val spectra on {device}")

    if not cfg.candidate_vocabulary["class"]:
        snapshots = [train_dataset._get_snapshot(i) for i in range(len(train_dataset))]
        keys = [c.csa_key for snapshot in snapshots for c in snapshot.candidate_inventory]
        cfg.candidate_vocabulary = {name:sorted({k[j] for k in keys})
                                    for j,name in enumerate(("class","subclass","adduct"))}
    model = CandidateRelationReranker(cfg).to(device)
    # Fit baseline scale strictly on train_dataset (P99)
    train_scale = BaselineScaler.fit_from_dataset(train_dataset)
    model.late_fusion.set_baseline_scale(train_scale)
    cfg.pooling_fusion.baseline_scale = train_scale
    print(f"Fitted baseline scale on train set: {train_scale:.4f} (P99)")

    loss_fn = ListwiseRankingLoss(res_lambda=1e-3, temperature=cfg.training.temperature)
    optimizer = AdamW(model.parameters(), lr=cfg.training.lr, weight_decay=cfg.training.weight_decay)

    epochs = int(args.epochs or cfg.training.epochs)
    output_dir = Path(args.output_dir or "checkpoints/rerank")
    output_dir.mkdir(parents=True, exist_ok=True)

    best_mrr = -1.0
    for epoch in range(1, epochs + 1):
        model.train()
        pf = cfg.pooling_fusion
        model.set_temperature(pf.tau_start*(pf.tau_end/pf.tau_start)**((epoch-1)/max(epochs-1,1)))
        train_loader = torch.utils.data.DataLoader(
            train_dataset,
            batch_size=cfg.training.batch_size,
            shuffle=True,
            collate_fn=lambda items: collate_evidence_batch(items, budget=cfg.budget),
        )

        total_loss = 0.0
        n_batches = 0
        for batch in train_loader:
            optimizer.zero_grad()
            _, loss_res = compute_batch_loss(model, batch, loss_fn, device)
            if loss_res.num_valid_spectra + loss_res.num_molecular_spectra > 0:
                loss_res.loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), cfg.training.grad_clip_norm)
                optimizer.step()
                total_loss += loss_res.loss.item()
                n_batches += 1

        if not n_batches:
            raise ValueError("No reference-supervised updates; no successful training result can be reported")
        avg_loss = total_loss / n_batches

        # Validation
        val_summary, _ = evaluate_dataset(model, val_dataset, device, batch_size=cfg.training.batch_size)
        print(f"Epoch {epoch:02d}/{epochs:02d} | Train Loss: {avg_loss:.4f} | Val Top-1: {val_summary.rerank_top1:.2%} | Val MRR: {val_summary.rerank_mrr:.4f} (Baseline: {val_summary.baseline_mrr:.4f})")

        if val_summary.rerank_mrr > best_mrr:
            best_mrr = val_summary.rerank_mrr
            save_checkpoint(model, optimizer, cfg, epoch, best_mrr, output_dir / "best_checkpoint.pt")

    save_checkpoint(model, optimizer, cfg, epochs, best_mrr, output_dir / "last_checkpoint.pt")
    print(f"Training completed. Best checkpoint saved to {output_dir / 'best_checkpoint.pt'}")
    return 0


def _cmd_evaluate(args: argparse.Namespace) -> int:
    """Evaluate trained checkpoint."""
    device_str = args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    device = torch.device(device_str)

    ckpt_path = Path(args.checkpoint)
    model, cfg, epoch, best_metric = load_checkpoint(ckpt_path, device=device)
    model.eval()

    split_path = Path(args.split)
    with open(split_path, "r", encoding="utf-8") as f:
        split_data = json.load(f)

    fold_key = str(args.fold or 0)
    split_name = str(args.split_name or "val")
    if split_name == "test":
        raise ValueError("Use the frozen research test-opening protocol for final test evaluation")
    eval_files = split_data["folds"][fold_key][split_name]

    reference = json.loads(Path(args.labels).read_text())
    labels = {uid:tuple(label["csa"] if isinstance(label, dict) else label) for uid,label in reference.items()}
    dataset = EvidenceDataset(eval_files, labels=labels, budget=cfg.budget, require_semantics=True)
    print(f"Evaluating checkpoint {ckpt_path.name} (epoch {epoch}) on {split_name} ({len(dataset)} spectra)...")

    summary, acc = evaluate_dataset(model, dataset, device, batch_size=cfg.training.batch_size)
    print("\n" + summary.markdown_table())

    if args.output:
        out_p = Path(args.output)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        with open(out_p, "w", encoding="utf-8") as f:
            json.dump(summary.to_dict(), f, indent=2)
        print(f"\nSaved evaluation metrics to {out_p}")

    return 0


def _cmd_infer(args: argparse.Namespace) -> int:
    """Run inference and rerank candidates for a snapshot."""
    device_str = args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    device = torch.device(device_str)

    ckpt_path = Path(args.checkpoint)
    model, cfg, _, _ = load_checkpoint(ckpt_path, device=device)
    model.eval()

    input_path = Path(args.input)
    with open(input_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    snapshot = EvidenceSnapshot.from_dict(data)

    dataset = EvidenceDataset([snapshot], budget=cfg.budget)
    items = [dataset[0]]
    batch = collate_evidence_batch(items, budget=cfg.budget)

    with torch.no_grad():
        out, _ = compute_batch_loss(model, batch, ListwiseRankingLoss(), device)

    # Sort CSAs descending by rerank score s_H
    num_csas = len(out.csa_keys)
    csa_results = []
    for i in range(num_csas):
        csa_results.append({
            "csa_key": list(out.csa_keys[i]),
            "baseline_score": float(out.b_bar_H[i].item() * cfg.pooling_fusion.baseline_scale),
            "residual": float(out.r_H[i].item()),
            "fused_score": float(out.s_H[i].item()),
            "winning_candidate_uid": out.winning_cand_uid[i],
        })

    csa_results.sort(key=lambda x: (x["fused_score"], x["baseline_score"]), reverse=True)

    result_doc = {
        "spectrum_uid": snapshot.spectrum.spectrum_uid,
        "precursor_mz": snapshot.spectrum.precursor_mz,
        "polarity": snapshot.spectrum.polarity,
        "reranked_csa_order": csa_results,
    }

    if args.output:
        out_p = Path(args.output)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        with open(out_p, "w", encoding="utf-8") as f:
            json.dump(result_doc, f, indent=2)
        print(f"Reranking results written to {out_p}")
    else:
        print(json.dumps(result_doc, indent=2))

    return 0


def build_parser() -> argparse.ArgumentParser:
    """Construct CLI parser for all rerank subcommands."""
    parser = argparse.ArgumentParser(prog="rerank", description="Candidate Relation Reranker CLI")
    subparsers = parser.add_subparsers(dest="command", required=True)

    # doctor
    p_doc = subparsers.add_parser("doctor", help="Check runtime environment and library integrity")
    p_doc.add_argument("--library", default="library.xml", help="Path to library.xml")
    p_doc.set_defaults(func=_cmd_doctor)

    # smoke
    p_smoke = subparsers.add_parser("smoke", help="Run training smoke test")
    p_smoke.add_argument("--device", default=None, help="Device (cpu or cuda)")
    p_smoke.set_defaults(func=_cmd_smoke)

    # snapshot-baseline
    p_snap = subparsers.add_parser("snapshot-baseline", help="Export evidence snapshots from baseline")
    p_snap.add_argument("--input", default="synthetic", help="Input spectra or 'synthetic'")
    p_snap.add_argument("--output", required=True, help="Output evidence directory")
    p_snap.add_argument("--library", default="library.xml", help="Path to library.xml")
    p_snap.add_argument("--config", default=None, help="Config path")
    p_snap.set_defaults(func=_cmd_snapshot_baseline)

    # audit-evidence
    p_audit = subparsers.add_parser("audit-evidence", help="Audit evidence snapshot JSONs")
    p_audit.add_argument("--input", required=True, help="Evidence directory or file")
    p_audit.set_defaults(func=_cmd_audit_evidence)

    # make-splits
    p_split = subparsers.add_parser("make-splits", help="Create grouped K-fold splits")
    p_split.add_argument("--evidence", required=True, help="Directory containing evidence snapshots")
    p_split.add_argument("--output", required=True, help="Output splits JSON file")
    p_split.add_argument("--groups", required=True, help="Verified leakage-group manifest JSON")
    p_split.add_argument("--n-folds", type=int, default=5, help="Number of folds")
    p_split.add_argument("--val-ratio", type=float, default=0.15, help="Validation ratio within train")
    p_split.add_argument("--seed", type=int, default=42, help="Random seed")
    p_split.set_defaults(func=_cmd_make_splits)

    # train
    p_train = subparsers.add_parser("train", help="Train candidate relation reranker")
    p_train.add_argument("--config", default=None, help="Config JSON path")
    p_train.add_argument("--split", required=True, help="Splits JSON path")
    p_train.add_argument("--labels", required=True, help="External reference labels JSON")
    p_train.add_argument("--fold", type=int, default=0, help="Fold index")
    p_train.add_argument("--output-dir", default="checkpoints/rerank", help="Checkpoint output directory")
    p_train.add_argument("--epochs", type=int, default=None, help="Epochs")
    p_train.add_argument("--seed", type=int, default=None, help="Random seed")
    p_train.add_argument("--device", default=None, help="Device (cpu or cuda)")
    p_train.set_defaults(func=_cmd_train)

    # evaluate
    p_eval = subparsers.add_parser("evaluate", help="Evaluate checkpoint on a split")
    p_eval.add_argument("--checkpoint", required=True, help="Path to checkpoint .pt")
    p_eval.add_argument("--split", required=True, help="Splits JSON path")
    p_eval.add_argument("--labels", required=True, help="External reference labels JSON")
    p_eval.add_argument("--fold", type=int, default=0, help="Fold index")
    p_eval.add_argument("--split-name", default="val", help="Development split: train or val")
    p_eval.add_argument("--output", default=None, help="Output metrics JSON path")
    p_eval.add_argument("--device", default=None, help="Device (cpu or cuda)")
    p_eval.set_defaults(func=_cmd_evaluate)

    # infer
    p_infer = subparsers.add_parser("infer", help="Run reranking inference on an evidence snapshot")
    p_infer.add_argument("--checkpoint", required=True, help="Path to checkpoint .pt")
    p_infer.add_argument("--input", required=True, help="Path to input evidence snapshot JSON")
    p_infer.add_argument("--output", default=None, help="Path to output JSON")
    p_infer.add_argument("--device", default=None, help="Device (cpu or cuda)")
    p_infer.set_defaults(func=_cmd_infer)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
