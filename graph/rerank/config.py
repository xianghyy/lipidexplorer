"""Configuration dataclasses for candidate relation reranker."""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any
import json


@dataclass
class SpectrumEncoderConfig:
    d_model: int = 128
    num_layers: int = 2
    num_heads: int = 4
    head_dim: int = 32
    ffn_dim: int = 384
    dropout: float = 0.10
    activation: str = "GELU"
    normalization: str = "pre_ln"
    positional_embedding: bool = False

    mass_n_pairs: int = 32
    mass_lambda_min: float = 0.001
    mass_lambda_max: float = 10000.0

    delta_n_pairs: int = 16
    delta_lambda_min: float = 0.001
    delta_lambda_max: float = 10000.0

    intensity_dim: int = 16
    polarity_dim: int = 8


@dataclass
class GNNConfig:
    node_dim: int = 128
    edge_dim: int = 32
    num_layers: int = 3
    num_heads: int = 4
    dropout: float = 0.10
    charge_dim: int = 8
    frag_chem_dim: int = 12
    chain_raw_dim: int = 10
    variant: str = "full"  # full, typed_pool, no_parent, no_chain, no_unexplained, no_chemistry

    # Parent edge Fourier encoding
    parent_diff_n_pairs: int = 16  # -> 32D
    parent_diff_lambda_min: float = 0.001
    parent_diff_lambda_max: float = 2000.0


def load_default_ontology_vocab() -> dict[str, list[str]]:
    vocab_p = Path(__file__).parent / "ontology_vocab.json"
    if vocab_p.exists():
        try:
            with open(vocab_p, "r", encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            pass
    return {"class": [], "subclass": [], "adduct": []}


@dataclass
class PoolingFusionConfig:
    pool_heads: int = 4
    pool_dropout: float = 0.10
    max_residual_bound: float = 0.5
    baseline_scale: float = 1.0

    # V3 Pooling & Fusion configurations
    train_pool_mode: str = "baseline_relative_logmeanexp"
    eval_pool_mode: str = "hardmax"      # "hardmax", "logmeanexp", "topk_mean"
    tau_start: float = 1.0
    tau_end: float = 0.02
    tau: float = 1.0                     # Active temperature
    topk_k: int = 3                      # for topk_mean mode
    fusion_mode: str = "candidate_level" # "candidate_level" or "legacy_csa_level"
    fusion_head: str = "residual"        # "residual" | "gated_mlp" | "neural_only"
    use_ontology_embedding: bool = False # Whether to inject discrete class/subclass/adduct embedding lookup
    zero_match_residual_zero: bool = True # Graceful fallback to baseline when 0 fragment matches (preserving precursor evidence)
    use_evidence_mlp: bool = True        # Explicit physical evidence completeness MLP gating


@dataclass
class BudgetConfig:
    max_csa_per_spectrum: int = 20
    max_chain_candidates_per_csa: int = 5
    peak_buckets: tuple[int, ...] = (128, 256, 512, 1024)
    max_encoder_peaks: int = 1024
    fragment_scope: str = "all_generated"

    def __init__(
        self,
        max_csa_per_spectrum: int = 20,
        max_chain_candidates_per_csa: int = 5,
        peak_buckets: tuple[int, ...] = (128, 256, 512, 1024),
        max_encoder_peaks: int = 1024,
        max_candidates_per_csa: int | None = None,
        fragment_scope: str = "all_generated",
    ) -> None:
        self.max_csa_per_spectrum = max_csa_per_spectrum
        if max_candidates_per_csa is not None:
            self.max_chain_candidates_per_csa = max_candidates_per_csa
        else:
            self.max_chain_candidates_per_csa = max_chain_candidates_per_csa
        self.peak_buckets = peak_buckets
        self.max_encoder_peaks = max_encoder_peaks
        if fragment_scope not in ("all_generated", "matched_only"):
            raise ValueError("Unsupported fragment scope")
        self.fragment_scope = fragment_scope

    @property
    def max_candidates_per_csa(self) -> int:
        return self.max_chain_candidates_per_csa

    @max_candidates_per_csa.setter
    def max_candidates_per_csa(self, val: int) -> None:
        self.max_chain_candidates_per_csa = val


@dataclass
class TrainConfig:
    lr: float = 1e-4
    weight_decay: float = 1e-4
    batch_size: int = 16
    epochs: int = 20
    temperature: float = 1.0
    grad_clip_norm: float = 5.0
    seed: int = 42
    device: str = "cuda"


@dataclass
class RerankConfig:
    architecture_version: str = "rerank_v4"
    candidate_vocabulary: dict[str, list[str]] = field(default_factory=load_default_ontology_vocab)
    budget: BudgetConfig = field(default_factory=BudgetConfig)
    spectrum_encoder: SpectrumEncoderConfig = field(default_factory=SpectrumEncoderConfig)
    gnn: GNNConfig = field(default_factory=GNNConfig)
    pooling_fusion: PoolingFusionConfig = field(default_factory=PoolingFusionConfig)
    training: TrainConfig = field(default_factory=TrainConfig)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> RerankConfig:
        cfg = cls()
        if "architecture_version" in data:
            cfg.architecture_version = str(data["architecture_version"])
        if "candidate_vocabulary" in data:
            cfg.candidate_vocabulary = {k:list(data["candidate_vocabulary"].get(k, [])) for k in ("class","subclass","adduct")}
        if "budget" in data:
            budget_dict = dict(data["budget"])
            if "max_candidates_per_csa" in budget_dict and "max_chain_candidates_per_csa" not in budget_dict:
                budget_dict["max_chain_candidates_per_csa"] = budget_dict.pop("max_candidates_per_csa")
            elif "max_candidates_per_csa" in budget_dict:
                budget_dict.pop("max_candidates_per_csa")
            if "peak_buckets" in budget_dict and isinstance(budget_dict["peak_buckets"], list):
                budget_dict["peak_buckets"] = tuple(budget_dict["peak_buckets"])
            cfg.budget = BudgetConfig(**budget_dict)
        if "spectrum_encoder" in data:
            cfg.spectrum_encoder = SpectrumEncoderConfig(**data["spectrum_encoder"])
        if "gnn" in data:
            cfg.gnn = GNNConfig(**data["gnn"])
        if "pooling_fusion" in data:
            cfg.pooling_fusion = PoolingFusionConfig(**data["pooling_fusion"])
        if "training" in data:
            cfg.training = TrainConfig(**data["training"])
        return cfg

    def save_json(self, path: Path | str) -> None:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(p.suffix + ".tmp")
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(self.to_dict(), f, indent=2)
            f.flush()
        tmp.replace(p)

    @classmethod
    def load_json(cls, path: Path | str) -> RerankConfig:
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
        return cls.from_dict(data)
