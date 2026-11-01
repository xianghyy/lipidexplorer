"""DeepSeek Harness MCP server for the deterministic Lipidagent service.

The server owns no scientific implementation.  It exposes the same
``LipidService`` used by the CLI and REST facade over MCP stdio so that
DeepSeek Harness can provide the conversational Agent runtime around it.
"""
from __future__ import annotations

import json
import logging
import os
import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

try:
    from mcp.server.fastmcp.utilities.types import Image as MCPImage
except ModuleNotFoundError:  # pragma: no cover - only old MCP SDKs
    MCPImage = None

try:
    from mcp.server.fastmcp import FastMCP
except ModuleNotFoundError:
    try:
        from mcp.server.mcpserver import MCPServer as FastMCP
    except ModuleNotFoundError:
        try:
            from mcp.server import MCPServer as FastMCP
        except ModuleNotFoundError as exc:  # pragma: no cover - startup diagnostic
            raise SystemExit(
                "The MCP server requires the optional dependency; install with "
                "python -m pip install -e '.[agent]'"
            ) from exc

from ..claims.claim_gate import ClaimGate
from ..config import Settings
from ..errors import AgentError
from ..service import LipidService
from ..tools.get_rule_summary import get_rule_summary

logging.basicConfig(stream=sys.stderr, level=logging.INFO, format="[lipidagent] %(message)s")
logger = logging.getLogger(__name__)

mcp = FastMCP("lipidagent")
_service: LipidService | None = None
_settings: Settings | None = None


def _service_instance() -> LipidService:
    global _service, _settings
    if _service is None:
        _settings = Settings.from_env()
        _service = LipidService(_settings)
        logger.info("loaded library %s", _settings.library_path)
    return _service


def _failure(exc: Exception) -> dict[str, Any]:
    if isinstance(exc, AgentError):
        return exc.as_dict()
    logger.exception("MCP tool failed")
    return {
        "status": "failed",
        "error_code": "INTERNAL_ERROR",
        "message": str(exc),
        "retryable": False,
    }


def _json(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)



def _plot_tool_result(artifact: dict[str, Any]) -> list[Any]:
    """Return compact metadata plus an MCP image attachment."""
    summary = {
        "status": "completed",
        "run_id": artifact["run_id"],
        "plot_id": artifact["plot_id"],
        "plot_type": artifact["plot_type"],
        "media_type": artifact["media_type"],
        "sha256": artifact["sha256"],
        "bytes": artifact["bytes"],
        "data_ref": artifact["data_ref"],
        "metadata": artifact["metadata"],
        "candidate_ids": artifact.get("candidate_ids", []),
    }
    if MCPImage is None:
        return [_json({**summary, "image_path": artifact["path"]})]
    return [_json(summary), MCPImage(path=artifact["path"])]


def _identify_tool_result(result: dict[str, Any], artifact: dict[str, Any] | None) -> list[Any]:
    """Return the bounded identification plus its automatic overview image."""
    payload = dict(result)
    # Keep internal ranking state in the run files, but do not expose the
    # implementation labels to the conversational model. The bounded public
    # view already contains the candidates, margin and verifiable evidence.
    public_view = payload.get("identification_view")
    if isinstance(public_view, dict):
        public_view = deepcopy(public_view)
        public_view.pop("status", None)
        public_view.pop("ambiguity", None)
        payload["identification_view"] = public_view
    if artifact is not None:
        payload["plot"] = {
            "plot_id": artifact["plot_id"],
            "plot_type": artifact["plot_type"],
            "media_type": artifact["media_type"],
            "sha256": artifact["sha256"],
            "bytes": artifact["bytes"],
            "data_ref": artifact["data_ref"],
            "metadata": artifact["metadata"],
        }
    if MCPImage is None or artifact is None:
        return [_json(payload)]
    return [_json(payload), MCPImage(path=artifact["path"])]


@mcp.tool(name="lipid_validate_library")
def lipid_validate_library(library_path: str | None = None) -> dict[str, Any]:
    """Validate the configured lipid rule library and return its manifest."""
    try:
        service = _service_instance()
        requested = Path(library_path).resolve() if library_path else service.settings.library_path.resolve()
        if requested != service.settings.library_path.resolve():
            return {
                "status": "failed",
                "error_code": "LIBRARY_PATH_FORBIDDEN",
                "message": "Only the configured libraryadd.xml may be used by this Agent.",
                "retryable": False,
            }
        return {"status": "valid", **service.engine.validate()}
    except Exception as exc:
        return _failure(exc)


@mcp.tool(name="lipid_identify_ms2", structured_output=False)
def lipid_identify_ms2(
    request: dict[str, Any],
    session_id: str | None = None,
) -> Any:
    """Identify one MS2 record and return a bounded view plus an overview image.

    ``polarity`` and ``adduct`` are optional. Callers must omit them when the
    source did not provide them; the deterministic engine then enumerates the
    compatible rule-library paths. Common display adducts such as ``[M+H]+``
    are normalized at the service boundary. Full engine details remain in the
    persisted run and are loaded only by explicit detail/evidence requests.
    """
    try:
        service = _service_instance()
        result = service.identify_ms2(request, session_id=session_id)
        # The overview is part of a normal identification response. It is
        # generated from persisted input/evidence, so the model never has to
        # request a second tool call just to see the spectrum.
        try:
            artifact = service.plot_ms2(result["run_id"], plot_type="overview")
        except Exception as exc:  # identification remains usable if plotting fails
            logger.exception("automatic MS2 overview failed")
            result = dict(result)
            result["plot_error"] = str(exc)
            artifact = None
        return _identify_tool_result(result, artifact)
    except Exception as exc:
        return _failure(exc)


@mcp.tool(name="lipid_identify_batch")
def lipid_identify_batch(
    requests: list[dict[str, Any]],
    session_id: str | None = None,
) -> dict[str, Any]:
    """Identify a bounded list of independent MS2 records.

    The batch response contains one bounded IdentificationView per item. It
    does not attach all images; request a selected run's plot separately.
    """
    try:
        return _service_instance().identify_batch(requests, session_id=session_id)
    except Exception as exc:
        return _failure(exc)


@mcp.tool(name="lipid_get_run")
def lipid_get_run(run_id: str, detail: str = "summary") -> dict[str, Any]:
    """Read one run; full engine JSON requires ``detail=full`` explicitly."""
    try:
        if detail not in {"summary", "full"}:
            return {"status": "failed", "error_code": "INVALID_DETAIL", "message": "detail must be summary or full.", "retryable": False}
        service = _service_instance()
        view = service.get_view(run_id)
        manifest = service.get_manifest(run_id)
        if detail == "summary":
            return {
                "status": "completed",
                "run_id": run_id,
                "identification_view": view,
                "library": {key: manifest.get(key) for key in ("sha256", "rule_count", "adduct_count", "product_ion_count")},
                "result_ref": f"run://{run_id}/result",
                "evidence_ref": f"run://{run_id}/evidence",
            }
        return {
            "status": "completed",
            "run_id": run_id,
            "identification_view": view,
            "result": service.get_result(run_id),
            "normalized_request": service.get_normalized_request(run_id),
            "library_manifest": manifest,
            "claim_audit": service.get_claim_audit(run_id),
            "result_ref": f"run://{run_id}/result",
            "evidence_ref": f"run://{run_id}/evidence",
        }
    except Exception as exc:
        return _failure(exc)


@mcp.tool(name="lipid_get_run_manifest")
def lipid_get_run_manifest(run_id: str) -> dict[str, Any]:
    """Read the immutable library and engine manifest for one run."""
    try:
        return {"status": "completed", "run_id": run_id, "manifest": _service_instance().get_manifest(run_id)}
    except Exception as exc:
        return _failure(exc)


@mcp.tool(name="lipid_get_evidence")
def lipid_get_evidence(
    run_id: str,
    candidate_id: str | None = None,
    max_matches: int = 20,
    full: bool = False,
) -> dict[str, Any]:
    """Read candidate-specific evidence; full evidence is explicit and bounded."""
    try:
        max_allowed = 2000 if full else 100
        if max_matches < 1 or max_matches > max_allowed:
            return {
                "status": "failed",
                "error_code": "INVALID_LIMIT",
                "message": f"max_matches must be between 1 and {max_allowed}.",
                "retryable": False,
            }
        service = _service_instance()
        view = service.get_view(run_id)
        selected_id = candidate_id
        if not selected_id and view.get("candidates"):
            selected_id = view["candidates"][0].get("candidate_id")
        evidence = deepcopy(service.get_evidence(run_id))
        if not full or selected_id:
            evidence["candidates"] = [
                candidate for candidate in evidence.get("candidates", [])
                if not selected_id or candidate.get("candidate_id") == selected_id
            ]
            evidence["matches"] = [
                match for match in evidence.get("matches", [])
                if not selected_id or match.get("candidate_id") == selected_id
            ]
        matches = evidence.get("matches", [])
        evidence["matches_truncated"] = len(matches) > max_matches
        evidence["matches"] = matches[:max_matches]
        if selected_id and isinstance(evidence.get("score_components"), dict):
            evidence["score_components"] = {selected_id: evidence["score_components"].get(selected_id, {})}
        return {
            "status": "completed",
            "run_id": run_id,
            "candidate_id": selected_id,
            "evidence": evidence,
        }
    except Exception as exc:
        return _failure(exc)


@mcp.tool(name="lipid_compare_candidates")
def lipid_compare_candidates(run_id: str, candidate_ids: list[str]) -> dict[str, Any]:
    """Compare selected candidates using the deterministic engine result."""
    try:
        if not candidate_ids or len(candidate_ids) > 20:
            return {
                "status": "failed",
                "error_code": "INVALID_CANDIDATE_SELECTION",
                "message": "Provide between 1 and 20 candidate IDs.",
                "retryable": False,
            }
        return {"status": "completed", "run_id": run_id, **_service_instance().compare(run_id, candidate_ids)}
    except Exception as exc:
        return _failure(exc)


@mcp.tool(name="lipid_plot_ms2", structured_output=False)
def lipid_plot_ms2(
    run_id: str,
    plot_type: str = "overview",
    candidate_id: str | None = None,
    candidate_rank: int | None = None,
    candidate_ids: list[str] | None = None,
    format: str = "png",
    annotate_top_n: int = 10,
) -> Any:
    """Render a deterministic MS2 result plot and attach the image."""
    try:
        artifact = _service_instance().plot_ms2(
            run_id,
            plot_type=plot_type,
            candidate_id=candidate_id,
            candidate_rank=candidate_rank,
            candidate_ids=candidate_ids,
            output_format=format,
            annotate_top_n=annotate_top_n,
        )
        return _plot_tool_result(artifact)
    except Exception as exc:
        return _failure(exc)


@mcp.tool(name="lipid_list_plots")
def lipid_list_plots(run_id: str) -> dict[str, Any]:
    """List persisted plot artifacts for one run without loading image data."""
    try:
        return {"status": "completed", "run_id": run_id, **_service_instance().list_plots(run_id)}
    except Exception as exc:
        return _failure(exc)


@mcp.tool(name="lipid_audit_claim")
def lipid_audit_claim(run_id: str, claims: list[dict[str, Any]]) -> dict[str, Any]:
    """Check scientific claims against persisted evidence IDs."""
    try:
        service = _service_instance()
        evidence = service.get_evidence(run_id)
        checked = [claim.model_dump() for claim in ClaimGate().check(claims, evidence)]
        audit = {"status": "completed", "run_id": run_id, "claims": checked}
        service.store.write(run_id, "claim_audit.json", audit)
        return audit
    except Exception as exc:
        return _failure(exc)


@mcp.tool(name="lipid_get_rule_summary")
def lipid_get_rule_summary(class_key: str | None = None, max_rules: int = 50) -> dict[str, Any]:
    """Return rules for one requested lipid class, never the whole library by default."""
    try:
        if not class_key or not class_key.strip():
            return {
                "status": "failed",
                "error_code": "CLASS_KEY_REQUIRED",
                "message": "class_key is required; request a specific class instead of the full library.",
                "retryable": False,
            }
        if max_rules < 1 or max_rules > 100:
            return {"status": "failed", "error_code": "INVALID_LIMIT", "message": "max_rules must be between 1 and 100.", "retryable": False}
        rules = get_rule_summary(_service_instance().engine, class_key.strip())
        return {"status": "completed", "class_key": class_key.strip(), "rule_count": len(rules), "truncated": len(rules) > max_rules, "rules": rules[:max_rules]}
    except Exception as exc:
        return _failure(exc)


@mcp.resource("library://manifest")
def library_manifest() -> str:
    """Expose the configured rule-library manifest as a read-only resource."""
    try:
        return _json(_service_instance().engine.validate())
    except Exception as exc:
        return _json(_failure(exc))


@mcp.resource("run://{run_id}/result")
def run_result(run_id: str) -> str:
    """Expose one persisted identification result."""
    try:
        return _json(_service_instance().get_view(run_id))
    except Exception as exc:
        return _json(_failure(exc))


@mcp.resource("run://{run_id}/evidence")
def run_evidence(run_id: str) -> str:
    """Expose one persisted evidence snapshot."""
    try:
        service = _service_instance()
        view = service.get_view(run_id)
        candidate_id = (view.get("candidates") or [{}])[0].get("candidate_id")
        evidence = deepcopy(service.get_evidence(run_id))
        evidence["candidates"] = [c for c in evidence.get("candidates", []) if c.get("candidate_id") == candidate_id]
        evidence["matches"] = [m for m in evidence.get("matches", []) if m.get("candidate_id") == candidate_id][:20]
        if candidate_id and isinstance(evidence.get("score_components"), dict):
            evidence["score_components"] = {candidate_id: evidence["score_components"].get(candidate_id, {})}
        evidence["matches_truncated"] = len(evidence.get("matches", [])) >= 20
        return _json({"status": "completed", "run_id": run_id, "candidate_id": candidate_id, "evidence": evidence})
    except Exception as exc:
        return _json(_failure(exc))


@mcp.resource("run://{run_id}/plots")
def run_plots(run_id: str) -> str:
    """Expose the persisted plot manifest without loading image bytes."""
    try:
        return _json({"status": "completed", "run_id": run_id, **_service_instance().list_plots(run_id)})
    except Exception as exc:
        return _json(_failure(exc))


@mcp.resource("run://{run_id}/plots/{plot_name}")
def run_plot_data(run_id: str, plot_name: str) -> str:
    """Expose one machine-readable plot data file; images stay attachments."""
    try:
        if Path(plot_name).name != plot_name or not plot_name.endswith('.json'):
            return _json({"status": "failed", "error_code": "INVALID_PLOT_RESOURCE", "message": "Only plot JSON artifacts can be read as MCP resources."})
        path = _service_instance().store.run_dir(run_id) / 'plots' / plot_name
        if not path.is_file():
            return _json({"status": "failed", "error_code": "PLOT_NOT_FOUND", "message": plot_name})
        return path.read_text(encoding='utf-8')
    except Exception as exc:
        return _json(_failure(exc))


@mcp.resource("run://{run_id}/claim-audit")
def run_claim_audit(run_id: str) -> str:
    """Expose the latest claim audit for one persisted run."""
    try:
        return _json(_service_instance().get_claim_audit(run_id))
    except Exception as exc:
        return _json(_failure(exc))


def main() -> None:
    """Run the MCP server over stdin/stdout; diagnostics stay on stderr."""
    compact = os.environ.get("LIPIDAGENT_COMPACT_TOOLS", "0").lower() in {"1", "true", "yes"}
    if compact:
        # The Web/Headless Agent gets the result and candidate-evidence path.
        # Administrative and open-ended inspection tools remain available to
        # direct/debug MCP clients when compact mode is disabled.
        for name in (
            "lipid_validate_library",
            "lipid_get_run_manifest",
            "lipid_audit_claim",
            "lipid_get_rule_summary",
        ):
            mcp.remove_tool(name)
    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
