"""Domain MCP adapter to the one desktop-owned local scientific service."""
from __future__ import annotations

from functools import wraps
import json
from mcp.server.fastmcp import FastMCP, Context
from mcp.server.fastmcp.exceptions import ToolError
from mcp.types import TextContent
from ..analysis.client import ScienceClient
from .evidence_views import feature_view, comparison_view, evidence_profile_view, bounded_response

mcp = FastMCP("lipidexplorer")
client = ScienceClient()

def compact_tool(fn):
    """Register one compact MCP text block, preserving the direct dict API."""
    @wraps(fn)
    def transport(*args, **kwargs):
        value=fn(*args, **kwargs)
        return [TextContent(type='text',text=json.dumps(value,ensure_ascii=False,separators=(',',':'),allow_nan=False))]
    mcp.tool(structured_output=False)(transport)
    return fn

def call(method, **params):
    try: return client.call(method, **params)
    except Exception as exc: raise ToolError(str(exc)) from exc

@mcp.tool()
def lipid_identify_ms2(request: dict, project_id: str | None = None) -> dict:
    """Identify one exact precursor/MS2 JSON. Polarity/adduct optional. Automatic plot references; no image pixels sent to model."""
    result = call('identify_ms2', request=request, project_id=project_id)
    assets = (result.get('plot') or {}).get('assets', [])
    for a in assets: a['url'] = '/lipidexplorer/assets/' + a['asset_id']
    if assets: result['figure_markdown'] = '![MS2 匹配图](' + assets[0]['url'] + ')'
    return result

@mcp.tool()
def lipid_rule_catalog(library_sha256: str | None = None, class_key: str | None = None, offset: int = 0, limit: int = 30) -> dict:
    """Inspect library-derived scope/adduct support before choosing a method. Max 50 rule summaries; no fragment/structure payloads. Do not invent rule IDs or compatible adducts."""
    if not 1<=limit<=50 or offset<0: raise ToolError('limit 1–50 and nonnegative offset required')
    result=call('rule_catalog',library_sha256=library_sha256)
    rows=[{k:v for k,v in r.items() if k!='details'} for r in result['rules'] if class_key is None or r['class_key']==class_key]
    return {k:v for k,v in result.items() if k!='rules'}|{'rules':rows[offset:offset+limit],'total':len(rows),'next_offset':offset+limit if offset+limit<len(rows) else None}

@mcp.tool()
def lipid_rule_profiles() -> dict:
    """Read saved method revisions and the default profile from the same store used by the desktop."""
    return call('list_rule_profiles')

@mcp.tool()
def lipid_preview_rules(selection: dict, polarity: str | None = None, adduct: str | None = None, include_labeled: bool = False) -> dict:
    """Validate exact version-bound rule/adduct selection without submitting or computing. Return effective counts and up to 20 skip reasons."""
    result=call('preview_rule_selection',selection=selection,polarity=polarity,adduct=adduct,include_labeled=include_labeled)
    result['skipped_total']=len(result['skipped']);result['skipped']=result['skipped'][:20]
    return result

@mcp.tool()
def lipid_submit_analysis(request: dict) -> dict:
    """Submit a complete native-Python mzml_independent/mzml_alignment workflow using registered file_ids. Return jobs immediately; never poll in a loop."""
    return call('submit_analysis', request=request)

@mcp.tool()
def lipid_import_results(file_ids: list[str], project_id: str | None = None) -> dict:
    """Index registered LipidExplorer/legacy GZ files without recomputing spectra or contacting a model."""
    return call('import_results', file_ids=file_ids, project_id=project_id)

@mcp.tool()
def lipid_get_job(job_id: str) -> dict:
    """Read durable task stage, progress, failures and result references once when asked."""
    return call('get_job', job_id=job_id)

@mcp.tool()
def lipid_query_results(query: dict) -> dict:
    """Filter project features by status/class/RT/mz/fragment tag. Default 20, max100 rows. Exports use query_id for complete data."""
    return call('query_results', request=query)

@mcp.tool()
def lipid_get_feature(feature_id: str, project_id: str | None = None, spectrum_id: str | None = None, limit: int = 20, offset: int = 0, candidate_ids: list[str] | None = None, spectra_limit: int = 20, spectra_offset: int = 0, result_id: str | None = None, candidate_limit: int = 5, candidate_offset: int = 0) -> dict:
    """Read an exact saved spectrum. Explicit candidate_ids select up to five candidates at any rank; otherwise page candidates. Matches and assessments belong to that same candidate page. Full totals, next offsets and a 48 KiB response bound; no peak arrays."""
    if not 1<=candidate_limit<=5 or (candidate_ids and len(candidate_ids)>5): raise ToolError('select or page at most five candidates')
    return feature_view(call('get_feature', feature_id=feature_id, project_id=project_id, spectrum_id=spectrum_id, limit=limit, offset=offset,candidate_ids=candidate_ids,spectra_limit=spectra_limit,spectra_offset=spectra_offset,
        result_id=result_id,candidate_limit=candidate_limit,candidate_offset=candidate_offset,candidate_scope='selection'))

@mcp.tool()
def lipid_compare(result_id: str, candidate_ids: list[str], project_id: str | None = None, feature_id: str | None = None, spectrum_id: str | None = None, experimental_context: dict | None = None) -> dict:
    """Compare two to five candidates on one saved spectrum. Separate peaks shared by all, shared by some, and exclusive to one selected candidate. Full counts plus finite examples; exclusivity is relative to this selection, not chemical specificity."""
    if not 2<=len(candidate_ids)<=5: raise ToolError('compare two to five saved candidates')
    return comparison_view(call('compare_candidates', result_id=result_id, candidate_ids=candidate_ids,
        project_id=project_id,feature_id=feature_id,spectrum_id=spectrum_id,experimental_context=experimental_context),result_id)

@mcp.tool()
def lipid_plot(result_id: str, plot_type: str, feature_id: str | None = None, candidate_ids: list[str] | None = None, formats: list[str] | None = None, sample_ids: list[str] | None = None, spectrum_id: str | None = None) -> dict:
    """Generate MS2/EIC/quantification/project PNG/SVG/PDF from saved data. Return UI asset links; don't load pixels into the model."""
    result = call('build_plot', result_id=result_id, plot_type=plot_type, feature_id=feature_id, candidate_ids=candidate_ids,
        formats=formats or ['png'], sample_ids=sample_ids,spectrum_id=spectrum_id)
    spec = result.pop('plot_spec', {})
    result['plot_summary'] = {k: spec.get(k) for k in ('plot_type', 'title', 'feature_id', 'spectrum_id', 'candidate_ids', 'evidence_total')}
    for asset in result.get('assets', []): asset['url'] = '/lipidexplorer/assets/' + asset['asset_id']
    return result

@mcp.tool()
def lipid_export(project_id: str, formats: list[str] | None = None, query_id: str | None = None, result_id: str | None = None, plot_types: list[str] | None = None) -> dict:
    """Submit complete GZ/TSV/offline HTML/ZIP/figure export as background work. evidence_json/evidence_csv interpret all saved candidates for selected features; ZIP also includes complete materialized review profiles with explicit scope. Never return full arrays to chat."""
    return call('export_result', project_id=project_id, formats=formats, query_id=query_id, result_id=result_id, plot_types=plot_types)

@mcp.tool()
def lipid_control_job(job_id: str, action: str, corrected_method: dict | None = None) -> dict:
    """Cancel/resume/retry an analysis. An explicitly corrected method creates a new revision with original results preserved."""
    return call('control_job', job_id=job_id, action=action, supplied=corrected_method)

@mcp.tool()
def lipid_audit_review(result_id: str, claims: list[dict], claims_version: int = 1, project_id: str | None = None, feature_id: str | None = None, spectrum_id: str | None = None, experimental_context: dict | None = None) -> dict:
    """V1 validates legacy local role references. V2 requires exact scope and candidate_id/role/value/evidence_ids, checks concrete class/sum/chain values and evidence combinations. Acceptance is bounded structural support, not unique identification. Unknown conditions and unverified sn/double-bond methods cannot elevate claims."""
    return call('audit_review', result_id=result_id, claims=claims,claims_version=claims_version,
        project_id=project_id,feature_id=feature_id,spectrum_id=spectrum_id,experimental_context=experimental_context)

@compact_tool
def lipid_get_evidence_profile(project_id: str, result_id: str, feature_id: str, spectrum_id: str, candidate_ids: list[str], offset: int = 0, limit: int = 12, experimental_context: dict | None = None) -> dict:
    """Interpret exact version-bound rule products into physical-peak evidence rows. Select 1–5 saved candidates; same-peak aliases count once. Preserve retained/lost chains, direct/inferred evidence, applicability and original scores. Page 1–20 peaks; complete JSON/CSV exports stay local. Review-supplied experimental context is a declaration, not acquisition proof."""
    if not 1<=len(candidate_ids)<=5 or not 1<=limit<=20 or offset<0: raise ToolError('select 1–5 candidates and 1–20 peaks, with nonnegative offset')
    return evidence_profile_view(call('get_evidence_profile',project_id=project_id,result_id=result_id,
        feature_id=feature_id,spectrum_id=spectrum_id,candidate_ids=candidate_ids,experimental_context=experimental_context),offset,limit)

@mcp.tool()
def lipid_audit_pc_family(project_id: str, result_id: str, feature_id: str,
                         spectrum_id: str, mode: str = 'routed', candidate_ids: list[str] | None = None) -> dict:
    """Execute PC and applicable competitor tools, compare evidence and return a lossless audit order.

    Omitting candidate_ids audits the complete saved spectrum pool. Mode is
    routed or exhaustive. Does not call an LLM or modify the saved archive.
    """
    if mode not in ('routed','exhaustive'):
        raise ToolError('mode must be routed or exhaustive')
    return call('pc_family_audit',project_id=project_id,result_id=result_id,feature_id=feature_id,
                spectrum_id=spectrum_id,mode=mode,candidate_ids=candidate_ids)

@mcp.tool()
def lipid_review_pc_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                               spectrum_id: str, candidate_ids: list[str],
                               experimental_context: dict | None = None) -> dict:
    """Apply the PC family MS2 method (legacy diacyl tool name).

    This tool preserves the engine ranking, limits comparison to the selected
    saved candidates, and returns the supported structure level plus evidence
    boundaries. It does not perform new identification or use a language model.
    """
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('pc_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_pc_agent(project_id: str, result_id: str, feature_id: str,
                        spectrum_id: str, candidate_ids: list[str],
                        executed_actions: list[str] | None = None,
                        step: int = 0,
                        experimental_context: dict | None = None,
                        verify_native: bool = False) -> dict:
    """Plan the next bounded PC investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('pc_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_pc_native(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved PC candidate through the native XML scorer."""
    return call('pc_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_pe_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                               spectrum_id: str, candidate_ids: list[str],
                               experimental_context: dict | None = None) -> dict:
    """Apply the deterministic PE diacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('pe_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_pe_agent(project_id: str, result_id: str, feature_id: str,
                        spectrum_id: str, candidate_ids: list[str],
                        executed_actions: list[str] | None = None,
                        step: int = 0,
                        experimental_context: dict | None = None,
                        verify_native: bool = False) -> dict:
    """Plan the next bounded PE investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('pe_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_pe_native(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved PE candidate through the native XML scorer."""
    return call('pe_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_ps_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                               spectrum_id: str, candidate_ids: list[str],
                               experimental_context: dict | None = None) -> dict:
    """Apply the deterministic PS diacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('ps_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_ps_agent(project_id: str, result_id: str, feature_id: str,
                        spectrum_id: str, candidate_ids: list[str],
                        executed_actions: list[str] | None = None,
                        step: int = 0,
                        experimental_context: dict | None = None,
                        verify_native: bool = False) -> dict:
    """Plan the next bounded PS investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('ps_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_ps_native(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved PS candidate through the native XML scorer."""
    return call('ps_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_pi_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                               spectrum_id: str, candidate_ids: list[str],
                               experimental_context: dict | None = None) -> dict:
    """Apply the deterministic PI diacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('pi_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_pi_agent(project_id: str, result_id: str, feature_id: str,
                        spectrum_id: str, candidate_ids: list[str],
                        executed_actions: list[str] | None = None,
                        step: int = 0,
                        experimental_context: dict | None = None,
                        verify_native: bool = False) -> dict:
    """Plan the next bounded PI investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('pi_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_pi_native(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved PI candidate through the native XML scorer."""
    return call('pi_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_pg_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                               spectrum_id: str, candidate_ids: list[str],
                               experimental_context: dict | None = None) -> dict:
    """Apply the deterministic PG diacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('pg_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_pg_agent(project_id: str, result_id: str, feature_id: str,
                        spectrum_id: str, candidate_ids: list[str],
                        executed_actions: list[str] | None = None,
                        step: int = 0,
                        experimental_context: dict | None = None,
                        verify_native: bool = False) -> dict:
    """Plan the next bounded PG investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('pg_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_pg_native(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved PG candidate through the native XML scorer."""
    return call('pg_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_pa_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                               spectrum_id: str, candidate_ids: list[str],
                               experimental_context: dict | None = None) -> dict:
    """Apply the deterministic PA diacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('pa_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_pa_agent(project_id: str, result_id: str, feature_id: str,
                        spectrum_id: str, candidate_ids: list[str],
                        executed_actions: list[str] | None = None,
                        step: int = 0,
                        experimental_context: dict | None = None,
                        verify_native: bool = False) -> dict:
    """Plan the next bounded PA investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('pa_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_pa_native(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved PA candidate through the native XML scorer."""
    return call('pa_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_dg_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                              spectrum_id: str, candidate_ids: list[str],
                              experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DG diacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('dg_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dg_agent(project_id: str, result_id: str, feature_id: str,
                        spectrum_id: str, candidate_ids: list[str],
                        executed_actions: list[str] | None = None,
                        step: int = 0,
                        experimental_context: dict | None = None,
                        verify_native: bool = False) -> dict:
    """Plan the next bounded DG investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('dg_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dg_native(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DG candidate through the native XML scorer."""
    return call('dg_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_mg_monoacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                spectrum_id: str, candidate_ids: list[str],
                                experimental_context: dict | None = None) -> dict:
    """Apply the deterministic MG monoacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('mg_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_mg_agent(project_id: str, result_id: str, feature_id: str,
                        spectrum_id: str, candidate_ids: list[str],
                        executed_actions: list[str] | None = None,
                        step: int = 0,
                        experimental_context: dict | None = None,
                        verify_native: bool = False) -> dict:
    """Plan the next bounded MG investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('mg_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_mg_native(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved MG candidate through the native XML scorer."""
    return call('mg_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_mgdg_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic MGDG diacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('mgdg_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_mgdg_agent(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_ids: list[str],
                          executed_actions: list[str] | None = None,
                          step: int = 0,
                          experimental_context: dict | None = None,
                          verify_native: bool = False) -> dict:
    """Plan the next bounded MGDG investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('mgdg_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_mgdg_native(project_id: str, result_id: str, feature_id: str,
                            spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved MGDG candidate through the native XML scorer."""
    return call('mgdg_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_dgdg_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DGDG diacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('dgdg_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dgdg_agent(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_ids: list[str],
                          executed_actions: list[str] | None = None,
                          step: int = 0,
                          experimental_context: dict | None = None,
                          verify_native: bool = False) -> dict:
    """Plan the next bounded DGDG investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('dgdg_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dgdg_native(project_id: str, result_id: str, feature_id: str,
                            spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DGDG candidate through the native XML scorer."""
    return call('dgdg_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_sqdg_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic SQDG diacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('sqdg_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_sqdg_agent(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_ids: list[str],
                          executed_actions: list[str] | None = None,
                          step: int = 0,
                          experimental_context: dict | None = None,
                          verify_native: bool = False) -> dict:
    """Plan the next bounded SQDG investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('sqdg_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_sqdg_native(project_id: str, result_id: str, feature_id: str,
                            spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved SQDG candidate through the native XML scorer."""
    return call('sqdg_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_sl_alkyl_acyl_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic SL alkyl_acyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('sl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_sl_agent(project_id: str, result_id: str, feature_id: str,
                        spectrum_id: str, candidate_ids: list[str],
                        executed_actions: list[str] | None = None,
                        step: int = 0,
                        experimental_context: dict | None = None,
                        verify_native: bool = False) -> dict:
    """Plan the next bounded SL investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('sl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_sl_native(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved SL candidate through the native XML scorer."""
    return call('sl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_mgmg_monoacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_ids: list[str],
                                   experimental_context: dict | None = None) -> dict:
    """Apply the deterministic MGMG monoacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('mgmg_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_mgmg_agent(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_ids: list[str],
                          executed_actions: list[str] | None = None,
                          step: int = 0,
                          experimental_context: dict | None = None,
                          verify_native: bool = False) -> dict:
    """Plan the next bounded MGMG investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('mgmg_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_mgmg_native(project_id: str, result_id: str, feature_id: str,
                            spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved MGMG candidate through the native XML scorer."""
    return call('mgmg_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_dgmg_monoacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_ids: list[str],
                                   experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DGMG monoacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('dgmg_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dgmg_agent(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_ids: list[str],
                          executed_actions: list[str] | None = None,
                          step: int = 0,
                          experimental_context: dict | None = None,
                          verify_native: bool = False) -> dict:
    """Plan the next bounded DGMG investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('dgmg_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dgmg_native(project_id: str, result_id: str, feature_id: str,
                            spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DGMG candidate through the native XML scorer."""
    return call('dgmg_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_sqmg_monoacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_ids: list[str],
                                   experimental_context: dict | None = None) -> dict:
    """Apply the deterministic SQMG monoacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('sqmg_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_sqmg_agent(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_ids: list[str],
                          executed_actions: list[str] | None = None,
                          step: int = 0,
                          experimental_context: dict | None = None,
                          verify_native: bool = False) -> dict:
    """Plan the next bounded SQMG investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('sqmg_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_sqmg_native(project_id: str, result_id: str, feature_id: str,
                            spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved SQMG candidate through the native XML scorer."""
    return call('sqmg_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_dg_alkyl_acyl_ms2(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_ids: list[str],
                                   experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DG alkyl-acyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('dg_alkyl_acyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dg_alkyl_acyl_agent(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  executed_actions: list[str] | None = None,
                                  step: int = 0,
                                  experimental_context: dict | None = None,
                                  verify_native: bool = False) -> dict:
    """Plan the next bounded DG alkyl-acyl investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('dg_alkyl_acyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dg_alkyl_acyl_native(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DG alkyl-acyl candidate through the native XML scorer."""
    return call('dg_alkyl_acyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_dg_alkenyl_acyl_ms2(project_id: str, result_id: str, feature_id: str,
                                     spectrum_id: str, candidate_ids: list[str],
                                     experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DG alkenyl-acyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('dg_alkenyl_acyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dg_alkenyl_acyl_agent(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_ids: list[str],
                                    executed_actions: list[str] | None = None,
                                    step: int = 0,
                                    experimental_context: dict | None = None,
                                    verify_native: bool = False) -> dict:
    """Plan the next bounded DG alkenyl-acyl investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('dg_alkenyl_acyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dg_alkenyl_acyl_native(project_id: str, result_id: str, feature_id: str,
                                      spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DG alkenyl-acyl candidate through the native XML scorer."""
    return call('dg_alkenyl_acyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_tg_alkyl_acyl_ms2(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_ids: list[str],
                                   experimental_context: dict | None = None) -> dict:
    """Apply the deterministic TG alkyl-acyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('tg_alkyl_acyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_tg_alkyl_acyl_agent(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  executed_actions: list[str] | None = None,
                                  step: int = 0,
                                  experimental_context: dict | None = None,
                                  verify_native: bool = False) -> dict:
    """Plan the next bounded TG alkyl-acyl investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('tg_alkyl_acyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_tg_alkyl_acyl_native(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved TG alkyl-acyl candidate through the native XML scorer."""
    return call('tg_alkyl_acyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_tg_alkenyl_acyl_ms2(project_id: str, result_id: str, feature_id: str,
                                     spectrum_id: str, candidate_ids: list[str],
                                     experimental_context: dict | None = None) -> dict:
    """Apply the deterministic TG alkenyl-acyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('tg_alkenyl_acyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_tg_alkenyl_acyl_agent(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_ids: list[str],
                                    executed_actions: list[str] | None = None,
                                    step: int = 0,
                                    experimental_context: dict | None = None,
                                    verify_native: bool = False) -> dict:
    """Plan the next bounded TG alkenyl-acyl investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('tg_alkenyl_acyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_tg_alkenyl_acyl_native(project_id: str, result_id: str, feature_id: str,
                                      spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved TG alkenyl-acyl candidate through the native XML scorer."""
    return call('tg_alkenyl_acyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_tg_aldehyde_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic TG aldehyde (TG(CHO)) ordinary-MS2 method to saved candidates."""
    return call('tg_aldehyde_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_tg_aldehyde_agent(project_id: str, result_id: str, feature_id: str,
                                spectrum_id: str, candidate_ids: list[str],
                                executed_actions: list[str] | None = None,
                                step: int = 0, experimental_context: dict | None = None,
                                verify_native: bool = False) -> dict:
    """Plan review actions for TG aldehyde (TG(CHO)) candidates."""
    return call('tg_aldehyde_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_tg_aldehyde_native(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved TG aldehyde candidate through the native XML scorer."""
    return call('tg_aldehyde_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_tg_carboxylic_ms2(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_ids: list[str],
                                   experimental_context: dict | None = None) -> dict:
    """Apply the deterministic TG carboxylic (TG(COOH)) ordinary-MS2 method to saved candidates."""
    return call('tg_carboxylic_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_tg_carboxylic_agent(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  executed_actions: list[str] | None = None,
                                  step: int = 0, experimental_context: dict | None = None,
                                  verify_native: bool = False) -> dict:
    """Plan review actions for TG carboxylic (TG(COOH)) candidates."""
    return call('tg_carboxylic_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_tg_carboxylic_native(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved TG carboxylic candidate through the native XML scorer."""
    return call('tg_carboxylic_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_dgts_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DGTS diacyl ordinary-MS2 method to saved candidates."""
    return call('dgts_diacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dgts_diacyl_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for DGTS diacyl candidates."""
    return call('dgts_diacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dgts_diacyl_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DGTS diacyl candidate through the native XML scorer."""
    return call('dgts_diacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_dgta_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DGTA diacyl ordinary-MS2 method to saved candidates."""
    return call('dgta_diacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dgta_diacyl_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for DGTA diacyl candidates."""
    return call('dgta_diacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dgta_diacyl_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DGTA diacyl candidate through the native XML scorer."""
    return call('dgta_diacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_dg_d5_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DG[D5] diacyl ordinary-MS2 method to saved candidates."""
    return call('dg_d5_diacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dg_d5_diacyl_agent(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  executed_actions: list[str] | None = None,
                                  step: int = 0, experimental_context: dict | None = None,
                                  verify_native: bool = False) -> dict:
    """Plan review actions for DG[D5] diacyl candidates."""
    return call('dg_d5_diacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dg_d5_diacyl_native(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DG[D5] diacyl candidate through the native XML scorer."""
    return call('dg_d5_diacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_tg_d5_triacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  experimental_context: dict | None = None) -> dict:
    """Apply the deterministic TG[D5] triacyl ordinary-MS2 method to saved candidates."""
    return call('tg_d5_triacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_tg_d5_triacyl_agent(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  executed_actions: list[str] | None = None,
                                  step: int = 0, experimental_context: dict | None = None,
                                  verify_native: bool = False) -> dict:
    """Plan review actions for TG[D5] triacyl candidates."""
    return call('tg_d5_triacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_tg_d5_triacyl_native(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved TG[D5] triacyl candidate through the native XML scorer."""
    return call('tg_d5_triacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_dgga_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DGGA diacyl ordinary-MS2 method to saved candidates."""
    return call('dgga_diacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dgga_diacyl_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for DGGA diacyl candidates."""
    return call('dgga_diacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dgga_diacyl_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DGGA diacyl candidate through the native XML scorer."""
    return call('dgga_diacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_adgga_triacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  experimental_context: dict | None = None) -> dict:
    """Apply the deterministic ADGGA triacyl ordinary-MS2 method to saved candidates."""
    return call('adgga_triacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_adgga_triacyl_agent(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  executed_actions: list[str] | None = None,
                                  step: int = 0, experimental_context: dict | None = None,
                                  verify_native: bool = False) -> dict:
    """Plan review actions for ADGGA triacyl candidates."""
    return call('adgga_triacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_adgga_triacyl_native(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved ADGGA triacyl candidate through the native XML scorer."""
    return call('adgga_triacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_smgdg_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  experimental_context: dict | None = None) -> dict:
    """Apply the deterministic SMGDG diacyl ordinary-MS2 method to saved candidates."""
    return call('smgdg_diacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_smgdg_diacyl_agent(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  executed_actions: list[str] | None = None,
                                  step: int = 0, experimental_context: dict | None = None,
                                  verify_native: bool = False) -> dict:
    """Plan review actions for SMGDG diacyl candidates."""
    return call('smgdg_diacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_smgdg_diacyl_native(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved SMGDG diacyl candidate through the native XML scorer."""
    return call('smgdg_diacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_smgdg_ether_ms2(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  experimental_context: dict | None = None) -> dict:
    """Apply the deterministic EtherSMGDG ordinary-MS2 method to saved candidates."""
    return call('smgdg_ether_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_smgdg_ether_agent(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  executed_actions: list[str] | None = None,
                                  step: int = 0, experimental_context: dict | None = None,
                                  verify_native: bool = False) -> dict:
    """Plan review actions for EtherSMGDG candidates."""
    return call('smgdg_ether_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_smgdg_ether_native(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved EtherSMGDG candidate through the native XML scorer."""
    return call('smgdg_ether_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_mgdg_ether_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic EtherMGDG ordinary-MS2 method to saved candidates."""
    return call('mgdg_ether_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_mgdg_ether_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for EtherMGDG candidates."""
    return call('mgdg_ether_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_mgdg_ether_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved EtherMGDG candidate through the native XML scorer."""
    return call('mgdg_ether_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_dgdg_ether_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic EtherDGDG ordinary-MS2 method to saved candidates."""
    return call('dgdg_ether_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dgdg_ether_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for EtherDGDG candidates."""
    return call('dgdg_ether_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dgdg_ether_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved EtherDGDG candidate through the native XML scorer."""
    return call('dgdg_ether_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_ldgts_monoacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_ids: list[str],
                                    experimental_context: dict | None = None) -> dict:
    """Apply the deterministic LDGTS monoacyl ordinary-MS2 method to saved candidates."""
    return call('ldgts_monoacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_ldgts_monoacyl_agent(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_ids: list[str],
                                    executed_actions: list[str] | None = None,
                                    step: int = 0, experimental_context: dict | None = None,
                                    verify_native: bool = False) -> dict:
    """Plan review actions for LDGTS candidates."""
    return call('ldgts_monoacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_ldgts_monoacyl_native(project_id: str, result_id: str, feature_id: str,
                                      spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved LDGTS candidate through the native XML scorer."""
    return call('ldgts_monoacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_dgcc_diacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DGCC diacyl ordinary-MS2 method to saved candidates."""
    return call('dgcc_diacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dgcc_diacyl_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for DGCC diacyl candidates."""
    return call('dgcc_diacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dgcc_diacyl_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DGCC candidate through the native XML scorer."""
    return call('dgcc_diacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_ldgcc_monoacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_ids: list[str],
                                    experimental_context: dict | None = None) -> dict:
    """Apply the deterministic LDGCC monoacyl ordinary-MS2 method to saved candidates."""
    return call('ldgcc_monoacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_ldgcc_monoacyl_agent(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_ids: list[str],
                                    executed_actions: list[str] | None = None,
                                    step: int = 0, experimental_context: dict | None = None,
                                    verify_native: bool = False) -> dict:
    """Plan review actions for LDGCC monoacyl candidates."""
    return call('ldgcc_monoacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_ldgcc_monoacyl_native(project_id: str, result_id: str, feature_id: str,
                                      spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved LDGCC candidate through the native XML scorer."""
    return call('ldgcc_monoacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_ldgta_monoacyl_ms2(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_ids: list[str],
                                    experimental_context: dict | None = None) -> dict:
    """Apply the deterministic LDGTA monoacyl ordinary-MS2 method to saved candidates."""
    return call('ldgta_monoacyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_ldgta_monoacyl_agent(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_ids: list[str],
                                    executed_actions: list[str] | None = None,
                                    step: int = 0, experimental_context: dict | None = None,
                                    verify_native: bool = False) -> dict:
    """Plan review actions for LDGTA monoacyl candidates."""
    return call('ldgta_monoacyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_ldgta_monoacyl_native(project_id: str, result_id: str, feature_id: str,
                                      spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved LDGTA candidate through the native XML scorer."""
    return call('ldgta_monoacyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_mg_monoalkyl_ms2(project_id: str, result_id: str, feature_id: str,
                                  spectrum_id: str, candidate_ids: list[str],
                                  experimental_context: dict | None = None) -> dict:
    """Apply the deterministic MG monoalkyl (MG(O-)) ordinary-MS2 method to saved candidates."""
    return call('mg_monoalkyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_mg_monoalkyl_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for MG monoalkyl (MG(O-)) candidates."""
    return call('mg_monoalkyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_mg_monoalkyl_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved MG monoalkyl candidate through the native XML scorer."""
    return call('mg_monoalkyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


@mcp.tool()
def lipid_review_mg_monoalkenyl_ms2(project_id: str, result_id: str, feature_id: str,
                                    spectrum_id: str, candidate_ids: list[str],
                                    experimental_context: dict | None = None) -> dict:
    """Apply the deterministic MG monoalkenyl (MG(P-)) ordinary-MS2 method to saved candidates."""
    return call('mg_monoalkenyl_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_mg_monoalkenyl_agent(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_ids: list[str],
                                   executed_actions: list[str] | None = None,
                                   step: int = 0, experimental_context: dict | None = None,
                                   verify_native: bool = False) -> dict:
    """Plan review actions for MG monoalkenyl (MG(P-)) candidates."""
    return call('mg_monoalkenyl_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_mg_monoalkenyl_native(project_id: str, result_id: str, feature_id: str,
                                     spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved MG monoalkenyl candidate through the native XML scorer."""
    return call('mg_monoalkenyl_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_mg_dlabeled_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic MG Dlabeled FA ordinary-MS2 method to saved candidates."""
    return call('mg_dlabeled_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_mg_dlabeled_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for MG Dlabeled FA candidates."""
    return call('mg_dlabeled_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_mg_dlabeled_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved MG Dlabeled candidate through the native XML scorer."""
    return call('mg_dlabeled_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_dg_dlabeled_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DG Dlabeled FA ordinary-MS2 method to saved candidates."""
    return call('dg_dlabeled_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dg_dlabeled_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for DG Dlabeled FA candidates."""
    return call('dg_dlabeled_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dg_dlabeled_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DG Dlabeled candidate through the native XML scorer."""
    return call('dg_dlabeled_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_tg_dlabeled_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic TG Dlabeled FA ordinary-MS2 method to saved candidates."""
    return call('tg_dlabeled_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_tg_dlabeled_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for TG Dlabeled FA candidates."""
    return call('tg_dlabeled_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_tg_dlabeled_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved TG Dlabeled candidate through the native XML scorer."""
    return call('tg_dlabeled_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_dg_ether_ms2(project_id: str, result_id: str, feature_id: str,
                              spectrum_id: str, candidate_ids: list[str],
                              experimental_context: dict | None = None) -> dict:
    """Apply the deterministic DG EtherDG ordinary-MS2 method to saved candidates."""
    return call('dg_ether_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_dg_ether_agent(project_id: str, result_id: str, feature_id: str,
                              spectrum_id: str, candidate_ids: list[str],
                              executed_actions: list[str] | None = None,
                              step: int = 0, experimental_context: dict | None = None,
                              verify_native: bool = False) -> dict:
    """Plan review actions for DG EtherDG candidates."""
    return call('dg_ether_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_dg_ether_native(project_id: str, result_id: str, feature_id: str,
                                spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved DG EtherDG candidate through the native XML scorer."""
    return call('dg_ether_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_tg_ether_ms2(project_id: str, result_id: str, feature_id: str,
                              spectrum_id: str, candidate_ids: list[str],
                              experimental_context: dict | None = None) -> dict:
    """Apply the deterministic TG EtherTG ordinary-MS2 method to saved candidates."""
    return call('tg_ether_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_tg_ether_agent(project_id: str, result_id: str, feature_id: str,
                              spectrum_id: str, candidate_ids: list[str],
                              executed_actions: list[str] | None = None,
                              step: int = 0, experimental_context: dict | None = None,
                              verify_native: bool = False) -> dict:
    """Plan review actions for TG EtherTG candidates."""
    return call('tg_ether_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_tg_ether_native(project_id: str, result_id: str, feature_id: str,
                                spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved TG EtherTG candidate through the native XML scorer."""
    return call('tg_ether_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@mcp.tool()
def lipid_review_oxtg_oxidized_ms2(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_ids: list[str],
                                   experimental_context: dict | None = None) -> dict:
    """Apply the deterministic OxTG oxidized ordinary-MS2 method to saved candidates."""
    return call('oxtg_oxidized_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_oxtg_oxidized_agent(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_ids: list[str],
                                   executed_actions: list[str] | None = None,
                                   step: int = 0, experimental_context: dict | None = None,
                                   verify_native: bool = False) -> dict:
    """Plan review actions for OxTG oxidized candidates."""
    return call('oxtg_oxidized_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_oxtg_oxidized_native(project_id: str, result_id: str, feature_id: str,
                                     spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved OxTG oxidized candidate through the native XML scorer."""
    return call('oxtg_oxidized_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)







@mcp.tool()
def lipid_review_tg_estolide_ms2(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 experimental_context: dict | None = None) -> dict:
    """Apply the deterministic TG estolide ordinary-MS2 method to saved candidates."""
    return call('tg_estolide_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_tg_estolide_agent(project_id: str, result_id: str, feature_id: str,
                                 spectrum_id: str, candidate_ids: list[str],
                                 executed_actions: list[str] | None = None,
                                 step: int = 0, experimental_context: dict | None = None,
                                 verify_native: bool = False) -> dict:
    """Plan review actions for TG estolide candidates."""
    return call('tg_estolide_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_tg_estolide_native(project_id: str, result_id: str, feature_id: str,
                                   spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved TG estolide candidate through the native XML scorer."""
    return call('tg_estolide_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)


def lipid_review_tg_triacyl_ms2(project_id: str, result_id: str, feature_id: str,
                               spectrum_id: str, candidate_ids: list[str],
                               experimental_context: dict | None = None) -> dict:
    """Apply the deterministic TG triacyl ordinary-MS2 method to saved candidates."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('tg_method_review', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, experimental_context=experimental_context)

@mcp.tool()
def lipid_plan_tg_agent(project_id: str, result_id: str, feature_id: str,
                        spectrum_id: str, candidate_ids: list[str],
                        executed_actions: list[str] | None = None,
                        step: int = 0,
                        experimental_context: dict | None = None,
                        verify_native: bool = False) -> dict:
    """Plan the next bounded TG investigation action from saved evidence."""
    if not 1 <= len(candidate_ids) <= 20:
        raise ToolError('select 1–20 candidates')
    return call('tg_agent_plan', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_ids=candidate_ids, executed_actions=executed_actions or [],
                step=step, experimental_context=experimental_context,
                verify_native=verify_native)

@mcp.tool()
def lipid_check_tg_native(project_id: str, result_id: str, feature_id: str,
                          spectrum_id: str, candidate_id: str) -> dict:
    """Replay the exact saved TG candidate through the native XML scorer."""
    return call('tg_native_check', project_id=project_id, result_id=result_id,
                feature_id=feature_id, spectrum_id=spectrum_id,
                candidate_id=candidate_id)

@compact_tool
def lipid_inspect_mixture(project_id: str, result_id: str, feature_id: str, spectrum_id: str, candidate_ids: list[str] | None = None) -> dict:
    """Read source-hash-bound mzML scan/isolation/CE/MS1 context for a selected result. A phosphocholine 184 signal is shared evidence; it proves neither PC nor mixture. Distinguish coexistence, co-isolation opportunity and unconfirmed fragment origin. Never remove peaks or alter scores."""
    if candidate_ids is not None and not 1<=len(candidate_ids)<=5: raise ToolError('select at most five candidates')
    return bounded_response(call('inspect_mixture',project_id=project_id,result_id=result_id,feature_id=feature_id,
        spectrum_id=spectrum_id,candidate_ids=candidate_ids),{'tool':'lipid_inspect_mixture','project_id':project_id,
            'result_id':result_id,'feature_id':feature_id,'spectrum_id':spectrum_id})

@mcp.tool()
def lipid_deconvolve_spectrum(project_id: str, result_id: str, feature_id: str, spectrum_id: str, options: dict | None = None) -> dict:
    """Only on an explicit request, schedule component extraction using repeated raw scans and the existing chromatogram model. Preserve original and derived spectra separately. Unsupported inputs and raw fallback are completed assessments; a derived component does not confirm mixture resolution or chemical fragment origin. Return job immediately; do not poll in a loop."""
    return call('submit_deconvolution',project_id=project_id,result_id=result_id,feature_id=feature_id,spectrum_id=spectrum_id,options=options)

@mcp.tool()
def lipid_get_selection(session_id: str) -> dict:
    """Get the desktop-bound result selection or registered file analysis draft. Draft files expose identities, names and methods, not paths or raw arrays."""
    return call('get_selection', session_id=session_id)

@mcp.tool()
def lipid_submit_current_analysis(session_id: str, corrected_method: dict | None = None) -> dict:
    """On an explicit request, submit the exact desktop-bound file workflow. Preserve selected file order, samples and mode. Optional partial method changes must reflect explicit user instructions."""
    return call('submit_current_analysis',session_id=session_id,corrected_method=corrected_method)

@mcp.tool()
def lipid_project_summary(project_id: str) -> dict:
    """Read complete indexed project counts, quantitative states and task states without loading spectra into chat."""
    return call('project_summary',project_id=project_id)

@mcp.tool()
def lipid_project_plot(project_id: str, plot_type: str = 'project_overview', formats: list[str] | None = None) -> dict:
    """Draw a complete-project feature summary or RT/mz distribution; matrices require a chosen aligned result."""
    result=call('build_project_plot',project_id=project_id,plot_type=plot_type,formats=formats or ['png'])
    spec=result.pop('plot_spec',{})
    result['plot_summary']={k:spec.get(k) for k in ('plot_type','title','subtitle','project_id')}
    for asset in result.get('assets',[]): asset['url']='/lipidexplorer/assets/'+asset['asset_id']
    return result

@mcp.tool()
def lipid_reidentify_spectrum(project_id: str, result_id: str, feature_id: str, spectrum_id: str, identification: dict) -> dict:
    """Only on an explicit user request, re-identify persisted observations with changed identification parameters. Preserve the source and original result; don't copy or invent peaks."""
    return call('submit_saved_spectrum',project_id=project_id,result_id=result_id,feature_id=feature_id,spectrum_id=spectrum_id,identification=identification)

def main():
    mcp.run(transport='stdio')

if __name__ == '__main__': main()
