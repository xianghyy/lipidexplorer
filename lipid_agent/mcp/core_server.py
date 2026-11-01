"""Compatibility wrappers over the Lipidagent service.

The real DeepSeek Harness entry point is :mod:`dsh_server`; these functions
remain importable for the CLI and older local integrations.
"""

from .manifest import tool_manifest


def identify_ms2(service, request):
    return service.identify_ms2(request)


def get_result(service, run_id):
    return service.get_result(run_id)


def get_evidence(service, run_id):
    return service.get_evidence(run_id)


def compare_candidates(service, run_id, candidate_ids):
    return service.compare(run_id, candidate_ids)
