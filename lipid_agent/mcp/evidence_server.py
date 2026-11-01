def get_run_manifest(service,run_id): return service.store.read(run_id,'library_manifest.json')
def get_result(service,run_id): return service.get_result(run_id)
def get_evidence(service,run_id): return service.get_evidence(run_id)
def compare_candidates(service,run_id,candidate_ids): return service.compare(run_id,candidate_ids)
