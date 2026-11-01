from ..preprocessing.msdial_adapter import MSdialAdapter
def prepare_mzml(path,config=None): return MSdialAdapter().prepare_single(path,config or {})
