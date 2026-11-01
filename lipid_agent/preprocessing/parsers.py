import json
from pathlib import Path

def parse_feature_json(path):
    data=json.loads(Path(path).read_text())
    return data.get('input',data)
