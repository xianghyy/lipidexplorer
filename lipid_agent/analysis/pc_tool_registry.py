"""Discover existing method contracts without pretending they are validated."""
from __future__ import annotations

import ast
from functools import lru_cache
import json
from pathlib import Path


@lru_cache(maxsize=1)
def method_registry():
    root=Path(__file__).resolve().parents[1]/'methods'
    entries={};issues=[]
    for source in sorted(root.rglob('review.py')):
        try:
            metadata=json.loads(source.with_name('manifest.json').read_text(encoding='utf8'))
            scope=metadata.get('scope') or {}
            classes=scope.get('class_keys') or [scope.get('class_key') or metadata.get('lipid_class') or metadata.get('class_key') or (metadata.get('target_rule') or {}).get('class_key')]
            classes=[c for c in classes if isinstance(c,str) and c]
            functions=[n.name for n in ast.parse(source.read_text(encoding='utf-8-sig')).body
                       if isinstance(n,ast.FunctionDef) and n.name.startswith('evaluate_')]
            if len(functions)!=1 or not classes:
                raise ValueError('explicit classes and one review function required')
            key=metadata['method_id']
            if key in entries:raise ValueError('duplicate method_id')
            entries[key]={'method_id':key,'classes':classes,
                          'module':'lipid_agent.methods.'+'.'.join(source.relative_to(root).with_suffix('').parts),
                          'function':functions[0],'version':metadata.get('version'),
                          'trust':'existing_method_observation_only_until_family_validation'}
        except Exception as exc:
            issues.append({'path':str(source),'reason':str(exc)})
    return entries,issues
