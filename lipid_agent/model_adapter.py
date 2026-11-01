"""Optional dieqiyun Responses API adapter.

The API key is intentionally read from the environment; cc-switch secrets are
never copied into this repository or run artifacts.
"""
from __future__ import annotations
import json, os, urllib.request, urllib.error
from .errors import AgentError

class DieqiyunAdapter:
    provider = 'dieqiyun'
    def __init__(self, api_key=None, base_url=None, model=None, timeout=90):
        self.api_key = api_key or os.getenv('DIEQIYUN_API_KEY') or os.getenv('OPENAI_API_KEY')
        self.base_url = (base_url or os.getenv('DIEQIYUN_BASE_URL') or 'https://hgapi.dieqiyun.top').rstrip('/')
        self.model = model or os.getenv('DIEQIYUN_MODEL') or 'gpt-5.6-terra'
        self.timeout = timeout
    @property
    def configured(self): return bool(self.api_key)
    def explain(self, question, context):
        if not self.configured: raise AgentError('LLM_NOT_CONFIGURED','Set DIEQIYUN_API_KEY (or OPENAI_API_KEY) to enable explanation')
        instructions = ('你是 lipidagent 的结果解释器。只能依据 IdentificationView 和明确给出的候选证据回答。'
                        '不要重新计算 m/z、枚举候选或把 score 当概率。使用固定顺序：鉴定结果、前 3 候选、输入来源、结构支持程度、质量标记、结论。不要使用内部状态标签或‘歧义’一词。'
                        '极性和加合物只写已提供或未提供。'
                        '没有 evidence_id 的结论必须明确说证据不足；不得确认 sn 位点、双键位置或唯一链结构。'
                        '隐藏 claim ID、SUPPORTED/UNSUPPORTED 和 candidate_evidence 等内部术语。')
        body={'model':self.model,'instructions':instructions,'input':[{'role':'user','content':[{'type':'input_text','text':json.dumps({'question':question,'context':context},ensure_ascii=False)}]}]}
        req=urllib.request.Request(self.base_url+'/v1/responses',data=json.dumps(body).encode(),headers={'Authorization':'Bearer '+self.api_key,'Content-Type':'application/json'},method='POST')
        try:
            with urllib.request.urlopen(req,timeout=self.timeout) as resp: data=json.loads(resp.read())
        except (urllib.error.URLError,TimeoutError) as exc: raise AgentError('LLM_REQUEST_FAILED',str(exc),True)
        text=data.get('output_text')
        if not text:
            parts=[]
            for item in data.get('output',[]):
                for c in item.get('content',[]):
                    if c.get('type') in ('output_text','text'): parts.append(c.get('text',''))
            text=''.join(parts)
        return {'provider':self.provider,'model':self.model,'text':text,'response_id':data.get('id')}
