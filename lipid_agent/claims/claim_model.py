from pydantic import BaseModel, Field
from typing import Literal
class ScientificClaim(BaseModel):
    claim_id: str
    claim_type: str
    text: str
    evidence_ids: list[str] = Field(default_factory=list)
    supported_level: str
    decision: Literal['SUPPORTED','PARTIALLY_SUPPORTED','UNSUPPORTED','CONTRADICTED','UNKNOWN']
    reason: str | None = None
    candidate_id: str | None = None
    spectrum_id: str | None = None
