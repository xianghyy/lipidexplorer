class AgentError(Exception):
    def __init__(self, code, message, retryable=False):
        super().__init__(message)
        self.code, self.retryable = code, retryable

    def as_dict(self):
        return {"status": "failed", "error_code": self.code,
                "message": str(self), "retryable": self.retryable}
