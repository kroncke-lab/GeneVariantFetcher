"""The LLM retry schedule stays stable across Tenacity releases."""

from types import SimpleNamespace
from unittest.mock import patch

from utils.retry_utils import llm_retry


def test_llm_wait_schedule():
    @llm_retry
    def target():
        pass

    def schedule():
        return [
            target.retry.wait(SimpleNamespace(attempt_number=i)) for i in range(1, 8)
        ]

    with patch("random.uniform", return_value=0.0):
        assert schedule() == [4, 8, 16, 32, 60, 60, 60]
    with patch("random.uniform", return_value=10.0) as jitter:
        assert schedule() == [14, 18, 26, 42, 60, 60, 60]
        jitter.assert_called_with(0, 10.0)
