"""Reference-labelled development integration, not a claimed accuracy benchmark.

Uses the current engine and frozen study, actual source labels, disjoint validation,
and round-trips the saved checkpoint. Does not select the first candidate as truth.
"""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from graph.training.research import reference_smoke


def test_milestone5():
    return reference_smoke(device='cpu')


if __name__ == '__main__':
    test_milestone5()
