"""
Benchmark module for evaluating eccDNA detection results against ground truth.

This module provides tools to:
- Compare CircleSeeker (or other tool) outputs against simulated ground truth
- Calculate precision, recall, F1 scores
- Analyze performance by eccDNA type (U/M/C) and detection source (Confirmed/Inferred)
- Generate comprehensive benchmark reports
"""

from eccbench.benchmark.comparator import BenchmarkComparator
from eccbench.benchmark.evaluator import BenchmarkEvaluator
from eccbench.benchmark.metrics import BenchmarkMetrics, TypeMetrics
from eccbench.benchmark.parsers import SUPPORTED_FORMATS, parse_tool_output
from eccbench.benchmark.report import BenchmarkReporter

__all__ = [
    "BenchmarkComparator",
    "BenchmarkEvaluator",
    "BenchmarkMetrics",
    "TypeMetrics",
    "BenchmarkReporter",
    "parse_tool_output",
    "SUPPORTED_FORMATS",
]
