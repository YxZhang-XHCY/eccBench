"""eccDNA detection and validation module."""

from eccbench.detect.circlemap import run_circlemap_pipeline
from eccbench.detect.cresil import run_cresil_pipeline
from eccbench.detect.repeats import find_terminal_repeats
from eccbench.detect.saturation import run_saturation
from eccbench.detect.validate import run_validation

__all__ = [
    "run_circlemap_pipeline",
    "run_cresil_pipeline",
    "run_validation",
    "find_terminal_repeats",
    "run_saturation",
]
