"""Simulation module for eccDNA and sequencing reads.

Provides two main components:
1. Region simulation (sim-region): Generate eccDNA sequences from reference genome
2. Read simulation (readsim): Simulate sequencing reads using external tools (ART, PBSIM2)

The unified `simulate` command combines both components in a single pipeline.
"""

from eccbench.simulate.pipeline import SimulatePipeline
from eccbench.simulate.readsim import fqsim, libsim, seqsim
from eccbench.simulate.region import run_region_simulation
from eccbench.simulate.unified_config import UnifiedSimulateConfig

__all__ = [
    # Region simulation
    "run_region_simulation",
    # Read simulation
    "seqsim",
    "libsim",
    "fqsim",
    # Unified pipeline
    "UnifiedSimulateConfig",
    "SimulatePipeline",
]
