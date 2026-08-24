"""Utility modules for eccToolkit."""

from eccbench.utils.bedtools import (
    create_genome_file,
    intersect,
    shuffle,
)
from eccbench.utils.config import (
    AUTOSOMES,
    DEFAULT_CORES,
    DEFAULT_PERMUTATIONS,
    HG19_GENOME_SIZES,
    HG38_GENOME_SIZES,
    get_chromosomes,
    get_genome_sizes,
    setup_thread_limits,
)
from eccbench.utils.io import (
    create_output_dirs,
    load_bed,
    load_eccdna_csv,
    merge_csv_files,
    save_bed,
)
from eccbench.utils.logging_utils import get_logger, setup_logger
from eccbench.utils.subprocess_utils import (
    check_tool_installed,
    require_tools,
    run_command,
)
from eccbench.utils.validation import (
    check_dependencies,
    filter_chromosomes,
    require_dependencies,
    validate_eccdna_columns,
    validate_file_exists,
)

__all__ = [
    "create_genome_file",
    "intersect",
    "shuffle",
    "AUTOSOMES",
    "DEFAULT_CORES",
    "DEFAULT_PERMUTATIONS",
    "HG19_GENOME_SIZES",
    "HG38_GENOME_SIZES",
    "get_chromosomes",
    "get_genome_sizes",
    "setup_thread_limits",
    "create_output_dirs",
    "load_bed",
    "load_eccdna_csv",
    "merge_csv_files",
    "save_bed",
    "get_logger",
    "setup_logger",
    "check_tool_installed",
    "require_tools",
    "run_command",
    "check_dependencies",
    "filter_chromosomes",
    "require_dependencies",
    "validate_eccdna_columns",
    "validate_file_exists",
]
