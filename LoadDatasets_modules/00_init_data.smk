# LoadDatasets_modules/00_init_data.smk
# Purpose: Global initialization and configuration for data loading pipeline

import os
from subprocess import run

# Define analysis groups (target species vs reference/base species)
groups = ["target", "base"]
GENOME = ["target_base"]

# Helper function to extract all queries
def get_queries():
    """
    Returns list of all query names from config.queries.
    Used for expanding rules across multiple queries.
    """
    return list(config.get("queries", {}).keys())
