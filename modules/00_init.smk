# ============================================================================
# MODULE: 00_init.smk
# Purpose: Global variables, helper functions, and configuration
# ============================================================================

import os
from glob import glob
from collections import defaultdict
from Bio import SeqIO
import pandas as pd
import re

# Load configuration
configfile: "config.yaml"

import sys
sys.path.insert(0, os.path.abspath("bin"))
from dynamic_discovery import read_domain_manifest, read_pair_manifest

# Global variables
GROUPS = ["target", "base"]
GENOME = ["target_base"]

def get_queries():
    """Load all query names from the config."""
    if "queries" in config:
        return list(config["queries"].keys())
    else:
        print("WARNING: No 'queries' defined in config. Using empty list.")
        return []

QUERIES = get_queries()

def checkpoint_domain_outputs(wildcards):
    """Resolve every domain-dependent output for one query after domain discovery."""
    checkpoint_output = checkpoints.split_by_domain.get(query=wildcards.query).output[0]
    manifest = config["domain_manifest"].format(query=wildcards.query)
    outputs = []
    for domain in read_domain_manifest(manifest):
        outputs.extend([
            config["meme_xml"].format(query=wildcards.query, domain=domain),
            config["msa_aligned"].format(query=wildcards.query, domain=domain),
            config["tree"].format(query=wildcards.query, domain=domain),
            config["domain_cds"].format(query=wildcards.query, domain=domain),
            config["first_property"].format(query=wildcards.query, domain=domain),
            config["gmap_annotation"].format(query=wildcards.query, domain=domain),
            config["annotations"].format(query=wildcards.query, domain=domain),
            config["select_genes"].format(query=wildcards.query, domain=domain),
            config["promoters"].format(query=wildcards.query, domain=domain),
            config["promoter_meme"].format(query=wildcards.query, domain=domain),
            config["crispr"].format(query=wildcards.query, domain=domain),
            config["chromosome_map"].format(query=wildcards.query, domain=domain),
            config["gene_structure"].format(query=wildcards.query, domain=domain),
            config["extra_properties"].format(query=wildcards.query, domain=domain),
        ])
        outputs.extend([
            config["primers"].format(query=wildcards.query, domain=domain, ptype=ptype)
            for ptype in ("cloning", "validation", "qpcr")
        ])
    return outputs

def checkpoint_pair_outputs(wildcards):
    """Resolve every pair-dependent output for one query after pair discovery."""
    checkpoint_output = checkpoints.calculate_conservation_and_kaks_input.get(query=wildcards.query).output.pair_list
    outputs = []
    for pair in read_pair_manifest(str(checkpoint_output)):
        outputs.extend([
            config["pair_cds"].format(query=wildcards.query, pair=pair),
            config["cds_align"].format(query=wildcards.query, pair=pair),
            config["ka/ks"].format(query=wildcards.query, pair=pair),
        ])
    outputs.append(config["pairs_to_run"].format(query=wildcards.query))
    return outputs
