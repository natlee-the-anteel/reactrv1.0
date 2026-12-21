# Fail before Snakemake schedules any expensive rules.
import os
import sys

# The catalog entry point lives in workflow/ and uses config/config.yaml.
# Direct root-Snakefile users retain the historical root config.yaml path.
if os.path.basename(workflow.basedir) == "workflow":
    REACTR_ROOT = os.path.abspath(os.path.join(workflow.basedir, ".."))
    REACTR_CONFIG = os.path.join(REACTR_ROOT, "config", "config.yaml")
else:
    REACTR_ROOT = os.path.abspath(workflow.basedir)
    REACTR_CONFIG = os.path.join(REACTR_ROOT, "config.yaml")

configfile: os.environ.get("REACTR_CONFIG_FILE", REACTR_CONFIG)

sys.path.insert(0, os.path.join(REACTR_ROOT, "bin"))
from config_validation import validate_user_config
validate_user_config(config)

include: "scripts/MainPipeline.smk"
include: "LoadDatasets_modules/00_init_data.smk"
include: "LoadDatasets_modules/01_download.smk"
include: "LoadDatasets_modules/02_gff_processing.smk"
include: "LoadDatasets_modules/03_annotation_db.smk"
include: "LoadDatasets_modules/04_cds_extraction.smk"
include: "LoadDatasets_modules/05_proteome_prep.smk"
include: "LoadDatasets_modules/06_alignment.smk"
include: "LoadDatasets_modules/07_synteny.smk"
include: "LoadDatasets_modules/08_indexing.smk"
include: "LoadDatasets_modules/09_provenance.smk"
