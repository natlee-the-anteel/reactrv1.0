[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21432121.svg)](https://doi.org/10.5281/zenodo.21432121)
[![Test Linux Install](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-linux-install.yml/badge.svg)](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-linux-install.yml)
[![CodeQL](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/github-code-scanning/codeql/badge.svg)](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/github-code-scanning/codeql)
[![Test macOS Install](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-macos-install.yml/badge.svg)](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-macos-install.yml)
[![Test Linux Full Pipeline](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-linux-full-pipeline.yml/badge.svg)](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-linux-full-pipeline.yml)

ABOUT
-----------
REACTR is a modular bioinformatics pipeline that automates exploration and analysis of genes, in addition to integrating wet-lab applications. It is a snakemake workflow that sequentially runs the following modules in a similar manner to manual gene identification and characterization methods.

**List of current sequential modules:** MCSCANX (synteny, collinear blocks); pair duplication type identification; Ka/Ks calculations when applicable; double BLAST calculation to retrieve orthologs of base species in target species and rescue additional homologs of base species; DIAMOND of target and base proteomes; conserved domain identification and sorting; protein motif detection among protein families; multiple sequence alignment and phylogenetic tree generation of gene families of target and base proteomes; gene annotation extraction; spliced CDS extraction; gene structure visualization, such as exons and introns; chromosomal localization and visualization; protein physiochemical property calculation, such as Pi/Mw; protein promoter detection and motif analysis of promoter; DeepLoc subcellular localization; PCR primer generation for qPCR, validation, and cloning; Primer Search off-target PCR scanning; FlashFry CRISPR gRNA generation and off-target scanning.


### Target-side BLASTP validation

The submitted query proteins are searched against the target proteome. Filtered, genuine BLAST rows are retained for downstream processing; empty result sets are valid and fabricated hits are never generated. See [target-side BLAST documentation](docs/target_blast.md) for the thresholds and validation behavior.

### HMMER result status

The query-level HMMER status artifact is written to
`output/{query}/domain_sorted/query_hmmer/SKIPPED` as JSON. Its
`status` field is one of `success`, `no_hit`, `skipped`, or `failed`;
an optional `reason` explains non-success outcomes. Empty or filtered-away
queries are marked `skipped`, a completed scan with no Pfam matches is
`no_hit`, and execution errors are marked `failed` before being re-raised.
The input query FASTA is never rewritten. Domain FASTAs are produced within
the query-scoped checkpoint output directory; workflow rules do not sweep
existing shared output directories.

### CDS sequence semantics

The sequence files produced by REACTR are spliced coding DNA (CDS), not full-length mRNA: UTRs and non-coding transcript exons are not included. Dataset-level outputs are written to `data/genome/{group}/cds_sequences.fasta`; domain-selected outputs are written to `output/{query}/domain_sorted/cds/{domain}/cds.fasta`. See [CDS reconstruction semantics](docs/cds_reconstruction.md) for strand order, GFF3 phase handling, and migration notes.

**Currently developing:** Gene expression fetching per target ortholog via NCBI GEO (Gene Expression Omnibus); Cis-regulatory element identification with promoter motifs; 3D protein visualization; protein-protein interaction prediction, cumulative summary generation (compiling graphs, etc)

## Execution profiles and resource requests

See [resource requirements and local/HPC profiles](docs/resources.md) for the
scheduler-facing CPU, memory, runtime, and disk settings, including example
local and Slurm invocations.

DOWNLOAD AND INSTALL INSTRUCTIONS:
---------------------------------------------

## Quick install (macOS and Linux)

    git clone https://github.com/natlee-the-anteel/reactrv1.0.git
    cd reactrv1.0
    bash setup.sh
    source "$HOME/miniforge3/etc/profile.d/conda.sh"
    conda activate reactr
    snakemake --use-conda --conda-frontend mamba --cores 8

The installer bootstraps Miniforge if needed, creates the pinned runtime,
installs version-pinned FlashFry and MCScanX assets, and verifies the Pfam 39.0
archive against Pfam's published checksum manifest before indexing it. It also
checks parser-time Python imports, required executables, and Snakemake workflow
parsing. Setup is safe to rerun and does not edit shell startup files. The
existing workflow still uses the compatibility runtime; rule-group YAMLs in
`workflow/envs/` are staged but are not yet connected to every rule.

Supported platforms: macOS (Apple Silicon and Intel) and Linux (x86_64/aarch64). 
Windows users: run via WSL2 (Windows Subsystem for Linux), which behaves 
as Linux for this pipeline.
The download is mildy heavy and the speed of the download will depend heavily on your internet speed (can be a few minutes on optimal regular speeds.)

## Manual installation (if you'd prefer to run each step yourself, or if setup.sh doesn't work for your system)

1. System Preparation (preparing the MacOS environment)
        
        xcode-select --install
        softwareupdate --install-rosetta --agree-to-license

2. Installation of Package Manager (Miniforge)

        curl -L https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-arm64.sh -o miniforge.sh
        bash miniforge.sh

3. Installation of reactr
      
        git clone https://github.com/natlee-the-anteel/reactrv1.0.git
        cd reactrv1.0
        export PATH=/path/to/reactrv1.0/bin/:$PATH

5. Startup the environment and activate it

        conda env create --file environment.yaml
        conda activate reactr

6. Download the non-conda dependencies (Flash fry, MCscanX, Pfam database (can take longer))

        mkdir -p preset
        cd preset
        wget https://github.com/mckennalab/FlashFry/releases/download/1.15/FlashFry-assembly-1.15.jar
        mv FlashFry-assembly-1.15.jar FlashFry.jar

        wget https://github.com/wyp1125/MCScanX/archive/80282092163088f1315e5bc9d45707771f30287d.zip -O MCScanX.zip
        unzip MCScanX.zip
        cd MCScanX-80282092163088f1315e5bc9d45707771f30287d
        make
        mv MCScanX ../
        mv duplicate_gene_classifier ../
        cd ..
        rm -rf MCScanX-master MCScanX.zip

        mkdir -p pfam
        cd pfam
        wget http://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
        gunzip Pfam-A.hmm.gz
        cd ../.. 
        hmmpress -f preset/pfam/Pfam-A.hmm

OPTIONAL for subcellular localization prediction:
Install deeploc2 from DTU (requires academic license). More installation details can be found here: https://services.healthtech.dtu.dk/services/DeepLoc-2.0/
If you chose to proceed with this, you can uncomment out lines 12 and 34 on the MainPipeline.smk. Generally, after you've received a link for a download after entering institutional affliation, you can run

    pip install ~/Downloads/deeploc-2.1.All.tar

Usage Instructions
-----------------------------------------------------

Steps for users

Activate the environment if you haven't already

    conda activate reactr

Next, you will need to edit two parts of config.yaml if you want to modify your query and species. Note that the current config.yaml (the file which you clone by default), comes with the example genome assembly string and protein fasta query.

`scripts/LoadDatasets.smk` must be run before `scripts/MainPipeline.smk` or Snakefile, because it downloads and prepares the data required by the main analysis pipeline:

    snakemake -s scripts/LoadDatasets.smk --use-conda --conda-frontend mamba --cores 8 

If you want to run the full pipeline from the new catalog-friendly entrypoint, use:

    snakemake -s Snakefile --use-conda --conda-frontend mamba --cores all 
    snakemake -s Snakefile --use-conda --conda-frontend mamba --cores all 

If you prefer to run only the data-loading/preprocessing stage, `scripts/LoadDatasets.smk` remains runnable by itself:

    snakemake -s scripts/LoadDatasets.smk --use-conda --conda-frontend mamba --cores 8 

To change the species:
Edit the taxonomy IDs in the /config.yaml (and the asssembly accession number if wanted for more precision), then rerun the LoadDatasets.smk

To change the protein query:
Edit or in query protein fasta(s) from the base genome, in the top of the /config.yaml, then rerun the MainPipeline.smk

The default `Snakefile` schedules data preparation, HMMER domain discovery, and downstream domain/pair jobs in one Snakemake DAG. Domain and pair manifests are query-scoped checkpoints, so fresh and resumed runs discover only outputs produced for the current query; empty manifests produce no dynamic downstream jobs. The stage-specific `scripts/LoadDatasets.smk` and `scripts/MainPipeline.smk` entrypoints remain available for separate execution.

Format Instructions
-----------------------------------------------------
The only things that you really should need to edit (unless you're directly manipulating to code), is the config.yaml. Specifically, just the taxonids and assembly IDs (they're ncbi ids, they autodownload all the necesary items if you simply run the LoadDatasets.smk rule (see above), and the query). Below is an example format: 

        query_contents: |
          >sp|Q9LQT8.1|GAI_ARATH RecName: Full=DELLA protein GAI; AltName: Full=GRAS family protein 3; Short=AtGRAS-3; AltName: Full=Gibberellic acid-insensitive mutant protein; AltName: Full=Restoration of growth on ammonia protein 2
          MKRDHHHHHHQDKKTMMMNEEDDGNGMDELLAVLGYKVRSSEMADVAQKLEQLEVMMSNVQEDDLSQLAT
          ETVHYNPAELYTWLDSMLTDLNPPSSNAEYDLKAIPGDAILNQFAIDSASSSNQGGGGDTYTTNKRLKCS
          NGVVETTTATAESTRHVVLVDSQENGVRLVHALLACAEAVQKENLTVAEALVKQIGFLAVSQIGAMRKVA
          TYFAEALARRIYRLSPSQSPIDHSLSDTLQMHFYETCPYLKFAHFTANQAILEAFQGKKRVHVIDFSMSQ
          GLQWPALMQALALRPGGPPVFRLTGIGPPAPDNFDYLHEVGCKLAHLAEAIHVEFEYRGFVANTLADLDA
          SMLELRPSEIESVAVNSVFELHKLLGRPGAIDKVLGVVNQIKPEIFTVVEQESNHNSPIFLDRFTESLHY
          YSTLFDSLEGVPSGQDKVMSEVYLGKQICNVVACDGPDRVERHETLSQWRNRFGSAGFAAAHIGSNAFKQ
          ASMLLALFNGGEGYRVEESDGCLMLGWHTRPLIATSAWKLSTN
          >sp|Q9SLH3.1|RGA_ARATH RecName: Full=DELLA protein RGA; AltName: Full=GAI-related sequence; AltName: Full=GRAS family protein 10; Short=AtGRAS-10; AltName: Full=Repressor on the ga1-3 mutant; AltName: Full=Restoration of growth on ammonia protein 1
          MKRDHHQFQGRLSNHGTSSSSSSISKDKMMMVKKEEDGGGNMDDELLAVLGYKVRSSEMAEVALKLEQLE
          TMMSNVQEDGLSHLATDTVHYNPSELYSWLDNMLSELNPPPLPASSNGLDPVLPSPEICGFPASDYDLKV
          IPGNAIYQFPAIDSSSSSNNQNKRLKSCSSPDSMVTSTSTGTQIGGVIGTTVTTTTTTTTAAGESTRSVI
          LVDSQENGVRLVHALMACAEAIQQNNLTLAEALVKQIGCLAVSQAGAMRKVATYFAEALARRIYRLSPPQ
          NQIDHCLSDTLQMHFYETCPYLKFAHFTANQAILEAFEGKKRVHVIDFSMNQGLQWPALMQALALREGGP
          PTFRLTGIGPPAPDNSDHLHEVGCKLAQLAEAIHVEFEYRGFVANSLADLDASMLELRPSDTEAVAVNSV
          FELHKLLGRPGGIEKVLGVVKQIKPVIFTVVEQESNHNGPVFLDRFTESLHYYSTLFDSLEGVPNSQDKV
          MSEVYLGKQICNLVACEGPDRVERHETLSQWGNRFGSSGLAPAHLGSNAFKQASMLLSVFNSGQGYRVEE
          SNGCLMLGWHTRPLITTSAWKLSTAAY 

You only need to manipulate the line below the bar (|), and make sure that it startings with a "<", then continues with the name (the name format really does not matter, we clean your query's header to turn into the ncbi header in the output files). After that, you have the query in amino acid fasta format, all in caps with all the letters. 

Notes
------------------------------------------
1. We have wildcards based on domains detected, the first one is to identify them, and the second is to do all the domain_sorted rules (i.e. meme, iqtree) its highly recommended, for accuracy, that you put a gene FAMILY's FASTAS into the the true_query file rather than just a singular gene (we do run an auto double BLAST search to recover any missed gene family queries).
2. Make sure that you know what assembly accession you're using (go to NCBI for more details, example for Arabidopsis: https://www.ncbi.nlm.nih.gov/datasets/genome/?taxon=3702. Enter the Gen Bank ID please (RefSeq ID's preferable whenever (even though they can often be misannotated with tons of unresolved isoforms)). 
4. LoadDatasets.smk takes some time (at least many minutes), depending on the annotation level and size of the genomes. This may last up to a few hours for certain large genomes (due to tools that build larger databases). Example: avocado target + Arabidopsis base = ~20 minutes.
5. You should expect MainPipeline.smk to be a lot faster (a few minutes max), but this also depends on the number of query sequences you upload (can scale really high). For small gene families (<10), expect a few minutes. However, for larger ones, it make more time and may crash your computer depending on your infrastructure capabilities.
6. If you don't want to run all the analysis tools, all you need to do is comment out what you do not want in the top of MainPipeline.smk "rule all: input." Do it line by line, but be aware that if that thing is demanded in line after it, it will still run we allow only select one sequenced version for simplicity.
7. You can manually upload your data, but make sure the paths are updated/renamed properly and the folder format is wildcard_constraints.
8. The purpose of the project is mainly to automate plant comparative genomics and gene family characterization studies (it can be run on ANY genome, it's just more common and reasonable to be running this on plants, esp. non-model and little annotated.

Further directions
------------------------------------------------------------------------------------------
See Detailed Capabilities for in-development modules. 

One of the big aims of this project is to run this en mass. Due to personal computational limits, we're looking to collaborate with any labs that may have any access to HPCs to run this pipeline en masse and create a larger database that has standard characterization profiles of as many species as possible, thereby decreasing the need for more independent papers that analyze singular genes with the tools we already integrate.

Validation/Case studies Walkthough
--------------------------------------------------------------------------------------------
See the REACTR Validation Summary Table (a pdf in the repo root) for a summary with % homologs identified, Robinson Foulds distance matrices, and false isoform rates. Raw and example outputs can be found here: https://dataverse.harvard.edu/dataverse/reactr

### GFF3 hierarchy and isoform handling

REACTR preserves all proteome isoforms by default. The GFF3 parser resolves
CDS → RNA transcript → gene relationships and emits a reversible isoform audit
table. Set `isoform_policy: longest` in `config.yaml` only when a workflow stage
must use one deterministic representative protein per gene. See
[GFF3 hierarchy and isoform handling](docs/isoform_handling.md).

Acknowledgements
--------------------------------------------------------------
The author conducted consultation calls with Prof. Zhiyong Wang, Dr. Jeffrey Groh, Shane Brubaker, and Dr. Lindy Jensen for advice on infrastructure changes, though this release does not necessarily reflect their views, nor does their inclusion constitute an endorsement of this code's content. The author would also like to thank Prof. Morton Nielson at the Technical University of Denmark for granting access to Deeploc (subcellular localization prediction). 


### MCScanX parameters

MCScanX is pinned to upstream v1.0.0. Its synteny parameters (`s`, `g`, `m`, and `e`) are configurable and validated at startup; see [MCScanX parameter semantics and verified defaults](docs/mcscanx_parameters.md).


## Standardized workflow layout

The root `Snakefile` and `config.yaml` remain supported compatibility
entry points. The Snakemake Workflow Catalog entry point is
`workflow/Snakefile`; configuration instructions and the discoverable schema
are in `config/README.md` and `workflow/schemas/config.schema.yaml`.
Catalog usage metadata is provided in `.snakemake-workflow-catalog.yml`.
See [methods](docs/methods.md), [input/output specifications](docs/inputs_outputs.md),
[troubleshooting](docs/troubleshooting.md),
[optional tools and licenses](docs/optional_tools_and_licenses.md), and
[release/citation guidance](docs/release_and_citation.md).

## Run summary and provenance

After dataset preparation has produced both assembly manifests, generate a
human-readable report and machine-readable metadata:

```bash
python bin/run_report.py \
  --manifest data/genome/target/provenance_manifest.json \
  --manifest data/genome/base/provenance_manifest.json
```

The outputs are `reports/run_summary.md` and `reports/run_metadata.json`.
They summarize recorded inputs, checksums, software, and assembly provenance.
Resource measurements are marked unavailable unless captured separately;
see [benchmark methodology](docs/benchmarks.md).

## Tests and benchmarking

Run `python -m pytest -q` for the unit and offline integration suite. The
catalog smoke-test configuration is documented in `.test/README.md`.
Benchmark design and the empty raw-results template are in
[docs/benchmarks.md](docs/benchmarks.md). No new benchmark values are claimed.
