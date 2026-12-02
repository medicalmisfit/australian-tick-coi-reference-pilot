# Reproducibility Guide

## 1. Software requirements

The original analysis was performed using:

- macOS
- Python 3.14
- Biopython 1.88
- Pandas 3.1.2
- NumPy 2.5.5
- Matplotlib 3.11.2
- MAFFT 7.526

Exact Python package versions are recorded in
`requirements.txt`.

## 2. Environment setup

Open a terminal in the project root directory.

Create a Python virtual environment:

```bash
python3 -m venv .venv
```

Activate the environment on macOS or Linux:

```bash
source .venv/bin/activate
```

Install the required Python packages:

```bash
python -m pip install -r requirements.txt
```

## 3. Install MAFFT

For macOS users with Homebrew:

```bash
brew install mafft
```

Check the installed version:

```bash
mafft --version
```

MAFFT is an external dependency and is not installed
through the Python requirements file.

## 4. Configure NCBI access

Set a valid contact email address for NCBI Entrez:

```bash
export NCBI_EMAIL="your-email@example.com"
```

This environment variable must be configured for each
new terminal session.

Personal email addresses should not be embedded in
published scripts.

## 5. Sequence retrieval and curation

Run the following scripts from the project root directory:

```bash
python scripts/01_search_genbank.py
python scripts/02_download_sequences.py
python scripts/03_extract_metadata.py
python scripts/04_quality_control.py
python scripts/05_verify_markers.py
python scripts/06_verify_taxonomy.py
python scripts/07_build_master_database.py
python scripts/08_generate_fasta.py
```

These scripts perform sequence retrieval, metadata
extraction, preliminary quality control, marker
verification, taxonomic screening and reference
FASTA generation.

To reproduce the original analysis rather than retrieve
updated NCBI records, retain the original raw GenBank
files and begin at script 03.

## 6. Multiple sequence alignment

```bash
mafft --auto data/fasta/Australian_ticks_COI.fasta > results/phylogeny/COI_aligned.fasta
```

## 7. Alignment and phylogenetic analysis

```bash
python scripts/09_alignment_summary.py
python scripts/10_trim_alignment.py
python scripts/11_build_phylogenetic_tree.py
python scripts/12_visualise_tree.py
```

## 8. Genetic distance and haplotype analysis

```bash
python scripts/13_genetic_distance.py
python scripts/14_distance_heatmap.py
python scripts/15_haplotype_analysis.py
```

## 9. Bootstrap analysis and visualisation

```bash
python scripts/16_bootstrap_analysis.py
python scripts/17_visualise_bootstrap_tree.py
```

The preliminary bootstrap analysis uses 1,000
replicates and a fixed random seed of 42.

The current clade-based bootstrap implementation
requires verification against unrooted bipartitions.

Bootstrap analysis uses 1,000 replicates and a fixed
random seed of 42.

Branch support is calculated using canonical unrooted
bipartitions, ensuring that support estimates are
independent of the arbitrary root position.

Internal node names are removed before Newick export
to preserve numerical bootstrap confidence values.

## 10. Expected results

Using the original sequence dataset:

| Metric | Expected result |
|---|---:|
| Candidate sequences | 23 |
| Species | 3 |
| Alignment length | 1,542 positions |
| Retained alignment positions | 567 |
| Conserved positions | 399 |
| Variable positions | 168 |
| Unique haplotypes | 15 |
| Pairwise comparisons | 253 |
| Maximum intraspecific distance | 10.053% |
| Minimum interspecific distance | 15.697% |
| Observed barcoding gap | 5.644 percentage points |

## 11. Output files

### data/raw/

Original GenBank records.

### data/curated/

Extracted metadata, master database, candidate
reference records and records requiring manual review.

### data/fasta/

Species-specific and combined reference sequences.

### results/qc/

Sequence quality control, marker verification and
taxonomic screening results.

### results/phylogeny/

Multiple sequence alignments, phylogenetic trees,
bootstrap results, genetic distance matrices,
haplotype summaries and scientific figures.

## 12. Reproducibility considerations

NCBI is a continuously updated database. Repeating
sequence retrieval at a later date may produce
different records and results.

The original raw sequence files should be preserved
to maintain a reproducible snapshot of the pilot
dataset.

Software versions, sequence ordering and alignment
settings may also influence computational results.

The workflow is exploratory and has not been
independently validated for diagnostic applications.

## 13. Data provenance

All nucleotide sequences were retrieved from publicly
available NCBI records.

Original accession numbers and sequence versions
are retained throughout the workflow to support
traceability.
