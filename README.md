# Australian Tick COI Reference Database

### An independent exploratory bioinformatics pilot project

**Author:** Sera Newall aka Sera Love 
**Student affiliation:** Murdoch University  
**Date:** December 2026  
**Status:** Exploratory proof of concept

## Project overview

This project explores the development of a curated mitochondrial
cytochrome c oxidase subunit I (COI) reference sequence database
for Australian ticks.

The workflow integrates automated sequence retrieval, metadata
extraction, quality control, taxonomic screening, multiple
sequence alignment and phylogenetic analysis.

The project was independently developed as an educational proof
of concept inspired by the CrypTick laboratory placement
project description.

## Target species

- *Ixodes holocyclus*
- *Ixodes tasmani*
- *Amblyomma triguttatum*

## Key findings

| Metric | Result |
|---|---:|
| Candidate reference sequences | 23 |
| Target species | 3 |
| Original alignment length | 1,542 bp |
| Comparable nucleotide positions | 567 |
| Conserved positions | 399 |
| Variable positions | 168 |
| Unique COI haplotypes | 15 |
| Pairwise genetic comparisons | 253 |
| Bootstrap replicates | 1,000 |
| Observed DNA barcoding gap | 5.644 percentage points |

All three species formed distinct genetic clusters with
100% unrooted bootstrap support.

Two genetic subgroups within *Ixodes tasmani*, each
containing five sequence records, also received 100%
bootstrap support.

Branch support was calculated using 1,000 bootstrap
replicates and canonical unrooted bipartitions.

These findings support further investigation of
intraspecific genetic diversity within *I. tasmani*.

## Genetic distance analysis

![COI genetic distance heatmap](results/phylogeny/COI_distance_heatmap.png)

### Intraspecific genetic variation

| Species | Records | Mean distance | Maximum distance |
|---|---:|---:|---:|
| *A. triguttatum* | 3 | 1.881% | 2.822% |
| *I. holocyclus* | 10 | 0.325% | 0.882% |
| *I. tasmani* | 10 | 5.569% | 10.053% |

### DNA barcoding gap

- Maximum intraspecific distance: 10.053%
- Minimum interspecific distance: 15.697%
- Observed barcoding gap: 5.644 percentage points

The observed separation suggests that COI has discriminatory
potential for the selected species within this dataset.

### Notable observation

Substantial intraspecific divergence was observed within
*Ixodes tasmani*, warranting further investigation into
population structure, cryptic genetic diversity, taxonomic
identification and sequence provenance.

These findings are exploratory and do not establish the
presence of cryptic species.

## Bioinformatics workflow

```mermaid
flowchart TD
    A[NCBI sequence retrieval] --> B[GenBank metadata extraction]
    B --> C[Preliminary quality control]
    C --> D[COI marker verification]
    D --> E[Taxonomic screening]
    E --> F[Master candidate reference database]
    F --> G[Reference FASTA generation]
    G --> H[MAFFT multiple sequence alignment]
    H --> I[Alignment assessment and trimming]
    I --> J[Neighbour-Joining phylogenetics]
    I --> K[Genetic distance analysis]
    I --> L[Haplotype analysis]
    J --> M[Bootstrap analysis]
    K --> N[Distance heatmap]
    M --> O[Phylogenetic visualisation]
```

## Repository structure

```text
CrypTick_Pilot/
├── scripts/
├── data/
│   ├── raw/
│   ├── curated/
│   └── fasta/
├── results/
│   ├── qc/
│   └── phylogeny/
├── docs/
│   └── scientific_overview.md
└── README.md
```

## Technologies

- Python 3.14
- Biopython
- Pandas
- Matplotlib
- MAFFT 7.526
- NCBI Entrez
- GenBank
- NCBI Taxonomy
- Visual Studio Code

## Documentation

The complete scientific overview, including methodology,
results, discussion and limitations, is available here:

[Scientific overview](docs/scientific_overview.md)
- [Reproducibility guide](docs/reproducibility.md)
- [Scientific references](docs/references.md)

## Limitations

This pilot uses a small, unevenly distributed dataset and
a single mitochondrial genetic marker.

Potential duplicate biological samples, incomplete metadata,
provisional quality control criteria and submitted species
identifications may influence the results.

Candidate reference sequences have not been independently
validated for diagnostic or research use.

## Future development

- Expand the Australian tick species dataset.
- Incorporate tick-borne parasite sequences.
- Integrate additional genetic markers.
- Investigate geographical and host-associated diversity.
- Verify sequence provenance and taxonomic identification.
- Incorporate BOLD and additional sequence repositories.
- Implement maximum-likelihood phylogenetic analysis.
- Develop a searchable curated reference database.

## Project declaration

This project was undertaken independently as an educational
proof of concept. It is not an official CrypTick laboratory
research output.

All nucleotide sequence data were obtained from publicly
available NCBI records.
