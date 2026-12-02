# Development of a Curated COI Reference Sequence Database for Australian Ticks

*An independent exploratory bioinformatics pilot study*

**Author:** Sera Newall  
**Date:** December 2026  
**Institution:** Murdoch University (student affiliation)

## Abstract

Accurate molecular identification of tick species relies on the availability of reliable and appropriately curated genetic reference sequences. This pilot study developed a reproducible bioinformatics workflow for retrieving, screening, organising and analysing mitochondrial cytochrome c oxidase subunit I (COI) sequences from three Australian tick species: *Ixodes holocyclus*, *Ixodes tasmani* and *Amblyomma triguttatum*.

Following preliminary sequence quality control, marker annotation verification and taxonomic screening, 23 candidate reference sequences were retained. Multiple sequence alignment and complete deletion produced a dataset of 567 comparable nucleotide positions.

Analysis identified 15 unique sequence haplotypes and an observed DNA barcoding gap of 5.644 percentage points. Substantial intraspecific genetic divergence was observed within *I. tasmani*, with two distinct genetic subgroups receiving strong preliminary bootstrap support.

These findings demonstrate the feasibility of developing an automated reference sequence curation workflow while highlighting the importance of investigating genetic diversity, sequence provenance and potential taxonomic discrepancies before incorporating records into a validated reference database.

## 1. Background

Ticks are medically and veterinary significant arthropods capable of transmitting a range of pathogens. Reliable species identification is important for epidemiological surveillance, vector ecology and investigations of tick-borne disease.

Public nucleotide databases provide valuable resources for molecular identification. However, variation in sequence length, annotation quality, metadata completeness and taxonomic accuracy can complicate their application.

The mitochondrial COI gene is commonly used in DNA barcoding due to its potential to distinguish species through nucleotide sequence variation.

This independent pilot project was developed to explore the practical implementation of a curated tick reference sequence database, inspired by the CrypTick laboratory placement project description.

## 2. Objectives

- Develop an automated workflow for retrieving tick nucleotide sequences from NCBI.
- Extract and organise associated biological and sequence metadata.
- Implement preliminary sequence quality control and taxonomic screening.
- Generate species-specific and combined reference FASTA files.
- Investigate intra- and interspecific genetic variation.
- Assess the potential discriminatory capacity of COI within the selected dataset.
- Develop reproducible scripts and scientific visualisations.

## 3. Methodology

### 3.1 Sequence retrieval

Publicly available nucleotide records were retrieved from NCBI using the Biopython Entrez interface.

Three Australian tick species were selected:

- *Ixodes holocyclus*
- *Ixodes tasmani*
- *Amblyomma triguttatum*

Search queries targeted records associated with the COI or COX1 gene.

### 3.2 Metadata extraction

GenBank records were parsed using Biopython to extract:

- Accession numbers and sequence versions
- Organism names
- Sequence descriptions and lengths
- Host information
- Geographical locality
- Collection dates
- Isolate identifiers
- Specimen voucher information
- Associated publication titles
- Nucleotide sequences

Metadata were consolidated into structured CSV files.

### 3.3 Quality control and taxonomic screening

Preliminary quality control assessed sequence length, nucleotide ambiguity, GC content, duplicate accession numbers, identical sequences and metadata completeness.

COI annotations were examined and corresponding nucleotide regions extracted where identifiable.

Species names were screened against NCBI Taxonomy. Original submitted names were preserved to maintain traceability.

Records meeting provisional inclusion criteria were classified as candidate references. Records requiring further investigation were retained separately for manual review.

### 3.4 Multiple sequence alignment

Candidate COI sequences were aligned using MAFFT version 7.526 with automatic algorithm selection.

MAFFT selected the L-INS-i alignment strategy.

Alignment columns containing gaps or ambiguous nucleotides in any sequence were removed using complete deletion. Original alignment positions were recorded to maintain reproducibility.

### 3.5 Phylogenetic analysis

An exploratory Neighbour-Joining tree was constructed using uncorrected p-distance.

Preliminary branch support was assessed using 1,000 bootstrap replicates with a fixed random seed of 42.

Phylogenetic figures were generated using Biopython and Matplotlib.

### 3.6 Genetic distance and haplotype analysis

Pairwise genetic distances were calculated across all retained nucleotide positions.

Intraspecific and interspecific distances were summarised to assess the presence of a DNA barcoding gap.

Identical sequences within the trimmed alignment were grouped into operational COI haplotypes while retaining their associated accession numbers.

## 4. Results

### 4.1 Dataset composition

| Species | Candidate records | Unique haplotypes |
|---|---:|---:|
| *Amblyomma triguttatum* | 3 | 2 |
| *Ixodes holocyclus* | 10 | 6 |
| *Ixodes tasmani* | 10 | 7 |
| Total | 23 | 15 |

### 4.2 Alignment characteristics

| Parameter | Result |
|---|---:|
| Original alignment length | 1,542 positions |
| Comparable nucleotide positions | 567 |
| Conserved positions | 399 |
| Variable positions | 168 |
| Positions removed | 975 |
| Shared alignment coverage | 36.77% |
| Conservation within retained positions | 70.37% |

All 23 candidate sequences were retained following alignment trimming.

### 4.3 Intraspecific genetic distances

| Species | Minimum | Mean | Maximum |
|---|---:|---:|---:|
| *A. triguttatum* | 0.000% | 1.881% | 2.822% |
| *I. holocyclus* | 0.000% | 0.325% | 0.882% |
| *I. tasmani* | 0.000% | 5.569% | 10.053% |

*Ixodes tasmani* exhibited the greatest observed intraspecific genetic divergence.

### 4.4 Interspecific genetic distances

| Species comparison | Minimum | Mean | Maximum |
|---|---:|---:|---:|
| *A. triguttatum* / *I. holocyclus* | 19.577% | 19.741% | 20.106% |
| *A. triguttatum* / *I. tasmani* | 19.224% | 19.871% | 21.164% |
| *I. holocyclus* / *I. tasmani* | 15.697% | 16.402% | 17.284% |

A total of 253 unique pairwise comparisons were performed.

### 4.5 DNA barcoding gap

The maximum observed intraspecific genetic distance was 10.053%, while the minimum observed interspecific distance was 15.697%.

This produced an observed DNA barcoding gap of 5.644 percentage points.

No overlap between intraspecific and interspecific distance ranges was observed within the selected dataset.

### 4.6 Phylogenetic analysis

The exploratory Neighbour-Joining tree demonstrated distinct
species-associated clustering.

Bootstrap support was calculated using 1,000 replicates and
canonical unrooted bipartitions to ensure that branch support
was independent of the arbitrary root position.

All three species clusters received 100% bootstrap support:

| Species | Records | Bootstrap support |
|---|---:|---:|
| *A. triguttatum* | 3 | 100% |
| *I. holocyclus* | 10 | 100% |
| *I. tasmani* | 10 | 100% |

Two distinct genetic subgroups within *I. tasmani*, each
containing five sequence records, also received 100%
bootstrap support.

Internal branches within *I. holocyclus* generally exhibited
lower bootstrap support, consistent with the limited genetic
variation observed within this dataset.

These findings demonstrate strong support for species-associated
genetic clustering within the selected dataset. However,
bootstrap support does not independently establish taxonomic
accuracy or definitive species boundaries.

### 4.7 Haplotype analysis

Fifteen unique COI haplotypes were identified across the 23 sequence records. Eight additional records shared an identical sequence with another record across the retained alignment positions.

These findings demonstrate sequence redundancy within the dataset but do not establish duplication of biological specimens.

## 5. Discussion

The observed DNA barcoding gap suggests that COI has potential discriminatory value for the three selected tick species within this preliminary dataset.

A notable finding was the substantial intraspecific divergence within *I. tasmani*. Its mean genetic distance was approximately 17 times greater than that observed within *I. holocyclus*.

The presence of two distinct genetic subgroups within *I. tasmani* raises several potential explanations, including geographical population structure, cryptic genetic diversity, historical taxonomic misidentification or sequence-related artefacts.

Further investigation of geographical metadata, specimen vouchers, associated publications and additional genetic markers would be necessary to distinguish between these possibilities.

The identification of identical COI haplotypes across multiple accession records also highlights the importance of maintaining sequence provenance and distinguishing genetic redundancy from biological sample duplication.

## 6. Limitations

- Small and unevenly distributed species sample sizes.
- Potential non-independence of GenBank and RefSeq records.
- Incomplete biological and geographical metadata.
- Reliance on submitted species identifications and NCBI Taxonomy.
- Provisional sequence inclusion and quality control thresholds.
- Loss of potentially informative nucleotide positions through complete deletion.
- Analysis restricted to a single mitochondrial marker.
- No independent assessment of specimen identity or mitochondrial pseudogenes.
- Use of uncorrected genetic distances and an exploratory Neighbour-Joining method.
- Preliminary bootstrap calculations based on displayed clades rather than explicitly verified unrooted bipartitions.
- Absence of independent validation using unknown specimens.

The results should therefore be interpreted as exploratory and should not be considered definitive evidence of species boundaries or validated diagnostic performance.

## 7. Future directions

Future development could incorporate:

- Additional Australian tick species.
- Tick-borne parasite reference sequences.
- Additional genetic markers, including mitochondrial 16S rRNA.
- Integration of BOLD and other sequence repositories.
- Independent taxonomic verification.
- Automated investigation of GenBank and RefSeq record relationships.
- Geographical and host-associated haplotype analysis.
- Maximum-likelihood phylogenetic reconstruction.
- Verification of unrooted bootstrap support.
- Development of a searchable reference database.
- Independent assessment of molecular species identification performance.

## 8. Conclusion

This pilot study successfully established a reproducible workflow for retrieving, screening, organising and analysing publicly available tick COI sequences.

The workflow generated a candidate reference sequence database, species-specific FASTA files, multiple sequence alignments, phylogenetic trees, genetic distance matrices and haplotype summaries.

Preliminary findings identified a DNA barcoding gap within the selected dataset and highlighted substantial genetic divergence within *Ixodes tasmani* as a potential area for further investigation.

The project demonstrates the feasibility of extending this workflow into a more comprehensive curated reference database supporting molecular identification and tick-borne disease research.

## Project declaration

This project was undertaken independently as an educational proof of concept. It is not an official CrypTick laboratory research output. All sequence data were obtained from publicly available NCBI records. Candidate reference sequences have not been independently validated for diagnostic or research use.

## References

[Scientific references and software citations](references.md)