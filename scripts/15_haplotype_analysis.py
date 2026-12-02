from Bio import AlignIO
from collections import defaultdict
import pandas as pd

# Load trimmed COI alignment
alignment = AlignIO.read(
    "results/phylogeny/COI_trimmed.fasta",
    "fasta"
)

# Group identical sequences
haplotypes = defaultdict(list)

for record in alignment:

    sequence = str(record.seq).upper()

    accession, species, marker = record.id.split("|")

    haplotypes[sequence].append({
        "accession": accession,
        "species": species
    })

results = []

# Assign haplotype identifiers
for index, (sequence, records) in enumerate(
    haplotypes.items(),
    start=1
):

    haplotype_id = f"H{index:03d}"

    species = sorted({
        record["species"]
        for record in records
    })

    results.append({
        "haplotype_id": haplotype_id,
        "species": "; ".join(species),
        "record_count": len(records),
        "accessions": "; ".join(
            record["accession"]
            for record in records
        ),
        "sequence_length_bp": len(sequence),
        "shared_across_species": len(species) > 1,
        "sequence": sequence
    })

df = pd.DataFrame(results)

# Save haplotype database
df.to_csv(
    "results/phylogeny/COI_haplotypes.csv",
    index=False
)

# Print overall summary
print("\nHAPLOTYPE ANALYSIS")
print("------------------")
print(f"Total sequence records: {len(alignment)}")
print(f"Unique haplotypes: {len(haplotypes)}")
print(
    f"Redundant sequence records: "
    f"{len(alignment) - len(haplotypes)}"
)

# Summarise haplotypes by species
species_sequences = defaultdict(list)

for record in alignment:

    species = record.id.split("|")[1]

    species_sequences[species].append(
        str(record.seq).upper()
    )

summary = []

for species, sequences in sorted(
    species_sequences.items()
):

    total = len(sequences)
    unique = len(set(sequences))

    summary.append({
        "species": species,
        "total_records": total,
        "unique_haplotypes": unique,
        "redundant_records": total - unique
    })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    "results/phylogeny/haplotype_summary.csv",
    index=False
)

print("\nHAPLOTYPES BY SPECIES")
print("---------------------")
print(summary_df.to_string(index=False))

print("\nIDENTICAL SEQUENCE GROUPS")
print("-------------------------")

duplicates = df[df["record_count"] > 1]

print(duplicates[[
    "haplotype_id",
    "species",
    "record_count",
    "accessions"
]].to_string(index=False))

print("\nHAPLOTYPES SHARED BETWEEN SPECIES")
print("---------------------------------")

shared = df[df["shared_across_species"]]

if shared.empty:
    print("No shared haplotypes detected.")
else:
    print(shared[[
        "haplotype_id",
        "species",
        "accessions"
    ]].to_string(index=False))

print("\nHaplotype analysis complete!")
