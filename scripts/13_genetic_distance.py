from Bio import AlignIO
from Bio.Phylo.TreeConstruction import DistanceCalculator
from itertools import combinations
import pandas as pd

# Load trimmed alignment
alignment = AlignIO.read(
    "results/phylogeny/COI_trimmed.fasta",
    "fasta"
)

# Calculate pairwise genetic distances
calculator = DistanceCalculator("identity")
matrix = calculator.get_distance(alignment)

results = []

# Compare every unique pair of sequences
for seq1, seq2 in combinations(matrix.names, 2):

    species1 = seq1.split("|")[1]
    species2 = seq2.split("|")[1]

    distance = matrix[seq1, seq2]

    comparison = (
        "Intraspecific"
        if species1 == species2
        else "Interspecific"
    )

    species_pair = " vs ".join(
        sorted([species1, species2])
    )

    results.append({
        "sequence_1": seq1,
        "sequence_2": seq2,
        "species_1": species1,
        "species_2": species2,
        "species_pair": species_pair,
        "comparison_type": comparison,
        "p_distance": distance,
        "distance_percent": distance * 100
    })

df = pd.DataFrame(results)

# Save all pairwise comparisons
df.to_csv(
    "results/phylogeny/pairwise_distances.csv",
    index=False
)

# Summarise distances by species comparison
summary = df.groupby(
    ["comparison_type", "species_pair"]
)["distance_percent"].agg(
    ["count", "min", "mean", "max", "std"]
).round(3)

summary.to_csv(
    "results/phylogeny/distance_summary.csv"
)

print("\nGENETIC DISTANCE SUMMARY (%)")
print("----------------------------")
print(summary.to_string())

# Assess potential barcoding gap
intra = df[
    df["comparison_type"] == "Intraspecific"
]["distance_percent"]

inter = df[
    df["comparison_type"] == "Interspecific"
]["distance_percent"]

max_intra = intra.max()
min_inter = inter.min()

gap = min_inter - max_intra

print("\nBARCODING GAP ANALYSIS")
print("----------------------")
print(f"Total comparisons: {len(df)}")
print(f"Maximum intraspecific distance: {max_intra:.3f}%")
print(f"Minimum interspecific distance: {min_inter:.3f}%")
print(f"Barcoding gap: {gap:.3f} percentage points")

if gap > 0:
    print("A barcoding gap is observed in this dataset.")
else:
    print("No complete barcoding gap observed.")

print("\nGenetic distance analysis complete!")
