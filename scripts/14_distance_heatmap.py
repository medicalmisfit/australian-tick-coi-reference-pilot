from Bio import AlignIO
from Bio.Phylo.TreeConstruction import DistanceCalculator
import pandas as pd
import matplotlib.pyplot as plt

# Load trimmed alignment
alignment = AlignIO.read(
    "results/phylogeny/COI_trimmed.fasta",
    "fasta"
)

# Calculate genetic distances
calculator = DistanceCalculator("identity")
matrix = calculator.get_distance(alignment)

# Sort sequences by species
names = sorted(
    matrix.names,
    key=lambda name: (
        name.split("|")[1],
        name.split("|")[0]
    )
)

# Construct percentage distance matrix
values = [
    [matrix[a, b] * 100 for b in names]
    for a in names
]

# Format full labels for CSV
labels = [
    name.split("|")[0] + " | " +
    name.split("|")[1].replace("_", " ")
    for name in names
]

df = pd.DataFrame(
    values,
    index=labels,
    columns=labels
)

# Save numerical matrix
df.to_csv(
    "results/phylogeny/genetic_distance_matrix.csv"
)

# Shorten species names for figure readability
abbreviations = {
    "Amblyomma_triguttatum": "A. triguttatum",
    "Ixodes_holocyclus": "I. holocyclus",
    "Ixodes_tasmani": "I. tasmani"
}

short_labels = [
    name.split("|")[0] + " | " +
    abbreviations.get(
        name.split("|")[1],
        name.split("|")[1]
    )
    for name in names
]

# Create figure with improved layout
fig, ax = plt.subplots(
    figsize=(12, 12),
    layout="constrained"
)

# Generate heatmap
image = ax.imshow(
    df.values,
    cmap="viridis",
    vmin=0,
    interpolation="nearest"
)

# Configure axis labels
ax.set_xticks(range(len(labels)))
ax.set_yticks(range(len(labels)))

ax.set_xticklabels(
    short_labels,
    rotation=90,
    fontsize=8
)

ax.set_yticklabels(
    short_labels,
    fontsize=8
)

ax.tick_params(length=0, pad=5)

# Add boundaries between species
for i in range(1, len(names)):

    previous = names[i - 1].split("|")[1]
    current = names[i].split("|")[1]

    if previous != current:

        ax.axhline(
            i - 0.5,
            color="white",
            linewidth=1.5
        )

        ax.axvline(
            i - 0.5,
            color="white",
            linewidth=1.5
        )

# Add colour scale
colourbar = fig.colorbar(
    image,
    ax=ax,
    shrink=0.8,
    pad=0.03
)

colourbar.set_label(
    "Genetic distance (%)",
    fontsize=11
)

# Main figure title
fig.suptitle(
    "Pairwise COI genetic distances in Australian ticks",
    fontsize=16,
    fontweight="bold"
)

# Dynamic subtitle
ax.set_title(
    f"{len(alignment)} sequences | "
    f"{alignment.get_alignment_length()} comparable nucleotide positions",
    fontsize=11,
    pad=18
)

# Export high-resolution PNG
plt.savefig(
    "results/phylogeny/COI_distance_heatmap.png",
    dpi=300,
    bbox_inches="tight",
    pad_inches=0.3,
    facecolor="white"
)

# Export scalable vector figure
plt.savefig(
    "results/phylogeny/COI_distance_heatmap.svg",
    bbox_inches="tight",
    pad_inches=0.3,
    facecolor="white"
)

print("\nGenetic distance heatmap saved successfully!")

plt.show()
