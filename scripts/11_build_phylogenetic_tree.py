from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator,
    DistanceTreeConstructor
)

# Load trimmed alignment
alignment = AlignIO.read(
    "results/phylogeny/COI_trimmed.fasta",
    "fasta"
)

# Calculate genetic distances
calculator = DistanceCalculator("identity")
distance_matrix = calculator.get_distance(alignment)

# Construct Neighbour-Joining tree
constructor = DistanceTreeConstructor()
tree = constructor.nj(distance_matrix)

# Save tree in Newick format
output = "results/phylogeny/COI_NJ_tree.nwk"

Phylo.write(tree, output, "newick")

# Display tree in terminal
print("\nPHYLOGENETIC TREE")
print("-----------------")

Phylo.draw_ascii(tree)

print(f"\nSequences analysed: {len(alignment)}")
print(f"Alignment length: {alignment.get_alignment_length()} bp")
print("Method: Neighbour-Joining")
print("Distance model: Uncorrected p-distance")
print(f"Tree saved to: {output}")
