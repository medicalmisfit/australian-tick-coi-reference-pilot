import random
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator,
    DistanceTreeConstructor
)
from Bio.Phylo.Consensus import bootstrap_trees

# Configuration
random.seed(42)
REPLICATES = 1000

output_dir = Path("results/phylogeny")
output_dir.mkdir(parents=True, exist_ok=True)

# Load trimmed alignment
alignment = AlignIO.read(
    output_dir / "COI_trimmed.fasta",
    "fasta"
)

# Construct reference NJ tree
calculator = DistanceCalculator("identity")
constructor = DistanceTreeConstructor(calculator, "nj")

reference_tree = constructor.build_tree(alignment)
reference_tree.rooted = False

all_taxa = frozenset(
    record.id for record in alignment
)

# Canonical representation of an unrooted split
def canonical_split(group):

    group = frozenset(group)
    complement = all_taxa - group

    if len(group) < 2 or len(complement) < 2:
        return None

    if len(group) < len(complement):
        return group

    if len(complement) < len(group):
        return complement

    return min(
        [group, complement],
        key=lambda x: tuple(sorted(x))
    )

# Extract unique internal bipartitions
def get_splits(tree):

    splits = set()

    for clade in tree.get_nonterminals():

        members = {
            tip.name for tip in clade.get_terminals()
        }

        split = canonical_split(members)

        if split is not None:
            splits.add(split)

    return splits

# Bootstrap resampling
split_counts = Counter()

print("UNROOTED BOOTSTRAP ANALYSIS")
print("---------------------------")
print(f"Sequences: {len(alignment)}")
print(f"Alignment length: {alignment.get_alignment_length()}")
print(f"Replicates: {REPLICATES}\n")

trees = bootstrap_trees(
    alignment,
    REPLICATES,
    constructor
)

for i, tree in enumerate(trees, start=1):

    split_counts.update(get_splits(tree))

    if i % 100 == 0:
        print(f"Completed {i}/{REPLICATES} replicates")

# Assign support to reference tree branches
results = []
seen_splits = set()

for clade in reference_tree.get_nonterminals():

    members = {
        tip.name for tip in clade.get_terminals()
    }

    split = canonical_split(members)

    if split is None:
        continue

    support = (
        split_counts[split] / REPLICATES
    ) * 100

    clade.confidence = support

    if split in seen_splits:
        continue

    seen_splits.add(split)

    complement = all_taxa - split

    species_a = sorted({
        name.split("|")[1] for name in split
    })

    species_b = sorted({
        name.split("|")[1] for name in complement
    })

    results.append({
        "clade": clade.name,
        "sequence_count": len(split),
        "species": "; ".join(species_a),
        "bootstrap_support": round(support, 1),
        "accessions": "; ".join(sorted(split)),
        "opposite_sequence_count": len(complement),
        "opposite_species": "; ".join(species_b),
        "opposite_accessions": "; ".join(
            sorted(complement)
        )
    })

# Remove internal node names to preserve bootstrap values
for clade in reference_tree.get_nonterminals():
    clade.name = None

# Export supported tree
Phylo.write(
    reference_tree,
    output_dir / "COI_bootstrap_tree.nwk",
    "newick"
)

# Export complete support table
df = pd.DataFrame(results)

df = df.sort_values(
    ["bootstrap_support", "sequence_count"],
    ascending=[False, False]
)

df.to_csv(
    output_dir / "bootstrap_support.csv",
    index=False
)

# Print summary
print("\nUNROOTED BOOTSTRAP SUPPORT SUMMARY")
print("----------------------------------")

print(
    df[[
        "clade",
        "sequence_count",
        "species",
        "bootstrap_support"
    ]].to_string(index=False)
)

# Assess complete species clusters
print("\nSPECIES-LEVEL BOOTSTRAP SUPPORT")
print("-------------------------------")

species_names = sorted({
    name.split("|")[1] for name in all_taxa
})

for species in species_names:

    members = {
        name for name in all_taxa
        if name.split("|")[1] == species
    }

    split = canonical_split(members)

    if split is not None:

        support = (
            split_counts[split] / REPLICATES
        ) * 100

        print(f"{species}: {support:.1f}%")

print("\nAnalysis complete.")
print("Updated bootstrap tree and support table saved.")
