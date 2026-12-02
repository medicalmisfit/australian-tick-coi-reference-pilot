from Bio import Phylo
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# Load our phylogenetic tree
tree = Phylo.read(
    "results/phylogeny/COI_NJ_tree.nwk",
    "newick"
)

# Assign colours to species
colours = {
    "Ixodes_holocyclus": "#0072B2",
    "Ixodes_tasmani": "#009E73",
    "Amblyomma_triguttatum": "#CC79A7"
}

# Format terminal labels and colours
label_colours = {}

for tip in tree.get_terminals():

    accession, species, marker = tip.name.split("|")

    colour = colours.get(species, "black")

    tip.name = f"{accession} | {species.replace('_', ' ')}"

    tip.color = colour
    label_colours[tip.name] = colour

# Create figure
fig, ax = plt.subplots(figsize=(13, 10))

# Draw phylogenetic tree
Phylo.draw(
    tree,
    axes=ax,
    do_show=False,
    label_colors=label_colours,
    label_func=lambda clade: (
        clade.name if clade.is_terminal() else None
    )
)

# Add figure title and axis labels
ax.set_title(
    "COI phylogenetic analysis of Australian ticks\n"
    "Neighbour-Joining | 23 sequences | 567 bp",
    fontsize=15,
    fontweight="bold",
    pad=20
)

ax.set_xlabel("Genetic distance (p-distance)")
ax.set_ylabel("")
ax.set_yticks([])

# Create species legend
legend_elements = [
    Line2D(
        [0], [0],
        color=colour,
        lw=3,
        label=species.replace("_", " ")
    )
    for species, colour in colours.items()
]

ax.legend(
    handles=legend_elements,
    loc="upper center",
    bbox_to_anchor=(0.5, -0.08),
    ncol=3,
    frameon=False
)

# Add methodological note
fig.text(
    0.5, 0.015,
    "Exploratory unrooted tree; bootstrap support not assessed.",
    ha="center",
    fontsize=9,
    color="grey"
)

plt.tight_layout(rect=[0, 0.06, 1, 1])

# Export high-resolution figure
plt.savefig(
    "results/phylogeny/COI_phylogenetic_tree.png",
    dpi=300,
    bbox_inches="tight"
)

# Export scalable vector figure
plt.savefig(
    "results/phylogeny/COI_phylogenetic_tree.svg",
    bbox_inches="tight"
)

print("\nPhylogenetic figures saved successfully!")

plt.show()
