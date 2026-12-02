from Bio import Phylo
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# Load bootstrap-supported tree
tree = Phylo.read(
    "results/phylogeny/COI_bootstrap_tree.nwk",
    "newick"
)

# Species colour palette
colours = {
    "Ixodes_holocyclus": "#0072B2",
    "Ixodes_tasmani": "#009E73",
    "Amblyomma_triguttatum": "#CC79A7"
}

label_colours = {}

# Format terminal labels
for tip in tree.get_terminals():

    accession, species, marker = tip.name.split("|")

    colour = colours.get(species, "black")

    tip.name = (
        f"{accession} | "
        f"{species.replace('_', ' ')}"
    )

    tip.color = colour
    label_colours[tip.name] = colour

# Display bootstrap values of at least 70%
def bootstrap_label(clade):

    if clade is tree.root:
        return None

    if clade.confidence is not None:
        if clade.confidence >= 70:
            return f"{clade.confidence:.0f}"

    return None

# Create figure
fig, ax = plt.subplots(figsize=(14, 11))

# Draw supported tree
Phylo.draw(
    tree,
    axes=ax,
    do_show=False,
    label_colors=label_colours,
    branch_labels=bootstrap_label,
    label_func=lambda clade: (
        clade.name if clade.is_terminal() else None
    )
)

# Main title
fig.suptitle(
    "COI phylogenetic analysis of Australian ticks",
    fontsize=17,
    fontweight="bold",
    y=0.97
)

# Subtitle
ax.set_title(
    "Neighbour-Joining | 23 sequences | 567 bp\n"
    "1,000 bootstrap replicates",
    fontsize=11,
    pad=15
)

ax.set_xlabel(
    "Genetic distance (uncorrected p-distance)"
)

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

# Methodological note
fig.text(
    0.5,
    0.025,
    "Exploratory unrooted tree. "
    "Bootstrap values ≥70% displayed.",
    ha="center",
    fontsize=10,
    color="grey"
)

plt.tight_layout(
    rect=[0, 0.07, 1, 0.93]
)

# Export figures
plt.savefig(
    "results/phylogeny/COI_bootstrap_tree.png",
    dpi=300,
    bbox_inches="tight",
    pad_inches=0.3,
    facecolor="white"
)

plt.savefig(
    "results/phylogeny/COI_bootstrap_tree.svg",
    bbox_inches="tight",
    pad_inches=0.3,
    facecolor="white"
)

print("\nBootstrap-supported figures saved successfully!")

plt.show()
