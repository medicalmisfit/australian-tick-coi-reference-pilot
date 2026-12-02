import os
from Bio import Entrez

# Identify ourselves to NCBI
Entrez.email = os.environ["NCBI_EMAIL"]

# Define our target species
species = [
    "Ixodes holocyclus",
    "Ixodes tasmani",
    "Amblyomma triguttatum"
]

# Search GenBank for COI sequences
for tick in species:

    query = f'"{tick}"[Organism] AND (COI[Gene] OR COX1[Gene])'

    with Entrez.esearch(
        db="nucleotide",
        term=query,
        retmax=10
    ) as handle:
        results = Entrez.read(handle)

    print(f"\nSpecies: {tick}")
    print(f"Records found: {results['Count']}")
    print(f"Record IDs: {results['IdList']}")
