import os
from Bio import Entrez
from pathlib import Path

Entrez.email = os.environ["NCBI_EMAIL"]

# Target species
species = [
    "Ixodes holocyclus",
    "Ixodes tasmani",
    "Amblyomma triguttatum"
]

# Set output directory
output_dir = Path("data/raw")
output_dir.mkdir(parents=True, exist_ok=True)

for tick in species:

    print(f"\nSearching for {tick}...")

    query = f'"{tick}"[Organism] AND (COI[Gene] OR COX1[Gene])'

    # Search NCBI
    with Entrez.esearch(
        db="nucleotide",
        term=query,
        retmax=10
    ) as handle:
        results = Entrez.read(handle)

    ids = results["IdList"]

    if not ids:
        print("No records found.")
        continue

    print(f"Downloading {len(ids)} records...")

    # Retrieve full GenBank records
    with Entrez.efetch(
        db="nucleotide",
        id=",".join(ids),
        rettype="gb",
        retmode="text"
    ) as handle:
        records = handle.read()

    # Create a filename for each species
    filename = tick.replace(" ", "_") + "_COI.gb"

    filepath = output_dir / filename

    # Save original records
    filepath.write_text(records)

    print(f"Saved to: {filepath}")

print("\nDownload complete!")
