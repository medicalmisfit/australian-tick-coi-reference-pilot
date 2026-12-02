from Bio import Entrez
import pandas as pd
from pathlib import Path
import time

Entrez.email = os.environ["NCBI_EMAIL"]

# Load our existing metadata
df = pd.read_csv("data/curated/tick_metadata.csv",
                 keep_default_na=False)

# Retrieve unique species names
species_list = df["species"].unique()

results = []

for species in species_list:

    print(f"\nChecking taxonomy: {species}")

    # Search NCBI Taxonomy
    with Entrez.esearch(
        db="taxonomy",
        term=f'"{species}"[All Names]',
        retmax=10
    ) as handle:
        search = Entrez.read(handle)

    ids = search["IdList"]

    if len(ids) != 1:

        results.append({
            "original_name": species,
            "accepted_name": "",
            "taxid": "",
            "rank": "",
            "family": "",
            "taxonomy_status": "Manual review required"
        })

        continue

    # Retrieve taxonomy record
    with Entrez.efetch(
        db="taxonomy",
        id=ids[0],
        retmode="xml"
    ) as handle:
        taxonomy = Entrez.read(handle)[0]

    accepted_name = taxonomy["ScientificName"]

    # Extract family classification
    family = ""

    for ancestor in taxonomy.get("LineageEx", []):
        if ancestor["Rank"] == "family":
            family = ancestor["ScientificName"]

    rank = taxonomy["Rank"]

    if rank != "species" or family != "Ixodidae":
        status = "Classification requires review"
    elif species == accepted_name:
        status = "Name matches NCBI"
    else:
        status = "Name difference - review"

    results.append({
        "original_name": species,
        "accepted_name": accepted_name,
        "taxid": taxonomy["TaxId"],
        "rank": rank,
        "family": family,
        "taxonomy_status": status
    })

    print(f"Current name: {accepted_name}")
    print(f"Family: {family}")
    print(f"Status: {status}")

    time.sleep(0.4)

# Create taxonomy table
taxonomy_df = pd.DataFrame(results)

output = Path("results/qc/taxonomy_verification.csv")

output.parent.mkdir(parents=True, exist_ok=True)

taxonomy_df.to_csv(output, index=False)

print("\nTAXONOMY VERIFICATION COMPLETE")
print(taxonomy_df.to_string(index=False))
print(f"\nSaved to: {output}")
