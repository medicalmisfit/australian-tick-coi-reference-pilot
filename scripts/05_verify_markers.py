from Bio import SeqIO
from pathlib import Path
import pandas as pd

raw_dir = Path("data/raw")
results = []

# Alternative names for the COI gene
marker_names = {
    "coi", "cox1", "co1", "cox i", "coxi",
    "cytochrome c oxidase subunit i",
    "cytochrome c oxidase subunit 1"
}

for file in raw_dir.glob("*.gb"):

    for record in SeqIO.parse(file, "genbank"):

        matches = []

        # Inspect annotated genetic features
        for feature in record.features:

            if feature.type not in ["gene", "CDS"]:
                continue

            genes = feature.qualifiers.get("gene", [])
            products = feature.qualifiers.get("product", [])

            annotations = [
                value.lower().strip()
                for value in genes + products
            ]

            if any(name in marker_names
                   for name in annotations):
                matches.append(feature)

        # Prefer coding sequence annotations
        coding_matches = [
            f for f in matches if f.type == "CDS"
        ]

        selected = coding_matches or matches

        if len(selected) == 1:

            feature = selected[0]
            extracted = feature.extract(record.seq)

            status = "COI annotation confirmed"
            sequence = str(extracted)
            location = str(feature.location)

        elif len(selected) > 1:

            status = "Multiple matches - review"
            sequence = ""
            location = ""

        else:

            status = "No matching annotation - review"
            sequence = ""
            location = ""

        results.append({
            "accession": record.id,
            "species": record.annotations.get("organism", ""),
            "original_length_bp": len(record.seq),
            "marker": "COI",
            "marker_status": status,
            "marker_location": location,
            "marker_length_bp": len(sequence),
            "marker_sequence": sequence
        })

df = pd.DataFrame(results)

output = Path("results/qc/marker_verification.csv")
output.parent.mkdir(parents=True, exist_ok=True)

df.to_csv(output, index=False)

print("\nMARKER VERIFICATION SUMMARY")
print("---------------------------")
print(f"Total records: {len(df)}")

print("\nVerification status:")
print(df["marker_status"].value_counts())

print("\nResults:")
print(df[[
    "accession",
    "species",
    "original_length_bp",
    "marker_length_bp",
    "marker_status"
]].to_string(index=False))

print(f"\nResults saved to: {output}")
