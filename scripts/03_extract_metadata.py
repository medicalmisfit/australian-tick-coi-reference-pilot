from Bio import SeqIO
from pathlib import Path
import pandas as pd

# Define input and output locations
raw_dir = Path("data/raw")
output_dir = Path("data/curated")

output_dir.mkdir(parents=True, exist_ok=True)

# Store extracted records
records = []

# Read each GenBank file
for file in raw_dir.glob("*.gb"):

    print(f"Processing: {file.name}")

    for record in SeqIO.parse(file, "genbank"):

        # Extract source metadata
        source = {}

        for feature in record.features:
            if feature.type == "source":
                source = feature.qualifiers
                break

        # Extract publication information
        references = record.annotations.get("references", [])

        publication = "; ".join(
            ref.title for ref in references if ref.title
        )

        # Create database entry
        entry = {
            "accession": record.id,
            "species": record.annotations.get("organism", ""),
            "description": record.description,
            "target_marker": "COI",
            "sequence_length_bp": len(record.seq),
            "host": source.get("host", [""])[0],
            "country_locality": source.get(
                "geo_loc_name",
                source.get("country", [""])
            )[0],
            "collection_date": source.get(
                "collection_date", [""]
            )[0],
            "isolate": source.get("isolate", [""])[0],
            "specimen_voucher": source.get(
                "specimen_voucher", [""]
            )[0],
            "publication": publication,
            "sequence": str(record.seq),
            "source_file": file.name
        }

        records.append(entry)

# Convert records into a dataframe
df = pd.DataFrame(records)

# Save as CSV
output_file = output_dir / "tick_metadata.csv"
df.to_csv(output_file, index=False)

print("\nMetadata extraction complete!")
print(f"Total records: {len(df)}")
print(f"Database saved to: {output_file}")

if not df.empty:
    print("\nRecords per species:")
    print(df["species"].value_counts())
