from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from pathlib import Path
import pandas as pd

# Load candidate reference sequences
df = pd.read_csv(
    "data/curated/tick_candidate_references.csv",
    keep_default_na=False
)

output_dir = Path("data/fasta")
output_dir.mkdir(parents=True, exist_ok=True)

all_records = []

# Group sequences by species
for species, group in df.groupby("species"):

    species_records = []

    for _, row in group.iterrows():

        sequence = row["marker_sequence"].upper()

        if not sequence:
            continue

        # Create a standardised FASTA identifier
        identifier = (
            row["accession"] + "|" +
            species.replace(" ", "_") + "|COI"
        )

        # Construct FASTA record
        record = SeqRecord(
            Seq(sequence),
            id=identifier,
            description=""
        )

        species_records.append(record)
        all_records.append(record)

    # Export individual species FASTA
    filename = species.replace(" ", "_") + "_COI.fasta"

    filepath = output_dir / filename

    SeqIO.write(species_records, filepath, "fasta")

    print(f"{species}: {len(species_records)} sequences")
    print(f"Saved: {filepath}")

# Export combined reference dataset
combined_file = output_dir / "Australian_ticks_COI.fasta"

SeqIO.write(all_records, combined_file, "fasta")

print("\nFASTA EXPORT SUMMARY")
print("--------------------")
print(f"Total sequences exported: {len(all_records)}")
print(f"Combined FASTA: {combined_file}")
print("\nFASTA generation complete!")
