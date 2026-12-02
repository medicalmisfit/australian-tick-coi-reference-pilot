from Bio import AlignIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment

# Load original alignment
alignment = AlignIO.read(
    "results/phylogeny/COI_aligned.fasta",
    "fasta"
)

original_length = alignment.get_alignment_length()

# Identify positions shared by all sequences
keep_positions = []

for i in range(original_length):

    column = alignment[:, i].upper()

    if all(base in "ACGT" for base in column):
        keep_positions.append(i)

if not keep_positions:
    raise ValueError("No fully comparable positions found.")

# Construct trimmed sequences
trimmed_records = []

for record in alignment:

    trimmed_sequence = "".join(
        str(record.seq[i]).upper()
        for i in keep_positions
    )

    trimmed_records.append(
        SeqRecord(
            Seq(trimmed_sequence),
            id=record.id,
            description=""
        )
    )

# Create trimmed alignment
trimmed_alignment = MultipleSeqAlignment(
    trimmed_records
)

# Save alignment
output = "results/phylogeny/COI_trimmed.fasta"

AlignIO.write(trimmed_alignment, output, "fasta")

# Save retained positions for reproducibility
with open("results/phylogeny/retained_positions.csv", "w") as file:

    file.write("trimmed_position,original_position\n")

    for index, position in enumerate(keep_positions, start=1):
        file.write(f"{index},{position + 1}\n")

# Print summary
print("\nTRIMMING SUMMARY")
print("----------------")
print(f"Sequences retained: {len(trimmed_alignment)}")
print(f"Original length: {original_length} bp")
print(f"Trimmed length: {len(keep_positions)} bp")
print(f"Positions removed: {original_length - len(keep_positions)}")
print(f"Saved to: {output}")
