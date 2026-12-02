from Bio import AlignIO
from collections import Counter

# Load our aligned sequences
alignment = AlignIO.read(
    "results/phylogeny/COI_aligned.fasta",
    "fasta"
)

length = alignment.get_alignment_length()

print("\nALIGNMENT SUMMARY")
print("-----------------")
print(f"Number of sequences: {len(alignment)}")
print(f"Alignment length: {length} bp")

conserved = 0
variable = 0
gap_columns = 0
comparable = 0

# Examine each alignment position
for i in range(length):

    column = alignment[:, i].upper()

    if "-" in column:
        gap_columns += 1

    if all(base in "ACGT" for base in column):

        comparable += 1
        counts = Counter(column)

        if len(counts) == 1:
            conserved += 1
        else:
            variable += 1

print(f"\nFully comparable positions: {comparable}")
print(f"Conserved positions: {conserved}")
print(f"Variable positions: {variable}")
print(f"Columns containing gaps: {gap_columns}")
print(f"Shared coverage: {comparable / length * 100:.2f}%")

if comparable:
    print(f"Conservation: {conserved / comparable * 100:.2f}%")

print("\nINDIVIDUAL SEQUENCE COVERAGE")
print("----------------------------")

for record in alignment:

    sequence = str(record.seq).upper()
    gaps = sequence.count("-")
    gap_percent = gaps / length * 100

    print(f"{record.id}: {gap_percent:.2f}% gaps")
