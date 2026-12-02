from pathlib import Path
import pandas as pd

# Load our extracted metadata
df = pd.read_csv("data/curated/tick_metadata.csv",
                 keep_default_na=False)

# Calculate ambiguous nucleotide counts
df["ambiguous_bases"] = df["sequence"].apply(
    lambda seq: sum(base not in "ACGT"
                    for base in seq.upper())
)

# Calculate percentage of ambiguous bases
df["ambiguous_percent"] = (
    df["ambiguous_bases"]
    / df["sequence_length_bp"] * 100
).round(2)

# Calculate GC content
df["gc_percent"] = df["sequence"].apply(
    lambda seq: round(
        (seq.upper().count("G") +
         seq.upper().count("C")) /
        len(seq) * 100, 2
    ) if seq else 0
)

# Identify duplicate accessions
df["duplicate_accession"] = df.duplicated(
    subset=["accession"], keep=False
)

# Identify identical sequences
df["identical_sequence"] = (
    df["sequence"].str.upper().duplicated(keep=False)
)

# Check metadata completeness
metadata_fields = [
    "host",
    "country_locality",
    "collection_date",
    "specimen_voucher",
    "publication"
]

df["missing_metadata_count"] = (
    df[metadata_fields].eq("").sum(axis=1)
)

# Assign preliminary QC flags
def quality_check(row):

    flags = []

    if row["sequence_length_bp"] < 300:
        flags.append("Short sequence")

    if row["sequence_length_bp"] > 1600:
        flags.append("Possible extended region or genome")

    if row["ambiguous_percent"] > 1:
        flags.append("High ambiguity")

    if row["duplicate_accession"]:
        flags.append("Duplicate accession")

    if row["identical_sequence"]:
        flags.append("Identical sequence")

    if row["missing_metadata_count"] > 0:
        flags.append("Incomplete metadata")

    return "; ".join(flags) if flags else "No flags"

df["qc_notes"] = df.apply(quality_check, axis=1)

df["qc_status"] = df["qc_notes"].apply(
    lambda notes: "Preliminary pass"
    if notes == "No flags" else "Review"
)

# Save QC results
output_dir = Path("results/qc")
output_dir.mkdir(parents=True, exist_ok=True)

df.to_csv(
    output_dir / "tick_quality_control.csv",
    index=False
)

# Print summary
print("\nQUALITY CONTROL SUMMARY")
print("-----------------------")
print(f"Total records: {len(df)}")

print("\nQC status:")
print(df["qc_status"].value_counts())

print("\nSequence length statistics:")
print(df["sequence_length_bp"].describe())

print("\nGC content by species:")
print(df.groupby("species")["gc_percent"].mean())

print("\nRecords requiring review:")
print(df.loc[
    df["qc_status"] == "Review",
    ["accession", "species", "qc_notes"]
].to_string(index=False))

print("\nQC report saved successfully!")
