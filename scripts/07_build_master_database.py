import pandas as pd
from pathlib import Path

# Load our existing datasets
metadata = pd.read_csv(
    "data/curated/tick_metadata.csv",
    keep_default_na=False
)

qc = pd.read_csv(
    "results/qc/tick_quality_control.csv",
    keep_default_na=False
)

markers = pd.read_csv(
    "results/qc/marker_verification.csv",
    keep_default_na=False
)

taxonomy = pd.read_csv(
    "results/qc/taxonomy_verification.csv",
    keep_default_na=False
)

# Check accession uniqueness before merging
for name, table in [
    ("Metadata", metadata),
    ("QC", qc),
    ("Markers", markers)
]:
    if table["accession"].duplicated().any():
        raise ValueError(
            f"{name} contains duplicate accessions. Review before merging."
        )

# Combine metadata and preliminary QC
master = metadata.merge(
    qc[[
        "accession",
        "gc_percent",
        "ambiguous_percent",
        "missing_metadata_count",
        "qc_notes",
        "qc_status"
    ]],
    on="accession",
    how="left",
    validate="one_to_one"
)

# Add verified marker information
master = master.merge(
    markers[[
        "accession",
        "marker_status",
        "marker_location",
        "marker_length_bp",
        "marker_sequence"
    ]],
    on="accession",
    how="left",
    validate="one_to_one"
)

# Add taxonomy information
master = master.merge(
    taxonomy,
    left_on="species",
    right_on="original_name",
    how="left",
    validate="many_to_one"
)

# Calculate ambiguity in extracted COI sequences
def ambiguity_percent(sequence):

    if not isinstance(sequence, str) or not sequence:
        return None

    ambiguous = sum(
        base not in "ACGT"
        for base in sequence.upper()
    )

    return round(ambiguous / len(sequence) * 100, 2)

master["marker_ambiguous_percent"] = (
    master["marker_sequence"].apply(ambiguity_percent)
)

# Flag identical extracted marker sequences
master["identical_marker"] = (
    master["marker_sequence"].fillna("").ne("")
    & master["marker_sequence"].fillna("").str.upper()
    .duplicated(keep=False)
)

# Assess suitability for preliminary reference use
def assess_record(row):

    flags = []

    if row["marker_status"] != "COI annotation confirmed":
        flags.append("Marker verification required")

    if row["taxonomy_status"] != "Name matches NCBI":
        flags.append("Taxonomy review required")

    if not 300 <= row["marker_length_bp"] <= 1600:
        flags.append("Marker length review")

    if pd.isna(row["marker_ambiguous_percent"]):
        flags.append("Missing marker sequence")

    elif row["marker_ambiguous_percent"] > 1:
        flags.append("High marker ambiguity")

    return "; ".join(flags) if flags else "No major flags"

master["final_qc_notes"] = master.apply(
    assess_record, axis=1
)

master["reference_status"] = master["final_qc_notes"].apply(
    lambda notes: "Candidate reference"
    if notes == "No major flags"
    else "Manual review"
)

# Save master database
output_dir = Path("data/curated")
output_dir.mkdir(parents=True, exist_ok=True)

master.to_csv(
    output_dir / "tick_master_database.csv",
    index=False
)

# Save candidate reference records separately
candidates = master[
    master["reference_status"] == "Candidate reference"
]

candidates.to_csv(
    output_dir / "tick_candidate_references.csv",
    index=False
)

# Save records requiring manual review
review = master[
    master["reference_status"] == "Manual review"
]

review.to_csv(
    output_dir / "tick_manual_review.csv",
    index=False
)

# Print database summary
print("\nMASTER DATABASE SUMMARY")
print("-----------------------")
print(f"Total records: {len(master)}")
print(f"Candidate references: {len(candidates)}")
print(f"Manual review: {len(review)}")

print("\nRecords by species and status:")
print(pd.crosstab(
    master["species"],
    master["reference_status"]
))

print("\nRecords requiring manual review:")
print(review[[
    "accession",
    "species",
    "final_qc_notes"
]].to_string(index=False))

print("\nMaster database successfully created!")
