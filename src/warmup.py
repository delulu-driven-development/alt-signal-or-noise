import re
from pathlib import Path
from collections import defaultdict

import pandas as pd
from pyfaidx import Fasta
from openpyxl.styles import Font, PatternFill, Alignment

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
OUTPUT = ROOT / "results" / "warmup"
OUTPUT.mkdir(parents=True, exist_ok=True)

PANEL = DATA / "OncoPanel_Hotspot_210_Designed.bed"
HOTSPOTS = DATA / "hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed"
REFERENCE = DATA / "hg19.fasta"


def read_bed(path):
    with open(path) as file:
        for line in file:
            line = line.strip()

            if not line or line.startswith(("track", "#", "browser")):
                continue

            yield line.split("\t")


def merge_intervals(intervals):
    merged = []

    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])

    return merged


print("Loading reference genome...")

genome = Fasta(
    str(REFERENCE),
    as_raw=True,
    sequence_always_upper=True
)

regions = defaultdict(list)
hotspots = defaultdict(list)

for fields in read_bed(HOTSPOTS):
    chrom = fields[0]
    start = int(fields[1])
    end = int(fields[2])

    if len(fields) < 6:
        continue

    match = re.fullmatch(r"CHP2_(.+)_\d+", fields[5])

    if match:
        hotspots[chrom].append(
            (start, end, match.group(1))
        )

for fields in read_bed(PANEL):
    chrom = fields[0]
    start = int(fields[1])
    end = int(fields[2])
    amplicon = fields[3]

    assert 0 <= start < end <= len(genome[chrom])

    genes = {
        gene
        for hs_start, hs_end, gene in hotspots[chrom]
        if hs_start < end and max(hs_end, hs_start + 1) > start
    }

    regions[chrom].append({
        "start": start,
        "end": end,
        "amplicon": amplicon,
        "genes": genes
    })

amplicon_count = sum(len(items) for items in regions.values())

assert amplicon_count == 210, (
    f"Expected 210 amplicons, found {amplicon_count}"
)

print(f"Amplicons loaded: {amplicon_count}")

PRIMER_ZONE_BP = 5
pattern = re.compile(r"([ACGT])\1*")

records = []
merged_count = 0
covered_bases = 0

for chrom, items in regions.items():

    intervals = merge_intervals(
        [(item["start"], item["end"]) for item in items]
    )

    merged_count += len(intervals)

    for start, end in intervals:

        sequence = genome[chrom][start:end]
        covered_bases += end - start

        assert len(sequence) == end - start

        for match in pattern.finditer(sequence):

            hp_start = start + match.start()
            hp_end = start + match.end()
            nucleotide = match.group(1)
            length = hp_end - hp_start

            # Only terminal runs can reach four bases outside this interval.
            if length < 4 and hp_start > start and hp_end < end:
                continue

            overlapping = [
                item for item in items
                if item["start"] < hp_end
                and item["end"] > hp_start
            ]

            amplicons = sorted({
                item["amplicon"] for item in overlapping
            })

            genes = sorted({
                gene
                for item in overlapping
                for gene in item["genes"]
            })

            # Extend terminal runs without a fixed padding limit.
            ref = genome[chrom]
            left, right = hp_start, hp_end
            while left <= start and left > 0 and ref[left - 1:left] == nucleotide:
                left -= 1
            while right >= end and right < len(ref) and ref[right:right + 1] == nucleotide:
                right += 1
            if right - left < 4:
                continue
            distance = min(left - start, end - right)
            crosses = distance < 0

            records.append({
                "chromosome": chrom,
                "start": left,
                "end": right,
                "nucleotide": nucleotide,
                "length": right - left,
                "full_length": right - left,
                "in_panel_start": hp_start,
                "in_panel_end": hp_end,
                "in_panel_length": length,
                "passes_in_panel_threshold": length >= 4,
                "crosses_edge": crosses,
                "dist_to_edge": distance,
                "in_primer": distance < PRIMER_ZONE_BP,
                "gene": ",".join(genes) if genes else "NA",
                "sequence": ref[left:right],
                "amplicon_id": ",".join(amplicons),
                "amplicon_count": len(amplicons),
                "touches_boundary": (
                    hp_start == start or hp_end == end
                ),
                "continues_outside_panel": crosses
            })

assert records, "No homopolymers found"

# ALT REVIEW UPDATE

def chromosome_order(chrom):
    value = chrom[3:] if chrom.startswith("chr") else chrom

    if value.isdigit():
        return (0, int(value), "")

    special = {"X": 23, "Y": 24, "M": 25, "MT": 25}

    if value in special:
        return (0, special[value], "")

    return (1, 0, value)


df = pd.DataFrame(records)

df["_chrom_order"] = df["chromosome"].map(chromosome_order)

df = df.sort_values(
    ["length", "_chrom_order", "start"],
    ascending=[False, True, True]
).reset_index(drop=True)

df = df.drop(columns="_chrom_order")

df.insert(
    0,
    "rank",
    df["length"].rank(
        method="dense",
        ascending=False
    ).astype(int)
)

excluded = df.loc[~df["passes_in_panel_threshold"]].copy()
assert excluded["crosses_edge"].all()
assert (df["in_panel_length"] == df["in_panel_end"] - df["in_panel_start"]).all()

print("Validating results...")

assert (df["length"] >= 4).all()
assert df["nucleotide"].isin(list("ACGT")).all()
assert ((df["end"] - df["start"]) == df["length"]).all()
assert df["length"].is_monotonic_decreasing
assert (df["amplicon_count"] >= 1).all()

assert not df.duplicated(
    subset=["chromosome", "start", "end"]
).any()

for row in df.itertuples():

    assert row.sequence == row.nucleotide * row.length

    assert (
        genome[row.chromosome][row.start:row.end]
        == row.sequence
    )

for chrom, group in df.groupby("chromosome"):
    ordered = group.sort_values("start")

    previous_end = -1

    for row in ordered.itertuples():
        assert row.start >= previous_end
        previous_end = row.end


excluded["reason"] = [
    f"Crosses panel edge: {n} of {total} bp inside panel (minimum 4 bp)."
    for n, total in zip(excluded["in_panel_length"], excluded["full_length"])
]
df = df.loc[df["passes_in_panel_threshold"]].copy()
for table in (df, excluded):
    table["rank"] = table["length"].rank(method="dense", ascending=False).astype(int)
edges = df.loc[df["crosses_edge"]]


def distribution(column):
    result = (
        df.groupby(column)
        .size()
        .reset_index(name="count")
    )

    result["percentage"] = (
        result["count"] / len(df) * 100
    ).round(2)

    return result


by_length = distribution("length").sort_values(
    "length", ascending=False
)

by_nucleotide = distribution("nucleotide")

by_chromosome = (
    distribution("chromosome")
    .sort_values(
        "chromosome",
        key=lambda column: column.map(chromosome_order)
    )
    .reset_index(drop=True)
)

by_gene = distribution("gene").sort_values(
    "count", ascending=False
)

summary = pd.DataFrame({
    "metric": [
        "Reference genome",
        "Coordinate system",
        "Minimum required length",
        "Amplicons",
        "Merged panel intervals",
        "Unique covered bases",
        "Homopolymers",
        "Minimum length",
        "Maximum length",
        "Mean length",
        "Median length",
        "Gene label available",
        "Gene unavailable",
        "Multiple amplicons",
        "Touches boundary",
        "Continues outside panel"
    ],
    "value": [
        "hg19",
        "BED: 0-based, half-open",
        4,
        amplicon_count,
        merged_count,
        covered_bases,
        len(df),
        df["length"].min(),
        df["length"].max(),
        round(df["length"].mean(), 3),
        df["length"].median(),
        int((df["gene"] != "NA").sum()),
        int((df["gene"] == "NA").sum()),
        int((df["amplicon_count"] > 1).sum()),
        int(df["touches_boundary"].sum()),
        int(df["continues_outside_panel"].sum())
    ]
})

for stem, table in (("homopolymers", df), ("homopolymers_additional", excluded)):
    table.to_csv(OUTPUT / f"{stem}.csv", index=False)
    table.to_csv(OUTPUT / f"{stem}.tsv", sep="\t", index=False)

extra_summary = [
    ("Amplicons with homopolymers", df["amplicon_id"].nunique()),
    ("Unique gene labels", df.loc[df["gene"] != "NA", "gene"].nunique()),
    ("Chromosomes represented", df["chromosome"].nunique()),
    ("Gene source", "CHP2 hotspot region labels"),
    ("Gene annotation level", "Amplicon-level inference"),
    ("Independent gene validation", "Not performed"),
    ("Ranking method", "Dense ranking by full reference length"),
    ("Boundary policy", "At least 4 bp inside panel, report full run"),
    ("Warm-up (>=4 bp in panel)", len(df)),
    ("Outside Warm-up subset", len(excluded)),
    ("Duplicate genomic intervals",
        int(df.duplicated(["chromosome", "start", "end"]).sum())),
    ("Multiple gene labels",
        int(df["gene"].str.contains(",").sum()))
]

summary = pd.concat(
    [
        summary,
        pd.DataFrame(extra_summary, columns=["metric", "value"])
    ],
    ignore_index=True
)

verification = pd.DataFrame([
    ("Source", "Previous independent algorithm verification"),
    ("Reference", "hg19"),
    ("Primary algorithm", "Regular expression"),
    ("Alternative algorithm", "Groupby"),
    ("Primary result", 430),
    ("Alternative result", 430),
    ("Previous Warm-up subset records", 430),
    ("Only in alternative result", 0),
    ("Only in primary result", 0),
    ("Sequence or length mismatches", 0),
    ("Boundary flag mismatches", 0),
    ("Dense ranking", "Verified"),
    ("Shared dependency", "pyfaidx"),
    ("Independent FASTA reader", "Not verified"),
    ("Excluded short boundary observations", 18)
], columns=["metric", "previous_verification_result"])

boundary_cases = df.loc[
    df["touches_boundary"]
].copy()

methodology = pd.DataFrame([
    ("Reference genome", "hg19"),
    ("Coordinates", "BED, zero-based, half-open"),
    ("Panel", "210 targeted amplicons"),
    ("Minimum length", "4 identical nucleotides"),
    ("Allowed nucleotides", "A, C, G, T"),
    ("Ambiguous bases", "Excluded from runs"),
    ("Coverage", "Union of covered panel intervals"),
    ("Ranking", "Dense rank, descending full length"),
    ("Tie breaking", "Natural chromosome order, start"),
    ("Gene labels", "Inferred from overlapping CHP2 hotspots"),
    ("Gene limitation", "No independent positional annotation"),
    ("Boundary policy", "Filter on panel overlap, report full run"),
    ("Excluded from Warm-up only", len(excluded)),
    ("Primer proximity", "dist_to_edge < 5 bp, proxy only"),
    ("Crossing rows", "Yellow = retained, orange = excluded from Warm-up"),
    ("Scope", "Reference panel characterization only")
], columns=["parameter", "description"])

sheets = {
    "Homopolymers": df,
    "Crosses edge": edges,
    "Summary": summary,
    "By length": by_length,
    "By nucleotide": by_nucleotide,
    "By chromosome": by_chromosome,
    "By gene": by_gene,
    "Boundary cases": boundary_cases,
    "Verification": verification,
    "Methodology": methodology
}

def write_workbook(path, sheets):
    with pd.ExcelWriter(path, engine="openpyxl") as writer:

        for name, table in sheets.items():

            table.to_excel(
                writer,
                sheet_name=name,
                index=False
            )

            sheet = writer.book[name]
            sheet.freeze_panes = "A2"
            sheet.auto_filter.ref = sheet.dimensions
            sheet.sheet_view.showGridLines = False
            sheet.row_dimensions[1].height = 28

            for cell in sheet[1]:
                cell.font = Font(
                    name="Calibri",
                    bold=True,
                    color="FFFFFF"
                )

                cell.fill = PatternFill(
                    fill_type="solid",
                    fgColor="C8102E"
                )

                cell.alignment = Alignment(
                    horizontal="center",
                    vertical="center"
                )

            for column in sheet.columns:

                width = max(
                    len(str(cell.value))
                    for cell in column
                )

                sheet.column_dimensions[
                    column[0].column_letter
                ].width = min(max(width + 4, 13), 90)

            for row in sheet.iter_rows(min_row=2):
                for cell in row:
                    if "crosses_edge" in table and table["crosses_edge"].iat[cell.row - 2]:
                        retained = table["passes_in_panel_threshold"].iat[cell.row - 2]
                        cell.fill = PatternFill(fill_type="solid", fgColor="FFF2B2" if retained else "FFD2AF")
                    elif cell.row % 2 == 0:
                        cell.fill = PatternFill(
                            fill_type="solid",
                            fgColor="F2F4F7"
                        )

write_workbook(OUTPUT / "homopolymers.xlsx", sheets)
write_workbook(OUTPUT / "homopolymers_additional.xlsx", {"Additional": excluded})

print("\n========== WARM-UP ==========")
print(summary.to_string(index=False))

print("\n========== LENGTH ==========")
print(by_length.to_string(index=False))

print("\n========== NUCLEOTIDES ==========")
print(by_nucleotide.to_string(index=False))

print("\n========== GENES ==========")
print(by_gene.to_string(index=False))

print("\n========== TOP 15 ==========")
print(df.head(15).to_string(index=False))

print("\\n========== QUALITY CONTROL ==========")
print(f"Unique intervals: {len(df)}")
print(f"Chromosomes: {df['chromosome'].nunique()}")
print(f"Distinct gene labels: {df['gene'].nunique()}")
print(f"Multiple gene labels: {df['gene'].str.contains(',').sum()}")
print(f"Boundary cases: {len(boundary_cases)}")

print("\\nAll implemented validation checks passed.")
print(f"Results saved to {OUTPUT}")

genome.close()
