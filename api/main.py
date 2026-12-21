from fastapi import FastAPI, Query
import csv
import json
import math
from pathlib import Path

app = FastAPI(
    title="TReXomeDB API",
    description="Public, read-only access to UniProt-annotated protein tandem repeat domains "
                "mapped to Ensembl exons.",
)

# -----------------------------
# Load source files
# -----------------------------
BASE_DIR = Path(__file__).resolve().parent.parent

DATA_PATH = BASE_DIR / "docs" / "all_annotated_repeats.json"
CSV_PATH = BASE_DIR / "docs" / "DCRT_Gene_list_July_2025.csv"

with open(DATA_PATH, encoding="utf-8") as f:
    repeats_data = json.load(f)

gene_eligibility = {}
with open(CSV_PATH, encoding="utf-8") as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        gene = (row.get("Entity Name") or "").strip()
        eligibility = (row.get("Eligibility") or "").strip()
        if gene:
            gene_eligibility[gene] = eligibility if eligibility else "N/A"

# Repeat type assessment (one line per repeat type: repeat_type, assessment)
ASSESSMENT_PATH = BASE_DIR / "docs" / "repeat_type_assessment.csv"
repeat_type_assessment = {}
if ASSESSMENT_PATH.exists():
    with open(ASSESSMENT_PATH, encoding="utf-8") as f:
        reader = csv.reader(f)
        next(reader, None)
        for row in reader:
            if len(row) >= 2 and row[0].strip() and row[1].strip():
                repeat_type_assessment[row[0].strip()] = row[1].strip()


# -----------------------------
# Helpers
# -----------------------------
def assessment_for(repeat_type):
    """Repeat type assessment label for one repeat type (None if the file is missing)."""
    if not repeat_type_assessment:
        return None
    return repeat_type_assessment.get(repeat_type or "Unknown", "Unclear")


def safe_lower(value):
    if value is None:
        return ""
    return str(value).strip().lower()


def to_int_list(value):
    """blockSizes and chromStarts are lists for some records and a plain string for others."""
    if value is None:
        return []
    if isinstance(value, list):
        return [int(v) for v in value]
    return [int(v) for v in str(value).split(",") if v.strip() != ""]


def repeat_blocks(item):
    """
    Genomic blocks of a repeat as 1-based inclusive (start, end) pairs.
    In UCSC data the last block must end at chromEnd; if the stored offset of the
    last block is inconsistent with that, the offset is corrected.
    """
    chrom_start = item.get("chromStart")
    chrom_end = item.get("chromEnd")
    sizes = to_int_list(item.get("blockSizes"))
    starts = to_int_list(item.get("chromStarts"))
    if chrom_start is None or not sizes or len(sizes) != len(starts):
        return []
    if chrom_end is not None and chrom_start + starts[-1] + sizes[-1] != chrom_end:
        starts[-1] = chrom_end - chrom_start - sizes[-1]
    return [(chrom_start + offset + 1, chrom_start + offset + size) for offset, size in zip(starts, sizes)]


def merged_length(intervals):
    """Total length covered by a set of inclusive intervals, counting overlaps once."""
    covered = 0
    current_start = current_end = None
    for start, end in sorted(intervals):
        if current_end is None or start > current_end + 1:
            if current_end is not None:
                covered += current_end - current_start + 1
            current_start, current_end = start, end
        elif end > current_end:
            current_end = end
    if current_end is not None:
        covered += current_end - current_start + 1
    return covered


def overlap_percentage(covered, exon_length):
    """Percentage of the exon (end - start + 1) that is covered; None if there is no overlap."""
    if covered <= 0 or exon_length <= 0:
        return None
    return math.floor(min(100.0, covered / exon_length * 100) * 100 + 0.5) / 100


# -----------------------------
# Pre-compute exon level information (once, at start-up)
# -----------------------------
def primary_transcripts():
    """
    The transcript shown for each protein on the website: the first canonical transcript
    (repeats taken in protein order); if there is none, the first transcript.
    """
    by_protein = {}
    for item in repeats_data:
        by_protein.setdefault(item.get("uniProtId"), []).append(item)

    result = {}
    for uniprot_id, items in by_protein.items():
        items = sorted(items, key=lambda r: r.get("protein_start") or 0)
        chosen = None
        for item in items:
            for transcript in item.get("ensembl_exon_info", {}).get("transcripts", []):
                if transcript.get("is_canonical"):
                    chosen = transcript.get("transcript_id")
                    break
            if chosen:
                break
        if not chosen:
            for item in items:
                transcripts = item.get("ensembl_exon_info", {}).get("transcripts", [])
                if transcripts:
                    chosen = transcripts[0].get("transcript_id")
                    break
        result[uniprot_id] = chosen
    return result


PRIMARY_TRANSCRIPT = primary_transcripts()


def resolve_frame_status(exon):
    """
    in_frame / out_of_frame only make sense for an exon with coding sequence on both sides.
    An exon that contains the start of the coding sequence (5' UTR, or an exon that begins at
    residue 1) or its end (3' UTR) is labelled as such, because skipping it would remove the
    start or stop codon. The original label is kept as frame_status_original.
    """
    if exon.get("coding_status") == "non_coding":
        return "non_coding"
    utr = exon.get("utr_status") or ""
    has_5 = "5'" in utr
    has_3 = "3'" in utr
    if has_5 and has_3:
        return "start_and_stop_codon"
    if has_5:
        return "start_codon"
    if has_3:
        return "stop_codon"
    protein_start = exon.get("protein_start")
    starts_protein = protein_start == 1 or (isinstance(protein_start, list) and 1 in protein_start)
    if exon.get("coding_status") == "fully_coding" and starts_protein:
        return "start_codon"
    return exon.get("frame_status")


def relabel_frame_status():
    for item in repeats_data:
        for transcript in item.get("ensembl_exon_info", {}).get("transcripts", []):
            for exon in transcript.get("containing_exons", []):
                if "frame_status_original" not in exon:
                    exon["frame_status_original"] = exon.get("frame_status")
                exon["frame_status"] = resolve_frame_status(exon)


relabel_frame_status()


def assign_repeat_labels():
    """
    Number the repeats the same way as the website: by position in the protein, counted per repeat
    type, so the third ANK repeat of a protein is ANK3.
    """
    by_protein = {}
    for item in repeats_data:
        by_protein.setdefault(item.get("uniProtId"), []).append(item)
    for items in by_protein.values():
        items.sort(key=lambda r: r.get("protein_start") or 0)
        counters = {}
        for item in items:
            repeat_type = item.get("repeatType") or "Unknown"
            counters[repeat_type] = counters.get(repeat_type, 0) + 1
            item["repeat_number"] = counters[repeat_type]
            item["repeat_label"] = f"{repeat_type}{counters[repeat_type]}"


assign_repeat_labels()


def build_exon_stats():
    """
    For every (UniProt entry, transcript, exon): the repeats that overlap the exon, whether any of
    them is spanning (blockCount > 1) or non-spanning (blockCount == 1), and the part of the exon
    covered by all of them together. The overlap stored for each repeat/exon pair in the nested
    records is recalculated at the same time (1-based inclusive coordinates, exon length = end - start + 1).
    """
    stats = {}
    for item in repeats_data:
        uniprot_id = item.get("uniProtId")
        repeat_key = (item.get("protein_start"), item.get("protein_end"))
        blocks = repeat_blocks(item)
        block_count = item.get("blockCount")

        for transcript in item.get("ensembl_exon_info", {}).get("transcripts", []):
            transcript_id = transcript.get("transcript_id")
            for exon in transcript.get("containing_exons", []):
                exon_start = exon.get("exon_start")
                exon_end = exon.get("exon_end")
                exon_length = exon_end - exon_start + 1

                pieces = []
                for block_start, block_end in blocks:
                    piece_start = max(block_start, exon_start)
                    piece_end = min(block_end, exon_end)
                    if piece_end >= piece_start:
                        pieces.append((piece_start, piece_end))

                own_overlap = merged_length(pieces)
                exon["overlap_bp"] = own_overlap if own_overlap > 0 else None
                exon["overlap_percentage"] = overlap_percentage(own_overlap, exon_length)

                entry = stats.setdefault(
                    (uniprot_id, transcript_id, exon.get("exon_id")),
                    {
                        "repeats": set(),
                        "has_spanning": False,
                        "has_non_spanning": False,
                        "pieces": [],
                        "length": exon_length,
                    },
                )
                entry["repeats"].add(repeat_key)
                entry["pieces"].extend(pieces)
                if block_count == 1:
                    entry["has_non_spanning"] = True
                elif block_count is not None and block_count > 1:
                    entry["has_spanning"] = True

    for entry in stats.values():
        covered = merged_length(entry["pieces"])
        entry["overlap_bp"] = covered if covered > 0 else None
        entry["overlap_percentage"] = overlap_percentage(covered, entry["length"])
        entry["repeat_count"] = len(entry["repeats"])
        del entry["pieces"], entry["repeats"]

    # Exon length and the overlap with all repeats together, added to every nested exon record.
    # (overlap_bp / overlap_percentage in the nested record refer to that one repeat only.)
    for item in repeats_data:
        uniprot_id = item.get("uniProtId")
        for transcript in item.get("ensembl_exon_info", {}).get("transcripts", []):
            for exon in transcript.get("containing_exons", []):
                entry = stats[(uniprot_id, transcript.get("transcript_id"), exon.get("exon_id"))]
                exon["exon_length"] = entry["length"]
                exon["exon_overlap_bp"] = entry["overlap_bp"]
                exon["exon_overlap_percentage"] = entry["overlap_percentage"]
    return stats


EXON_STATS = build_exon_stats()


def flatten_repeat_exon_matches():
    """
    Create one row per repeat-exon match.
    """
    results = []

    for item in repeats_data:
        gene = item.get("geneName", "Unknown")
        uniprot_id = item.get("uniProtId")

        for transcript in item.get("ensembl_exon_info", {}).get("transcripts", []):
            transcript_id = transcript.get("transcript_id")

            for exon in transcript.get("containing_exons", []):
                stats = EXON_STATS[(uniprot_id, transcript_id, exon.get("exon_id"))]
                results.append({
                    "gene": gene,
                    "uniprot_id": uniprot_id,
                    "repeat_type": item.get("repeatType"),
                    "repeat_label": item.get("repeat_label"),
                    "repeat_number": item.get("repeat_number"),
                    "repeat_type_assessment": assessment_for(item.get("repeatType")),
                    "status": item.get("status"),
                    "chrom": item.get("chrom"),
                    "chrom_start": item.get("chromStart"),
                    "chrom_end": item.get("chromEnd"),
                    "protein_start": item.get("protein_start"),
                    "protein_end": item.get("protein_end"),
                    "block_count": item.get("blockCount"),
                    "eligibility": gene_eligibility.get(gene, "N/A"),
                    "transcript_id": transcript_id,
                    "is_canonical_transcript": transcript.get("is_canonical"),
                    "is_primary_transcript": transcript_id == PRIMARY_TRANSCRIPT.get(uniprot_id),
                    "exon_id": exon.get("exon_id"),
                    "exon_number": exon.get("exon_number"),
                    "frame_status": exon.get("frame_status"),
                    "coding_status": exon.get("coding_status"),
                    "exon_start": exon.get("exon_start"),
                    "exon_end": exon.get("exon_end"),
                    "exon_length": stats["length"],
                    "repeat_overlap_bp": exon.get("overlap_bp"),
                    "repeat_overlap_percentage": exon.get("overlap_percentage"),
                    "exon_repeat_count": stats["repeat_count"],
                    "exon_has_spanning_repeat": stats["has_spanning"],
                    "exon_has_non_spanning_repeat": stats["has_non_spanning"],
                    "exon_overlap_bp": stats["overlap_bp"],
                    "exon_overlap_percentage": stats["overlap_percentage"],
                    "source": item,
                })

    return results


ALL_REPEAT_EXON_MATCHES = flatten_repeat_exon_matches()


def is_candidate(row):
    """
    The exons starred by default on the website: primary transcript, in-frame, fully coding,
    contains only non-spanning repeats (at least one), and exactly one repeat.
    """
    return (
        row["is_primary_transcript"]
        and row["frame_status"] == "in_frame"
        and row["coding_status"] == "fully_coding"
        and row["exon_has_non_spanning_repeat"]
        and not row["exon_has_spanning_repeat"]
        and row["exon_repeat_count"] == 1
    )


def is_single_repeat_exon(row):
    """Older, broader filter: in-frame, fully coding exon with exactly one repeat (spanning or not)."""
    return (
        row["frame_status"] == "in_frame"
        and row["coding_status"] == "fully_coding"
        and row["exon_repeat_count"] == 1
    )


for _row in ALL_REPEAT_EXON_MATCHES:
    _row["is_candidate_exon"] = is_candidate(_row)


def build_protein_summaries():
    """
    One summary per UniProt entry, built from all repeat records
    (including proteins without exon information).
    """
    proteins = {}

    for item in repeats_data:
        key = item.get("uniProtId")
        if not key:
            continue

        gene = item.get("geneName", "Unknown")
        if key not in proteins:
            proteins[key] = {
                "gene": gene,
                "uniprot_id": key,
                "repeat_type": item.get("repeatType"),
                "status": item.get("status"),
                "chrom": item.get("chrom"),
                "eligibility": gene_eligibility.get(gene, "N/A"),
                "repeat_count": 0,
                "transcript_ids": set(),
                "exon_ids": set(),
                "exon_numbers": set(),
                "has_in_frame_exons": False,
                "has_fully_coding_exons": False,
                "has_single_repeat_exon": False,
                "has_candidate_exon": False,
                "source_repeats": [],
                "_seen_repeats": set(),
            }

        protein = proteins[key]
        repeat_identifier = (item.get("protein_start"), item.get("protein_end"), item.get("position"))
        if repeat_identifier not in protein["_seen_repeats"]:
            protein["_seen_repeats"].add(repeat_identifier)
            protein["repeat_count"] += 1
            protein["source_repeats"].append(item)

    for row in ALL_REPEAT_EXON_MATCHES:
        protein = proteins.get(row["uniprot_id"])
        if protein is None:
            continue
        protein["transcript_ids"].add(row["transcript_id"])
        protein["exon_ids"].add(row["exon_id"])
        protein["exon_numbers"].add(row["exon_number"])
        if row["frame_status"] == "in_frame":
            protein["has_in_frame_exons"] = True
        if row["coding_status"] == "fully_coding":
            protein["has_fully_coding_exons"] = True
        if is_single_repeat_exon(row):
            protein["has_single_repeat_exon"] = True
        if row["is_candidate_exon"]:
            protein["has_candidate_exon"] = True

    for protein in proteins.values():
        type_counts = {}
        for repeat in protein["source_repeats"]:
            repeat_type = repeat.get("repeatType") or "Unknown"
            type_counts[repeat_type] = type_counts.get(repeat_type, 0) + 1
        protein["repeat_types"] = [
            {
                "repeat_type": repeat_type,
                "count": count,
                "repeat_type_assessment": assessment_for(repeat_type),
            }
            for repeat_type, count in sorted(type_counts.items(), key=lambda x: (-x[1], x[0]))
        ]
        del protein["_seen_repeats"]
        protein["transcript_ids"] = sorted(x for x in protein["transcript_ids"] if x is not None)
        protein["exon_ids"] = sorted(x for x in protein["exon_ids"] if x is not None)
        protein["exon_numbers"] = sorted(x for x in protein["exon_numbers"] if x is not None)

    return list(proteins.values())


PROTEIN_SUMMARIES = build_protein_summaries()


def paginate(results, page, page_size):
    total_results = len(results)
    total_pages = math.ceil(total_results / page_size) if total_results > 0 else 0
    start_idx = (page - 1) * page_size
    return {
        "page": page,
        "page_size": page_size,
        "total_results": total_results,
        "total_pages": total_pages,
        "results": results[start_idx:start_idx + page_size],
    }


# -----------------------------
# Endpoints
# -----------------------------
@app.get("/")
def root():
    return {"message": "TReXomeDB API is running"}


@app.get("/api/repeats/raw")
def get_raw_repeats():
    return {
        "count": len(repeats_data),
        "results": repeats_data[:10],
    }


@app.get("/api/repeats")
def get_repeats(
    gene: str | None = None,
    uniprot_id: str | None = None,
    transcript_id: str | None = None,
    exon_id: str | None = None,
    exon_number: str | None = None,
    repeat_type: str | None = None,
    repeat_type_assessment: str | None = None,
    chrom: str | None = None,
    start: int | None = None,
    end: int | None = None,
    canonical_only: bool = False,
    in_frame: bool = False,
    fully_coding: bool = False,
    non_spanning: bool = False,
    single_repeat: bool = False,
    candidate: bool = False,
    single_repeat_exon: bool = False,
    page: int = Query(1, ge=1),
    page_size: int = Query(50, ge=1, le=200),
):
    results = []

    for row in ALL_REPEAT_EXON_MATCHES:
        if gene and safe_lower(row["gene"]) != safe_lower(gene):
            continue

        if uniprot_id and safe_lower(row["uniprot_id"]) != safe_lower(uniprot_id):
            continue

        if transcript_id and safe_lower(row["transcript_id"]) != safe_lower(transcript_id):
            continue

        if exon_id and safe_lower(row["exon_id"]) != safe_lower(exon_id):
            continue

        if exon_number is not None and str(row["exon_number"]) != str(exon_number):
            continue

        if repeat_type and safe_lower(row["repeat_type"]) != safe_lower(repeat_type):
            continue

        if repeat_type_assessment and safe_lower(row["repeat_type_assessment"]) != safe_lower(repeat_type_assessment):
            continue

        if chrom and safe_lower(row["chrom"]) != safe_lower(chrom):
            continue

        # Overlap logic for genomic interval queries
        row_start = row.get("chrom_start")
        row_end = row.get("chrom_end")

        if start is not None and row_end is not None and row_end < start:
            continue

        if end is not None and row_start is not None and row_start > end:
            continue

        # Exon criteria; the same as the tick boxes on the website.
        # candidate=true switches on all of them (the website default).
        if (candidate or canonical_only) and not row["is_primary_transcript"]:
            continue

        if (candidate or in_frame) and row["frame_status"] != "in_frame":
            continue

        if (candidate or fully_coding) and row["coding_status"] != "fully_coding":
            continue

        if (candidate or non_spanning) and not (
            row["exon_has_non_spanning_repeat"] and not row["exon_has_spanning_repeat"]
        ):
            continue

        if (candidate or single_repeat) and row["exon_repeat_count"] != 1:
            continue

        if single_repeat_exon and not is_single_repeat_exon(row):
            continue

        results.append(row)

    return paginate(results, page, page_size)


@app.get("/api/proteins")
def get_proteins(
    gene: str | None = None,
    uniprot_id: str | None = None,
    repeat_type: str | None = None,
    repeat_type_assessment: str | None = None,
    status: str | None = None,
    eligibility: str | None = None,
    candidate: bool = False,
    single_repeat_exon: bool = False,
    page: int = Query(1, ge=1),
    page_size: int = Query(50, ge=1, le=200),
):
    results = []

    for protein in PROTEIN_SUMMARIES:
        if gene and safe_lower(protein["gene"]) != safe_lower(gene):
            continue

        if uniprot_id and safe_lower(protein["uniprot_id"]) != safe_lower(uniprot_id):
            continue

        if repeat_type and not any(
            safe_lower(t["repeat_type"]) == safe_lower(repeat_type) for t in protein["repeat_types"]
        ):
            continue

        if repeat_type_assessment and not any(
            safe_lower(t["repeat_type_assessment"]) == safe_lower(repeat_type_assessment)
            for t in protein["repeat_types"]
        ):
            continue

        if status and safe_lower(protein["status"]) != safe_lower(status):
            continue

        if eligibility and safe_lower(protein["eligibility"]) != safe_lower(eligibility):
            continue

        if candidate and not protein["has_candidate_exon"]:
            continue

        if single_repeat_exon and not protein["has_single_repeat_exon"]:
            continue

        results.append(protein)

    return paginate(results, page, page_size)
