#!/usr/bin/env python3
"""Build deterministic post-Salmon transcript-homology reference bundles.

The builder never changes Salmon's reference or output.  It reconstructs the
target universe observed in STAR transcriptome BAMs, identifies eligible
cross-gene small-RNA sequence groups, and writes the static mapping consumed by
``merge_homology_quant.py``.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence, TextIO


SCHEMA_VERSION = 1
ALGORITHM_VERSION = "3.0.0"
OUTPUT_FILES = (
    "homology.groups.tsv",
    "homology.representatives.fa",
    "homology.tx2gene.tsv",
    "homology.gene_table.tsv",
)
CANONICAL_GENE_COLUMNS = (
    "gene_id",
    "gene_name",
    "gene_type",
    "chrom",
    "start",
    "end",
    "strand",
)
GROUP_COLUMNS = (
    "transcript_id",
    "output_id",
    "representative_transcript_id",
    "gene_id",
    "gene_type",
    "family",
    "merge_kind",
    "group_size",
    "gene_count",
    "representative_length",
    "sequence_sha256",
    "identity_to_representative",
    "query_coverage_to_representative",
    "representative_coverage",
    "trna_amino_acid",
    "trna_anticodon",
    "snorna_box_type",
    "rrna_subtype",
    "low_confidence_trna",
)
AUDIT_GENE_COLUMNS = (
    "homology_group_count",
    "homology_representative_transcript_id",
    "homology_member_count",
    "homology_gene_count",
    "homology_member_transcript_ids",
    "homology_member_gene_ids",
    "homology_family",
    "homology_merge_kind",
    "homology_min_identity",
    "homology_min_query_coverage",
    "homology_min_representative_coverage",
    "trna_amino_acid",
    "trna_anticodon",
    "snorna_box_type",
    "rrna_subtype",
)
ACGT_RE = re.compile(r"^[ACGT]+$")
TRNA_RE = re.compile(r"(?:^|[^A-Za-z])tRNA-([^-]+)-([^-]+)-", re.IGNORECASE)
GTF_ATTRIBUTE_RE = re.compile(r'(?:^|;\s*)([^\s;]+)\s+"([^"]*)"')


class BuildError(ValueError):
    """A reference validation/build error that should be shown concisely."""


@dataclass
class GtfRecord:
    transcript_id: str
    gene_id: str
    gene_name: str
    gene_type: str
    chrom: str
    start: int
    end: int
    strand: str

    def add_exon(
        self,
        *,
        gene_id: str,
        gene_name: str,
        gene_type: str,
        chrom: str,
        start: int,
        end: int,
        strand: str,
        source: Path,
        line_number: int,
    ) -> None:
        if gene_id and self.gene_id and gene_id != self.gene_id:
            raise BuildError(
                f"{source}:{line_number}: transcript {self.transcript_id!r} has "
                f"multiple gene IDs ({self.gene_id!r}, {gene_id!r})"
            )
        if chrom != self.chrom or strand != self.strand:
            raise BuildError(
                f"{source}:{line_number}: transcript {self.transcript_id!r} spans "
                "inconsistent chromosomes or strands"
            )
        self.start = min(self.start, start)
        self.end = max(self.end, end)
        if not self.gene_id:
            self.gene_id = gene_id
        if not self.gene_name:
            self.gene_name = gene_name
        if not self.gene_type:
            self.gene_type = gene_type


@dataclass(frozen=True)
class TranscriptRecord:
    transcript_id: str
    sequence: str
    gene_id: str
    gene_name: str
    gene_type: str
    biotype_key: str
    family: str | None
    chrom: str
    start: int
    end: int
    strand: str
    trna_amino_acid: str | None
    trna_anticodon: str | None
    snorna_box_type: str | None
    rrna_subtype: str | None
    low_confidence_trna: bool


@dataclass
class BuildResult:
    records: dict[str, TranscriptRecord]
    components: list[tuple[str, ...]]
    representatives: dict[tuple[str, ...], str]
    merge_kinds: dict[tuple[str, ...], str]
    member_metrics: dict[str, tuple[float, float, float]]
    mmseqs_metadata: dict[str, object]


def open_text(path: Path) -> TextIO:
    """Open plain or gzip-compressed text with consistent newline handling."""

    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def name_set_sha256(names: Iterable[str]) -> str:
    digest = hashlib.sha256()
    for name in sorted(names):
        digest.update(name.encode("utf-8"))
        digest.update(b"\n")
    return digest.hexdigest()


def sequence_sha256(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def normalize_sequence(sequence: str, transcript_id: str) -> str:
    normalized = "".join(sequence.split()).upper().replace("U", "T")
    if not normalized:
        raise BuildError(f"empty sequence for FASTA record {transcript_id!r}")
    try:
        normalized.encode("ascii")
    except UnicodeEncodeError as exc:
        raise BuildError(f"non-ASCII sequence for FASTA record {transcript_id!r}") from exc
    return normalized


def read_fasta(path: Path) -> dict[str, str]:
    sequences: dict[str, str] = {}
    current_id: str | None = None
    pieces: list[str] = []

    def finish_record() -> None:
        nonlocal current_id, pieces
        if current_id is None:
            return
        if current_id in sequences:
            raise BuildError(f"duplicate FASTA identifier {current_id!r} in {path}")
        sequences[current_id] = normalize_sequence("".join(pieces), current_id)

    with open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                finish_record()
                header = line[1:].strip()
                if not header:
                    raise BuildError(f"{path}:{line_number}: empty FASTA header")
                current_id = header.split()[0]
                pieces = []
            elif current_id is None:
                if line.strip():
                    raise BuildError(f"{path}:{line_number}: sequence before first FASTA header")
            else:
                pieces.append(line)
    finish_record()
    if not sequences:
        raise BuildError(f"no FASTA records found in {path}")
    return sequences


def read_star_contigs(star_index: Path) -> tuple[set[str], Path]:
    chr_name_path = star_index / "chrName.txt" if star_index.is_dir() else star_index
    if not chr_name_path.is_file():
        raise BuildError(f"STAR chrName.txt does not exist: {chr_name_path}")
    contigs = {
        line.strip()
        for line in chr_name_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    }
    if not contigs:
        raise BuildError(f"STAR chromosome list is empty: {chr_name_path}")
    return contigs, chr_name_path


def parse_gtf_attributes(raw: str) -> dict[str, str]:
    return dict(GTF_ATTRIBUTE_RE.findall(raw))


def read_gtf_expected(
    path: Path, fasta_ids: set[str], star_contigs: set[str]
) -> dict[str, GtfRecord]:
    transcripts: dict[str, GtfRecord] = {}
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t", 8)
            if len(fields) != 9 or fields[2] != "exon" or fields[0] not in star_contigs:
                continue
            attrs = parse_gtf_attributes(fields[8])
            transcript_id = attrs.get("transcript_id", "")
            if not transcript_id or transcript_id not in fasta_ids:
                continue
            gene_id = attrs.get("gene_id", "")
            gene_name = attrs.get("gene_name", gene_id)
            gene_type = attrs.get(
                "gene_type", attrs.get("gene_biotype", attrs.get("transcript_type", ""))
            )
            try:
                start = int(fields[3])
                end = int(fields[4])
            except ValueError as exc:
                raise BuildError(f"{path}:{line_number}: invalid exon coordinates") from exc
            if transcript_id not in transcripts:
                transcripts[transcript_id] = GtfRecord(
                    transcript_id=transcript_id,
                    gene_id=gene_id,
                    gene_name=gene_name,
                    gene_type=gene_type,
                    chrom=fields[0],
                    start=start,
                    end=end,
                    strand=fields[6],
                )
            else:
                transcripts[transcript_id].add_exon(
                    gene_id=gene_id,
                    gene_name=gene_name,
                    gene_type=gene_type,
                    chrom=fields[0],
                    start=start,
                    end=end,
                    strand=fields[6],
                    source=path,
                    line_number=line_number,
                )
    if not transcripts:
        raise BuildError(
            f"no FASTA transcripts overlap exon records on STAR-indexed contigs in {path}"
        )
    return transcripts


def read_tx2gene(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    with open_text(path) as handle:
        reader = csv.reader(handle, delimiter="\t")
        for line_number, fields in enumerate(reader, start=1):
            if not fields or (len(fields) == 1 and not fields[0].strip()):
                continue
            if line_number == 1 and fields[0].lstrip("\ufeff").strip().lower() in {
                "transcript_id",
                "transcript",
            }:
                continue
            if len(fields) != 2:
                raise BuildError(
                    f"{path}:{line_number}: expected two tab-separated fields, found {len(fields)}"
                )
            transcript_id, gene_id = (value.strip() for value in fields)
            if not transcript_id or not gene_id:
                raise BuildError(f"{path}:{line_number}: empty transcript or gene identifier")
            if transcript_id in mapping:
                raise BuildError(f"{path}:{line_number}: duplicate transcript {transcript_id!r}")
            mapping[transcript_id] = gene_id
    if not mapping:
        raise BuildError(f"tx2gene mapping is empty: {path}")
    return mapping


def _column(fieldnames: Sequence[str], aliases: Sequence[str], *, required: bool) -> str | None:
    normalized = {name.strip().lower(): name for name in fieldnames}
    for alias in aliases:
        if alias.lower() in normalized:
            return normalized[alias.lower()]
    if required:
        raise BuildError(f"missing required table column; accepted names: {', '.join(aliases)}")
    return None


def read_gene_table(
    path: Path, needed_gene_ids: set[str], gtf_by_tx: Mapping[str, GtfRecord]
) -> tuple[dict[str, dict[str, str]], list[str]]:
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise BuildError(f"gene table has no header: {path}")
        fieldnames = [
            name.lstrip("\ufeff").strip() if index == 0 else name.strip()
            for index, name in enumerate(reader.fieldnames)
        ]
        reader.fieldnames = fieldnames
        gene_id_col = _column(fieldnames, ("gene_id", "gene", "id"), required=True)
        gene_name_col = _column(fieldnames, ("gene_name", "name", "symbol"), required=False)
        gene_type_col = _column(
            fieldnames, ("gene_type", "gene_biotype", "biotype"), required=False
        )
        chrom_col = _column(fieldnames, ("chrom", "chr", "seqname"), required=False)
        start_col = _column(fieldnames, ("start", "gene_start"), required=False)
        end_col = _column(fieldnames, ("end", "gene_end"), required=False)
        strand_col = _column(fieldnames, ("strand",), required=False)

        aliases = {
            gene_id_col,
            gene_name_col,
            gene_type_col,
            chrom_col,
            start_col,
            end_col,
            strand_col,
        }
        extra_columns = [
            name
            for name in fieldnames
            if name not in aliases and name not in AUDIT_GENE_COLUMNS
        ]
        records: dict[str, dict[str, str]] = {}
        for line_number, row in enumerate(reader, start=2):
            if None in row:
                raise BuildError(f"{path}:{line_number}: too many fields")
            gene_id = (row.get(gene_id_col or "", "") or "").strip()
            if not gene_id or gene_id not in needed_gene_ids:
                continue
            if gene_id in records:
                raise BuildError(f"{path}:{line_number}: duplicate gene ID {gene_id!r}")
            record = {
                "gene_id": gene_id,
                "gene_name": ((row.get(gene_name_col or "", "") or "").strip() or gene_id),
                "gene_type": (row.get(gene_type_col or "", "") or "").strip(),
                "chrom": (row.get(chrom_col or "", "") or "").strip(),
                "start": (row.get(start_col or "", "") or "").strip(),
                "end": (row.get(end_col or "", "") or "").strip(),
                "strand": (row.get(strand_col or "", "") or "").strip(),
            }
            for column in extra_columns:
                record[column] = (row.get(column, "") or "").strip()
            records[gene_id] = record

    fallback: dict[str, list[GtfRecord]] = defaultdict(list)
    for gtf_record in gtf_by_tx.values():
        fallback[gtf_record.gene_id].append(gtf_record)
    for gene_id in sorted(needed_gene_ids):
        gtf_records = fallback.get(gene_id, [])
        if gene_id not in records:
            if not gtf_records:
                raise BuildError(
                    f"gene {gene_id!r} is absent from both {path} and expected GTF exons"
                )
            chroms = {record.chrom for record in gtf_records}
            strands = {record.strand for record in gtf_records}
            gene_types = {record.gene_type for record in gtf_records if record.gene_type}
            gene_names = {record.gene_name for record in gtf_records if record.gene_name}
            if len(chroms) != 1 or len(strands) != 1 or len(gene_types) > 1:
                raise BuildError(f"inconsistent GTF fallback metadata for gene {gene_id!r}")
            records[gene_id] = {
                "gene_id": gene_id,
                "gene_name": sorted(gene_names)[0] if gene_names else gene_id,
                "gene_type": next(iter(gene_types), ""),
                "chrom": next(iter(chroms)),
                "start": str(min(record.start for record in gtf_records)),
                "end": str(max(record.end for record in gtf_records)),
                "strand": next(iter(strands)),
                **{column: "" for column in extra_columns},
            }
        else:
            record = records[gene_id]
            if gtf_records:
                if not record["gene_type"]:
                    types = {value.gene_type for value in gtf_records if value.gene_type}
                    if len(types) == 1:
                        record["gene_type"] = next(iter(types))
                if not record["gene_name"] or record["gene_name"] == gene_id:
                    names = {value.gene_name for value in gtf_records if value.gene_name}
                    if len(names) == 1:
                        record["gene_name"] = next(iter(names))
                if not record["chrom"]:
                    record["chrom"] = gtf_records[0].chrom
                if not record["start"]:
                    record["start"] = str(min(value.start for value in gtf_records))
                if not record["end"]:
                    record["end"] = str(max(value.end for value in gtf_records))
                if not record["strand"]:
                    record["strand"] = gtf_records[0].strand
        if not records[gene_id]["gene_type"]:
            raise BuildError(f"missing gene_type for expected gene {gene_id!r}")
        records[gene_id]["gene_name"] = records[gene_id]["gene_name"] or gene_id
        records[gene_id]["chrom"] = records[gene_id]["chrom"] or "."
        records[gene_id]["start"] = records[gene_id]["start"] or "-1"
        records[gene_id]["end"] = records[gene_id]["end"] or "-1"
        records[gene_id]["strand"] = records[gene_id]["strand"] or "."
    return records, extra_columns


def normalize_biotype(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", value.casefold()).strip("_")


def eligible_family(gene_type: str) -> str | None:
    value = normalize_biotype(gene_type)
    if "pseudogene" in value:
        return None
    if value in {"trna", "pre_trna", "mt_trna", "mitochondrial_trna"}:
        return "tRNA"
    if value in {"mirna", "pre_mirna", "primary_mirna"}:
        return "miRNA"
    if value == "snrna":
        return "snRNA"
    if value == "snorna":
        return "snoRNA"
    if value == "scarna":
        return "scaRNA"
    if value == "rrna" or value.endswith("_rrna") or "pre_rrna" in value:
        return "rRNA"
    return None


def normalize_low_confidence_id(value: str) -> set[str]:
    value = value.strip()
    if not value:
        return set()
    aliases = {value}
    prefix = "Arabidopsis_thaliana_"
    if value.startswith(prefix):
        aliases.add(value[len(prefix) :])
    return aliases


def read_low_confidence(path: Path) -> set[str]:
    identifiers: set[str] = set()
    with open_text(path) as handle:
        for line in handle:
            if line.lstrip().startswith("#"):
                continue
            value = line.strip().split("\t", 1)[0]
            identifiers.update(normalize_low_confidence_id(value))
    return identifiers


def normalize_sno_box(value: str) -> str | None:
    normalized = value.casefold().replace("-", "_").replace(" ", "")
    has_cd = any(token in normalized for token in ("c/d", "c_d", "cdbox", "cd_box"))
    has_haca = any(
        token in normalized for token in ("h/aca", "h_aca", "haca", "h_acabox")
    )
    if has_cd == has_haca:
        return None
    return "C/D" if has_cd else "H/ACA"


def read_sno_boxes(path: Path) -> dict[str, str | None]:
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise BuildError(f"snoRNA box table has no header: {path}")
        fieldnames = [name.lstrip("\ufeff") for name in reader.fieldnames]
        reader.fieldnames = fieldnames
        gene_id_col = _column(fieldnames, ("gene_id", "gene"), required=True)
        gene_name_col = _column(fieldnames, ("gene_name", "name"), required=False)
        box_col = _column(fieldnames, ("box_type", "box", "sno_box"), required=True)
        result: dict[str, str | None] = {}
        for row in reader:
            box = normalize_sno_box(row.get(box_col or "", "") or "")
            keys = {
                (row.get(gene_id_col or "", "") or "").strip(),
                (row.get(gene_name_col or "", "") or "").strip(),
            }
            for key in {key for key in keys if key}:
                aliases = {key, re.sub(r"\.\d+$", "", key)}
                for alias in aliases:
                    if alias in result and result[alias] != box:
                        result[alias] = None
                    else:
                        result[alias] = box
        return result


def parse_trna_identity(*values: str) -> tuple[str | None, str | None]:
    for value in values:
        match = TRNA_RE.search(value)
        if not match:
            continue
        amino_acid = match.group(1).strip()
        anticodon = match.group(2).strip().upper().replace("U", "T")
        if amino_acid.casefold() in {"x", "unk", "unknown", "undet", "undetermined"}:
            return None, None
        if not re.fullmatch(r"[ACGT]{3}", anticodon):
            return None, None
        return amino_acid, anticodon
    return None, None


def infer_rrna_subtype(gene_type: str, gene_name: str, transcript_id: str) -> str | None:
    raw = " ".join((gene_type, gene_name, transcript_id)).casefold()
    compact = re.sub(r"[^a-z0-9]+", "", raw)
    patterns = (
        ("5.8S", ("5.8s", "58s")),
        ("45S", ("45s",)),
        ("28S", ("28s",)),
        ("18S", ("18s",)),
        ("16S", ("16s", "rnr2")),
        ("12S", ("12s", "rnr1")),
        ("5S", ("5s",)),
    )
    for label, tokens in patterns:
        if any(token.replace(".", "") in compact for token in tokens):
            return label
    return None


def build_transcript_records(
    sequences: Mapping[str, str],
    gtf_records: Mapping[str, GtfRecord],
    tx2gene: Mapping[str, str],
    gene_records: Mapping[str, Mapping[str, str]],
    low_confidence: set[str],
    sno_boxes: Mapping[str, str | None],
) -> dict[str, TranscriptRecord]:
    records: dict[str, TranscriptRecord] = {}
    for transcript_id in sorted(gtf_records):
        if transcript_id not in tx2gene:
            raise BuildError(f"expected transcript {transcript_id!r} is absent from tx2gene")
        gene_id = tx2gene[transcript_id]
        gtf_record = gtf_records[transcript_id]
        if gtf_record.gene_id and gtf_record.gene_id != gene_id:
            raise BuildError(
                f"tx2gene/GTF mismatch for {transcript_id!r}: "
                f"{gene_id!r} versus {gtf_record.gene_id!r}"
            )
        if gene_id not in gene_records:
            raise BuildError(f"missing annotation for expected gene {gene_id!r}")
        gene = gene_records[gene_id]
        gene_name = gene.get("gene_name", gene_id) or gene_id
        gene_type = gene.get("gene_type", "")
        family = eligible_family(gene_type)
        amino_acid: str | None = None
        anticodon: str | None = None
        sno_box: str | None = None
        rrna_subtype: str | None = None
        is_low_confidence = False
        if family == "tRNA":
            amino_acid, anticodon = parse_trna_identity(transcript_id, gene_id, gene_name)
            is_low_confidence = transcript_id in low_confidence or gene_id in low_confidence
        elif family in {"snoRNA", "scaRNA"}:
            sno_box = sno_boxes.get(
                gene_id,
                sno_boxes.get(re.sub(r"\.\d+$", "", gene_id), sno_boxes.get(gene_name)),
            )
        elif family == "rRNA":
            rrna_subtype = infer_rrna_subtype(gene_type, gene_name, transcript_id)
        records[transcript_id] = TranscriptRecord(
            transcript_id=transcript_id,
            sequence=sequences[transcript_id],
            gene_id=gene_id,
            gene_name=gene_name,
            gene_type=gene_type,
            biotype_key=normalize_biotype(gene_type),
            family=family,
            chrom=gtf_record.chrom,
            start=gtf_record.start,
            end=gtf_record.end,
            strand=gtf_record.strand,
            trna_amino_acid=amino_acid,
            trna_anticodon=anticodon,
            snorna_box_type=sno_box,
            rrna_subtype=rrna_subtype,
            low_confidence_trna=is_low_confidence,
        )
    return records


def representative_rank(record: TranscriptRecord) -> tuple[int, str]:
    return (-len(record.sequence), record.transcript_id)


def select_representative(members: Iterable[str], records: Mapping[str, TranscriptRecord]) -> str:
    return min(members, key=lambda transcript_id: representative_rank(records[transcript_id]))


def exact_components(records: Mapping[str, TranscriptRecord]) -> list[tuple[str, ...]]:
    buckets: dict[tuple[str, str], list[str]] = defaultdict(list)
    for transcript_id, record in records.items():
        if record.family is not None:
            buckets[(record.biotype_key, record.sequence)].append(transcript_id)
    assigned: set[str] = set()
    components: list[tuple[str, ...]] = []
    for members in buckets.values():
        members = sorted(members)
        if len(members) >= 2 and len({records[item].gene_id for item in members}) >= 2:
            component = tuple(members)
            components.append(component)
            assigned.update(component)
    for transcript_id in sorted(set(records) - assigned):
        components.append((transcript_id,))
    return sorted(components, key=lambda members: members[0])


def near_guard(
    component: tuple[str, ...], records: Mapping[str, TranscriptRecord]
) -> tuple[str, str, str] | None:
    component_records = [records[transcript_id] for transcript_id in component]
    families = {record.family for record in component_records}
    biotypes = {record.biotype_key for record in component_records}
    if len(families) != 1 or len(biotypes) != 1:
        return None
    family = next(iter(families))
    if family not in {"tRNA", "snoRNA", "rRNA"}:
        return None
    if any(
        len(record.sequence) < 20 or not ACGT_RE.fullmatch(record.sequence)
        for record in component_records
    ):
        return None
    if family == "tRNA":
        if any(record.low_confidence_trna for record in component_records):
            return None
        identities = {
            (record.trna_amino_acid, record.trna_anticodon) for record in component_records
        }
        if len(identities) != 1 or None in next(iter(identities)):
            return None
        amino_acid, anticodon = next(iter(identities))
        label = f"{amino_acid}:{anticodon}"
    elif family == "snoRNA":
        labels = {record.snorna_box_type for record in component_records}
        if len(labels) != 1 or next(iter(labels)) is None:
            return None
        label = str(next(iter(labels)))
    else:
        labels = {record.rrna_subtype for record in component_records}
        if len(labels) != 1 or next(iter(labels)) is None:
            return None
        label = str(next(iter(labels)))
    return family, next(iter(biotypes)), label


def run_mmseqs_partition(
    components: list[tuple[str, ...]],
    records: Mapping[str, TranscriptRecord],
    guard_by_component: Mapping[tuple[str, ...], tuple[str, str, str]],
    *,
    mmseqs: str,
    threads: int,
    workdir: Path,
) -> tuple[
    list[
        tuple[
            tuple[str, ...],
            list[tuple[str, ...]],
            dict[tuple[str, ...], tuple[float, float, float]],
        ]
    ],
    str,
]:
    part_dir = workdir / "guarded_search"
    part_dir.mkdir(parents=True, exist_ok=False)
    fasta_path = part_dir / "candidates.fa"
    alignment_path = part_dir / "alignments.tsv"
    tmp_dir = part_dir / "tmp"

    ordered = sorted(
        components,
        key=lambda component: representative_rank(
            records[select_representative(component, records)]
        ),
    )
    proxy_to_component: dict[str, tuple[str, ...]] = {}
    with fasta_path.open("w", encoding="utf-8", newline="\n") as handle:
        for index, component in enumerate(ordered):
            proxy = f"S{index:08d}"
            proxy_to_component[proxy] = component
            representative = select_representative(component, records)
            handle.write(f">{proxy}\n{records[representative].sequence}\n")

    options = [
        "--search-type",
        "3",
        "--dbtype",
        "2",
        "--min-seq-id",
        "0.95",
        "-c",
        "0.95",
        "--cov-mode",
        "0",
        "--seq-id-mode",
        "2",
        "--rescore-mode",
        "3",
        "--strand",
        "1",
        "--shuffle",
        "0",
        "--mask",
        "0",
        "--comp-bias-corr",
        "0",
        "--max-seqs",
        "100000",
        "-s",
        "7.5",
        "--threads",
        str(threads),
        "--createdb-mode",
        "0",
        "--remove-tmp-files",
        "1",
        "--sort-results",
        "1",
        "--format-output",
        "query,target,fident,qcov,tcov",
        "-v",
        "1",
    ]
    command = [
        mmseqs,
        "easy-search",
        str(fasta_path),
        str(fasta_path),
        str(alignment_path),
        str(tmp_dir),
        *options,
    ]
    completed = subprocess.run(command, text=True, capture_output=True, check=False)
    if completed.returncode != 0:
        detail = "\n".join(
            part.strip() for part in (completed.stdout, completed.stderr) if part.strip()
        )
        raise BuildError(
            "MMseqs2 failed for guarded near95 search "
            f"(exit {completed.returncode}): {detail[-2000:]}"
        )

    if not alignment_path.is_file():
        raise BuildError(f"MMseqs2 did not create alignment table: {alignment_path}")
    adjacency: dict[str, dict[str, tuple[float, float, float]]] = {
        proxy: {proxy: (1.0, 1.0, 1.0)} for proxy in proxy_to_component
    }
    with alignment_path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\r\n").split("\t")
            if (
                len(fields) != 5
                or fields[0] not in proxy_to_component
                or fields[1] not in proxy_to_component
            ):
                raise BuildError(
                    f"{alignment_path}:{line_number}: malformed MMseqs alignment row"
                )
            try:
                identity, query_coverage, target_coverage = map(float, fields[2:])
            except ValueError as exc:
                raise BuildError(
                    f"{alignment_path}:{line_number}: non-numeric MMseqs metric"
                ) from exc
            identity = identity / 100.0 if identity > 1.0 else identity
            query_coverage = query_coverage / 100.0 if query_coverage > 1.0 else query_coverage
            target_coverage = target_coverage / 100.0 if target_coverage > 1.0 else target_coverage
            if min(identity, query_coverage, target_coverage) + 1e-9 < 0.95:
                # MMseqs can report a post-rescore alignment that no longer
                # satisfies the prefilter coverage (notably for split long
                # rRNAs). Recheck the exported metrics and discard it rather
                # than allowing a sub-threshold edge into a group.
                continue
            query_component = proxy_to_component[fields[0]]
            target_component = proxy_to_component[fields[1]]
            if guard_by_component[query_component] == guard_by_component[target_component]:
                forward = (identity, query_coverage, target_coverage)
                reverse = (identity, target_coverage, query_coverage)
                if min(forward) > min(adjacency[fields[0]].get(fields[1], (0.0, 0.0, 0.0))):
                    adjacency[fields[0]][fields[1]] = forward
                if min(reverse) > min(adjacency[fields[1]].get(fields[0], (0.0, 0.0, 0.0))):
                    adjacency[fields[1]][fields[0]] = reverse

    # Greedy representative-centred clustering. Every member therefore has a
    # directly observed 95/95 forward-strand global alignment to its chosen
    # representative; transitive chains cannot weaken the group definition.
    unassigned = set(proxy_to_component)
    parsed_clusters: list[
        tuple[
            tuple[str, ...],
            list[tuple[str, ...]],
            dict[tuple[str, ...], tuple[float, float, float]],
        ]
    ] = []
    for representative in proxy_to_component:
        if representative not in unassigned:
            continue
        member_proxies = [
            proxy for proxy in proxy_to_component
            if proxy in unassigned and proxy in adjacency[representative]
        ]
        member_genes = {
            records[transcript_id].gene_id
            for proxy in member_proxies
            for transcript_id in proxy_to_component[proxy]
        }
        if len(member_genes) < 2:
            # Do not let an earlier same-gene isoform consume a neighbor that
            # can form a valid cross-gene group around a later representative.
            member_proxies = [representative]
        unassigned.difference_update(member_proxies)
        parsed_clusters.append(
            (
                proxy_to_component[representative],
                [proxy_to_component[proxy] for proxy in member_proxies],
                {
                    proxy_to_component[proxy]: adjacency[representative][proxy]
                    for proxy in member_proxies
                },
            )
        )
    if unassigned:
        raise BuildError("internal error: MMseqs greedy clustering omitted candidates")
    return parsed_clusters, " ".join(
        [
            "mmseqs",
            "easy-search",
            "<partition.fa>",
            "<partition.fa>",
            "<alignments.tsv>",
            "<tmp_dir>",
            *options,
        ]
    )


def near95_components(
    base_components: list[tuple[str, ...]],
    records: Mapping[str, TranscriptRecord],
    *,
    mmseqs: str,
    threads: int,
    temp_parent: Path | None,
) -> tuple[
    list[tuple[str, ...]],
    dict[tuple[str, ...], str],
    dict[str, tuple[float, float, float]],
    dict[str, object],
]:
    executable = shutil.which(mmseqs)
    if executable is None:
        raise BuildError(f"MMseqs2 executable not found: {mmseqs}")
    version_result = subprocess.run(
        [executable, "version"], text=True, capture_output=True, check=False
    )
    if version_result.returncode != 0:
        raise BuildError(f"cannot determine MMseqs2 version from {executable}")
    version = (version_result.stdout or version_result.stderr).strip().splitlines()[0]

    partitions: dict[tuple[str, str, str], list[tuple[str, ...]]] = defaultdict(list)
    for component in base_components:
        guard = near_guard(component, records)
        if guard is not None:
            partitions[guard].append(component)

    used_components: set[tuple[str, ...]] = set()
    final_components: list[tuple[str, ...]] = []
    representatives: dict[tuple[str, ...], str] = {}
    member_metrics: dict[str, tuple[float, float, float]] = {}
    command_template = ""
    partition_summaries: list[dict[str, object]] = []
    with tempfile.TemporaryDirectory(
        prefix="csrna_homology_mmseqs_",
        dir=str(temp_parent) if temp_parent is not None else None,
    ) as temporary_directory:
        workdir = Path(temporary_directory)
        searchable_partitions = {
            guard: components
            for guard, components in partitions.items()
            if len(components) >= 2
        }
        searchable_components = [
            component
            for guard in sorted(searchable_partitions)
            for component in searchable_partitions[guard]
        ]
        guard_by_component = {
            component: guard
            for guard, components in searchable_partitions.items()
            for component in components
        }
        merged_counts: dict[tuple[str, str, str], int] = defaultdict(int)
        if searchable_components:
            clusters, command_template = run_mmseqs_partition(
                searchable_components,
                records,
                guard_by_component,
                mmseqs=executable,
                threads=threads,
                workdir=workdir,
            )
            for representative_component, cluster, component_metrics in clusters:
                if len(cluster) < 2:
                    continue
                all_members = tuple(sorted(item for component in cluster for item in component))
                if len({records[item].gene_id for item in all_members}) < 2:
                    continue
                if any(component in used_components for component in cluster):
                    raise BuildError("internal error: an exact component entered two near95 clusters")
                selected = select_representative(all_members, records)
                mmseqs_representative = select_representative(
                    representative_component, records
                )
                if selected != mmseqs_representative:
                    raise BuildError(
                        "MMseqs representative does not match deterministic "
                        "longest/lexicographic ranking"
                    )
                final_components.append(all_members)
                representatives[all_members] = selected
                for component in cluster:
                    metrics = component_metrics[component]
                    for transcript_id in component:
                        member_metrics[transcript_id] = metrics
                used_components.update(cluster)
                merged_counts[guard_by_component[representative_component]] += 1
        for guard, components in sorted(searchable_partitions.items()):
            partition_summaries.append(
                {
                    "family": guard[0],
                    "gene_type": guard[1],
                    "functional_label": guard[2],
                    "candidate_component_count": len(components),
                    "merged_cluster_count": merged_counts[guard],
                }
            )

    for component in base_components:
        if component not in used_components:
            final_components.append(component)
            representatives[component] = select_representative(component, records)
            for transcript_id in component:
                member_metrics[transcript_id] = (1.0, 1.0, 1.0)
    final_components.sort(key=lambda members: members[0])
    metadata = {
        "used": True,
        "executable": executable,
        "version": version,
        "command_template": command_template,
        "partition_count": len(partition_summaries),
        "partitions": partition_summaries,
    }
    return final_components, representatives, member_metrics, metadata


def build_groups(
    records: dict[str, TranscriptRecord],
    *,
    mode: str,
    mmseqs: str,
    threads: int,
    temp_parent: Path | None,
) -> BuildResult:
    base = exact_components(records)
    if mode == "near95":
        components, representatives, member_metrics, mmseqs_metadata = near95_components(
            base,
            records,
            mmseqs=mmseqs,
            threads=threads,
            temp_parent=temp_parent,
        )
    else:
        components = base
        representatives = {
            component: select_representative(component, records) for component in components
        }
        member_metrics = {
            transcript_id: (1.0, 1.0, 1.0) for transcript_id in records
        }
        mmseqs_metadata = {"used": False}

    flattened = [item for component in components for item in component]
    if len(flattened) != len(set(flattened)) or set(flattened) != set(records):
        raise BuildError("internal error: final components do not partition the input universe")
    merge_kinds: dict[tuple[str, ...], str] = {}
    for component in components:
        if len(component) == 1:
            merge_kinds[component] = "retained"
            continue
        if len({records[item].gene_id for item in component}) < 2:
            raise BuildError("internal error: attempted to merge a same-gene-only component")
        biotypes = {records[item].biotype_key for item in component}
        if len(biotypes) != 1:
            raise BuildError("internal error: attempted to merge different gene types")
        unique_sequences = {records[item].sequence for item in component}
        merge_kinds[component] = "near95" if mode == "near95" else "exact"
        if mode == "exact" and len(unique_sequences) != 1:
            raise BuildError("internal error: exact mode produced a non-identical group")
        # Exact-identical groups are safe in a near95 bundle even when the
        # functional annotation is absent (for example miRNA/snRNA/scaRNA).
        # Functional guards apply only to genuinely non-identical clusters.
        if mode == "near95" and len(unique_sequences) > 1:
            guards = {near_guard((item,), records) for item in component}
            if None in guards or len(guards) != 1:
                raise BuildError("internal error: near95 group violates a functional guard")
            if any(min(member_metrics[item]) + 1e-9 < 0.95 for item in component):
                raise BuildError("internal error: near95 member is below the 95/95 thresholds")
    if set(member_metrics) != set(records):
        raise BuildError("internal error: similarity metrics do not cover all transcripts")
    return BuildResult(
        records,
        components,
        representatives,
        merge_kinds,
        member_metrics,
        mmseqs_metadata,
    )


def component_annotations(
    component: tuple[str, ...], records: Mapping[str, TranscriptRecord]
) -> dict[str, str]:
    def unanimous(attribute: str) -> str:
        values = {
            str(value)
            for value in (getattr(records[item], attribute) for item in component)
            if value is not None and str(value) != ""
        }
        return next(iter(values)) if len(values) == 1 else ("mixed" if values else "")

    return {
        "trna_amino_acid": unanimous("trna_amino_acid"),
        "trna_anticodon": unanimous("trna_anticodon"),
        "snorna_box_type": unanimous("snorna_box_type"),
        "rrna_subtype": unanimous("rrna_subtype"),
    }


def build_namespace(
    result: BuildResult,
) -> tuple[dict[str, str], dict[str, tuple[str, ...]], dict[str, str]]:
    input_to_output: dict[str, str] = {}
    output_to_component: dict[str, tuple[str, ...]] = {}
    output_to_representative: dict[str, str] = {}
    for component in result.components:
        output_id = result.representatives[component]
        if output_id not in component:
            raise BuildError(f"representative is not a member of output component {output_id!r}")
        if output_id in output_to_component:
            raise BuildError(f"representative output identifier is not unique: {output_id}")
        output_to_component[output_id] = component
        output_to_representative[output_id] = result.representatives[component]
        for transcript_id in component:
            input_to_output[transcript_id] = output_id
    return input_to_output, output_to_component, output_to_representative


def write_groups(
    path: Path,
    result: BuildResult,
    input_to_output: Mapping[str, str],
    output_to_component: Mapping[str, tuple[str, ...]],
    output_to_representative: Mapping[str, str],
) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=GROUP_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for transcript_id in sorted(result.records):
            record = result.records[transcript_id]
            output_id = input_to_output[transcript_id]
            component = output_to_component[output_id]
            representative = output_to_representative[output_id]
            identity, query_coverage, representative_coverage = result.member_metrics[
                transcript_id
            ]
            writer.writerow(
                {
                    "transcript_id": transcript_id,
                    "output_id": output_id,
                    "representative_transcript_id": representative,
                    "gene_id": record.gene_id,
                    "gene_type": record.gene_type,
                    "family": record.family or "",
                    "merge_kind": result.merge_kinds[component],
                    "group_size": len(component),
                    "gene_count": len({result.records[item].gene_id for item in component}),
                    "representative_length": len(result.records[representative].sequence),
                    "sequence_sha256": sequence_sha256(record.sequence),
                    "identity_to_representative": f"{identity:.6f}",
                    "query_coverage_to_representative": f"{query_coverage:.6f}",
                    "representative_coverage": f"{representative_coverage:.6f}",
                    "trna_amino_acid": record.trna_amino_acid or "",
                    "trna_anticodon": record.trna_anticodon or "",
                    "snorna_box_type": record.snorna_box_type or "",
                    "rrna_subtype": record.rrna_subtype or "",
                    "low_confidence_trna": "true" if record.low_confidence_trna else "false",
                }
            )


def write_representatives(
    path: Path,
    result: BuildResult,
    output_to_representative: Mapping[str, str],
) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for output_id in sorted(output_to_representative):
            representative = output_to_representative[output_id]
            sequence = result.records[representative].sequence
            handle.write(f">{output_id}\n")
            for index in range(0, len(sequence), 80):
                handle.write(sequence[index : index + 80] + "\n")


def write_tx2gene(
    path: Path,
    result: BuildResult,
    output_to_component: Mapping[str, tuple[str, ...]],
    output_to_representative: Mapping[str, str],
) -> dict[str, str]:
    mapping: dict[str, str] = {}
    for output_id, component in output_to_component.items():
        representative = output_to_representative[output_id]
        mapping[output_id] = result.records[representative].gene_id
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for output_id in sorted(mapping):
            writer.writerow((output_id, mapping[output_id]))
    return mapping


def write_gene_table(
    path: Path,
    result: BuildResult,
    gene_records: Mapping[str, Mapping[str, str]],
    extra_gene_columns: Sequence[str],
    tx2gene_output: Mapping[str, str],
    output_to_component: Mapping[str, tuple[str, ...]],
    output_to_representative: Mapping[str, str],
) -> None:
    fieldnames = list(CANONICAL_GENE_COLUMNS) + list(extra_gene_columns) + list(AUDIT_GENE_COLUMNS)
    used_gene_ids = set(tx2gene_output.values())
    groups_by_representative_gene: dict[str, list[tuple[str, ...]]] = defaultdict(list)
    for output_id, component in output_to_component.items():
        if len(component) <= 1:
            continue
        representative = output_to_representative[output_id]
        representative_gene_id = result.records[representative].gene_id
        groups_by_representative_gene[representative_gene_id].append(component)

    rows: dict[str, dict[str, str]] = {}
    for gene_id in sorted(used_gene_ids):
        if gene_id not in gene_records:
            raise BuildError(f"output tx2gene references unannotated gene {gene_id!r}")
        row = {column: "" for column in fieldnames}
        for column in CANONICAL_GENE_COLUMNS:
            row[column] = str(gene_records[gene_id].get(column, ""))
        for column in extra_gene_columns:
            row[column] = str(gene_records[gene_id].get(column, ""))

        components = sorted(
            groups_by_representative_gene.get(gene_id, []),
            key=lambda component: result.representatives[component],
        )
        if components:
            representatives = [result.representatives[component] for component in components]
            all_members = tuple(
                sorted(transcript_id for component in components for transcript_id in component)
            )
            all_metrics = [result.member_metrics[item] for item in all_members]
            families = {
                result.records[representative].family or ""
                for representative in representatives
            }
            merge_kinds = {result.merge_kinds[component] for component in components}
            row.update(
                {
                    "homology_group_count": str(len(components)),
                    "homology_representative_transcript_id": ";".join(representatives),
                    "homology_member_count": str(len(all_members)),
                    "homology_gene_count": str(
                        len({result.records[item].gene_id for item in all_members})
                    ),
                    "homology_member_transcript_ids": ";".join(all_members),
                    "homology_member_gene_ids": ";".join(
                        sorted({result.records[item].gene_id for item in all_members})
                    ),
                    "homology_family": (
                        next(iter(families)) if len(families) == 1 else "mixed"
                    ),
                    "homology_merge_kind": (
                        next(iter(merge_kinds)) if len(merge_kinds) == 1 else "mixed"
                    ),
                    "homology_min_identity": f"{min(value[0] for value in all_metrics):.6f}",
                    "homology_min_query_coverage": f"{min(value[1] for value in all_metrics):.6f}",
                    "homology_min_representative_coverage": f"{min(value[2] for value in all_metrics):.6f}",
                    **component_annotations(all_members, result.records),
                }
            )
        rows[gene_id] = row
    if set(rows) != used_gene_ids:
        raise BuildError("gene-table namespace does not equal tx2gene gene namespace")
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for gene_id in sorted(rows):
            writer.writerow(rows[gene_id])


def validate_reference_outputs(
    result: BuildResult,
    input_to_output: Mapping[str, str],
    output_to_component: Mapping[str, tuple[str, ...]],
    output_to_representative: Mapping[str, str],
    tx2gene_output: Mapping[str, str],
) -> None:
    if set(input_to_output) != set(result.records):
        raise BuildError("input mapping does not cover the expected transcript universe")
    if set(input_to_output.values()) != set(output_to_component):
        raise BuildError("output namespace differs between mapping and components")
    if set(tx2gene_output) != set(output_to_component):
        raise BuildError("tx2gene transcript keys do not equal the output namespace")
    for output_id, component in output_to_component.items():
        representative = output_to_representative[output_id]
        if representative not in component:
            raise BuildError(f"representative is not a member of {output_id}")
        if output_id != representative:
            raise BuildError(f"output identifier is not its representative transcript: {output_id}")
        expected_gene_id = result.records[representative].gene_id
        if tx2gene_output[output_id] != expected_gene_id:
            raise BuildError(
                f"output {output_id!r} does not map to representative gene {expected_gene_id!r}"
            )


def build_reference(args: argparse.Namespace) -> dict[str, object]:
    paths = {
        "transcript_fasta": args.transcript_fasta,
        "gtf": args.gtf,
        "tx2gene": args.tx2gene,
        "gene_table": args.gene_table,
        "snorna_box": args.snorna_box,
        "trna_low_confidence": args.trna_low_confidence,
    }
    for label, path in paths.items():
        if not path.is_file():
            raise BuildError(f"{label} does not exist: {path}")
    if args.threads < 1:
        raise BuildError("--threads must be at least 1")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.mmseqs_temp is not None:
        args.mmseqs_temp.mkdir(parents=True, exist_ok=True)

    sequences = read_fasta(args.transcript_fasta)
    fasta_transcript_count = len(sequences)
    star_contigs, chr_name_path = read_star_contigs(args.star_index)
    gtf_records = read_gtf_expected(args.gtf, set(sequences), star_contigs)
    tx2gene = read_tx2gene(args.tx2gene)
    missing_tx2gene = sorted(set(gtf_records) - set(tx2gene))
    if missing_tx2gene:
        raise BuildError(
            f"tx2gene is missing {len(missing_tx2gene)} expected transcripts; "
            f"examples: {', '.join(missing_tx2gene[:5])}"
        )
    needed_gene_ids = {tx2gene[transcript_id] for transcript_id in gtf_records}
    gene_records, extra_gene_columns = read_gene_table(
        args.gene_table, needed_gene_ids, gtf_records
    )
    low_confidence = read_low_confidence(args.trna_low_confidence)
    sno_boxes = read_sno_boxes(args.snorna_box)
    records = build_transcript_records(
        sequences,
        gtf_records,
        tx2gene,
        gene_records,
        low_confidence,
        sno_boxes,
    )
    del sequences

    result = build_groups(
        records,
        mode=args.mode,
        mmseqs=args.mmseqs,
        threads=args.threads,
        temp_parent=args.mmseqs_temp,
    )
    input_to_output, output_to_component, output_to_representative = build_namespace(result)

    groups_path = args.output_dir / "homology.groups.tsv"
    representatives_path = args.output_dir / "homology.representatives.fa"
    tx2gene_path = args.output_dir / "homology.tx2gene.tsv"
    gene_table_path = args.output_dir / "homology.gene_table.tsv"
    manifest_path = args.output_dir / "homology.manifest.json"
    write_groups(
        groups_path,
        result,
        input_to_output,
        output_to_component,
        output_to_representative,
    )
    write_representatives(representatives_path, result, output_to_representative)
    tx2gene_output = write_tx2gene(
        tx2gene_path,
        result,
        output_to_component,
        output_to_representative,
    )
    write_gene_table(
        gene_table_path,
        result,
        gene_records,
        extra_gene_columns,
        tx2gene_output,
        output_to_component,
        output_to_representative,
    )
    validate_reference_outputs(
        result,
        input_to_output,
        output_to_component,
        output_to_representative,
        tx2gene_output,
    )

    files = {
        filename: {
            "sha256": file_sha256(args.output_dir / filename),
            "size_bytes": (args.output_dir / filename).stat().st_size,
        }
        for filename in OUTPUT_FILES
    }
    input_paths = {**paths, "star_chr_name": chr_name_path}
    input_files = {
        label: {
            "path": str(path.resolve()),
            "sha256": file_sha256(path),
            "size_bytes": path.stat().st_size,
        }
        for label, path in input_paths.items()
    }
    merged_components = [component for component in result.components if len(component) > 1]
    family_counts: dict[str, int] = defaultdict(int)
    for component in merged_components:
        family = result.records[component[0]].family or "unknown"
        family_counts[family] += 1
    near_members = [
        transcript_id
        for component in merged_components
        if result.merge_kinds[component] == "near95"
        for transcript_id in component
    ]
    builder_path = Path(__file__).resolve()
    manifest: dict[str, object] = {
        "schema_version": SCHEMA_VERSION,
        "algorithm_version": ALGORITHM_VERSION,
        "genome": args.genome,
        "mode": args.mode,
        "builder": {
            "filename": builder_path.name,
            "sha256": file_sha256(builder_path),
        },
        "parameters": {
            "exact_sequence_normalization": "uppercase,U-to-T,forward-strand",
            "eligible_gene_types": ["tRNA", "rRNA", "snRNA", "snoRNA", "scaRNA", "miRNA", "organellar equivalents"],
            "same_raw_biotype_only": True,
            "cross_gene_only": True,
            "representative_selection": "longest_sequence_then_lexicographic_transcript_id",
            "output_identifier": "representative_transcript_id",
            "output_gene_identifier": "representative_gene_id",
            "merged_group_merge_kind": args.mode,
            "near95_min_sequence_identity": 0.95 if args.mode == "near95" else None,
            "near95_min_query_and_target_coverage": 0.95 if args.mode == "near95" else None,
            "near95_nonidentical_families": ["tRNA", "snoRNA", "rRNA"] if args.mode == "near95" else [],
            "near95_nonidentical_min_sequence_length": 20 if args.mode == "near95" else None,
            "near95_includes_exact_safe_family_groups": args.mode == "near95",
        },
        "input_transcript_count": len(result.records),
        "input_transcript_sha256": name_set_sha256(result.records),
        "output_transcript_count": len(output_to_component),
        "output_transcript_sha256": name_set_sha256(output_to_component),
        "merged_group_count": len(merged_components),
        "merged_member_count": sum(len(component) for component in merged_components),
        "retained_transcript_count": sum(
            1 for component in result.components if len(component) == 1
        ),
        "merged_group_count_by_family": dict(sorted(family_counts.items())),
        "near95_similarity_audit": {
            "member_count": len(near_members),
            "minimum_identity": min(
                (result.member_metrics[item][0] for item in near_members), default=None
            ),
            "minimum_query_coverage": min(
                (result.member_metrics[item][1] for item in near_members), default=None
            ),
            "minimum_representative_coverage": min(
                (result.member_metrics[item][2] for item in near_members), default=None
            ),
        },
        "fasta_transcript_count": fasta_transcript_count,
        "gtf_star_fasta_intersection_count": len(gtf_records),
        "mmseqs": result.mmseqs_metadata,
        "inputs": input_files,
        "files": files,
    }
    with manifest_path.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return manifest


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Build a deterministic homology mapping for post-Salmon aggregation."
    )
    parser.add_argument("--genome", required=True, choices=("hg38", "mm10", "TAIR10"))
    parser.add_argument("--mode", choices=("exact", "near95"), default="exact")
    parser.add_argument("--transcript-fasta", required=True, type=Path)
    parser.add_argument("--gtf", required=True, type=Path)
    parser.add_argument("--star-index", required=True, type=Path)
    parser.add_argument("--tx2gene", required=True, type=Path)
    parser.add_argument("--gene-table", required=True, type=Path)
    parser.add_argument("--snorna-box", required=True, type=Path)
    parser.add_argument("--trna-low-confidence", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--mmseqs", default="mmseqs")
    parser.add_argument("--mmseqs-temp", type=Path)
    parser.add_argument("--threads", type=int, default=1)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        manifest = build_reference(args)
    except (BuildError, OSError, csv.Error, subprocess.SubprocessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        f"Built {args.genome} {args.mode} homology reference: "
        f"{manifest['input_transcript_count']} input transcripts -> "
        f"{manifest['output_transcript_count']} output rows "
        f"({manifest['merged_group_count']} merged groups)",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
