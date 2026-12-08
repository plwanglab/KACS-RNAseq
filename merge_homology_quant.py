#!/usr/bin/env python3
"""Collapse precomputed homologous transcript groups in a Salmon quantification.

This is deliberately a post-processing step.  It reads an existing ``quant.sf``
and a static, genome-specific homology reference, then writes one independent
Salmon-shaped table.  It never modifies Salmon's original output or auxiliary
files.

The reference directory must contain:

``homology.groups.tsv``
    One row per input transcript with the columns ``transcript_id``,
    ``output_id``, ``representative_transcript_id``, and ``merge_kind``.
    Retained transcripts map to themselves.  Every merged group maps to its
    original representative transcript identifier.

``homology.manifest.json``
    At minimum, ``input_transcript_count`` and ``input_transcript_sha256``.
    Output count/digest fields are also checked when present.  Digests are
    SHA-256 over sorted UTF-8 identifiers, each followed by a newline.

``homology.tx2gene.tsv`` (optional for stand-alone use, expected in production)
    Its transcript keys must exactly equal the output namespace.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation, localcontext
from pathlib import Path
from typing import Iterable, Mapping, Sequence


QUANT_COLUMNS = ("Name", "Length", "EffectiveLength", "TPM", "NumReads")
NUMERIC_COLUMNS = ("Length", "EffectiveLength", "TPM", "NumReads")
HEX_SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")


class MergeError(ValueError):
    """A validation error that should be presented without a traceback."""


@dataclass(frozen=True)
class QuantRow:
    """A validated input row, retaining its original numeric spellings."""

    name: str
    raw: Mapping[str, str]
    values: Mapping[str, Decimal]


@dataclass(frozen=True)
class MappingEntry:
    transcript_id: str
    output_id: str
    representative_transcript_id: str
    merge_kind: str


@dataclass(frozen=True)
class OutputRow:
    name: str
    length: str
    effective_length: str
    tpm: str
    num_reads: str

    def fields(self) -> tuple[str, str, str, str, str]:
        return (
            self.name,
            self.length,
            self.effective_length,
            self.tpm,
            self.num_reads,
        )


def name_set_sha256(names: Iterable[str]) -> str:
    """Return the canonical digest used by the homology manifest."""

    digest = hashlib.sha256()
    for name in sorted(names):
        digest.update(name.encode("utf-8"))
        digest.update(b"\n")
    return digest.hexdigest()


def file_sha256(path: Path) -> str:
    """Return a conventional SHA-256 digest of a file's raw bytes."""

    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
    except OSError as exc:
        raise MergeError(f"cannot hash reference file {path}: {exc}") from exc
    return digest.hexdigest()


def _validate_identifier(value: str, *, field: str, source: Path, line: int) -> str:
    if not value:
        raise MergeError(f"{source}:{line}: empty {field}")
    if value != value.strip():
        raise MergeError(f"{source}:{line}: {field} has leading/trailing whitespace: {value!r}")
    if "\t" in value or "\r" in value or "\n" in value:
        raise MergeError(f"{source}:{line}: {field} contains a tab or newline")
    return value


def _parse_nonnegative_decimal(raw: str, *, column: str, source: Path, line: int) -> Decimal:
    if raw == "" or raw != raw.strip():
        raise MergeError(f"{source}:{line}: invalid {column} value {raw!r}")
    try:
        value = Decimal(raw)
    except InvalidOperation as exc:
        raise MergeError(f"{source}:{line}: invalid {column} value {raw!r}") from exc
    if not value.is_finite():
        raise MergeError(f"{source}:{line}: non-finite {column} value {raw!r}")
    if value < 0:
        raise MergeError(f"{source}:{line}: negative {column} value {raw!r}")
    return value


def read_quant(path: Path) -> dict[str, QuantRow]:
    """Read and strictly validate a Salmon quant.sf file."""

    rows: dict[str, QuantRow] = {}
    try:
        handle = path.open("r", encoding="utf-8", newline="")
    except OSError as exc:
        raise MergeError(f"cannot open quantification {path}: {exc}") from exc

    with handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration as exc:
            raise MergeError(f"quantification is empty: {path}") from exc
        if header:
            header[0] = header[0].lstrip("\ufeff")
        if len(header) != len(set(header)):
            raise MergeError(f"duplicate column name in {path}: {header}")
        missing = [column for column in QUANT_COLUMNS if column not in header]
        if missing:
            raise MergeError(f"{path}: missing required columns: {', '.join(missing)}")
        index = {column: header.index(column) for column in QUANT_COLUMNS}

        for line_number, fields in enumerate(reader, start=2):
            if not fields or (len(fields) == 1 and fields[0] == ""):
                continue
            if len(fields) != len(header):
                raise MergeError(
                    f"{path}:{line_number}: expected {len(header)} tab-separated fields, "
                    f"found {len(fields)}"
                )
            name = _validate_identifier(
                fields[index["Name"]], field="Name", source=path, line=line_number
            )
            if name in rows:
                raise MergeError(f"{path}:{line_number}: duplicate Name {name!r}")
            raw = {column: fields[index[column]] for column in NUMERIC_COLUMNS}
            values = {
                column: _parse_nonnegative_decimal(
                    raw[column], column=column, source=path, line=line_number
                )
                for column in NUMERIC_COLUMNS
            }
            rows[name] = QuantRow(name=name, raw=raw, values=values)

    if not rows:
        raise MergeError(f"quantification has no data rows: {path}")
    return rows


def _noncomment_lines(path: Path) -> list[str]:
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            return [line for line in handle if line.strip() and not line.lstrip().startswith("#")]
    except OSError as exc:
        raise MergeError(f"cannot open reference file {path}: {exc}") from exc


def _find_column(fieldnames: Sequence[str], aliases: Sequence[str], *, label: str, path: Path) -> str:
    normalized = {name.strip().lower(): name for name in fieldnames}
    for alias in aliases:
        if alias.lower() in normalized:
            return normalized[alias.lower()]
    raise MergeError(
        f"{path}: missing {label} column; accepted names: {', '.join(aliases)}"
    )


def read_mapping(path: Path) -> dict[str, MappingEntry]:
    """Read the complete input-to-output transcript mapping."""

    lines = _noncomment_lines(path)
    if not lines:
        raise MergeError(f"mapping is empty: {path}")
    reader = csv.DictReader(lines, delimiter="\t")
    if not reader.fieldnames:
        raise MergeError(f"mapping has no header: {path}")
    fieldnames = [name.lstrip("\ufeff") if i == 0 else name for i, name in enumerate(reader.fieldnames)]
    reader.fieldnames = fieldnames
    if len(fieldnames) != len(set(fieldnames)):
        raise MergeError(f"duplicate column name in {path}: {fieldnames}")

    source_column = _find_column(
        fieldnames,
        ("transcript_id", "input_transcript_id", "member_transcript_id", "member_id", "input_id"),
        label="input transcript",
        path=path,
    )
    output_column = _find_column(
        fieldnames,
        ("output_id", "output_transcript_id", "homology_id", "group_id", "merged_id"),
        label="output transcript",
        path=path,
    )
    representative_column = _find_column(
        fieldnames,
        ("representative_transcript_id", "representative_id", "representative"),
        label="representative transcript",
        path=path,
    )
    merge_kind_column = _find_column(
        fieldnames,
        ("merge_kind", "group_kind", "homology_kind"),
        label="merge kind",
        path=path,
    )

    entries: dict[str, MappingEntry] = {}
    for line_number, row in enumerate(reader, start=2):
        if None in row:
            raise MergeError(f"{path}:{line_number}: too many tab-separated fields")
        source_id = _validate_identifier(
            row.get(source_column, ""), field="transcript_id", source=path, line=line_number
        )
        output_id = _validate_identifier(
            row.get(output_column, ""), field="output_id", source=path, line=line_number
        )
        representative_id = _validate_identifier(
            row.get(representative_column, ""),
            field="representative_transcript_id",
            source=path,
            line=line_number,
        )
        merge_kind = _validate_identifier(
            row.get(merge_kind_column, ""),
            field="merge_kind",
            source=path,
            line=line_number,
        )
        if merge_kind not in {"retained", "exact", "near95"}:
            raise MergeError(
                f"{path}:{line_number}: unsupported merge_kind {merge_kind!r}"
            )
        if source_id in entries:
            raise MergeError(f"{path}:{line_number}: duplicate mapping for {source_id!r}")
        entries[source_id] = MappingEntry(
            source_id, output_id, representative_id, merge_kind
        )

    if not entries:
        raise MergeError(f"mapping has no data rows: {path}")
    _validate_mapping_structure(entries, path)
    return entries


def _validate_mapping_structure(entries: Mapping[str, MappingEntry], path: Path) -> None:
    groups: dict[str, list[MappingEntry]] = defaultdict(list)
    for entry in entries.values():
        groups[entry.output_id].append(entry)

    for output_id, members in groups.items():
        representatives = {member.representative_transcript_id for member in members}
        if len(representatives) != 1:
            raise MergeError(
                f"{path}: output {output_id!r} has inconsistent representatives: "
                f"{', '.join(sorted(representatives))}"
            )
        representative = next(iter(representatives))
        merge_kinds = {member.merge_kind for member in members}
        if len(merge_kinds) != 1:
            raise MergeError(
                f"{path}: output {output_id!r} has inconsistent merge kinds: "
                f"{', '.join(sorted(merge_kinds))}"
            )
        merge_kind = next(iter(merge_kinds))
        member_ids = {member.transcript_id for member in members}
        if representative not in member_ids:
            raise MergeError(
                f"{path}: representative {representative!r} is not a member of output {output_id!r}"
            )
        if output_id != representative:
            raise MergeError(
                f"{path}: output {output_id!r} must equal its representative "
                f"transcript ID {representative!r}"
            )

        if len(members) == 1:
            if merge_kind != "retained" or member_ids != {output_id}:
                raise MergeError(
                    f"{path}: retained output {output_id!r} must be a one-to-one "
                    "self mapping with merge_kind 'retained'"
                )
        elif merge_kind not in {"exact", "near95"}:
            raise MergeError(
                f"{path}: merged output {output_id!r} must have merge_kind "
                "'exact' or 'near95'"
            )


def _load_json(path: Path) -> Mapping[str, object]:
    try:
        with path.open("r", encoding="utf-8") as handle:
            value = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        raise MergeError(f"cannot read manifest {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise MergeError(f"manifest root must be a JSON object: {path}")
    return value


def validate_manifest_selection(
    manifest: Mapping[str, object],
    *,
    path: Path,
    expected_genome: str | None,
    expected_mode: str | None,
) -> str:
    """Ensure workflow-selected reference identity matches the loaded bundle."""

    parameters = manifest.get("parameters")
    parameter_values = parameters if isinstance(parameters, dict) else {}

    if expected_genome is not None:
        observed_genome = manifest.get(
            "genome", manifest.get("reference_genome", parameter_values.get("genome"))
        )
        if not isinstance(observed_genome, str) or observed_genome != expected_genome:
            raise MergeError(
                f"{path}: reference genome mismatch: expected {expected_genome!r}, "
                f"observed {observed_genome!r}"
            )

    observed_mode = manifest.get(
        "mode", manifest.get("homology_mode", parameter_values.get("mode"))
    )
    if not isinstance(observed_mode, str) or observed_mode not in {"exact", "near95"}:
        raise MergeError(
            f"{path}: manifest must identify homology mode as 'exact' or 'near95'; "
            f"observed {observed_mode!r}"
        )
    if expected_mode is not None and observed_mode != expected_mode:
        raise MergeError(
            f"{path}: homology mode mismatch: expected {expected_mode!r}, "
            f"observed {observed_mode!r}"
        )
    return observed_mode


def validate_mapping_mode(
    mapping: Mapping[str, MappingEntry], *, mode: str, path: Path
) -> None:
    """Require every merged group to match the reference bundle's mode."""

    groups: dict[str, list[MappingEntry]] = defaultdict(list)
    for entry in mapping.values():
        groups[entry.output_id].append(entry)
    incompatible = [
        (output_id, members[0].merge_kind)
        for output_id, members in groups.items()
        if len(members) > 1 and members[0].merge_kind != mode
    ]
    if incompatible:
        preview = ", ".join(
            f"{output_id!r} ({merge_kind})"
            for output_id, merge_kind in sorted(incompatible)[:5]
        )
        raise MergeError(
            f"{path}: {mode!r} homology reference contains merged groups from "
            f"a different mode: {preview}"
        )


def _artifact_digest_from_manifest(
    manifest: Mapping[str, object], path: Path, *, kind: str, manifest_path: Path
) -> str | None:
    """Find an optional raw-file checksum in common manifest layouts."""

    basenames = {
        path.name,
        "homology.groups.tsv" if kind == "groups" else "homology.tx2gene.tsv",
        kind,
    }
    digest_value: object | None = None

    top_level_keys = {
        "groups": ("groups_sha256", "homology_groups_sha256", "mapping_sha256"),
        "tx2gene": ("tx2gene_sha256", "homology_tx2gene_sha256"),
    }[kind]
    for key in top_level_keys:
        if key in manifest:
            digest_value = manifest[key]
            break

    if digest_value is None:
        for container_key in ("files", "artifacts", "checksums", "file_sha256"):
            container = manifest.get(container_key)
            if not isinstance(container, dict):
                continue
            for basename in basenames:
                if basename not in container:
                    continue
                candidate = container[basename]
                if isinstance(candidate, dict):
                    digest_value = candidate.get("sha256")
                else:
                    digest_value = candidate
                break
            if digest_value is not None:
                break

    if digest_value is None:
        return None
    if not isinstance(digest_value, str) or not HEX_SHA256_RE.fullmatch(digest_value):
        raise MergeError(
            f"{manifest_path}: invalid SHA-256 recorded for {path.name}: {digest_value!r}"
        )
    return digest_value.lower()


def validate_artifact_digest(
    path: Path, manifest: Mapping[str, object], *, kind: str, manifest_path: Path
) -> None:
    """Verify a reference artifact when its checksum is present in the manifest."""

    expected = _artifact_digest_from_manifest(
        manifest, path, kind=kind, manifest_path=manifest_path
    )
    if expected is None:
        return
    observed = file_sha256(path)
    if observed != expected:
        raise MergeError(
            f"{path}: SHA-256 mismatch; manifest expected {expected}, observed {observed}"
        )


def _manifest_candidates(manifest: Mapping[str, object], kind: str) -> list[Mapping[str, object]]:
    candidates: list[Mapping[str, object]] = [manifest]
    for key in (kind, f"{kind}_universe", f"expected_{kind}"):
        value = manifest.get(key)
        if isinstance(value, dict):
            candidates.append(value)
    universes = manifest.get("universes")
    if isinstance(universes, dict):
        value = universes.get(kind)
        if isinstance(value, dict):
            candidates.append(value)
    return candidates


def _manifest_count_digest(
    manifest: Mapping[str, object], *, kind: str, required: bool, path: Path
) -> tuple[int, str] | None:
    if kind == "input":
        count_keys = (
            "input_transcript_count",
            "input_name_count",
            "expected_input_count",
            "transcript_count",
            "name_count",
            "count",
        )
        digest_keys = (
            "input_transcript_sha256",
            "input_name_sha256",
            "input_names_sha256",
            "expected_input_sha256",
            "transcript_sha256",
            "name_sha256",
            "sha256",
        )
    else:
        count_keys = (
            "output_transcript_count",
            "output_name_count",
            "expected_output_count",
            "transcript_count",
            "name_count",
            "count",
        )
        digest_keys = (
            "output_transcript_sha256",
            "output_name_sha256",
            "output_names_sha256",
            "expected_output_sha256",
            "transcript_sha256",
            "name_sha256",
            "sha256",
        )

    count: object | None = None
    digest: object | None = None
    for candidate in _manifest_candidates(manifest, kind):
        for key in count_keys:
            if key in candidate:
                count = candidate[key]
                break
        for key in digest_keys:
            if key in candidate:
                digest = candidate[key]
                break
        if count is not None or digest is not None:
            break

    if count is None and digest is None and not required:
        return None
    if count is None or digest is None:
        raise MergeError(f"{path}: manifest must provide both {kind} count and SHA-256 digest")
    if isinstance(count, bool):
        raise MergeError(f"{path}: invalid {kind} transcript count {count!r}")
    try:
        parsed_count = int(count)
    except (TypeError, ValueError) as exc:
        raise MergeError(f"{path}: invalid {kind} transcript count {count!r}") from exc
    if parsed_count < 0 or str(parsed_count) != str(count):
        raise MergeError(f"{path}: invalid {kind} transcript count {count!r}")
    if not isinstance(digest, str) or not HEX_SHA256_RE.fullmatch(digest):
        raise MergeError(f"{path}: invalid {kind} SHA-256 digest {digest!r}")
    return parsed_count, digest.lower()


def _describe_set_difference(expected: set[str], observed: set[str]) -> str:
    missing = sorted(expected - observed)
    extra = sorted(observed - expected)
    pieces = []
    if missing:
        pieces.append(
            f"missing {len(missing)} [{', '.join(repr(name) for name in missing[:5])}]"
        )
    if extra:
        pieces.append(f"extra {len(extra)} [{', '.join(repr(name) for name in extra[:5])}]")
    return "; ".join(pieces) or "sets differ"


def validate_manifest_universe(
    names: set[str], manifest: Mapping[str, object], *, kind: str, required: bool, path: Path
) -> None:
    expected = _manifest_count_digest(manifest, kind=kind, required=required, path=path)
    if expected is None:
        return
    expected_count, expected_digest = expected
    observed_digest = name_set_sha256(names)
    if len(names) != expected_count or observed_digest != expected_digest:
        raise MergeError(
            f"{path}: {kind} universe mismatch: expected count={expected_count}, "
            f"sha256={expected_digest}; observed count={len(names)}, sha256={observed_digest}"
        )


def read_tx2gene_keys(path: Path) -> set[str]:
    """Read unique transcript keys from a headered or two-column tx2gene TSV."""

    lines = _noncomment_lines(path)
    if not lines:
        raise MergeError(f"tx2gene table is empty: {path}")
    reader = csv.reader(lines, delimiter="\t")
    rows = list(reader)
    if not rows or not rows[0]:
        raise MergeError(f"tx2gene table is empty: {path}")

    header_aliases = {
        "transcript_id",
        "transcript",
        "tx_id",
        "tx",
        "name",
        "output_id",
    }
    first = rows[0][0].lstrip("\ufeff")
    start = 0
    transcript_index = 0
    normalized_header = [field.strip().lower() for field in rows[0]]
    if first.strip().lower() in header_aliases:
        start = 1
        for index, field in enumerate(normalized_header):
            if field in header_aliases:
                transcript_index = index
                break

    keys: set[str] = set()
    for row_index, fields in enumerate(rows[start:], start=start + 1):
        if len(fields) != 2:
            raise MergeError(
                f"{path}:{row_index}: expected exactly two tab-separated fields, "
                f"found {len(fields)}"
            )
        name = _validate_identifier(
            fields[transcript_index], field="transcript_id", source=path, line=row_index
        )
        gene_index = 1 - transcript_index
        _validate_identifier(
            fields[gene_index], field="gene_id", source=path, line=row_index
        )
        if name in keys:
            raise MergeError(f"{path}:{row_index}: duplicate transcript key {name!r}")
        keys.add(name)
    if not keys:
        raise MergeError(f"tx2gene table has no data rows: {path}")
    return keys


def _format_decimal(value: Decimal) -> str:
    if value == 0:
        return "0"
    rendered = format(value, "f")
    if "." in rendered:
        rendered = rendered.rstrip("0").rstrip(".")
    return rendered


def aggregate_rows(
    quant_rows: Mapping[str, QuantRow], mapping: Mapping[str, MappingEntry]
) -> list[OutputRow]:
    """Aggregate mapped groups and return lexicographically sorted rows."""

    quant_names = set(quant_rows)
    mapping_names = set(mapping)
    if quant_names != mapping_names:
        raise MergeError(
            "quantification Name set does not exactly match the homology reference input set: "
            + _describe_set_difference(mapping_names, quant_names)
        )
    _validate_mapping_structure(mapping, Path("<in-memory homology mapping>"))

    groups: dict[str, list[MappingEntry]] = defaultdict(list)
    for entry in mapping.values():
        groups[entry.output_id].append(entry)

    output: list[OutputRow] = []
    with localcontext() as context:
        context.prec = 80
        for output_id in sorted(groups):
            members = sorted(groups[output_id], key=lambda entry: entry.transcript_id)
            representative_id = members[0].representative_transcript_id
            representative = quant_rows[representative_id]

            if len(members) == 1:
                member = quant_rows[members[0].transcript_id]
                output.append(
                    OutputRow(
                        name=output_id,
                        length=member.raw["Length"],
                        effective_length=member.raw["EffectiveLength"],
                        tpm=member.raw["TPM"],
                        num_reads=member.raw["NumReads"],
                    )
                )
                continue

            source_rows = [quant_rows[member.transcript_id] for member in members]
            undefined_effective_length = [
                row.name
                for row in source_rows
                if row.values["NumReads"] > 0 and row.values["EffectiveLength"] == 0
            ]
            if undefined_effective_length:
                raise MergeError(
                    f"cannot aggregate {output_id!r}: positive NumReads with zero "
                    "EffectiveLength for "
                    + ", ".join(repr(name) for name in undefined_effective_length[:5])
                )
            tpm = sum((row.values["TPM"] for row in source_rows), Decimal(0))
            num_reads = sum((row.values["NumReads"] for row in source_rows), Decimal(0))

            eligible = [
                row
                for row in source_rows
                if row.values["NumReads"] > 0 and row.values["EffectiveLength"] > 0
            ]
            denominator = sum(
                (
                    row.values["NumReads"] / row.values["EffectiveLength"]
                    for row in eligible
                ),
                Decimal(0),
            )
            if eligible and denominator > 0:
                eligible_counts = sum(
                    (row.values["NumReads"] for row in eligible), Decimal(0)
                )
                effective_length = _format_decimal(eligible_counts / denominator)
            else:
                effective_length = representative.raw["EffectiveLength"]

            output.append(
                OutputRow(
                    name=output_id,
                    length=representative.raw["Length"],
                    effective_length=effective_length,
                    tpm=_format_decimal(tpm),
                    num_reads=_format_decimal(num_reads),
                )
            )

    return output


def _decimal_close(observed: Decimal, expected: Decimal) -> bool:
    absolute_tolerance = Decimal("1e-9")
    relative_tolerance = Decimal("1e-12") * abs(expected)
    return abs(observed - expected) <= max(absolute_tolerance, relative_tolerance)


def validate_output(
    output_rows: Sequence[OutputRow],
    quant_rows: Mapping[str, QuantRow],
    mapping: Mapping[str, MappingEntry],
    *,
    manifest: Mapping[str, object],
    manifest_path: Path,
    tx2gene_keys: set[str] | None,
) -> None:
    output_names = [row.name for row in output_rows]
    if output_names != sorted(output_names):
        raise MergeError("internal error: output rows are not sorted by Name")
    if len(output_names) != len(set(output_names)):
        raise MergeError("internal error: duplicate output Names")

    expected_output_names = {entry.output_id for entry in mapping.values()}
    observed_output_names = set(output_names)
    if observed_output_names != expected_output_names:
        raise MergeError(
            "output Name set does not match mapping: "
            + _describe_set_difference(expected_output_names, observed_output_names)
        )
    if len(output_rows) != len(expected_output_names):
        raise MergeError(
            f"output row count mismatch: expected {len(expected_output_names)}, "
            f"observed {len(output_rows)}"
        )

    merged_nonrepresentative_names = {
        entry.transcript_id
        for entry in mapping.values()
        if entry.merge_kind in {"exact", "near95"}
        and entry.transcript_id != entry.representative_transcript_id
    }
    leaked = merged_nonrepresentative_names & observed_output_names
    if leaked:
        raise MergeError(
            "merged source transcript identifiers leaked into output: "
            + ", ".join(sorted(leaked)[:5])
        )

    validate_manifest_universe(
        observed_output_names,
        manifest,
        kind="output",
        required=False,
        path=manifest_path,
    )
    if tx2gene_keys is not None and observed_output_names != tx2gene_keys:
        raise MergeError(
            "output Name set does not exactly match homology.tx2gene.tsv keys: "
            + _describe_set_difference(tx2gene_keys, observed_output_names)
        )

    source_tpm = sum((row.values["TPM"] for row in quant_rows.values()), Decimal(0))
    source_reads = sum(
        (row.values["NumReads"] for row in quant_rows.values()), Decimal(0)
    )
    try:
        output_tpm = sum((Decimal(row.tpm) for row in output_rows), Decimal(0))
        output_reads = sum((Decimal(row.num_reads) for row in output_rows), Decimal(0))
    except InvalidOperation as exc:
        raise MergeError("internal error: generated a non-numeric abundance") from exc

    if not _decimal_close(output_tpm, source_tpm):
        raise MergeError(
            f"TPM conservation failed: input={source_tpm}, output={output_tpm}"
        )
    if not _decimal_close(output_reads, source_reads):
        raise MergeError(
            f"NumReads conservation failed: input={source_reads}, output={output_reads}"
        )

    for row in output_rows:
        for column, raw in zip(NUMERIC_COLUMNS, row.fields()[1:]):
            _parse_nonnegative_decimal(
                raw, column=column, source=Path("<generated output>"), line=0
            )


def atomic_write(path: Path, rows: Sequence[OutputRow]) -> None:
    """Write a complete table beside its destination, then atomically replace it."""

    path.parent.mkdir(parents=True, exist_ok=True)
    file_descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".tmp", dir=path.parent
    )
    temporary_path = Path(temporary_name)
    try:
        # mkstemp deliberately creates mode 0600. Pipeline products should instead
        # follow the caller's normal file-creation policy so collaborators can read
        # them when the project umask permits group access.
        current_umask = os.umask(0)
        os.umask(current_umask)
        os.fchmod(file_descriptor, 0o666 & ~current_umask)
        with os.fdopen(file_descriptor, "w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(QUANT_COLUMNS)
            for row in rows:
                writer.writerow(row.fields())
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary_path, path)
    except BaseException:
        try:
            temporary_path.unlink()
        except FileNotFoundError:
            pass
        raise


def _resolve_file(
    explicit: Path | None,
    reference_dir: Path | None,
    candidates: Sequence[str],
    *,
    label: str,
    required: bool,
) -> Path | None:
    if explicit is not None:
        if not explicit.is_file():
            raise MergeError(f"{label} file does not exist: {explicit}")
        return explicit
    if reference_dir is not None:
        for candidate in candidates:
            path = reference_dir / candidate
            if path.is_file():
                return path
    if required:
        location = reference_dir if reference_dir is not None else "(no --reference-dir)"
        raise MergeError(
            f"cannot find {label} under {location}; expected one of: {', '.join(candidates)}"
        )
    return None


def merge_quant(
    quant_path: Path,
    output_path: Path,
    *,
    reference_dir: Path | None = None,
    groups_path: Path | None = None,
    manifest_path: Path | None = None,
    tx2gene_path: Path | None = None,
    expected_genome: str | None = None,
    expected_mode: str | None = None,
) -> tuple[int, int]:
    """Validate, merge, and atomically write one homology quantification."""

    quant_path = Path(quant_path)
    output_path = Path(output_path)
    reference_dir = Path(reference_dir) if reference_dir is not None else None
    groups_path = Path(groups_path) if groups_path is not None else None
    manifest_path = Path(manifest_path) if manifest_path is not None else None
    tx2gene_path = Path(tx2gene_path) if tx2gene_path is not None else None

    if quant_path.resolve() == output_path.resolve():
        raise MergeError("--output must differ from the input quant.sf path")
    if reference_dir is not None and not reference_dir.is_dir():
        raise MergeError(f"reference directory does not exist: {reference_dir}")

    groups_path = _resolve_file(
        groups_path,
        reference_dir,
        ("homology.groups.tsv", "homology.mapping.tsv", "groups.tsv"),
        label="homology mapping",
        required=True,
    )
    manifest_path = _resolve_file(
        manifest_path,
        reference_dir,
        ("homology.manifest.json", "manifest.json"),
        label="homology manifest",
        required=True,
    )
    tx2gene_path = _resolve_file(
        tx2gene_path,
        reference_dir,
        ("homology.tx2gene.tsv",),
        label="homology tx2gene",
        required=False,
    )
    assert groups_path is not None
    assert manifest_path is not None

    manifest = _load_json(manifest_path)
    reference_mode = validate_manifest_selection(
        manifest,
        path=manifest_path,
        expected_genome=expected_genome,
        expected_mode=expected_mode,
    )
    validate_artifact_digest(
        groups_path, manifest, kind="groups", manifest_path=manifest_path
    )
    if tx2gene_path is not None:
        validate_artifact_digest(
            tx2gene_path, manifest, kind="tx2gene", manifest_path=manifest_path
        )

    quant_rows = read_quant(quant_path)
    mapping = read_mapping(groups_path)
    validate_mapping_mode(mapping, mode=reference_mode, path=groups_path)

    input_names = set(quant_rows)
    mapping_names = set(mapping)
    if input_names != mapping_names:
        raise MergeError(
            "quantification Name set does not exactly match the homology mapping: "
            + _describe_set_difference(mapping_names, input_names)
        )
    validate_manifest_universe(
        input_names, manifest, kind="input", required=True, path=manifest_path
    )

    tx2gene_keys = read_tx2gene_keys(tx2gene_path) if tx2gene_path is not None else None
    output_rows = aggregate_rows(quant_rows, mapping)
    validate_output(
        output_rows,
        quant_rows,
        mapping,
        manifest=manifest,
        manifest_path=manifest_path,
        tx2gene_keys=tx2gene_keys,
    )
    atomic_write(output_path, output_rows)
    return len(quant_rows), len(output_rows)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Merge precomputed homologous transcripts in a Salmon quant.sf file."
    )
    parser.add_argument("--quant", required=True, type=Path, help="Original Salmon quant.sf")
    parser.add_argument(
        "--reference-dir",
        type=Path,
        help="Directory containing homology.groups.tsv and homology.manifest.json",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="New threshold-specific homology quantification",
    )
    parser.add_argument("--groups", type=Path, help="Override homology mapping TSV")
    parser.add_argument("--manifest", type=Path, help="Override homology manifest JSON")
    parser.add_argument("--tx2gene", type=Path, help="Override homology tx2gene TSV")
    parser.add_argument(
        "--expected-genome",
        help="Require this genome identifier in the reference manifest",
    )
    parser.add_argument(
        "--expected-mode",
        choices=("exact", "near95"),
        help="Require this homology mode in the reference manifest",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        input_count, output_count = merge_quant(
            args.quant,
            args.output,
            reference_dir=args.reference_dir,
            groups_path=args.groups,
            manifest_path=args.manifest,
            tx2gene_path=args.tx2gene,
            expected_genome=args.expected_genome,
            expected_mode=args.expected_mode,
        )
    except (MergeError, OSError, csv.Error) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        f"Wrote {args.output} ({input_count} input transcripts -> "
        f"{output_count} output transcripts)",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
