#!/usr/bin/env python3
"""Sample-sheet loading used by the KacsRNA-seq Snakemake workflow."""

from __future__ import annotations

import csv
import json
import os
import warnings
from collections import OrderedDict
from pathlib import Path
from typing import Any


VALID_LIBRARY_TYPES = {"RF", "FR", "R", "F", "NONE"}


def resolve_resource_paths(obj: Any, base: Path) -> Any:
    """Resolve the string paths of a parsed resources.yaml.

    Parameters
    ----------
    obj : Any
        Parsed YAML value: nested dicts/lists of path strings.
    base : Path
        Directory against which relative paths are resolved, normally the
        directory containing the resources file.

    Returns
    -------
    Any
        The same structure with ``~`` and environment variables expanded and
        relative paths joined to ``base``. Empty strings and non-string
        scalars are returned unchanged.
    """
    if isinstance(obj, dict):
        return {key: resolve_resource_paths(value, base) for key, value in obj.items()}
    if isinstance(obj, list):
        return [resolve_resource_paths(value, base) for value in obj]
    if isinstance(obj, str) and obj.strip():
        expanded = os.path.expandvars(os.path.expanduser(obj.strip()))
        if os.path.isabs(expanded):
            return expanded
        return str(Path(base) / expanded)
    return obj


def _read_sample_sheet(path: Path) -> tuple[dict[str, str], list[dict[str, str]]]:
    metadata: dict[str, str] = {}
    table_lines: list[str] = []

    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("##"):
                entry = line[2:].strip()
                if "=" not in entry:
                    raise ValueError(
                        f"Malformed metadata at {path}:{line_number}; expected ##key=value"
                    )
                key, value = entry.split("=", 1)
                metadata[key.strip()] = value.strip()
            elif line.startswith("#") or not line.strip():
                continue
            else:
                table_lines.append(line)

    if not table_lines:
        raise ValueError(f"Sample sheet contains no table rows: {path}")

    reader = csv.DictReader(table_lines, delimiter="\t")
    if reader.fieldnames is None or "sample" not in reader.fieldnames:
        raise ValueError(f"Sample sheet must contain a 'sample' column: {path}")
    rows = [
        {key: (value or "").strip() for key, value in row.items()}
        for row in reader
    ]
    if not rows:
        raise ValueError(f"Sample sheet contains a header but no samples: {path}")
    return metadata, rows


def _resolve_fastq(base_path: str, value: str) -> str:
    expanded = os.path.expanduser(value)
    if os.path.isabs(expanded):
        return expanded
    return os.path.join(os.path.expanduser(base_path), expanded)


def _merge_sample_runs(
    existing: dict[str, Any],
    incoming: dict[str, Any],
    *,
    sample: str,
    run_key: str,
    source: Path,
) -> dict[str, Any]:
    merged = dict(incoming)
    for key in set(existing).union(incoming):
        old_value = existing.get(key, "")
        new_value = incoming.get(key, "")
        if key in {"R1", "R2"}:
            old_files = old_value if isinstance(old_value, list) else [old_value]
            new_files = new_value if isinstance(new_value, list) else [new_value]
            merged[key] = [value for value in old_files + new_files if value]
        elif key == run_key:
            continue
        elif old_value != new_value:
            raise ValueError(
                f"Sample {sample!r} has inconsistent {key!r} values in "
                f"{source}: {old_value!r} versus {new_value!r}"
            )
        else:
            merged[key] = old_value
    return merged


def _write_sample_inventory(
    sample_data: dict[str, dict[str, Any]],
    save_prefix: str,
) -> None:
    prefix = Path(save_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with Path(f"{prefix}.json").open("w", encoding="utf-8") as handle:
        json.dump(sample_data, handle, indent=4)
        handle.write("\n")

    columns: list[str] = []
    for row in sample_data.values():
        for key in row:
            if key not in columns:
                columns.append(key)
    with Path(f"{prefix}.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample_id", *columns])
        for sample_id, row in sample_data.items():
            writer.writerow(
                [
                    sample_id,
                    *[
                        ";".join(value) if isinstance(value, list) else value
                        for value in (row.get(column, "") for column in columns)
                    ],
                ]
            )


def load_sample_info(
    fn: str,
    allow_multi_runs: bool = False,
    append_genome_version: bool = True,
    run_key: str = "run",
    save_prefix: str | None = None,
) -> dict[str, dict[str, Any]]:
    """Load a paired-end sample sheet and optionally merge repeated lane rows."""
    source = Path(os.path.expanduser(fn))
    metadata, rows = _read_sample_sheet(source)
    if "path" not in metadata:
        raise ValueError("Sample-sheet metadata must contain a ##path=... entry")

    samples: OrderedDict[str, dict[str, Any]] = OrderedDict()
    for row in rows:
        sample = row.get("sample", "")
        if not sample:
            raise ValueError(f"Encountered an empty sample name in {source}")
        if not row.get("R1") or not row.get("R2"):
            raise ValueError(
                f"Sample {sample!r} must provide paired R1 and R2 FASTQ files"
            )

        row["R1"] = _resolve_fastq(metadata["path"], row["R1"])
        row["R2"] = _resolve_fastq(metadata["path"], row["R2"])
        if not row.get("genome") and metadata.get("genome"):
            row["genome"] = metadata["genome"]
        if not row.get("genome"):
            raise ValueError(f"Sample {sample!r} has no genome in {source}")

        if not row.get("library_type") and metadata.get("library_type"):
            row["library_type"] = metadata["library_type"]
        if row.get("library_type") and row["library_type"] not in VALID_LIBRARY_TYPES:
            raise ValueError(
                f"Invalid library_type {row['library_type']!r} for sample "
                f"{sample!r}; expected one of {sorted(VALID_LIBRARY_TYPES)}"
            )
        if row.get("group") and row["group"] not in {"IP", "input"}:
            raise ValueError(
                f"Invalid group {row['group']!r} for sample {sample!r}; "
                "expected 'IP' or 'input'"
            )

        row["__layout__"] = "PE"
        if sample in samples:
            if not allow_multi_runs:
                raise ValueError(f"Duplicate sample name {sample!r} in {source}")
            warnings.warn(
                f"Duplicate sample name {sample!r} in {source}; merging FASTQ lanes.",
                stacklevel=2,
            )
            row = _merge_sample_runs(
                samples[sample],
                row,
                sample=sample,
                run_key=run_key,
                source=source,
            )
        samples[sample] = row

    if append_genome_version:
        sample_data = OrderedDict(
            (f"{sample}.{row['genome']}", row)
            for sample, row in samples.items()
        )
    else:
        sample_data = samples

    if save_prefix is not None:
        _write_sample_inventory(sample_data, save_prefix)
    return sample_data
