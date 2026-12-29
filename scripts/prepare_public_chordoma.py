#!/usr/bin/env python3
"""Retrieve the pinned public files and select the 32 chordoma tumor columns."""
import argparse
import csv
import json
import shutil
import socket
import tempfile
from pathlib import Path
from urllib.request import urlopen

from convert_public_tpm import CONFIG, COUNTS, FULL, META, ROOT, read_counts, sha256
from rnaseq.bio_helpers import login_host


def prepare_file(relative, spec, source):
    target = ROOT / relative
    if target.exists():
        if sha256(target) != spec["sha256"]:
            raise ValueError(f"Existing file differs from the pinned input: {target}")
        print("Verified", relative)
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as folder:
        stage = Path(folder) / target.name
        if source:
            shutil.copyfile(source / relative, stage)
        else:
            print("Downloading", spec["url"], flush=True)
            with urlopen(spec["url"], timeout=120) as response, stage.open("wb") as out:
                shutil.copyfileobj(response, out)
        if sha256(stage) != spec["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {relative}")
        stage.replace(target)
    print("Verified", relative)


def select_tumors():
    with META.open(newline="") as f:
        records = list(csv.DictReader(f))
    metadata = {r["sample"]: r for r in records}
    if len(metadata) != len(records):
        raise ValueError("Duplicate metadata sample")
    with tempfile.TemporaryDirectory(dir=COUNTS.parent) as folder:
        subset = Path(folder) / COUNTS.name
        with FULL.open(newline="") as src, subset.open("w", newline="") as dst:
            reader = csv.reader(src)
            writer = csv.writer(dst, lineterminator="\n")
            header = next(reader)
            if header[0] != "gene" or len(set(header)) != len(header):
                raise ValueError("Missing gene column or duplicate sample")
            columns = [0] + [i for i, s in enumerate(header[1:], 1)
                             if metadata[s]["source"] == "chordoma"]
            if len(columns) != 33:
                raise ValueError("Expected 32 tumors")
            writer.writerow([header[i] for i in columns])
            for row in reader:
                if len(row) != len(header):
                    raise ValueError(f"Unexpected column count at line {reader.line_num}")
                writer.writerow([row[i] for i in columns])
        # Export only the fields needed to describe the count-table columns.
        key = Path(folder) / "sample_metadata.tsv"
        with key.open("w", newline="") as dst:
            writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample", "source", "published_type", "used_for_tpm"])
            for i, sample in enumerate(header[1:], 1):
                record = metadata[sample]
                writer.writerow([sample, record["source"], record["type"], i in columns])
        subset.replace(COUNTS)
        key.replace(COUNTS.parent / key.name)
    samples, counts = read_counts()
    print(f"Verified {len(counts):,} genes and {len(samples)} tumors in source order.")


def main():
    if login_host(socket.gethostname()):
        raise SystemExit("Do not run this preparation on a cluster login node.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-dir", type=Path, metavar="ROOT",
                        help="Copy the five inputs from ROOT/data/... instead of downloading them.")
    args = parser.parse_args()
    for name, spec in json.loads(CONFIG.read_text()).items():
        prepare_file(name, spec, args.from_dir)
    select_tumors()


if __name__ == "__main__":
    main()
