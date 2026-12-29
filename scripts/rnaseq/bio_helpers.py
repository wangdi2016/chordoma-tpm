"""Read Ensembl GTF attributes and versioned cDNA FASTA records."""
import gzip
import re
from pathlib import Path


class ValidationError(ValueError):
    pass


def login_host(hostname):
    name = hostname.lower().split(".")[0]
    return bool(name in ("biowulf", "helix") or re.fullmatch(r"biowulf[-_]?\d+", name)
                or re.fullmatch(r"(?:login|head|frontend|submit|helix)(?:[-_]?\d+)?", name))


def open_text(path):
    path = Path(path)
    if path.suffix.lower() in (".gz", ".gzip", ".bgz", ".bgzf"):
        return gzip.open(path, "rt", encoding="ascii", newline="")
    return path.open("rt", encoding="ascii", newline="")


def parse_attributes(text):
    attrs = {}
    for field in text.strip().split(";"):
        field = field.strip()
        if not field:
            continue
        match = re.fullmatch(r'(\S+)\s+"([^"]*)"', field)
        if not match:
            raise ValidationError(f"Unsupported GTF attribute syntax: {field!r}")
        if match[1] in attrs and attrs[match[1]] != match[2]:
            if match[1] in ("gene_id", "transcript_id", "gene_version", "transcript_version"):
                raise ValidationError(f"Conflicting GTF identity attribute: {match[1]}")
            continue  # Repeated nonidentity tags (e.g. tag) are legal GTF.
        attrs[match[1]] = match[2]
    return attrs


def fasta_records(path):
    records, seen, seen_sequence = [], set(), False
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if records and not seen_sequence:
                    raise ValidationError("cDNA FASTA contains a sequence without bases")
                tokens = line[1:].split()
                if not tokens or tokens[0] in seen:
                    raise ValidationError("cDNA FASTA has empty or duplicate transcript identifiers")
                genes = [token[5:] for token in tokens[1:] if token.startswith("gene:")]
                if len(set(genes)) > 1:
                    raise ValidationError("cDNA FASTA has conflicting gene identifiers")
                seen.add(tokens[0])
                records.append((tokens[0], genes[0] if genes else None))
                seen_sequence = False
            elif line.strip():
                if not records:
                    raise ValidationError("cDNA sequence appears before a FASTA header")
                seen_sequence = True
    if not records or not seen_sequence:
        raise ValidationError("cDNA FASTA is empty or has an empty final sequence")
    return records
