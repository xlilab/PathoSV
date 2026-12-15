"""Generate a conservative offline GenCC/ClinGen snapshot from public exports."""
import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path

GENCC = "https://thegencc.org/download/action/submissions-export-tsv?format=new"
CLINGEN = "https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv"
MOI = {"HP:0000006": "AD", "HP:0000007": "AR", "HP:0001417": "XL",
       "HP:0001419": "XL", "HP:0001423": "XL"}
PRIMARY = {"Definitive": 2, "Strong": 1}
DISPUTED = {"Disputed Evidence", "Disputed", "Refuted Evidence", "Refuted"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dosage(path):
    result = defaultdict(set)
    with path.open(encoding="utf-8-sig", newline="") as handle:
        header = next(line.lstrip("#") for line in handle if line.startswith("#Gene Symbol\t"))
        for row in csv.DictReader(handle, fieldnames=header.rstrip().split("\t"), delimiter="\t"):
            for column, mechanism in (("Haploinsufficiency", "HI"), ("Triplosensitivity", "TS")):
                if row[f"{column} Score"] == "3":
                    disease = row[f"{column} Disease ID"]
                    result[row["Gene Symbol"].upper(), disease].add(mechanism)
    return result


def assertions(path, curated):
    latest = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sid = row["sgc_id"]
            version = int(row["version_number"])
            if sid not in latest or version > int(latest[sid]["version_number"]):
                latest[sid] = row
    grouped = defaultdict(list)
    for row in latest.values():
        if re.fullmatch(r"MONDO:\d{7}", row["disease_curie"]) and row["moi_curie"] in MOI:
            group = row["gene_curie"], row["disease_curie"], MOI[row["moi_curie"]]
            grouped[group].append(row)
    panel = []
    for (gene_id, disease_id, mode), entries in sorted(grouped.items()):
        if not re.fullmatch(r"HGNC:\d+", gene_id) or any(e["classification_title"] in DISPUTED for e in entries):
            continue
        trusted = [e for e in entries if e["classification_title"] in PRIMARY]
        if not trusted:
            continue
        row = max(trusted, key=lambda e: (PRIMARY[e["classification_title"]], e["sgc_id"]))
        gene = row["gene_symbol"].upper()
        if not gene or not row["disease_title"]:
            continue
        dose = curated[gene, disease_id] if mode == "AD" else set()
        sources = ", ".join(sorted({f'{item["sgc_id"]} ({item["submitter_title"]})' for item in trusted}))
        for mechanism in sorted(dose or {"unknown"}):
            panel.append({
                "gene": gene, "gene_id": gene_id, "disease": row["disease_title"], "disease_aliases": [disease_id],
                "mechanism": mechanism, "inheritance": mode, "gene_disease_evidence": row["classification_title"].lower(),
                "source": f"GenCC {sources}" + (f"; ClinGen {mechanism}=3 for {disease_id}" if dose else ""),
            })
    return panel


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gencc", required=True, type=Path)
    parser.add_argument("--clingen", required=True, type=Path)
    parser.add_argument("--version", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    panel = assertions(args.gencc, dosage(args.clingen))
    if not panel or not any(row["mechanism"] != "unknown" for row in panel):
        raise ValueError("Empty public snapshot or exact dosage intersection.")
    data = {"assembly": "GRCh38", "version": args.version, "license": "CC0-1.0",
            "source": f"GenCC {GENCC} sha256={digest(args.gencc)}; ClinGen {CLINGEN} sha256={digest(args.clingen)}",
            "panel": panel}
    args.output.write_bytes(gzip.compress(json.dumps(data, ensure_ascii=False, separators=(",", ":")).encode(),
                                         compresslevel=9, mtime=0))
    print(f"{len(panel)} assertions; {sum(row['mechanism'] != 'unknown' for row in panel)} exact HI/TS joins")
    print(digest(args.output))


if __name__ == "__main__":
    main()
