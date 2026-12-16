#!/usr/bin/env python3
"""Run PathoSV on a single sample of paired-end human short-read WGS.

PathoSV software development initiated by Xin Li.
PathoSV algorithm developed by Xubing Liu and Haoyu Shen.
Maintained by the Xin Li Lab, Shanghai Institute of Nutrition and Health,
Chinese Academy of Sciences.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from src import clinical_triage, sv_confidence, tissue_map
from src.sv_results import EVENTS, GENES, LARGE_EVENT_BP, MATCH_COUNTS, REPORT, REVIEW, write_review_outputs

ROOT = Path(__file__).resolve().parent
REFERENCES = {
    "background": "1KG_china_gtex_manta_qc_jasmine_merge0.8_max_af.txt.gz",
    "gene": "gene_gencodev26_OMIM_GO_info.txt.gz",
    "exon": "gencode.v26.annotation_exon_info_with_mane.txt.gz",
    "gnocchi": "constraint_z_genome_1kb.qc.download.txt.gz",
    "clinvar": "clinvar_20241027_sv_info.txt.gz",
    "tpm_trans": "55tissues_p10_v26_transcript_tpm_mean.txt.gz",
    "mods": "Mods_49GTEX_tissues_tmp_anno.txt",
}
ANNOTATION_COLUMNS = {
    "background": ("CHROM", "START", "END", "SVTYPE", "Background_AF"),
    "gene": ("CHROM", "START", "END", "ENSG", "GENE_TYPE", "SYMBOL", "MIM", "Phenotypes", "GO_MF", "GO_BP", "GO_CC"),
    "exon": ("CHROM", "CLASS", "START", "END", "ENSG", "ENST", "GENE_TYPE", "SYMBOL", "TRANS_TYPE", "MANE"),
    "gnocchi": ("chrom", "start", "end", "z"),
    "clinvar": ("CHROM", "START", "END", "SVTYPE", "CLNSIG", "CLNDN", "ALLELEID"),
    "tpm_trans": ("ENST", "ENSG"),
    "mods": ("ENSG",),
}
TDR_THRESHOLD = 0.25
TDR_FEATURE_SCOPE = "GENCODE v26 exon intervals in the release annotation snapshot"
BAM_REFERENCE_CHECKS = {
    "all_alignment_contigs_md5_match": "all BAM contig names, lengths and MD5s match the FASTA",
    "contig_names_and_lengths_match_with_available_md5s": (
        "BAM contig names and lengths match, and available MD5s agree. "
        "Some BAM contigs lack MD5s. Confirm the original alignment FASTA."
    ),
}
PRIMARY = dict(zip(
    [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"],
    [248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
     159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
     114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
     58617616, 64444167, 46709983, 50818468, 156040895, 57227415],
))
BWA_INDEX = (".amb", ".ann", ".bwt", ".pac", ".sa")
DOI = "https://doi.org/10.1186/s13073-026-01653-7"
REPOSITORY = "https://github.com/xlilab/PathoSV"
MAINTAINER = "Xin Li Lab, Shanghai Institute of Nutrition and Health, Chinese Academy of Sciences"
REFERENCE_SETUP = (
    "Run 'pathosv prepare-reference --fasta /refs/GRCh38.fa "
    "--output /refs/reference.json'. Use an uncompressed GRCh38 FASTA with "
    "chr1–chr22, chrX and chrY. For BAM input, use the same FASTA used for alignment."
)


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def put_json(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def input_file(value, preserve_name=False, *, label="input file", hint=""):
    """Keep the staged filename for assets with adjacent indexes."""
    path = Path(value).expanduser()
    path = path.absolute() if preserve_name else path.resolve()
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"Missing or empty {label}: {path}.{(' ' + hint) if hint else ''}")
    return path


def open_table(path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open(encoding="utf-8", newline="")


def tool(name):
    executable = shutil.which(name)
    if executable is None:
        raise ValueError(f"Required tool is unavailable: {name}. Use the pinned PathoSV runtime.")
    return executable


def logged(commands, log, stdout=None):
    """Run a command or a pipeline and check every stage's exit status."""
    processes = []
    with log.open("ab") as errors:
        target = stdout.open("wb") if stdout else errors
        try:
            for index, command in enumerate(commands):
                previous = processes[-1].stdout if processes else None
                errors.write((json.dumps([str(arg) for arg in command]) + "\n").encode())
                errors.flush()
                process = subprocess.Popen(
                    command, stdin=previous,
                    stdout=target if index == len(commands) - 1 else subprocess.PIPE,
                    stderr=errors,
                )
                processes.append(process)
                if previous:
                    previous.close()
            statuses = [process.wait() for process in processes]
            if any(statuses):
                readable = ", ".join(f"{Path(cmd[0]).name}={code}" for cmd, code in zip(commands, statuses))
                raise ValueError(f"Command failed ({readable}). See {log}.")
        finally:
            for process in processes:
                if process.poll() is None:
                    process.terminate()
                    process.wait()
                if process.stdout:
                    process.stdout.close()
            if stdout:
                target.close()


def reference_index(fasta):
    """Check primary contig names and lengths before accepting a reference."""
    index = input_file(
        str(fasta) + ".fai", preserve_name=True, label="FASTA index",
        hint="Run 'pathosv prepare-reference' to build the .fai, or stage the existing .fai for this FASTA.",
    )
    with index.open() as handle:
        try:
            entries = {fields[0]: int(fields[1]) for fields in csv.reader(handle, delimiter="\t")}
        except (IndexError, ValueError) as exc:
            raise ValueError(f"Malformed FASTA index: {index}. Rebuild it from the matching FASTA.") from exc
    for contig, length in PRIMARY.items():
        if entries.get(contig) != length:
            actual = f"{entries[contig]} bp" if contig in entries else "missing"
            raise ValueError(
                f"GRCh38 reference mismatch in {index}: {contig} is {actual}; expected {length} bp. "
                "Use the matching UCSC-style GRCh38 FASTA and its .fai."
            )
    return index, entries


def bwa_indexes(fasta):
    """Locate BWA-MEM indexes alongside the FASTA staged for FASTQ input."""
    return [
        input_file(
            str(fasta) + suffix, preserve_name=True, label="BWA index",
            hint="Run 'pathosv prepare-reference' without --bam-only and --reuse-indices to build the indexes.",
        )
        for suffix in BWA_INDEX
    ]


def prepare_reference(args):
    """Prepare once per reference build and record checksums for subsequent runs."""
    fasta = input_file(args.fasta, preserve_name=True, label="GRCh38 FASTA", hint=REFERENCE_SETUP)
    if fasta.suffix in {".gz", ".bgz"}:
        raise ValueError(f"Compressed FASTA: {fasta}. Decompress it before running prepare-reference.")
    manifest = Path(args.output).expanduser().resolve()
    if manifest.exists():
        raise ValueError(
            f"Reference manifest already exists: {manifest}. Reuse it if the reference is unchanged, "
            "or choose a new JSON filename to prepare a different reference."
        )
    if not manifest.parent.is_dir():
        raise ValueError("Create the reference output directory first.")
    if fasta.parent.resolve() != manifest.parent:
        raise ValueError("Store the FASTA and reference manifest in the same directory.")
    samtools = tool("samtools")
    reuse_indices = getattr(args, "reuse_indices", False)
    bam_only = getattr(args, "bam_only", False)
    if not reuse_indices:
        subprocess.run([samtools, "faidx", fasta], check=True)
    index, _ = reference_index(fasta)
    if not bam_only and not reuse_indices:
        subprocess.run([tool("bwa"), "index", fasta], check=True)
    dictionary = subprocess.check_output([samtools, "dict", fasta], text=True)
    md5s = {}
    for line in dictionary.splitlines():
        if line.startswith("@SQ\t"):
            tags = dict(tag.split(":", 1) for tag in line.split("\t")[1:])
            md5s[tags["SN"]] = tags["M5"].lower()
    parts = [fasta, index]
    if not bam_only:
        parts.extend(bwa_indexes(fasta))
        alternate = Path(str(fasta) + ".alt")
        if alternate.exists():
            parts.append(input_file(alternate, preserve_name=True))
    from src.rd_review import gap_bed
    gap=manifest.with_name(manifest.name+'.gaps.bed')
    gap_bed(fasta,gap)
    parts.append(gap)
    put_json(manifest, {
        "format": 1, "assembly": "GRCh38", "fasta": fasta.name, "contig_md5": md5s,
        "input_modes": ["BAM"] if bam_only else ["BAM", "FASTQ"],
        "sha256": {part.name: sha256(part) for part in parts},
    })
    print(manifest)


def load_reference(value, needs_bwa):
    """Verify the alignment reference independently of the annotation resources."""
    manifest = input_file(value, label="reference JSON manifest", hint=REFERENCE_SETUP)
    try:
        with manifest.open(encoding="utf-8") as handle:
            # A FASTA passed as --reference can be several GB. Reject it before
            # the JSON reader loads the entire file into memory.
            prefix = handle.read(4096).lstrip()
            if prefix and not prefix.startswith("{"):
                raise ValueError(f"--reference expects a JSON manifest. Got {manifest}. {REFERENCE_SETUP}")
            handle.seek(0)
            data = json.load(handle)
    except (UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"Invalid reference JSON manifest: {manifest}. {REFERENCE_SETUP}") from exc
    if (
        not isinstance(data, dict) or data.get("format") != 1 or data.get("assembly") != "GRCh38"
        or not isinstance(data.get("sha256"), dict) or not isinstance(data.get("contig_md5"), dict)
    ):
        raise ValueError(f"Expected a GRCh38 manifest generated by prepare-reference: {manifest}. {REFERENCE_SETUP}")
    name = data.get("fasta")
    if not isinstance(name, str) or not name or name in {".", ".."} or name != Path(name).name:
        raise ValueError(f"Invalid FASTA filename in {manifest}. {REFERENCE_SETUP}")
    fasta = input_file(
        manifest.parent / name, preserve_name=True, label="GRCh38 FASTA",
        hint="Keep the FASTA and its indexes next to reference.json, or stage them as readable symbolic links.",
    )
    index, lengths = reference_index(fasta)
    parts = [fasta, index]
    if needs_bwa:
        if data.get("input_modes") == ["BAM"]:
            raise ValueError(
                f"Reference was prepared for BAM only: {manifest}. "
                "Run 'pathosv prepare-reference' without --bam-only and choose a new JSON filename."
            )
        parts.extend(bwa_indexes(fasta))
        alternate = Path(str(fasta) + ".alt")
        if alternate.exists() or alternate.name in data["sha256"]:
            parts.append(input_file(
                alternate, preserve_name=True, label="BWA ALT index",
                hint="Restore the .alt file recorded in the reference manifest.",
            ))
    gap=manifest.with_name(manifest.name+'.gaps.bed')
    if gap.name in data['sha256']:parts.append(input_file(gap,preserve_name=True))
    for part in parts:
        if sha256(part) != data["sha256"].get(part.name):
            raise ValueError(
                f"Reference checksum mismatch: {part}. Restore the FASTA/index set recorded in {manifest}, "
                "or prepare a new manifest using a verified reference and matching indexes."
            )
    return fasta, lengths, data["sha256"], data["contig_md5"]


def choices(path, id_columns):
    with open_table(path) as handle:
        return next(csv.reader(handle, delimiter="\t"))[id_columns:]


def make_bam(args, fasta, output, log, samtools):
    """Stage a BAM link or align the FASTQ pair and mark duplicate reads."""
    if args.bam:
        bam = output / "alignment.bam"
        bam.symlink_to(input_file(
            args.bam, label="BAM",
            hint="Supply a readable, coordinate-sorted, single-sample WGS BAM with --bam.",
        ))
        return bam

    r1, r2 = (
        input_file(path, label=f"{mate} FASTQ", hint="Supply both files in order with --reads R1 R2.")
        for mate, path in zip(("R1", "R2"), args.reads)
    )
    if r1.samefile(r2):
        raise ValueError("Provide distinct R1 and R2 FASTQ files.")
    bwa = tool("bwa")
    stats_args = ["-@", str(max(0, args.threads - 1))]
    read_group = f"@RG\\tID:{args.sample}\\tSM:{args.sample}\\tPL:ILLUMINA"
    name_bam = output / "name_sorted.bam"
    fix_bam = output / "fixmate.bam"
    sorted_bam = output / "coordinate_sorted.bam"
    bam = output / "alignment.bam"
    logged([
        [bwa, "mem", "-t", str(max(1, args.threads - 1)), "-R", read_group, fasta, r1, r2],
        [samtools, "sort", "-n", "-m", "768M", "-o", name_bam, "-"],
    ], log)
    # BWA can return success when one mate file ends early. Treat its paired-input
    # warnings as a failed alignment before a partial BAM can reach SV calling.
    with log.open(encoding="utf-8", errors="replace") as handle:
        if any("has fewer sequences" in line or "different names" in line
               for line in handle):
            raise ValueError("FASTQ mate files must contain the same paired reads in the same order.")
    logged([[samtools, "fixmate", *stats_args, "-m", name_bam, fix_bam]], log)
    name_bam.unlink()
    logged([[samtools, "sort", *stats_args, "-m", "768M", "-o", sorted_bam, fix_bam]], log)
    fix_bam.unlink()
    logged([[samtools, "markdup", *stats_args, sorted_bam, bam]], log)
    sorted_bam.unlink()
    return bam


def check_bam(bam, lengths, md5s, log, samtools, threads, output):
    """Validate the BAM before calling SVs and create a run-local index."""
    logged([[samtools, "quickcheck", "-v", bam]], log)
    header = subprocess.check_output([samtools, "view", "-H", bam], text=True)
    bam_contigs = {}
    bam_md5 = {}
    samples = set()
    coordinate_sorted = False
    for line in header.splitlines():
        record, *tags = line.split("\t")
        fields = dict(field.split(":", 1) for field in tags if ":" in field)
        if record == "@HD":
            coordinate_sorted = fields.get("SO") == "coordinate"
        elif record == "@SQ":
            bam_contigs[fields["SN"]] = int(fields["LN"])
            if fields.get("M5"):
                bam_md5[fields["SN"]] = fields["M5"].lower()
        elif record == "@RG" and fields.get("SM"):
            samples.add(fields["SM"])
    if not coordinate_sorted:
        raise ValueError("BAM header is missing coordinate sort order. Supply a coordinate-sorted BAM.")
    if len(samples) != 1:
        raise ValueError(f"BAM has {len(samples)} distinct @RG SM values. Supply one sample with valid read groups.")
    for contig in PRIMARY:
        if bam_contigs.get(contig) != lengths[contig]:
            actual = f"{bam_contigs[contig]} bp" if contig in bam_contigs else "missing"
            raise ValueError(
                f"BAM and GRCh38 reference disagree for {contig}: BAM is {actual}; "
                f"reference is {lengths[contig]} bp. Use the same chr-prefixed FASTA used to align this BAM."
            )
    for contig, length in bam_contigs.items():
        if lengths.get(contig) != length:
            raise ValueError(
                f"BAM @SQ record {contig} ({length} bp) differs from the prepared FASTA. "
                "Use the original alignment FASTA, including its alternate and decoy contigs."
            )
    for contig, value in bam_md5.items():
        if md5s.get(contig) != value:
            raise ValueError(
                f"BAM @SQ sequence MD5 differs from the prepared FASTA for {contig}. "
                "Use the original alignment FASTA and its reference.json."
            )
    logged([[samtools, "index", "-@", str(max(0, threads - 1)), bam]], log)
    metrics = output / "alignment_qc.json"
    logged([[samtools, "flagstat", "-@", str(max(0, threads - 1)), "-O", "json", bam]], log, metrics)
    if json.loads(metrics.read_text())["QC-passed reads"]["with itself and mate mapped"] == 0:
        raise ValueError("BAM has no QC-passed mapped read pairs.")
    return ("all_alignment_contigs_md5_match" if len(bam_md5) == len(bam_contigs)
            else "contig_names_and_lengths_match_with_available_md5s")


def eligible_calls(vcf, output, lengths):
    """Convert eligible Manta records to the interval table used by PathoSV."""
    counts = Counter(records_after_inversion_conversion=0, eligible=0)
    seen = set()
    saw_header = False
    with open_table(vcf) as source, output.open("w", newline="") as target:
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow(["CHROM", "START", "END", "SVTYPE", "Call_ID"])
        for line in source:
            if line.startswith("#CHROM\t"):
                if len(line.rstrip("\r\n").split("\t")) != 10:
                    raise ValueError("Expected a VCF with exactly one genotyped sample.")
                saw_header = True
            if line.startswith("#"):
                continue
            counts["records_after_inversion_conversion"] += 1
            if not saw_header:
                raise ValueError("VCF records appear before the #CHROM header.")
            chrom, pos, call_id, ref, alt, _, filters, info, form, genotype = line.rstrip("\r\n").split("\t")
            if filters != "PASS":
                counts["caller_filter"] += 1
                continue
            fields = dict(field.split("=", 1) for field in info.split(";") if "=" in field)
            kind = fields.get("SVTYPE")
            if kind not in {"DEL", "DUP", "INV", "INS"} or chrom not in PRIMARY or "," in alt:
                counts["unsupported_type_contig_or_alleles"] += 1
                continue
            gt = dict(zip(form.split(":"), genotype.split(":"))).get("GT", ".")
            if not re.fullmatch(r"[01](?:[|/][01])?", gt) or "1" not in gt:
                counts["no_alternate_genotype"] += 1
                continue
            start = int(pos)
            end = int(fields.get("END", pos))
            if kind == "INS":
                if "SVLEN" in fields:
                    size = abs(int(fields["SVLEN"]))
                elif alt.startswith("<"):
                    counts["unresolved_insertion_length"] += 1
                    continue
                else:
                    size = len(alt) - len(ref)
                # The repository AF table represents an insertion as POS to
                # POS+SVLEN. TDR uses POS as the insertion breakpoint.
                end = start + size
                if end > lengths[chrom]:
                    counts["insertion_outside_annotation_interval"] += 1
                    continue
            # Manta inversion conversion can emit coincident breakends.
            # Keep their VCF evidence, never invent an annotation span.
            if kind == "INV" and end == start and fields.get("SVLEN") == "0" and 1 <= start <= lengths[chrom] and "END" in fields:
                counts["zero_span_inversion"] += 1
                continue
            if not 1 <= start < end <= lengths[chrom]:
                raise ValueError(f"Invalid SV interval in Manta VCF record {call_id}.")
            if end - start < 50:
                counts["below_50bp"] += 1
                continue
            key = (chrom, start, end, kind)
            if key in seen:
                counts["duplicate_interval"] += 1
                continue
            seen.add(key)
            writer.writerow([*key, call_id])
            counts["eligible"] += 1
    if not saw_header:
        raise ValueError("Manta VCF is missing its #CHROM header.")
    return dict(counts)


def annotate_function(source, tissue, prefix, log, refs, use_mods):
    args = [sys.executable, ROOT / "src/sv_pathogenic_annotaion.py",
            "--sv", source, "-o", prefix, "--tissue", tissue]
    for key in ("gene", "exon", "gnocchi", "clinvar", "tpm_trans"):
        args.extend([f"--{key}", refs[key]])
    if use_mods:
        args.extend(["--mods", refs["mods"]])
    logged([args], log)
    return prefix.with_name(f"{prefix.name}_{tissue}_transcriptom_annotation.txt")


def annotate(calls, tissue, output, log, refs, use_mods):
    """Apply population AF first, then compute and rank tissue TDR for rare SVs."""
    prefix = output / "pathosv"
    match_counts = output / MATCH_COUNTS
    match_counts.parent.mkdir(exist_ok=True)
    logged([[
        sys.executable, ROOT / "src/sv_background_af_annotation.py",
        "--background", refs["background"], "--sv", calls, "-o", prefix,
        "--match-counts", match_counts,
    ]], log)
    rare = output / "pathosv_background_af_annotation_rare.txt"
    annotated = annotate_function(rare, tissue, prefix, log, refs, use_mods)
    with annotated.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames
        priority = [row for row in reader if row["TDR_raw"] not in {"", "-"}
                    and TDR_THRESHOLD < float(row["TDR_raw"]) <= 1.0]
    priority.sort(key=lambda row: -float(row["TDR_raw"]))
    with (output / "prioritized_candidates.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(priority)
    with rare.open() as handle:
        rare_count = sum(1 for _ in csv.DictReader(handle, delimiter="\t"))
    return rare_count, len(priority)


def source_revision():
    if revision := os.environ.get("PATHOSV_REVISION"):
        return revision
    revision_file = ROOT / "REVISION"
    if revision_file.is_file():
        return revision_file.read_text(encoding="utf-8").strip()
    try:
        return subprocess.check_output(
            ["git", "-C", ROOT, "rev-parse", "HEAD"], stderr=subprocess.DEVNULL, text=True
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return "unavailable"


def annotation_directory():
    return Path(os.environ.get("PATHOSV_ANNOTATION_DIR", ROOT / "ref_dir")).resolve()


def annotation_paths():
    """Report the complete set of missing annotation files in one pass."""
    directory = annotation_directory()
    refs = {key: directory / name for key, name in REFERENCES.items()}
    missing = [path.name for path in refs.values() if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise ValueError(
            f"Missing or empty PathoSV annotation files in {directory}: {', '.join(missing)}. "
            "Set PATHOSV_ANNOTATION_DIR to the directory containing the seven files in the release checksum list."
        )
    return refs


def validate_annotation_assets(refs):
    """Verify the pinned annotation snapshot and required table headers."""
    manifest = ROOT / "annotation_files.sha256"
    expected = {}
    for line in manifest.read_text(encoding="utf-8").splitlines():
        checksum, separator, name = line.partition("  ")
        if not separator or not re.fullmatch(r"[0-9a-f]{64}", checksum) or name in expected:
            raise ValueError(f"Invalid annotation checksum list: {manifest}")
        expected[name] = checksum
    if expected.keys() != set(REFERENCES.values()):
        raise ValueError(f"Incomplete annotation checksum list: {manifest}")

    actual = {}
    for key, path in refs.items():
        name = REFERENCES[key]
        actual[name] = sha256(path)
        if actual[name] != expected[name]:
            raise ValueError(
                f"Annotation checksum mismatch: {path}. Restore {name} from the matching PathoSV release."
            )
        with open_table(path) as handle:
            header = next(csv.reader(handle, delimiter="\t"), [])
        required = ANNOTATION_COLUMNS[key]
        if key in {"tpm_trans", "mods"}:
            valid_header = tuple(header[:len(required)]) == required and len(header) > len(required)
        else:
            valid_header = set(required).issubset(header)
        if not valid_header:
            raise ValueError(f"Invalid annotation table header: {path}. Required fields: {', '.join(required)}.")
    return actual


def targeted_annotations(output, case, annotations, tissue, log, refs, use_mods, mode="full", prefix="syndrome"):
    """Reuse annotated pairs and compute missing group hits outside the primary evidence stream."""
    case["_target_paths"]=[]
    pairs=case.get("_syndrome_pairs",{})
    candidates=case.get("_syndrome_calls",{})
    from collections import defaultdict
    seen=defaultdict(set)
    if candidates:
        for path in annotations:
            for row in clinical_triage.read_rows(path):
                key=clinical_triage.eligible_key(row)
                if key in candidates:
                    seen[key].add(row.get("SYMBOL","").upper())
    pending={k for k in candidates if pairs[k]-seen[k]}
    case["_pending"]=pending
    case["_annotation_mode"]=mode
    skipped=case["_skipped"]={}
    if pending and mode=="screened" and case["sample_qc"]!="fail":
        counts,background=clinical_triage.branch_frequencies(output)
        for record in clinical_triage.read_rows(output/sv_confidence.EVIDENCE):
            key=clinical_triage.technical_key(record)
            if key in pending:
                verdict=clinical_triage.syndrome.gate(key,record,counts,background,clinical_triage.HIGH_AF_REVIEW)
                if verdict!="pass":
                    skipped[key]=verdict
        pending=pending-skipped.keys()
    path=output/f"{prefix}_pending.tsv"
    clinical_triage.write_tsv(path,("CHROM","START","END","SVTYPE","Call_ID"),
                              (r for k,r in candidates.items() if k in pending))
    if not pending or case["sample_qc"]=="fail":
        return None
    symbols=set().union(*(pairs[k] for k in pending))
    subset=output/f"details/{prefix}_genes.tsv"
    subset.parent.mkdir(exist_ok=True)
    records=[r for r in clinical_triage.rows(refs["gene"]) if r["SYMBOL"].upper() in symbols]
    if not records:
        raise ValueError("Missing gene reference for protected syndrome hits.")
    clinical_triage.write_tsv(subset,tuple(records[0]),records)
    result=annotate_function(path,tissue,output/f"{prefix}_targeted",log,dict(refs,gene=subset),use_mods)
    case["_target_paths"]=[result]
    return result


def kb_annotations(output,case,annotations,tissue,log,refs,use_mods):
    if "_front" not in case:return
    import time
    start=time.monotonic()
    f=case["_front"]
    shadow=dict(_syndrome_pairs=f["pairs"],_syndrome_calls=f["calls"],sample_qc=case["sample_qc"])
    targeted_annotations(output,shadow,annotations+case.get("_target_paths",[]),tissue,log,refs,use_mods,"screened","kb")
    f["paths"]=shadow["_target_paths"]
    f["requested"]=shadow["_pending"]-shadow["_skipped"].keys() if f["paths"] else set()
    f["seconds"]+=time.monotonic()-start


def run(args):
    """Run one sample and leave an auditable status record on success or failure."""
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}", args.sample):
        raise ValueError("Use a short sample alias with letters, digits, periods, underscores or hyphens.")
    if args.threads < 1 or args.memory_gb < 1:
        raise ValueError("Threads and memory must be positive.")
    case_path = getattr(args, "clinical_context", None)
    knowledge = getattr(args, "clinical_knowledge", None)
    knowledge_is_bundled = False
    if knowledge is None:
        bundled = ROOT / "clinical_knowledge.json.gz"
        if bundled.is_file():
            knowledge = bundled
            knowledge_is_bundled = True
    case = clinical_triage.read_case(case_path, knowledge)
    if getattr(args,"specialty_panel",None) and not getattr(args,"evidence_kb",None):
        raise ValueError("--specialty-panel requires --evidence-kb.")
    if getattr(args,"evidence_kb",None):
        case["_kb_folder"]=args.evidence_kb
        case["_panel_id"]=getattr(args,"specialty_panel",None)
    if knowledge_is_bundled:
        expected = (ROOT / "clinical_knowledge.sha256").read_text(encoding="utf-8").split()
        if expected != [case["knowledge"]["sha256"], bundled.name]:
            raise ValueError("Bundled clinical knowledge failed its SHA-256 manifest check.")
    output = Path(args.output).expanduser().resolve()
    try:
        output.mkdir(exist_ok=False)
    except FileExistsError as exc:
        raise ValueError(f"Output path already exists: {output}. Use a new --output directory for this run.") from exc
    log = output / "workflow.log"
    status = {
        "status": "running", "workflow": "PathoSV", "implementation": "manta-short-read-wgs",
        "sample_alias": args.sample, "input_type": "BAM" if args.bam else "paired FASTQ",
        "assembly": "GRCh38", "tissue": args.tissue, "paper": DOI, "repository": REPOSITORY,
        "maintainer": MAINTAINER, "development_initiator": "Xin Li",
        "source_revision": source_revision(),
        "release": os.environ.get("PATHOSV_RELEASE", "0.10.0"),
        "recurrence_profile": clinical_triage.recurrence.VERSION,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "interpretation": "Research candidate prioritization; review read and segregation evidence.",
        "tdr_feature_scope": TDR_FEATURE_SCOPE,
        "tdr_prioritization": {"field": "TDR_raw", "operator": ">", "threshold": TDR_THRESHOLD},
    }
    state = output / "run.json"

    def begin(stage, message):
        status["stage"] = stage
        put_json(state, status)
        print(f"PathoSV [{stage}]: {message}", file=sys.stderr, flush=True)

    begin("preflight", "Checking the GRCh38 reference, PathoSV annotation files and runtime.")
    try:
        fasta, lengths, checksums, md5s = load_reference(args.reference, bool(args.reads))
        status["alignment_reference_sha256"] = checksums
        refs = annotation_paths()
        status["annotation_reference_sha256"] = validate_annotation_assets(refs)
        if args.tissue != "AUTO" and args.tissue not in choices(refs["tpm_trans"], 2):
            raise ValueError(f"Unrecognized tissue: {args.tissue!r}. Run 'pathosv tissues' and copy an exact name.")
        status["tissue_mapping"] = tissue_map.resolve(args.tissue, choices(refs["mods"],1))
        use_mods = bool(status["tissue_mapping"]["mods"])
        status["mods"] = "annotated" if use_mods else "tissue_not_in_reference"
        samtools = tool("samtools")
        config_manta = Path(tool("configManta.py")).resolve()
        if args.tissue == "AUTO":
            status["mods"] = "per_tissue_in_reverse"
            status["tissue_mapping"] = {"expression": "AUTO", "mods": "", "match": "per_tissue"}
        convert_inv = input_file(config_manta.parent.parent / "libexec/convertInversion.py")
        status["tools"] = {
            "samtools": subprocess.check_output([samtools, "--version"], text=True).splitlines()[0],
            "manta": subprocess.check_output([config_manta, "--version"], text=True).strip(),
            "python": sys.version.split()[0],
        }
        import numpy
        import pandas
        status["tools"].update(numpy=numpy.__version__, pandas=pandas.__version__)
        if args.reads:
            bwa_version = subprocess.run([tool("bwa")], capture_output=True, text=True).stderr
            status["tools"]["bwa"] = next(line for line in bwa_version.splitlines() if line.startswith("Version:"))
        put_json(state, status)

        begin("input", "Staging the supplied BAM." if args.bam else "Aligning paired FASTQ and marking duplicates.")
        bam = make_bam(args, fasta, output, log, samtools)
        begin("bam_qc", "Checking BAM integrity, sample identity, pairing and reference compatibility.")
        status["bam_reference_identity"] = check_bam(
            bam, lengths, md5s, log, samtools, args.threads, output
        )
        bam_reference_check = BAM_REFERENCE_CHECKS[status["bam_reference_identity"]]
        print(f"PathoSV [bam_qc]: {bam_reference_check}", file=sys.stderr, flush=True)
        manta = output / "manta"
        begin("sv_calling", "Calling structural variants with Manta.")
        logged([[config_manta, "--bam", bam, "--referenceFasta", fasta, "--runDir", manta]], log)
        logged([[manta / "runWorkflow.py", "-m", "local", "-j", str(args.threads),
                 "-g", str(args.memory_gb)]], log)
        raw_vcf = input_file(manta / "results/variants/diploidSV.vcf.gz")
        converted = output / "manta_diploid_inversions.vcf"
        begin("vcf_normalization", "Converting inversion records and building the eligible SV table.")
        logged([[convert_inv, samtools, fasta, raw_vcf]], log, converted)
        calls = output / "eligible_sv.tsv"
        counts = eligible_calls(converted, calls, lengths)
        begin("technical_confidence", "Recording Manta technical evidence and confidence tiers.")
        gap=Path(args.reference).expanduser().resolve()
        gap=gap.with_name(gap.name+'.gaps.bed')
        supplied=getattr(args,'mask_bed',None)
        masks=[m for m in (gap if gap.name in checksums else None,supplied) if m]
        mask_path=None
        if masks:
            mask_path=output/'effective_mask.bed'
            with mask_path.open('x') as fh:
                for m in masks:
                    for ch,(starts,ends) in sv_confidence.read_mask(m).items():
                        for a,z in zip(starts,ends):print(ch,a,z,sep='\t',file=fh)
        status['mask_scope']=dict(reference_gaps=gap.name in checksums,user_bed=bool(supplied),sha256=sha256(mask_path) if mask_path else None)
        technical = sv_confidence.score_vcf(
            converted, output, mask_bed=mask_path,
            depth_tsv=getattr(args, "depth_tsv", None),
            alignment=bam, samtools=samtools, lengths=lengths,
        )
        status["technical_confidence"] = technical
        begin("clinical_protection", "Identifying reviewed and patient-context SVs before AF/TDR screening.")
        protected, protected_calls, protected_eligible = clinical_triage.discover(
            output, calls, output / sv_confidence.EVIDENCE, refs, case,
        )
        begin("annotation", f"Annotating population frequency and TDR for {args.tissue}.")
        counts["rare"], _ = annotate(
            calls, args.tissue, output, log, refs, use_mods
        )
        begin("reporting", "Writing the event review report and analysis tables.")
        annotated = output / f"pathosv_{args.tissue}_transcriptom_annotation.txt"
        write_review_outputs(
            output, annotated, status, counts, technical_path=output / sv_confidence.EVIDENCE,
        )
        annotations = [annotated]
        if protected_eligible:
            annotations.append(annotate_function(
                protected_calls, args.tissue, output / "clinical_protected", log, refs, use_mods,
            ))
        branch_path = targeted_annotations(output, case, annotations, args.tissue, log, refs, use_mods, getattr(args,"syndrome_annotation","full"))
        kb_annotations(output,case,annotations,args.tissue,log,refs,use_mods)
        from src import sv_burden
        case["_burden"]=status["sv_burden"]=sv_burden.run(
            output,converted,refs,annotated,protected_calls,bam,samtools,lengths,
            sv_confidence.read_mask(mask_path),fasta=fasta)
        from src import locus,sv_results
        case['_gap_scope']='reference_gaps' if gap.name in checksums else ('user_only' if supplied else 'missing')
        region_mask=sv_confidence.read_mask(mask_path)
        case['_ploidy']=locus.sample_model(bam,samtools,lengths,region_mask)
        targeted=[clinical_triage.eligible_key(r) for r in sv_results.read_rows(output/'sv_burden_audit.tsv') if r['CHROM'] in ('chrX','chrY') and (r['baseline_pass']=='1' or r['protected']=='1')]
        case['_sex_rd']=locus.sex_depth(bam,samtools,lengths,region_mask,targeted)
        bc=case["_burden"]["counts"]
        counts["integrated_candidates"]=bc["low_AF"]+bc["unresolved"]
        status["clinical_review"] = clinical_triage.write_findings(
            output, protected, annotations, status, case, refs["clinvar"].name,
        )
        status["clinical_review"]["context_sha256"] = sha256(case_path) if case_path else None
        from src import review_visual
        status["report_visuals"] = review_visual.render(
            output, status, status["clinical_review"], refs["exon"].parent
        )
        if args.tissue == "AUTO" or not (case["disease"] or case["hpo"]):
            begin("reverse", "Ranking tissue expression and gene-disease hypotheses offline.")
            from src import reverse
            status["reverse"] = reverse.run(output, annotated, case, status, refs, (bam,samtools,fasta,"chr"))
        summary = [
            "PathoSV",
            MAINTAINER,
            "Software development initiated by Xin Li",
            "",
            f"Sample alias: {args.sample}",
            f"Input: {status['input_type']}",
            f"Assembly and tissue: GRCh38 / {args.tissue}",
            f"BAM reference check: {bam_reference_check}",
            f"Workflow: {status['implementation']}",
            f"Release: {status['release']}",
            f"Code revision: {status['source_revision']}",
            f"Eligible SVs: {counts.get('eligible', 0)}",
            f"AF screen (includes unmatched): {counts['rare']}",
            f"Integrated screen including unresolved: {counts['integrated_candidates']}",
            f"Legacy TDR candidates: {counts['tdr_prioritized_svs']}",
            f"Unique candidate SV-gene pairs: {counts['tdr_prioritized_sv_gene_pairs']}",
            f"Large candidate SVs (at least 10 Mb): {counts['large_candidate_svs']}",
            f"TDR feature scope: {TDR_FEATURE_SCOPE}",
            f"Prioritization rule: TDR_raw > {TDR_THRESHOLD}",
            f"Clinical review report: {clinical_triage.REPORT}",
            f"Technical report: {REPORT}",
            "",
            "Results support research prioritization and review of sequencing and segregation evidence.",
            "Method and citation: " + DOI,
            "Code and issue reporting: " + REPOSITORY,
        ]
        if "reverse" in status:
            if args.tissue == "AUTO":
                summary = [x for x in summary if not x.startswith(("Legacy TDR", "Unique candidate", "Large candidate", "Prioritization rule"))]
                summary.append("AUTO: single-tissue TDR tables are intentionally empty. See reverse_tissues.tsv.")
            summary.append("Research Top 3 (not clinical tiers): " + str(status["reverse"]["research_count"]) + " / research_top3.tsv")
        (output / "PathoSV_summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
        status.update(status="complete", stage="complete", counts=counts, output_schema_version=12, outputs={"locus_review":"locus_review.tsv","core_del_review":"core_del_review.tsv","coding_review":"coding_review.tsv",
            "integrated_candidates":"integrated_candidates.tsv", "dual_windows":"dual_windows.tsv","rd_segments":"rd_segments.tsv","rd_calibration":"rd_calibration.tsv","rd_controls":"rd_controls.tsv","recurrent_review":"recurrent_review.tsv",
            "burden_audit":"sv_burden_audit.tsv", "burden_focus":"sv_burden_focus.tsv", "burden_summary":"sv_burden.json", "adaptive_windows":"adaptive_windows.tsv",
            "report": clinical_triage.REPORT, "technical_report": REPORT, "clinical_review": clinical_triage.TABLE, "syndrome_review": "syndrome_review.tsv",
            "syndrome_protection":"syndrome_protected.tsv", "syndrome_audit":"syndrome_audit.tsv",
            "syndrome_pending":"syndrome_pending.tsv", "syndrome_annotations":branch_path.name if branch_path else None,
            "knowledge_evidence": ["knowledge_evidence.tsv","phenotype_evidence.tsv"] if case.get("_kb_folder") else [],
            "clinical_protection": protected_calls.name, "clinical_annotations": [path.name for path in annotations],
            "candidate_svs": EVENTS, "candidate_sv_genes": GENES,
            "technical_evidence": sv_confidence.EVIDENCE, "technical_summary": sv_confidence.SUMMARY,
            "technical_review": REVIEW, "depth_windows": sv_confidence.DEPTH_WINDOWS,
            "legacy_prioritized_candidates": "prioritized_candidates.tsv",
            "annotation": annotated.name, "background_match_counts": MATCH_COUNTS,
        })
        if "reverse" in status:
            status["outputs"].update(reverse.FILES)
            status["output_schema_version"] = 14
        status["large_event_review_min_bp"] = LARGE_EVENT_BP
    except (Exception, KeyboardInterrupt) as exc:
        status.update(status="failed", error=str(exc) or type(exc).__name__)
        print(f"PathoSV failed at stage {status['stage']}. Status: {state}", file=sys.stderr)
        raise
    finally:
        status["finished_utc"] = datetime.now(timezone.utc).isoformat()
        put_json(state, status)
    if args.tissue == "AUTO":
        result = f"Research Top 3: {status['reverse']['research_count']}. Profiles: {status['reverse']['profiles']}."
    else:
        result = (f"Candidate SVs: {counts['tdr_prioritized_svs']}. "
                  f"Unique SV–gene pairs: {counts['tdr_prioritized_sv_gene_pairs']}.")
    print(f"PathoSV complete. {result} Report: {output / clinical_triage.REPORT}", file=sys.stderr)
    print(state)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__.splitlines()[0],
        epilog="Prepare a GRCh38 reference manifest once with prepare-reference. "
               "Configure the separate PathoSV annotation directory with PATHOSV_ANNOTATION_DIR.",
    )
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser(
        "prepare-reference", help="Build or register GRCh38 indexes and write reference.json.",
        description=REFERENCE_SETUP,
    )
    prepare.add_argument("--fasta", required=True, help="Uncompressed chr-prefixed GRCh38 FASTA.")
    prepare.add_argument("--output", required=True, help="New reference.json next to the FASTA and indexes.")
    prepare.add_argument("--bam-only", action="store_true",
                         help="Prepare for existing BAMs. Skip BWA indexes; the FASTA .fai is still used.")
    prepare.add_argument("--reuse-indices", action="store_true",
                         help="Reuse the adjacent .fai and, for FASTQ, BWA indexes built from this exact FASTA.")
    check = commands.add_parser("check-reference", help="Verify a prepared reference without running a sample.")
    check.add_argument("--reference", required=True, help="reference.json generated by prepare-reference.")
    check.add_argument("--bam-only", action="store_true", help="Check the BAM reference files without BWA indexes.")
    commands.add_parser("tissues", help="List exact names in the transcript TPM reference.")
    confidence = commands.add_parser("sv-confidence", help="Triage technical evidence in an existing Manta VCF.")
    sv_confidence.confidence_command(confidence)
    analysis = commands.add_parser(
        "run", help="Call and prioritize SVs from reads or a BAM.",
        usage="%(prog)s (--reads R1 R2 | --bam BAM) --sample SAMPLE --reference JSON "
              "[--tissue TISSUE] --output OUTPUT [options]",
        description="Run one sample with paired FASTQ or a coordinate-sorted WGS BAM. " + REFERENCE_SETUP,
    )
    inputs = analysis.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--reads", nargs=2, metavar=("R1", "R2"), help="Paired FASTQ files, in R1 then R2 order.")
    inputs.add_argument("--bam", help="Coordinate-sorted, single-sample WGS BAM aligned to the prepared FASTA.")
    analysis.add_argument("--sample", required=True, help="Non-identifying sample alias.")
    analysis.add_argument("--reference", help="GRCh38 reference.json generated by prepare-reference (required).")
    analysis.add_argument("--tissue", default="AUTO", help="Omit for a 55-tissue exploratory scan, or supply an exact name from 'pathosv tissues', e.g. Retina.")
    analysis.add_argument("--output", required=True, help="New directory for this run.")
    analysis.add_argument("--threads", type=int, default=8)
    analysis.add_argument("--memory-gb", type=int, default=16, help="Manta local scheduler memory.")
    sv_confidence.evidence_options(analysis)
    analysis.add_argument("--syndrome-annotation",choices=("full","screened"),default="full",
                          help="Annotate all protected group hits or skip hits failing technical/AF gates.")
    analysis.add_argument("--evidence-kb",type=Path,help="Optional internal offline evidence directory.")
    analysis.add_argument("--specialty-panel",choices=("307","466"),help="Explicit PanelApp scope (307 retinal, 466 adult-onset ataxia).")
    analysis.add_argument("--clinical-context", type=Path,
                          help="Optional versioned GRCh38 JSON with disease, HPO, panel and reviewed evidence.")
    analysis.add_argument("--clinical-knowledge", type=Path,
                          help="Optional offline, versioned GRCh38 clinical knowledge JSON.")
    args = parser.parse_args()
    if args.command == "run" and not args.reference:
        analysis.error(f"--reference requires a prepared GRCh38 reference.json. {REFERENCE_SETUP}")
    try:
        if args.command == "prepare-reference":
            prepare_reference(args)
        elif args.command == "check-reference":
            fasta, _, _, _ = load_reference(args.reference, needs_bwa=not args.bam_only)
            mode = "BAM" if args.bam_only else "FASTQ and BAM"
            print(f"GRCh38 reference verified for {mode}: {fasta}")
        elif args.command == "sv-confidence":
            sv_confidence.run_command(args)
        elif args.command == "tissues":
            tpm = input_file(
                annotation_directory() / REFERENCES["tpm_trans"], label="transcript expression reference",
                hint="Set PATHOSV_ANNOTATION_DIR to the directory containing the seven annotation files.",
            )
            print("\n".join(choices(tpm, 2)))
        else:
            run(args)
    except (OSError, ValueError, KeyError, StopIteration, subprocess.SubprocessError) as exc:
        parser.exit(1, f"PathoSV: {exc}\n")


if __name__ == "__main__":
    main()
