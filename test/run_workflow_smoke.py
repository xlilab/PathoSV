"""Exercise both entrances on a deterministic, non-patient GRCh38 slice fixture."""
import gzip
import json
import tempfile
from argparse import Namespace
from pathlib import Path
from random import Random
from urllib.request import urlopen

import pathosv

SLICE = "https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr1;start=0;end=2000000"
REFERENCE_SHA256 = "f9ce1417d24ff80889864eca5cbcf09ad80e4c62f09d7c8c56cf1a2bff0c7d82"
DELETIONS = [(823179, 823473), (1510714, 1516932)]


def fixture(root):
    with urlopen(SLICE, timeout=45) as handle:
        reference = json.load(handle)["dna"].upper()
    fasta = root / "chr1.fa"
    fasta.write_text(">chr1\n" + "\n".join(reference[i:i+60] for i in range(0, len(reference), 60)) + "\n")
    if pathosv.sha256(fasta) != REFERENCE_SHA256:
        raise ValueError("The downloaded GRCh38 slice differs from the test fixture.")
    mutant = reference
    for start, end in reversed(DELETIONS):
        mutant = mutant[:start] + mutant[end:]
    random = Random(271)
    complement = str.maketrans("ACGTN", "TGCAN")
    reads = [root / "reads_1.fq.gz", root / "reads_2.fq.gz"]
    with gzip.open(reads[0], "wt") as first, gzip.open(reads[1], "wt") as second:
        index = 0
        for genome in (reference, mutant):
            for _ in range(130000):
                length = min(520, max(300, round(random.gauss(385, 35))))
                start = random.randrange(0, len(genome) - length)
                r1 = genome[start:start+150]
                r2 = genome[start+length-150:start+length].translate(complement)[::-1]
                if "N" in r1 + r2:
                    continue
                index += 1
                first.write(f"@synthetic_{index}/1\n{r1}\n+\n" + "I"*150 + "\n")
                second.write(f"@synthetic_{index}/2\n{r2}\n+\n" + "I"*150 + "\n")
    return fasta, reads


def main():
    with tempfile.TemporaryDirectory(prefix="pathosv-smoke-") as directory:
        root = Path(directory)
        fasta, reads = fixture(root)
        # Only the test harness uses a shortened reference dictionary.
        pathosv.PRIMARY = {"chr1": 2000000}
        reference = root / "reference.json"
        pathosv.prepare_reference(Namespace(fasta=fasta, output=reference))
        args = Namespace(
            bam=None, reads=reads, reference=reference, tissue="Retina",
            sample="Synthetic1", threads=4, memory_gb=8, output=root / "from_fastq",
        )
        pathosv.run(args)
        bam_args = Namespace(**vars(args))
        bam_args.bam = args.output / "alignment.bam"
        bam_args.reads = None
        bam_args.output = root / "from_bam"
        pathosv.run(bam_args)
        for name in ["eligible_sv.tsv", "pathosv_Retina_transcriptom_annotation.txt", "prioritized_candidates.tsv",
                     "candidate_svs.tsv", "candidate_sv_genes.tsv"]:
            if (args.output / name).read_bytes() != (bam_args.output / name).read_bytes():
                raise ValueError(f"FASTQ/BAM discordance in {name}")
        expected = {
            "records_after_inversion_conversion": 2, "eligible": 2,
            "rare": 2, "tdr_prioritized_sv_gene_pairs": 1,
            "tdr_prioritized_svs": 1, "tdr_prioritized_source_rows": 1,
            "large_candidate_svs": 0, "large_candidate_sv_gene_pairs": 0,
            "tdr_out_of_range_sv_gene_pairs": 0,
        }
        counts = json.loads((args.output / "run.json").read_text())["counts"]
        if counts != expected:
            raise ValueError(f"Unexpected synthetic fixture counts: {counts}")
        cases = (args.output / "eligible_sv.tsv").read_text()
        if any(f"chr1\t{start}\t{end}\tDEL\t" not in cases for start, end in DELETIONS):
            raise ValueError("An expected deletion or breakpoint was not recovered.")
        print("Recovered both simulated deletions. FASTQ and BAM tables match byte-for-byte.")


if __name__ == "__main__":
    main()
