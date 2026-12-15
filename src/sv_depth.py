"""Estimate local copy-depth support using indexed, same-sample alignments."""
import bisect
import subprocess
from collections import Counter
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

METHOD = "bam-local-windows-v3-q20-254"
SHORT_WINDOW = 2_000
FLANK_GAP = 10_000
MIN_FLANK_DEPTH = 10
AUTOSOMES = {str(i) for i in range(1, 23)}


def depth_category(kind, ratio):
    if kind == "DEL":
        return "supports" if ratio <= 0.75 else "discordant" if ratio >= 0.9 else "inconclusive"
    return "supports" if ratio >= 1.25 else "discordant" if ratio <= 1.1 else "inconclusive"


def windows(chrom, start, end, count, mask):
    if end - start < count * SHORT_WINDOW:
        return []
    starts, ends = mask.get(chrom, ((), ())) if mask else ((), ())
    result = []
    for i in range(count):
        left = start + i * (end - start - SHORT_WINDOW) // (count - 1)
        right = left + SHORT_WINDOW
        index = bisect.bisect_right(ends, left)
        if index == len(starts) or starts[index] >= right:
            result.append((chrom, left, right))
    return result


def interior_window_count(size):
    if size < 1_000_000:
        return 9
    if size < 10_000_000:
        return 19
    return 39 if size < 50_000_000 else 79


def window_sets(chrom, pos, end, length, mask):
    # The first affected base is VCF POS + 1, which starts at BED POS.
    # Exclude the nearby breakpoint sequence from the center and both flanks.
    flank_span = min(250_000, (end - pos) // 2)
    return (
        windows(chrom, max(0, pos - FLANK_GAP - flank_span), pos - FLANK_GAP, 5, mask),
        windows(chrom, pos + FLANK_GAP, end - FLANK_GAP, interior_window_count(end - pos), mask),
        windows(chrom, end + FLANK_GAP, min(length, end + FLANK_GAP + flank_span), 5, mask),
    )


def measure_windows(bam, samtools, planned, mapq=20):
    ordered = sorted({window for groups in planned.values() for group in groups for window in group})
    if not ordered:
        return {}
    if mapq==20:
        if __package__:
            from .rd_sample import paired
        else:
            from rd_sample import paired
        return {w:v[1] for w,v in paired(bam,samtools,ordered).items()}
    if mapq!=0:raise ValueError('Expected Q0 or Q20')
    with TemporaryDirectory(prefix="pathosv-depth-") as directory:
        bed = Path(directory) / "windows.bed"
        bed.write_text("".join(f"{chrom}\t{start}\t{end}\n" for chrom, start, end in ordered))
        result = subprocess.run(
            [samtools, "bedcov", "-Q", str(mapq), "-G", "0xF04", "-j", bed, bam],
            capture_output=True, text=True, check=False,
        )
        if result.returncode:
            raise ValueError(f"samtools bedcov failed: {result.stderr.strip()}")
    coverage = {}
    for line in result.stdout.splitlines():
        chrom, start, end, covered_bases = line.split("\t")
        start, end = int(start), int(end)
        coverage[chrom, start, end] = int(covered_bases) / (end - start)
    if coverage.keys() != set(ordered):
        raise ValueError("samtools bedcov did not return all requested PathoSV depth windows.")
    return coverage


def evaluate(groups, coverage, kind):
    left, center, right = [[coverage[window] for window in group] for group in groups]
    flank_medians = [median(left), median(right)]
    if min(flank_medians) < MIN_FLANK_DEPTH:
        return None, "low_flank_depth"
    if max(flank_medians) > 1.25 * min(flank_medians):
        return None, "uneven_flank_depth"
    for flank, depth in zip((left, right), flank_medians):
        if sum(abs(value - depth) <= 0.25 * depth for value in flank) * 4 < len(flank) * 3:
            return None, "variable_flank_depth"
    baseline = sum(flank_medians) / 2
    ratios = [value / baseline for value in center]
    ratio = median(ratios)
    outcome = depth_category(kind, ratio)
    if sum(depth_category(kind, item) == outcome for item in ratios) * 3 < len(ratios) * 2:
        return ratio, "variable_event_depth"
    return ratio, "measured"


def measure_cnv_depth(bam, samtools, lengths, candidates, mask):
    """Retain an explicit reason for sites where local normalization is unreliable."""
    results, planned, all_windows = {}, {}, {}
    for ident, (chrom, pos, end, kind) in candidates.items():
        length = lengths.get(chrom)
        if chrom.removeprefix("chr") not in AUTOSOMES:
            results[ident] = None, "nonautosomal"
        elif length is None or end > length:
            results[ident] = None, "outside_alignment_contigs"
        else:
            groups = window_sets(chrom, pos, end, length, mask)
            all_windows[ident] = groups
            minimum_interior = (2 * interior_window_count(end - pos) + 2) // 3
            if any(len(group) < minimum for group, minimum in zip(groups, (3, minimum_interior, 3))):
                results[ident] = None, "insufficient_windows"
            else:
                planned[ident] = groups
    coverage = measure_windows(bam, samtools, planned)
    for ident, groups in planned.items():
        results[ident] = evaluate(groups, coverage, candidates[ident][3])
    window_rows = (
        (ident, region, *window, coverage.get(window) if ident in planned else None, results[ident][1])
        for ident, groups in all_windows.items()
        for region, group in zip(("left", "interior", "right"), groups)
        for window in group
    )
    return results, window_rows, {
        "method": METHOD, "targeted": len(candidates), "unique_windows": len(coverage),
        "qc_counts": Counter(qc for _, qc in results.values()),
    }
