"""Shared coordinate conventions for interval-based SV annotations."""

import numpy as np


def reference_chromosome(chromosome):
    chromosome = str(chromosome)
    return chromosome if chromosome.startswith("chr") else "chr" + chromosome


def reciprocal_overlap(reference_starts, reference_ends, start, end):
    """Return intersection length divided by the longer interval length."""
    intersection = np.maximum(0, np.minimum(reference_ends, end) - np.maximum(reference_starts, start))
    denominator = np.maximum(reference_ends - reference_starts, end - start)
    return np.divide(
        intersection, denominator, out=np.zeros(len(denominator), dtype=float), where=denominator > 0
    )
