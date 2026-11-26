"""Compute TPM (Transcripts Per Million) from RNA-seq read counts.

TPM corrects raw read counts for two things:
  1. gene length   - longer genes get more reads just because they are longer
  2. sequencing depth - some samples are sequenced more deeply than others

For each sample:
  rate_i = count_i / (length_i in kilobases)
  TPM_i  = rate_i / sum(all rates) * 1,000,000

So the TPM values in every sample add up to 1,000,000,
which makes samples comparable to each other.

Usage:
    python tpm.py                 (uses counts.csv next to this file)
    python tpm.py my_counts.csv
"""

import csv
import math
import os
import sys


def compute_tpm(counts, lengths):
    """Return a list of TPM values.

    counts  -- list of read counts, one per gene
    lengths -- list of gene lengths in base pairs, same order as counts
    """
    rates = [count / (length / 1000) for count, length in zip(counts, lengths)]
    total = sum(rates)
    return [rate / total * 1_000_000 for rate in rates]


def group_samples(samples):
    """Group sample names by the part before the last "_".

    ["control_1", "control_2", "treated_1"] -> {"control": ["control_1", "control_2"], "treated": ["treated_1"]}
    A name without "_" is a group of its own.
    """
    groups = {}
    for sample in samples:
        group = sample.rsplit("_", 1)[0]
        groups.setdefault(group, []).append(sample)
    return groups


def log2_fold_change(reference, compare, pseudocount=1):
    """Return log2 of (mean of compare + pseudocount) / (mean of reference + pseudocount).

    reference, compare -- lists of TPM values of one gene in each sample of the two groups
    The pseudocount avoids dividing by zero (and log of zero) for genes with 0 TPM.
    Positive = higher in compare, negative = lower, 1 = twice as high.
    """
    mean_reference = sum(reference) / len(reference)
    mean_compare = sum(compare) / len(compare)
    return math.log2((mean_compare + pseudocount) / (mean_reference + pseudocount))


def compare_groups(genes, tpm, reference, compare, threshold=1):
    """Compare two groups of samples gene by gene.

    tpm       -- {sample: [TPM per gene]}
    reference -- list of sample names of the reference group (e.g. controls)
    compare   -- list of sample names of the other group (e.g. treated)
    Returns a list of dicts sorted from most up to most down, with
    gene, mean_reference, mean_compare, log2fc and change ("up", "down" or "-").
    A gene is "up" / "down" when |log2fc| >= threshold (1 = at least 2-fold).
    """
    results = []
    for i, gene in enumerate(genes):
        ref_values = [tpm[s][i] for s in reference]
        cmp_values = [tpm[s][i] for s in compare]
        fc = log2_fold_change(ref_values, cmp_values)
        if fc >= threshold:
            change = "up"
        elif fc <= -threshold:
            change = "down"
        else:
            change = "-"
        results.append({
            "gene": gene,
            "mean_reference": sum(ref_values) / len(ref_values),
            "mean_compare": sum(cmp_values) / len(cmp_values),
            "log2fc": fc,
            "change": change,
        })
    return sorted(results, key=lambda r: r["log2fc"], reverse=True)


def parse_counts(lines):
    """Parse CSV lines and return (genes, lengths, {sample: counts})."""
    reader = csv.DictReader(lines)
    samples = reader.fieldnames[2:]  # columns after gene and length
    genes, lengths = [], []
    counts = {sample: [] for sample in samples}
    for row in reader:
        genes.append(row["gene"])
        lengths.append(int(row["length"]))
        for sample in samples:
            counts[sample].append(int(row[sample]))
    return genes, lengths, counts


def read_counts(filename):
    """Read the CSV file and return (genes, lengths, {sample: counts})."""
    with open(filename, newline="") as fh:
        return parse_counts(fh)


def main():
    if len(sys.argv) > 1:
        filename = sys.argv[1]
    else:
        filename = os.path.join(os.path.dirname(__file__), "counts.csv")

    genes, lengths, counts = read_counts(filename)
    tpm = {sample: compute_tpm(values, lengths) for sample, values in counts.items()}

    samples = list(tpm)
    print("gene".ljust(10) + "".join(s.rjust(12) for s in samples))
    for i, gene in enumerate(genes):
        print(gene.ljust(10) + "".join(f"{tpm[s][i]:12.1f}" for s in samples))
    print("total".ljust(10) + "".join(f"{sum(tpm[s]):12.0f}" for s in samples))

    # Compare the first two groups (e.g. control vs treated)
    groups = group_samples(samples)
    if len(groups) >= 2:
        reference, compare = list(groups)[:2]
        print()
        print(f"{compare} vs {reference}")
        print("gene".ljust(10) + "log2FC".rjust(10) + "  change")
        for row in compare_groups(genes, tpm, groups[reference], groups[compare]):
            print(row["gene"].ljust(10) + f"{row['log2fc']:10.2f}" + "  " + row["change"])


if __name__ == "__main__":
    main()
