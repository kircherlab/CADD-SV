import sys

import numpy as np
import pandas as pd
import pysam


# Match the contiguous reduction blocks used by the workflow's NumPy version.
BLOCK_SIZE = 8192
SIGNED_COLUMNS = range(5, 13)
FEATURE_COLUMNS = range(3, 15)


def aggregate_features(records):
    minima = [None] * 15
    maxima = [None] * 15
    totals = [0.0] * 15
    # Buffer each signed column independently because records may omit trailing fields.
    buffers = {i: [] for i in SIGNED_COLUMNS}

    for line in records:
        fields = line.strip().split("\t")
        for i in range(3, min(len(fields), 15)):
            value = 0.0 if fields[i] == "." else float(fields[i])
            if maxima[i] is None or value > maxima[i]:
                maxima[i] = value
            if i in buffers:
                if minima[i] is None or value < minima[i]:
                    minima[i] = value
                column = buffers[i]
                column.append(value)
                if len(column) == BLOCK_SIZE:
                    totals[i] += np.sum(np.abs(column))
                    column.clear()
            else:
                totals[i] += value

    output = []
    for i in FEATURE_COLUMNS:
        if maxima[i] is None:
            output.extend(["."] * (3 if i in buffers else 2))
            continue
        if i in buffers:
            if buffers[i]:
                totals[i] += np.sum(np.abs(buffers[i]))
            output.append(minima[i])
        output.extend((maxima[i], totals[i]))
    return output


def main(bed_path, annotation_path):
    input_bed = pd.read_table(bed_path, header=None)
    with pysam.TabixFile(annotation_path) as annotations:
        contigs = set(annotations.contigs)
        for chrom, start, end in input_bed.iloc[:, :3].itertuples(index=False, name=None):
            records = annotations.fetch(chrom, start, end) if chrom in contigs else ()
            print(chrom, start, end, *aggregate_features(records), sep="\t")


if __name__ == "__main__":
    main(*sys.argv[1:3])
