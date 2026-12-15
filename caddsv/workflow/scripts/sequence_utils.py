"""Reference sequence windows used by both sequence preparation scripts."""


def fetch_trimmed_span(fasta, chrom, start, end):
    """Match trimming a full FASTA fetch, including clipping at the contig end."""
    if end - start <= 1008:
        return fasta.fetch(chrom, start, end)

    stop = min(end, fasta.get_reference_length(chrom))
    if stop - start <= 1008:
        return fasta.fetch(chrom, start, end)

    left = fasta.fetch(chrom, start, start + 498)
    right = fasta.fetch(chrom, stop - 498, stop)
    return left + "N" * 12 + right
