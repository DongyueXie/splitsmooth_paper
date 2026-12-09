"""Count filtered read starts in disjoint bins on autosomes (GRCh38).

Unit: one 5' read start per uniquely mapped read (single-end libraries; for a
paired-end library the fragment midpoint of read 1 of each proper pair would be
used instead). Filters: MAPQ >= 30; drop unmapped, secondary, supplementary,
QC-fail and duplicate-flagged reads. Output: <out>.npz with one uint32 array of
bin counts per chromosome, plus a JSON summary of filter counts.

Usage: python count_bins.py BAM BIN_BP OUT_PREFIX
"""
import sys, json
import numpy as np, pysam

bam_path, bin_bp, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
autos = [f"chr{i}" for i in range(1, 23)]
bam = pysam.AlignmentFile(bam_path, "rb")
lengths = dict(zip(bam.references, bam.lengths))
stats = {"total": 0, "unmapped": 0, "secondary": 0, "supplementary": 0, "qcfail": 0,
         "duplicate": 0, "mapq_lt_30": 0, "non_autosomal": 0, "paired": 0, "kept": 0}
counts = {ch: np.zeros(lengths[ch] // bin_bp + 1, dtype=np.uint32) for ch in autos}
for r in bam.fetch(until_eof=True):          # one pass; no index needed
    stats["total"] += 1
    if r.is_unmapped: stats["unmapped"] += 1; continue
    if r.is_secondary: stats["secondary"] += 1; continue
    if r.is_supplementary: stats["supplementary"] += 1; continue
    if r.is_qcfail: stats["qcfail"] += 1; continue
    if r.is_duplicate: stats["duplicate"] += 1; continue
    if r.mapping_quality < 30: stats["mapq_lt_30"] += 1; continue
    c = counts.get(r.reference_name)
    if c is None: stats["non_autosomal"] += 1; continue
    if r.is_paired:
        stats["paired"] += 1
        if not (r.is_proper_pair and r.is_read1): continue
        pos = min(r.reference_start, r.next_reference_start) + abs(r.template_length) // 2
    else:
        pos = r.reference_end - 1 if r.is_reverse else r.reference_start
    c[pos // bin_bp] += 1
    stats["kept"] += 1
np.savez_compressed(out + ".npz", **counts)
stats.update(bam=bam_path, bin_bp=bin_bp, chrom_lengths={k: lengths[k] for k in autos})
json.dump(stats, open(out + ".json", "w"), indent=1)
print(json.dumps({k: v for k, v in stats.items() if k != "chrom_lengths"}))
