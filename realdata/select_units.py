"""Exclusion mask, window/region selection (replicate 1 only), exposures, unit files.

Excluded bins: any overlap with the ENCODE GRCh38 exclusion list (ENCFF356LFX) or
the UCSC hg38 assembly-gap table; both fixed independently of the counts.
Scale 1: autosomes tiled into nonoverlapping 1024-bin windows from each chromosome
start; eligible = complete and no excluded bin. 100 selected uniformly (smallest
md5 of "chrom:start-end"), then 100 more (same hash order) from eligible windows
whose replicate-1 count is in the top quartile, excluding those already chosen.
Scale 2: 100,000-bin regions; eligible = complete and < 1% excluded bins; 10 by
smallest hash. Exposure of each replicate = its count over autosomal non-excluded
bins outside every selected window and region of that mark.
Usage: python select_units.py MARK BIN_BP
"""
import sys, json, gzip, hashlib, os
import numpy as np

mark, bin_bp = sys.argv[1], int(sys.argv[2])
c1 = np.load(f"counts/{mark}_rep1.npz")
rep2_path = f"counts/{mark}_rep2.npz"
c2 = np.load(rep2_path) if os.path.exists(rep2_path) else None
meta = json.load(open(f"counts/{mark}_rep1.json"))
autos = [f"chr{i}" for i in range(1, 23)]
nb = {ch: meta["chrom_lengths"][ch] // bin_bp for ch in autos}   # complete bins only

excl = {ch: np.zeros(len(c1[ch]), dtype=bool) for ch in autos}
def mark_excl(ch, s, e):
    if ch in excl: excl[ch][s // bin_bp: (e - 1) // bin_bp + 1] = True
with gzip.open("annot/ENCFF356LFX.bed.gz", "rt") as h:
    for l in h:
        f = l.split("\t"); mark_excl(f[0], int(f[1]), int(f[2]))
with gzip.open("annot/hg38_gap.txt.gz", "rt") as h:
    for l in h:
        f = l.split("\t"); mark_excl(f[1], int(f[2]), int(f[3]))

def md5(ch, s, e): return hashlib.md5(f"{ch}:{s}-{e}".encode()).hexdigest()
def tiles(width):
    out = []
    for ch in autos:
        for k in range(nb[ch] // width):
            b0, b1 = k * width, (k + 1) * width
            s, e = b0 * bin_bp, b1 * bin_bp
            out.append(dict(chrom=ch, start_bin=b0, end_bin=b1, start_bp=s, end_bp=e, hash=md5(ch, s, e),
                            excluded_bins=int(excl[ch][b0:b1].sum()), train_total=int(c1[ch][b0:b1].sum())))
    return out

units = []
win = [w for w in tiles(1024) if w["excluded_bins"] == 0]
win.sort(key=lambda w: w["hash"])
uni = win[:100]
q75 = float(np.quantile([w["train_total"] for w in win], 0.75))
chosen = {w["hash"] for w in uni}
top = [w for w in win if w["train_total"] >= q75 and w["hash"] not in chosen][:100]
for w in uni: units.append(dict(w, scale="window", stratum="uniform"))
for w in top: units.append(dict(w, scale="window", stratum="top_quartile"))
reg = [r for r in tiles(100000) if r["excluded_bins"] < 0.01 * 100000]
reg.sort(key=lambda r: r["hash"])
for r in reg[:10]: units.append(dict(r, scale="region", stratum="uniform"))

used = {ch: np.zeros(len(c1[ch]), dtype=bool) for ch in autos}
for u in units: used[u["chrom"]][u["start_bin"]:u["end_bin"]] = True
expo = {"rep1": int(sum(c1[ch][:nb[ch]][~excl[ch][:nb[ch]] & ~used[ch][:nb[ch]]].sum() for ch in autos))}
if c2 is not None:
    expo["rep2"] = int(sum(c2[ch][:nb[ch]][~excl[ch][:nb[ch]] & ~used[ch][:nb[ch]]].sum() for ch in autos))

os.makedirs(f"units/{mark}", exist_ok=True)
for i, u in enumerate(units):
    u["unit_id"] = f"{mark}_{u['scale']}_{u['stratum']}_{u['chrom']}_{u['start_bp']}"
    ch, b0, b1 = u["chrom"], u["start_bin"], u["end_bin"]
    with gzip.open(f"units/{mark}/{u['unit_id']}.csv.gz", "wt") as h:
        if c2 is not None:
            h.write("y_train,y_test,excluded\n")
            for a, b, x in zip(c1[ch][b0:b1], c2[ch][b0:b1], excl[ch][b0:b1]):
                h.write(f"{a},{b},{int(x)}\n")
        else:
            h.write("y_train,excluded\n")
            for a, x in zip(c1[ch][b0:b1], excl[ch][b0:b1]):
                h.write(f"{a},{int(x)}\n")
keys = ["unit_id", "scale", "stratum", "chrom", "start_bin", "end_bin", "start_bp", "end_bp", "hash",
        "excluded_bins", "train_total"]
with open(f"units/{mark}_units.csv", "w") as h:
    h.write(",".join(keys) + "\n")
    for u in units: h.write(",".join(str(u[k]) for k in keys) + "\n")
summary = dict(mark=mark, bin_bp=bin_bp, eligible_windows=len(win), eligible_regions=len(reg),
               top_quartile_threshold=q75, exposure=expo, n_units=len(units),
               excluded_bins_autosomal=int(sum(excl[ch][:nb[ch]].sum() for ch in autos)),
               total_bins_autosomal=int(sum(nb.values())))
json.dump(summary, open(f"units/{mark}_selection.json", "w"), indent=1)
print(json.dumps(summary))
