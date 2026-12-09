"""GTEx inputs, recorded before any fit.
Genes: every identified gene interval in the processed-coverage folder (the
unidentified chr20 interval is kept apart). Run column GTEXAdipose_SRR1069097,
selected by name. Input = the counts of the observed bases in genomic order;
bases absent from the processed matrix are missing (not zero) and are left out
for every method. Exon annotation: Ensembl GRCh37 canonical transcript.
Zoom: the canonical exon boundary nearest the interval midpoint, +/- 400 bp."""
import gzip, glob, json, os, re
RUN = "GTEXAdipose_SRR1069097"
os.makedirs("gtex/inputs", exist_ok=True)
genes = {}
for f in sorted(glob.glob("gtex/raw/*.txt.gz")):
    nm = os.path.basename(f); g, ch, a, b = re.match(r"(\w+)_(\w+)[:_](\d+)-(\d+)\.txt\.gz", nm).groups()
    a, b = int(a), int(b)
    with gzip.open(f, "rt") as h:
        hdr = h.readline().rstrip("\n").split("\t"); c = hdr.index(RUN)
        rows = [l.rstrip("\n").split("\t") for l in h]
    pos = [int(r[1]) + 1 for r in rows]; y = [int(r[c]) for r in rows]          # 1-based base position
    with open(f"gtex/inputs/{g}.csv", "w") as h:
        h.write("pos,y\n"); h.writelines(f"{p},{v}\n" for p, v in zip(pos, y))
    rec = dict(file=nm, chrom=ch, start1=a + 1, end1=b, span=b - a, observed=len(pos), missing=(b - a) - len(pos),
               identified=(g != "Counts"), total=sum(y))
    ens = f"meta/ensembl37_{g}.json"
    if os.path.exists(ens):
        d = json.load(open(ens)); can = [t for t in d["Transcript"] if t.get("is_canonical")][0]
        ex = sorted([(e["start"], e["end"]) for e in can["Exon"]])
        mid = (rec["start1"] + rec["end1"]) / 2
        bnd = [p for e in ex for p in e if rec["start1"] < p < rec["end1"]]
        z = min(bnd, key=lambda p: abs(p - mid)) if bnd else int(mid)
        rec.update(strand=d["strand"], transcript=can["id"], exons=ex, zoom=[z - 400, z + 400], gene_start=d["start"], gene_end=d["end"])
    genes[g] = rec
spec = dict(run=RUN, main="EEF2", supplement=["FTH1", "FTL"], assembly="GRCh37",
            extension=[g for g in genes if genes[g]["identified"]], genes=genes)
json.dump(spec, open("gtex/gene_list.json", "w"), indent=1)
for g, r in genes.items(): print(g, r["observed"], r["missing"], r["total"], r.get("zoom"))
