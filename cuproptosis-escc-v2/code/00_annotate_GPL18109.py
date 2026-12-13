"""Re-annotate Agilent GPL18109 (GSE53625) by exact 60-mer probe matching to hg19 UCSC knownGene transcripts.
Inputs: GPL18109.soft(.gz) from GEO; TxDb.Hsapiens.UCSC.hg19.knownGene (sqlite), BSgenome.Hsapiens.UCSC.hg19 (2bit),
org.Hs.eg.db (sqlite) - paths below. Requires py2bit and gcc (match.c in the same folder)."""
import sqlite3, collections, subprocess, py2bit, pandas as pd
TX = "TxDb.Hsapiens.UCSC.hg19.knownGene.sqlite"; TWOBIT = "single_sequences.2bit"; ORG = "org.Hs.eg.sqlite"
GPL = "GPL18109.soft.gz"   # plain-text SOFT despite the extension
# 1. probe sequences (non-control)
rows, on = [], False
for line in open(GPL, encoding="latin-1"):
    if line.startswith("!platform_table_begin"): on = True; continue
    if on and not line.startswith(("ID\t", "!")):
        f = line.rstrip("\r\n").split("\t")
        if len(f) >= 6 and f[4] == "FALSE" and f[5]: rows.append((f[0], f[5].upper()))
open("probes.tsv", "w").write("".join(f"{a}\t{b}\n" for a, b in rows))
# 2. transcript sequences
c = sqlite3.connect(TX)
tx = {r[0]: r[1:] for r in c.execute("select _tx_id, tx_name, tx_chrom, tx_strand from transcript")}
gene = {r[0]: r[1] for r in c.execute("select _tx_id, gene_id from gene")}
ex = collections.defaultdict(list)
for t, rank, s, e in c.execute("select s._tx_id, s.exon_rank, x.exon_start, x.exon_end from splicing s join exon x on s._exon_id=x._exon_id"):
    ex[t].append((s, e))
tb = py2bit.open(TWOBIT); chroms = tb.chroms(); comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
with open("tx.fa", "w") as f, open("tx2gene.tsv", "w") as g:
    for t, (name, ch, st) in tx.items():
        if ch not in chroms or t not in gene: continue
        seq = "".join(tb.sequence(ch, s - 1, e) for s, e in sorted(ex[t]))
        if st == "-": seq = seq.translate(comp)[::-1]
        f.write(f">{name}\n{seq.upper()}\n"); g.write(f"{name}\t{gene[t]}\n")
# 3. exact matching (C, both strands) -> hits.tsv
subprocess.run("gcc -O3 -o match match.c && ./match", shell=True, check=True)
# 4. keep sense hits to a single Entrez gene; map symbols
h = pd.read_csv("hits.tsv", sep="\t", header=None, names=["probe", "tx", "strand", "pos"]).query("strand == 0")
h = h.merge(pd.read_csv("tx2gene.tsv", sep="\t", header=None, names=["tx", "entrez"]), on="tx")
ng = h.groupby("probe").entrez.nunique()
m = h[h.probe.isin(ng[ng == 1].index)].drop_duplicates("probe")[["probe", "entrez"]]
sym = pd.read_sql("select g.gene_id as entrez, s.symbol from genes g join gene_info s on g._id=s._id", sqlite3.connect(ORG))
sym.entrez = sym.entrez.astype(int)
m.merge(sym, on="entrez", how="left").to_csv("GPL18109_probe2gene_hg19knownGene.csv", index=False)
