python - annotation.gtf transcript_to_gene.tsv gene_id_symbol.tsv << 'PY'
import re, sys

gtf, tx_out, gene_out = sys.argv[1:]
tx_gene, gene_symbol = {}, {}

with open(gtf) as f:
    for line in f:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        attrs = dict(re.findall(r'(\S+)\s+"([^"]+)"', fields[8]))
        gid = attrs.get("gene_id")
        tid = attrs.get("transcript_id")
        symbol = attrs.get("gene_name", "") or attrs.get("gene", "")
        if gid and tid:
            tx_gene[tid] = gid
        if gid and symbol:
            gene_symbol[gid] = symbol

with open(tx_out, "w") as f:
    for tid, gid in sorted(tx_gene.items()):
        f.write(f"{tid}\t{gid}\n")

with open(gene_out, "w") as f:
    for gid, symbol in sorted(gene_symbol.items()):
        f.write(f"{gid}\t{symbol}\n")

print(f"Wrote {len(tx_gene)} transcript-to-gene mappings")
print(f"Wrote {len(gene_symbol)} gene ID-to-symbol mappings")
PY
