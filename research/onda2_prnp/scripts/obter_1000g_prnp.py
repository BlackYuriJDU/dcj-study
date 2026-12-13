"""Extrai haplótipos faseados do 1000G fase 3 (GRCh37), 503 pessoas EUR, SNVs bialélicos
em chr20:4.400.000-4.950.000, por tabix remoto.  Uso: python3 -I obter_1000g_prnp.py saida.tsv"""
import sys, urllib.request, pysam
BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
painel = urllib.request.urlopen(BASE + "integrated_call_samples_v3.20130502.ALL.panel").read().decode().splitlines()
eur = [l.split()[0] for l in painel[1:] if l.split()[2] == "EUR"]
v = pysam.VariantFile(BASE + "ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")
v.subset_samples(eur)
with open(sys.argv[1], "w") as f:
    f.write("pos\tid\tref\talt\t" + "\t".join(s + "_" + x for s in eur for x in "ab") + "\n")
    for r in v.fetch("20", 4400000, 4950000):
        if len(r.alts) != 1 or len(r.ref) != 1 or len(r.alts[0]) != 1:
            continue
        g = [str(a) for s in eur for a in r.samples[s]["GT"]]
        f.write(f"{r.pos}\t{r.id}\t{r.ref}\t{r.alts[0]}\t" + "\t".join(g) + "\n")
print(len(eur), "pessoas EUR")
