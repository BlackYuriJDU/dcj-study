"""Baixa uma parte do colocalisation do OT 26.12, guarda só GWAS-GWAS e o conjunto de loci com QTL, apaga o bruto.
Uso: python reduz_coloc.py URL_DA_PARTE PREFIXO_SAIDA"""
import sys, hashlib, subprocess, pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow as pa, os
url, out = sys.argv[1], sys.argv[2]
raw = out + '.raw'
subprocess.run(['curl', '-s', '--retry', '5', '-o', raw, url], check=True)
h = hashlib.sha256(open(raw, 'rb').read()).hexdigest()
t = pq.read_table(raw, columns=['leftLocusId', 'rightLocusId', 'rightStudyType', 'colocalisationMethod', 'h4', 'clpp', 'betaRatioSignAverage'])
g = t.filter(pc.equal(t['rightStudyType'], 'gwas'))
pq.write_table(g, out + '.gwas.parquet')
q = t.filter(pc.not_equal(t['rightStudyType'], 'gwas'))
pq.write_table(pa.table({'leftLocusId': pc.unique(q['leftLocusId'])}), out + '.qtl.parquet')
os.remove(raw)
print(os.path.basename(url), h, t.num_rows, g.num_rows)
