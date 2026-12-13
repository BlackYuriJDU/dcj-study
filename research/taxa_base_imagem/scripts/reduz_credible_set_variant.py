"""Resume uma parte do credible_set_variant: por credible set GWAS, número de variantes e dados do líder; apaga o bruto.
Uso: python reduz_credible_set_variant.py URL_DA_PARTE PREFIXO_SAIDA CS_GWAS.parquet"""
import sys, os, hashlib, subprocess, pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc
url, out, cs_p = sys.argv[1:4]
cs = pq.read_table(cs_p, columns=['id', 'leadVariantId'])  # id, leadVariantId
raw = out + '.raw'
if not os.path.exists(raw):
    subprocess.run(['curl', '-s', '--retry', '8', '--retry-all-errors', '-o', raw, url], check=True)
h = hashlib.sha256(open(raw, 'rb').read()).hexdigest()
t = pq.read_table(raw, columns=['credibleSetId', 'variantId', 'pValueMantissa', 'pValueExponent', 'effectAlleleFrequency', 'sampleSize', 'posteriorProbability'])
ids = cs['id']
t = t.filter(pc.is_in(t['credibleSetId'], value_set=ids))
n = t.group_by('credibleSetId').aggregate([('variantId', 'count')]).rename_columns(['credibleSetId', 'nvar'])
lead = pa.table({'credibleSetId': cs['id'], 'variantId': cs['leadVariantId']})
l = t.join(lead, keys=['credibleSetId', 'variantId'], join_type='inner')
pq.write_table(n, out + '.nvar.parquet'); pq.write_table(l, out + '.lead.parquet')
os.remove(raw)
print(os.path.basename(url), h, t.num_rows, n.num_rows, l.num_rows)
