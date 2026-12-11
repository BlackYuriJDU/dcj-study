"""Extrai os credible sets GWAS do credible_set do Open Targets 26.12.
Uso: python reduz_credible_set.py CREDIBLE_SET.parquet CS_GWAS.parquet"""
import sys, pyarrow.parquet as pq, pyarrow.compute as pc
src, out = sys.argv[1:3]
t = pq.read_table(src, columns=['id', 'studyId', 'studyType', 'leadVariantId', 'fineMappingMethod', 'chromosome', 'locusStart', 'locusEnd', 'confidence'])
for c in ['studyType', 'fineMappingMethod', 'chromosome']:
    t = t.set_column(t.schema.get_field_index(c), c, pc.cast(t[c], 'string'))
t = t.filter(pc.equal(t['studyType'], 'gwas'))
pq.write_table(t, out)
print(t.num_rows)
