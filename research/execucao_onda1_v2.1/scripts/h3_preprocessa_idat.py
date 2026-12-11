"""H3: reprocessamento dos IDATs do GSE156994 (450K) com methylprep (noob + correção de viés de corante, padrão do methylprep/sesame).
Corrige a leitura das sondas de controle do manifesto Illumina (incompatibilidade methylprep 1.7.1 x pandas 3).
Uso: python h3_preprocessa_idat.py DIR_IDAT MANIFESTO_CSV SAIDA_PARQUET"""
import sys, pandas as pd, methylprep
from methylprep.files import manifests as M
idat_dir, man, out = sys.argv[1], sys.argv[2], sys.argv[3]
def read_control_probes(self, manifest_file):
    lines = open(man).read().split('\n')
    i = [k for k, l in enumerate(lines) if l.startswith('[Controls]')][0]
    rows = [l.split(',')[:4] for l in lines[i + 1:] if l.strip()]
    df = pd.DataFrame(rows, columns=list(M.CONTROL_COLUMNS))
    df['Address_ID'] = df['Address_ID'].astype(int)
    return df.set_index('Address_ID')
M.Manifest.read_control_probes = read_control_probes
df = methylprep.run_pipeline(idat_dir, array_type='450k', manifest_filepath=man, betas=True,
                             make_sample_sheet=True, export=False, batch_size=40)
df.columns = [str(c) for c in df.columns]
df.astype('float32').to_parquet(out)
print(df.shape)
