# Pós-hoc: quais dos 38 CpGs caem em segmentos de DNA mitocondrial inseridos no genoma nuclear (NumtS, UCSC hg19),
# e se as sondas dessas regiões andam juntas no GSE156994 (sinal comum compatível com cópias de DNA mitocondrial).
import os as _os, sys as _sys
def caminho(nome):  # entradas por variável de ambiente (ver README.md do mapa)
    v = _os.environ.get(nome)
    if not v: _sys.exit(f'defina a variável de ambiente {nome} (ver README.md)')
    return v

import pandas as pd, json, urllib.request, time
CG = open(caminho('DCJ_CPGS38')).read().split()
man = pd.read_csv(caminho('DCJ_MANIFESTO'), usecols=lambda c: c in ['Name', 'CHR', 'MAPINFO', 'UCSC_RefGene_Name'], low_memory=False)
mi = man.set_index('Name'); rows = []
for cg in CG:
    a = mi.loc[cg]; c = f"chr{a.CHR}"; p = int(a.MAPINFO)
    j = json.load(urllib.request.urlopen(f"https://api.genome.ucsc.edu/getData/track?genome=hg19;track=numtS;chrom={c};start={p-60};end={p+60}", timeout=30))
    rows.append(dict(cpg=cg, chr=c, pos=p, gene=a.UCSC_RefGene_Name, numt=';'.join(h['name'] for h in j.get('numtS', [])))); time.sleep(0.3)
df = pd.DataFrame(rows); print(df[df.numt != ''].to_string())
meta = pd.read_csv(caminho('DCJ_META156'), sep='\t').set_index('gsm')
B = pd.read_parquet(caminho('DCJ_MIN_PARQUET'))[meta.index]
x = B.loc['cg05740793']
reg = man[(man.CHR.astype(str) == '1') & (man.MAPINFO.between(564464, 570304))].Name.tolist() + man[(man.CHR.astype(str) == '11') & (man.MAPINFO.between(10525000, 10537000))].Name.tolist()
for cg in reg:
    if cg in B.index:
        v = B.loc[cg]; print(cg, 'r com cg05740793', round(v.corr(x), 3), 'Δmediana sCJD - controle', round(v[meta.caso == 1].median() - v[meta.caso == 0].median(), 4))
print('correlação de cg05740793 com 2000 CpGs ao acaso: mediana |r|', round(B.sample(2000, random_state=1).T.corrwith(x).abs().median(), 3))
