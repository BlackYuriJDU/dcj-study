"""Junta as réplicas de simula.py. Uso: python -I resume_simulacao.py resultados/h2.json dados/replicas.json.gz resultados/simulacao.tsv arq.json...
Sem arquivos, relê dados/replicas.json.gz e só refaz a tabela."""
import gzip, json, sys
import numpy as np
H, rep, tab, *arqs = sys.argv[1:]
if arqs:
    with gzip.GzipFile(rep, 'wb', mtime=0) as f:
        f.write(json.dumps([json.load(open(a)) for a in arqs]).encode())


def linhas(R, h2max=.0415, amin=1.0617):
    out = []
    for r in R:
        v = np.array(r['valores']); n = len(v)
        out.append(dict(arquitetura=r['arquitetura'], ld=r['ld'], h2=r['h2'], inflacao=r['inflacao'], replicas=n, E1_h2=v[:, 0].mean(), E1_dp=v[:, 0].std(ddof=1),
                        cobertura95=np.mean(abs(v[:, 0] - r['h2']) <= 1.96 * v[:, 1]), intercepto=v[:, 2].mean(), intercepto_max=v[:, 2].max(),
                        E2_h2=v[:, 4].mean(), extremos=int(((v[:, 0] <= h2max) & (v[:, 2] >= amin)).sum())))
    return out


if __name__ == '__main__':
    L = linhas(json.loads(gzip.open(rep).read()))
    with open(tab, 'w') as f:
        f.write('\t'.join(L[0]) + '\n')
        for l in L:
            f.write('\t'.join(f'{x:.4f}' if isinstance(x, float) else str(x) for x in l.values()) + '\n')
    print(open(tab).read())
