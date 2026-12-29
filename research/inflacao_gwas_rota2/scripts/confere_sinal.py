"""Emenda 4, item 5: a que alelo se refere o beta de GCST90435377 e GCST90435378? Conferência sem o LD do UK Biobank.

Em pares de SNPs quase iguais (|r| ≥ 0,9 nos 503 europeus do 1000 Genomas), os z têm de ter o sinal de r. Conta a concordância com o beta lido
como do `effect_allele` e lido como do alelo menor. Basta o começo do cromossomo 1 (arquivos podem estar cortados no fim).

Uso: python -I confere_sinal.py chr1.vcf.gz painel.tsv resultados/confere_sinal.json nome=gwas.tsv [nome=gwas.tsv ...]
"""
import json, sys, zlib
import numpy as np

R, Z, MAF_MAX, JANELA = .9, 2., .40, 200_000


def linhas(arq):
    """linhas de um .gz em blocos (BGZF), mesmo cortado no fim"""
    resto, d = b'', zlib.decompressobj(31)
    with open(arq, 'rb') as f:
        while b := f.read(1 << 20):
            while b:
                try:
                    x = d.decompress(b)
                except zlib.error:
                    return
                b = d.unused_data; d = zlib.decompressobj(31) if d.eof else d; b = b if x or b else b''
                *ls, resto = (resto + x).split(b'\n'); yield from ls


def gwas(arq):
    g = {}
    with open(arq) as f:
        next(f)
        for l in f:
            c = l.rstrip('\n').split('\t')
            if c[0] != '1' or len(c) < 8:
                break
            g[int(c[1])] = (c[2], c[3], float(c[4]) / float(c[5]), float(c[6]))
    return g


if __name__ == '__main__':
    vcf, painel, saida = sys.argv[1:4]; G = {a.split('=')[0]: gwas(a.split('=')[1]) for a in sys.argv[4:]}
    eur = {l.split('\t')[0] for l in open(painel) if l.split('\t')[2] == 'EUR'}; quer = {p for g in G.values() for p, v in g.items() if abs(v[2]) >= Z}
    pos, al, X = [], [], []
    for l in linhas(vcf):
        if l.startswith(b'#CHROM'):
            col = [i for i, n in enumerate(l.decode().rstrip().split('\t')) if n in eur]
        if l.startswith(b'#') or int(l[2:l.index(b'\t', 2)]) not in quer:
            continue
        c = l.decode().split('\t')
        if len(c) <= col[-1] or len(c[3]) > 1 or len(c[4]) > 1:
            continue
        pos.append(int(c[1])); al.append((c[3], c[4])); X.append([int(c[i][0]) + int(c[i][2]) for i in col])
    X = np.array(X, float); f = X.mean(1) / 2; dup = {p for p, n in zip(*np.unique(pos, return_counts=True)) if n > 1}; out = dict(europeus=len(col), limiares=dict(r=R, z=Z, maf_max=MAF_MAX, janela=JANELA), ate_a_posicao=int(max(pos)), arquivos={})
    for nome, g in G.items():
        I = []
        for i, p in enumerate(pos):
            v = g.get(p); m = min(f[i], 1 - f[i])
            if v and p not in dup and abs(v[2]) >= Z and .01 <= m < MAF_MAX and {v[0], v[1]} == set(al[i]):
                I.append((i, p, v[2], v[0] == al[i][1], f[i] < .5, v[3]))                # efeito é o ALT?  o ALT é o menor?
        c = dict(effect_allele=0, alelo_menor=0); n = nd = 0; blocos = set(); Y = X[[q[0] for q in I]]; Y = (Y - Y.mean(1, keepdims=True)) / Y.std(1, keepdims=True)
        for a in range(len(I)):
            b = a + 1
            while b < len(I) and I[b][1] - I[a][1] <= JANELA:
                r = float(Y[a] @ Y[b] / Y.shape[1])
                if abs(r) >= R:
                    s = np.sign(I[a][2] * I[b][2] * r); e = [1 if I[k][3] else -1 for k in (a, b)]; m = [1 if I[k][4] else -1 for k in (a, b)]
                    n += 1; c['effect_allele'] += s * e[0] * e[1] > 0; c['alelo_menor'] += s * m[0] * m[1] > 0; blocos.add(I[a][1] // 1_000_000); nd += e[0] * e[1] != m[0] * m[1]
                b += 1
        eaf = np.array([q[5] for q in I]); fe = np.array([f[q[0]] if q[3] else 1 - f[q[0]] for q in I])
        out['arquivos'][nome] = dict(snps=len(I), pares=n, pares_em_que_as_leituras_divergem=nd, regioes_de_1Mb=len(blocos), concordancia={k: v / n for k, v in c.items()}, efeito_e_o_alelo_maior=float((fe > .5).mean()),
                                     frequencia_depositada_max=float(eaf.max()), dif_mediana_da_frequencia_do_effect_allele=float(np.median(abs(eaf - fe))), dif_mediana_da_frequencia_do_menor=float(np.median(abs(eaf - np.minimum(fe, 1 - fe)))))
        print(nome, out['arquivos'][nome])
    json.dump(out, open(saida, 'w'), indent=1, ensure_ascii=False)
