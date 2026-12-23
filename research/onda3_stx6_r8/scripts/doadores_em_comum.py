"""Doadores em comum entre Fairfax 2014 e Nassiri 2025 (PLANO.md §3): correlação dos z das variantes nulas (|z| < 2 nos
dois) nos mesmos genes, em duas janelas fora de STX6 e PRNP. Com doadores em comum, os erros de estimação do mesmo gene
se correlacionam: ρ ≈ n_comum/√(n1·n2) × correlação da expressão entre ensaios.

Precisa de pyarrow e rede (os dados não são versionados: ~1 Mb × todos os genes). Saída: resultados/doadores_em_comum.tsv."""
import math
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parquet_r8 as P  # noqa: E402

JANELAS = [("1", 153_000_000, 154_000_000), ("19", 49_000_000, 50_000_000)]
CONJ = {"QTD000081": ("QTS000010", "Fairfax repouso"), "QTD000084": ("QTS000010", "Fairfax LPS 24 h"),
        "QTD001030": ("QTS000058", "Nassiri repouso"), "QTD001042": ("QTS000058", "Nassiri LPS 24 h"),
        "QTD000021": ("QTS000002", "BLUEPRINT repouso")}
PARES = [("QTD000081", "QTD001030", "teste"), ("QTD000081", "QTD000084", "controle positivo (mesmos doadores)"),
         ("QTD001030", "QTD001042", "controle positivo (mesmos doadores)"),
         ("QTD000081", "QTD000021", "controle negativo"), ("QTD001030", "QTD000021", "controle negativo")]


def baixar(arg):
    q, j = arg
    L, _ = P.ler_janela(CONJ[q][0], q, *j, colunas=["molecular_trait_id", "chromosome", "position", "ref", "alt", "beta",
                                                     "se", "gene_id"])
    d = defaultdict(dict)
    for r in L:
        if r["se"]:
            d[(r["gene_id"], r["molecular_trait_id"])][(r["position"], r["ref"], r["alt"])] = r["beta"] / r["se"]
    return q, d


def rho_por_gene(a, b):
    """{gene: ρ} usando, no microarray, a média dos ρ das sondas do gene."""
    pg_a, pg_b = defaultdict(list), defaultdict(list)
    for (g, _), v in a.items():
        pg_a[g].append(v)
    for (g, _), v in b.items():
        pg_b[g].append(v)
    out = {}
    for g in set(pg_a) & set(pg_b):
        rs = []
        for x in pg_a[g]:
            for y in pg_b[g]:
                k = [c for c in set(x) & set(y) if abs(x[c]) < 2 and abs(y[c]) < 2]
                if len(k) >= 200:
                    rs.append(float(np.corrcoef([x[c] for c in k], [y[c] for c in k])[0, 1]))
        if rs:
            out[g] = sum(rs) / len(rs)
    return out


def main():
    dados = defaultdict(dict)
    with ThreadPoolExecutor(3) as ex:
        for q, d in ex.map(baixar, [(q, j) for q in CONJ for j in JANELAS]):
            dados[q].update(d)
    rng = np.random.default_rng(20261223)
    linhas = ["par\tpapel\tn_genes\trho_medio\tIC95_inf\tIC95_sup\tfracao_genes_rho_positivo"]
    for a, b, papel in PARES:
        r = np.array(list(rho_por_gene(dados[a], dados[b]).values()))
        bs = np.array([rng.choice(r, len(r)).mean() for _ in range(5000)])
        linhas.append(f"{CONJ[a][1]} × {CONJ[b][1]}\t{papel}\t{len(r)}\t{r.mean():.3f}\t{np.quantile(bs, .025):.3f}\t"
                      f"{np.quantile(bs, .975):.3f}\t{(r > 0).mean():.2f}")
        assert not math.isnan(r.mean())
    saida = Path(__file__).resolve().parents[1] / "resultados" / "doadores_em_comum.tsv"
    saida.write_text("\n".join(linhas) + "\n", encoding="utf-8")
    print("\n".join(linhas))


if __name__ == "__main__":
    main()
