"""Plano F, investigação da checagem de orientação (que falhou com a codificação ALT do 1000G).

Hipóteses de codificação da inclinação do FastQTL no Kim-Hellmuth:
  ALT    — efeito por cópia do ALT da referência (o que PLANO_F supôs);
  MENOR  — efeito por cópia do alelo menor no painel EUR (comum quando o VCF vem de PLINK, que põe o alelo menor
           como A1/ALT);
  REF    — efeito por cópia do REF (controle: a correlação com o Fairfax inverte em bloco).
Critério independente do Fairfax e do GWAS: o λ de discordância entre z e o LD do painel (estimate_s_rss,
"null-mle"), que sobe quando parte das variantes tem o alelo trocado. Menor λ = codificação mais consistente com o
LD. A correlação com o Fairfax é mostrada só como descrição.
Saída: resultados/f_kh_diag_alelos.tsv."""
import numpy as np

import comum as K
import f_kh_analise as F

S = K.S


ALT = {f"KHalt_{c}": (e, r + " (suposição ALT)", est, n) for c, (e, r, est, n) in
       ((k.split("_", 1)[1], v) for k, v in F.KH.items())}
K.CONJ.update(ALT)


def main():
    linhas = ["conjunto\tcodificacao\tlambda_LD\tn_var\tcorrelacao_z_com_Fairfax\tvariantes_invertidas"]
    fx = {kh: K.carregar(f) for kh, f in F.PARES_ORIENT}
    for kh, _ in F.PARES_ORIENT:
        d = K.carregar(kh.replace("KH_", "KHalt_"))
        autos = S.autodecomposicao(d["R"])
        faf = {}
        for l in (K.AQUI.parent / "dados_kh" / f"eqtl_{kh.replace('KH_', 'KHalt_')}_stx6.tsv").read_text().splitlines():
            f = l.split("\t")
            faf[(int(f[0]) + K.OFFSET_B38_B37, f[1], f[2])] = float(f[7])
        b = fx[kh]
        ib = {k: j for j, k in enumerate(b["chaves"])}
        for cod in ("ALT", "MENOR", "REF"):
            sinal = [(-1.0 if (cod == "REF" or (cod == "MENOR" and faf[k] > 0.5)) else 1.0) for k in d["chaves"]]
            z = [s * x for s, x in zip(sinal, d["z2"])]
            lam = S.estimar_s_rss(z, autos, d["n"])
            comuns = [(i, ib[k]) for i, k in enumerate(d["chaves"]) if k in ib]
            r = float(np.corrcoef([z[i] for i, _ in comuns], [b["z2"][j] for _, j in comuns])[0, 1])
            linhas.append(f"{kh}\t{cod}\t{lam:.4f}\t{len(z)}\t{r:.3f}\t{sum(s < 0 for s in sinal)}")
    # Variantes com frequência do ALT entre 0,4 e 0,6 (o líder do GWAS tem 0,569) são as que podem ter o alelo
    # menor diferente na amostra alemã. Checagem: (a) inverter só essa faixa piora o λ? (b) o z do líder com a
    # codificação MENOR bate com o previsto pelas variantes fora da faixa, E[z_i | z_U] = R_iU (R_UU + 0,1 I)⁻¹ z_U?
    linhas.append("conjunto\tchecagem_faixa_0.4-0.6\tlambda_MENOR\tlambda_faixa_invertida\tn_faixa\t"
                  "z_lider_ALT_MENOR\tz_lider_previsto_fora_da_faixa")
    for kh, _ in F.PARES_ORIENT:
        d = K.carregar(kh)
        R = np.array(d["R"])
        fa = np.array([float(l.split("\t")[7]) for l in sorted(
            (K.AQUI.parent / "dados_kh" / f"eqtl_{kh}_stx6.tsv").read_text().splitlines(),
            key=lambda l: int(l.split("\t")[0]))])
        assert len(fa) == len(d["chaves"])
        z = np.array(d["z2"])
        faixa = (fa >= 0.4) & (fa <= 0.6)
        autos = S.autodecomposicao(d["R"])
        zb = z.copy()
        zb[faixa] *= -1
        U = np.where(~faixa)[0]
        i = d["i_lider"]
        prev = float(R[i, U] @ np.linalg.solve(R[np.ix_(U, U)] + 0.1 * np.eye(len(U)), z[U]))
        linhas.append(f"{kh}\t—\t{S.estimar_s_rss(list(z), autos, d['n']):.4f}\t"
                      f"{S.estimar_s_rss(list(zb), autos, d['n']):.4f}\t{int(faixa.sum())}\t{z[i]:.2f}\t{prev:.2f}")
    # Achado 1 da revisão adversária: o λ não muda se todos os z trocam de sinal, então ele fixa só a codificação
    # RELATIVA. O sinal global (alelo menor × alelo maior) vem da convenção do PLINK (A1 = menor) e da concordância
    # com conjuntos de repouso INDEPENDENTES do Fairfax e do líder do GWAS (Quach, BLUEPRINT). Aqui também:
    # inverter só o bloco do líder (|r| ≥ 0,99 com ele) piora o λ?
    linhas.append("conjunto_KH\tchecagem\tvalor")
    for kh in ("KH_ctrl",):
        d = K.carregar(kh)
        ia = {k: i for i, k in enumerate(d["chaves"])}
        for q in ("QTD000409", "QTD000021"):
            b = K.carregar(q)
            comuns = [(ia[k], j) for j, k in enumerate(b["chaves"]) if k in ia]
            r = float(np.corrcoef([d["z2"][i] for i, _ in comuns], [b["z2"][j] for _, j in comuns])[0, 1])
            linhas.append(f"{kh}\tcorrelacao_z_com_{q}_{K.rotulo(q).replace(' ', '_')}_n{len(comuns)}\t{r:.3f}")
    for kh, _ in F.PARES_ORIENT:
        d = K.carregar(kh)
        i = d["i_lider"]
        bloco = [j for j in range(len(d["z2"])) if abs(d["R"][i][j]) >= 0.99]
        z = list(d["z2"])
        zb = [(-x if j in bloco else x) for j, x in enumerate(z)]
        autos = S.autodecomposicao(d["R"])
        linhas.append(f"{kh}\tlambda_MENOR_vs_bloco_do_lider_invertido(n_bloco={len(bloco)})\t"
                      f"{S.estimar_s_rss(z, autos, d['n']):.4f} vs {S.estimar_s_rss(zb, autos, d['n']):.4f}")
    (K.AQUI / "resultados" / "f_kh_diag_alelos.tsv").write_text("\n".join(linhas) + "\n")
    print("\n".join(linhas))


if __name__ == "__main__":
    main()
