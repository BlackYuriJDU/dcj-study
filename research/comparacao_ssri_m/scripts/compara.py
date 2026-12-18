"""Comparação com a análise pública ssri-m/Systems-Biology-of-Creutzfeldt-Jakob-Disease (GSE124571).

Rótulo: descritivo. Lê só arquivos versionados:
- a matriz de série do censo (research/censo/GSE124571/dados), com as funções do próprio censo;
- tabelas copiadas do repositório ssri-m (licença MIT, commit 303a2d8), em ../dados/.

Grava ../resultados/comparacao.json. Uso: python3 -I research/comparacao_ssri_m/scripts/compara.py
"""
import csv
import hashlib
import importlib.util
import json
import os

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(AQUI)
DADOS = os.path.join(BASE, "dados")
RES = os.path.join(BASE, "resultados")
RAIZ = os.path.dirname(os.path.dirname(BASE))
CENSO_SCRIPTS = os.path.join(RAIZ, "research", "censo", "GSE124571", "scripts")

LIMIAR_Q = 0.05
LIMIAR_FC = float(np.log2(1.5))


def _censo():
    spec = importlib.util.spec_from_file_location("censo_gse124571_analise", os.path.join(CENSO_SCRIPTS, "analise.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def confere_manifesto():
    with open(os.path.join(DADOS, "MANIFESTO.tsv"), encoding="utf-8") as f:
        for linha in csv.DictReader(f, delimiter="\t"):
            h = hashlib.sha256(open(os.path.join(DADOS, linha["arquivo"]), "rb").read()).hexdigest()
            if h != linha["sha256"]:
                raise SystemExit(f"sha256 diverge em {linha['arquivo']}")


def le_csv(nome):
    with open(os.path.join(DADOS, nome), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def genes_que_passam(an, x, ids, sym, cjd, ctl, com_fc):
    """Critério do censo por sonda (Welch, BH sobre sondas com Symbol); gene passa se alguma sonda passa."""
    linhas = [i for i, pid in enumerate(ids) if sym.get(pid)]
    d, _, p = an.welch_vetorizado(x[linhas][:, cjd], x[linhas][:, ctl])
    q = np.array(an.estat.bh(list(p)))
    passa = q < LIMIAR_Q
    if com_fc:
        passa &= np.abs(d) >= LIMIAR_FC
    genes, sinais = {}, {}
    for k, i in enumerate(linhas):
        if not passa[k]:
            continue
        g = sym[ids[i]]
        sinais.setdefault(g, set()).add(bool(d[k] > 0))
        if g not in genes or p[k] < genes[g][1]:
            genes[g] = (float(d[k]), float(p[k]))
    # como no censo (CRITERIO_ASSINATURA.md, item 6): sondas que passam em direções opostas excluem o gene
    return {g: v for g, v in genes.items() if len(sinais[g]) == 1}


def compara():
    confere_manifesto()
    an = _censo()
    an.confere_sha()
    meta, gsm, ids, val = an.le_matriz()
    sym, _ = an.le_anotacao()
    info = an.amostras(meta, gsm)

    # ---- o que o ssri-m fez ----
    anot = le_csv("ssri-m_GSE124571_sample_annotation.csv")
    n_scjd_ssri = sum(1 for r in anot if r["group"] == "sCJD")
    replica_como_caso = any(r["sample_id"] == an.REPLICA and r["group"] == "sCJD" for r in anot)
    deg = le_csv("ssri-m_GSE124571_DEG_significant.csv")
    genes_ssri = {r[""]: float(r["logFC"]) for r in deg}
    logfc = np.array(list(genes_ssri.values()))

    # ---- decomposição dos dois erros (mesmo teste e mesmo BH do censo) ----
    doadores = [g for g in gsm if g != an.REPLICA]
    cjd10 = [gsm.index(g) for g in doadores if info[g]["condicao"] == "sCJD"]
    cjd11 = cjd10 + [gsm.index(an.REPLICA)]
    ctl = [gsm.index(g) for g in doadores if info[g]["condicao"] == "controle"]
    xlog = np.log2(val)
    cenarios = {
        "linear_11_sCJD": genes_que_passam(an, val, ids, sym, cjd11, ctl, False),
        "linear_10_sCJD": genes_que_passam(an, val, ids, sym, cjd10, ctl, False),
        "log2_11_sCJD": genes_que_passam(an, xlog, ids, sym, cjd11, ctl, False),
        "log2_10_sCJD": genes_que_passam(an, xlog, ids, sym, cjd10, ctl, False),
    }
    correto = cenarios["log2_10_sCJD"]
    correto_fc = genes_que_passam(an, xlog, ids, sym, cjd10, ctl, True)

    em_comum = [g for g in genes_ssri if g in correto]
    concordam = sum(1 for g in em_comum if np.sign(genes_ssri[g]) == np.sign(correto[g][0]))

    # ---- PRNP: contexto estrutural do códon 129 (AlphaFold, tabelas do ssri-m) ----
    plddt = {int(r["residue_number"]): float(r["plddt"]) for r in le_csv("ssri-m_PRNP_per_residue_plddt.csv")}
    dssp = {int(r["residue_number"]): r for r in le_csv("ssri-m_PRNP_AlphaFold_dssp.csv")}
    nterm = [plddt[i] for i in range(23, 121)]
    globular = [plddt[i] for i in range(121, 231)]

    out = {
        "ssri_m": {
            "commit": "303a2d8",
            "n_sCJD_no_desenho": n_scjd_ssri,
            "replica_tecnica_contada_como_caso": replica_como_caso,
            "n_genes_DEG": len(genes_ssri),
            "logFC_min": float(logfc.min()),
            "logFC_max": float(logfc.max()),
            "fracao_DEG_com_abs_logFC_maior_1": float(np.mean(np.abs(logfc) > 1)),
        },
        "matriz_GEO_valor_max": float(val.max()),
        "genes_q005_por_cenario": {k: len(v) for k, v in cenarios.items()},
        "correto_q005_fc15": len(correto_fc),
        "ssri_m_genes_que_passam_no_correto": len(em_comum),
        "ssri_m_genes_que_nao_passam_no_correto": len(genes_ssri) - len(em_comum),
        "ssri_m_genes_que_passam_correto_com_fc15": sum(1 for g in genes_ssri if g in correto_fc),
        "direcao_concordante": concordam,
        "prnp_codon129": {
            "plddt": plddt[129],
            "dssp": dssp[129]["dssp_code"],
            "estrutura": dssp[129]["ss_simplified"],
            "plddt_medio_23_120": float(np.mean(nterm)),
            "plddt_medio_121_230": float(np.mean(globular)),
        },
    }
    os.makedirs(RES, exist_ok=True)
    with open(os.path.join(RES, "comparacao.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, sort_keys=True)
        f.write("\n")
    return out


if __name__ == "__main__":
    print(json.dumps(compara(), ensure_ascii=False, indent=2, sort_keys=True))
