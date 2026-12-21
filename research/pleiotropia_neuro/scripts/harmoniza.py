#!/usr/bin/env python3
"""Harmoniza os sumários de GWAS secundários contra o GWAS de sCJD (GCST90001389).

Segue o PRE_REGISTRO.md: casamento por rsID, alelos orientados para o alelo de efeito
da sCJD, saída de alelos incompatíveis, palindrômicas com frequência 0,42-0,58 e
frequência menor que 1% (frequência da sCJD). z = sinal(beta) * Phi^-1(1 - p/2).

Uso: python3 -I harmoniza.py <dir_sumarios> <dir_saida> [doença,doença,...]
"""
import csv, gzip, hashlib, json, math, sys
from pathlib import Path
from scipy.stats import norm

COMP = str.maketrans("ACGT", "TGCA")
csv.field_size_limit(10**9)

ARQ = {
    "sCJD": "32949544-GCST90001389-EFO_1000656.h.tsv.gz",
    "AD":   "Kunkle_etal_Stage1_results.txt",
    "PD":   "GCST009324.h.tsv.gz",
    "ALS":  "34873335-GCST90027164-MONDO_0004976.h.tsv.gz",
    "DLB":  "33589841-GCST90001390-EFO_0006792.h.tsv.gz",
    "PSP":  "GCST90565775.h.tsv.gz",
    "MSA":  "GCST90406924.h.tsv.gz",
    "HEIGHT": "Meta-analysis_Wood_et_al+UKBiobank_2018.txt.gz",
}

def abre(p):
    p = str(p)
    if p.endswith(".gz"):
        return gzip.open(p, "rt", newline="")
    return open(p, newline="")

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None

def linhas(nome, caminho):
    """Gera (rsid, efeito, outro, sinal, p, eaf) em formato comum."""
    with abre(caminho) as f:
        sep = " " if nome == "AD" else "\t"
        r = csv.reader(f, delimiter=sep, skipinitialspace=True)
        cab = next(r)
        ix = {c: i for i, c in enumerate(cab)}
        g = lambda row, c: row[ix[c]] if c in ix and ix[c] < len(row) else None
        for row in r:
            if nome == "AD":
                rs, ea, oa, b, p, eaf = g(row,"MarkerName"), g(row,"Effect_allele"), g(row,"Non_Effect_allele"), fnum(g(row,"Beta")), fnum(g(row,"Pvalue")), None
            elif nome == "HEIGHT":
                rs, ea, oa, b, p, eaf = g(row,"SNP"), g(row,"Tested_Allele"), g(row,"Other_Allele"), fnum(g(row,"BETA")), fnum(g(row,"P")), fnum(g(row,"Freq_Tested_Allele_in_HRS"))
            elif "hm_rsid" in ix:
                rs, ea, oa = g(row,"hm_rsid"), g(row,"hm_effect_allele"), g(row,"hm_other_allele")
                b = fnum(g(row,"hm_beta"))
                if b is None:
                    orr = fnum(g(row,"hm_odds_ratio"))
                    b = math.log(orr) if orr and orr > 0 else None
                p, eaf = fnum(g(row,"p_value")), fnum(g(row,"hm_effect_allele_frequency"))
            else:
                rs, ea, oa = g(row,"rsid"), g(row,"effect_allele"), g(row,"other_allele")
                b = fnum(g(row,"beta"))
                if b is None:
                    orr = fnum(g(row,"odds_ratio"))
                    b = math.log(orr) if orr and orr > 0 else None
                p, eaf = fnum(g(row,"p_value")), fnum(g(row,"effect_allele_frequency"))
            if not rs or not rs.startswith("rs") or b is None or p is None or not (0 < p <= 1):
                continue
            if not ea or not oa:
                continue
            ea, oa = ea.upper(), oa.upper()
            if len(ea) != 1 or len(oa) != 1 or ea not in "ACGT" or oa not in "ACGT":
                continue
            yield rs, ea, oa, (1 if b > 0 else -1 if b < 0 else 0), p, eaf

def z_de(sinal, p):
    p = max(p, 1e-300)
    return sinal * norm.isf(p / 2)

def main(dsum, dout, so=None):
    dsum, dout = Path(dsum), Path(dout)
    dout.mkdir(parents=True, exist_ok=True)
    prov = {}
    # referência sCJD com posição GRCh37
    ref = {}
    cont = {"lidas": 0, "maf<1%": 0, "palindromica_ambigua": 0, "rsid_duplicado": 0}
    with abre(dsum / ARQ["sCJD"]) as f:
        r = csv.DictReader(f, delimiter="\t")
        for d in r:
            cont["lidas"] += 1
            rs = d["hm_rsid"]; ea = (d["hm_effect_allele"] or "").upper(); oa = (d["hm_other_allele"] or "").upper()
            b, p, eaf = fnum(d["hm_beta"]), fnum(d["p_value"]), fnum(d["hm_effect_allele_frequency"])
            if not rs or not rs.startswith("rs") or len(ea) != 1 or len(oa) != 1 or b is None or p is None or eaf is None:
                continue
            maf = min(eaf, 1 - eaf)
            if maf < 0.01:
                cont["maf<1%"] += 1; continue
            if {ea, oa} in ({"A","T"}, {"C","G"}) and 0.42 <= eaf <= 0.58:
                cont["palindromica_ambigua"] += 1; continue
            if rs in ref:
                cont["rsid_duplicado"] += 1; ref[rs] = None; continue
            ref[rs] = (d["chromosome"], int(d["base_pair_location"]), ea, oa, z_de(1 if b > 0 else -1 if b < 0 else 0, p), p, eaf)
    ref = {k: v for k, v in ref.items() if v}
    prov["sCJD"] = {"arquivo": ARQ["sCJD"], "sha256": sha256(dsum / ARQ["sCJD"]), "contagens": cont, "mantidas": len(ref)}
    print("sCJD", prov["sCJD"]["contagens"], len(ref), flush=True)

    for nome, arq in ARQ.items():
        if nome == "sCJD" or (so and nome not in so):
            continue
        c = {"lidas_validas": 0, "fora_da_sCJD": 0, "alelos_incompativeis": 0, "invertidas": 0, "fita_trocada": 0, "duplicadas": 0, "casadas": 0}
        vistos = {}
        for rs, ea, oa, s, p, eaf in linhas(nome, dsum / arq):
            c["lidas_validas"] += 1
            v = ref.get(rs)
            if v is None:
                c["fora_da_sCJD"] += 1; continue
            _, _, rea, roa, _, _, _ = v
            pal = {rea, roa} in ({"A","T"}, {"C","G"})
            if (ea, oa) == (rea, roa):
                sg = s
            elif (ea, oa) == (roa, rea):
                sg = -s; c["invertidas"] += 1
            elif not pal and (ea.translate(COMP), oa.translate(COMP)) == (rea, roa):
                sg = s; c["fita_trocada"] += 1
            elif not pal and (ea.translate(COMP), oa.translate(COMP)) == (roa, rea):
                sg = -s; c["fita_trocada"] += 1; c["invertidas"] += 1
            else:
                c["alelos_incompativeis"] += 1; continue
            if rs in vistos:
                c["duplicadas"] += 1; vistos[rs] = None; continue
            vistos[rs] = (z_de(sg, p), p)
        saida = dout / f"harm_sCJD_{nome}.tsv.gz"
        n = 0
        with gzip.open(saida, "wt") as g:
            g.write("rsid\tchr\tpos37\tea\toa\teaf_scjd\tz_scjd\tp_scjd\tz_sec\tp_sec\n")
            for rs, w in vistos.items():
                if not w:
                    continue
                ch, pos, rea, roa, zs, ps, eaf = ref[rs]
                g.write(f"{rs}\t{ch}\t{pos}\t{rea}\t{roa}\t{eaf:.4g}\t{zs:.5g}\t{ps:.4g}\t{w[0]:.5g}\t{w[1]:.4g}\n")
                n += 1
        c["casadas"] = n
        prov[nome] = {"arquivo": arq, "sha256": sha256(dsum / arq), "contagens": c}
        print(nome, c, flush=True)
    (dout / "proveniencia.json").write_text(json.dumps(prov, indent=1, ensure_ascii=False))

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3].split(",") if len(sys.argv) > 3 else None)
