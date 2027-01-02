#!/usr/bin/env python3
"""Precisao esperada da replicacao do pQTL de GAL3ST1, antes de qualquer dado ser lido.

So usa o n publicado de cada coorte e a frequencia do alelo de efeito no arquivo ja versionado
do AGES. Nada aqui depende de abrir o Fenland ou o deCODE.

    se(n) = 1 / sqrt(2 f (1-f) n)            # efeito em desvios-padrao da proteina, por alelo
    MDE   = (z_{alfa/2} + z_{0,20}) * se     # menor efeito com 80% de poder
    IC/2  = 1,96 * se                        # meia-largura do intervalo de 95%

Uso: python3 -I research/pqtl_replicacao/scripts/poder.py [--saida ARQUIVO]
"""
import argparse
import json
from math import sqrt
from pathlib import Path
from statistics import NormalDist

F = 0.303          # freq. do alelo de efeito de rs2267161 no arquivo do AGES (GCST90090264)
MARGEM = 0.05      # margem de equivalencia pre-registrada, em desvios-padrao
COORTES = [
    ("ages", "AGES-Reykjavik", 5353, False),
    ("fenland", "Fenland", 10708, True),
    ("decode", "deCODE", 35559, True),
    ("meta_primaria", "Fenland + deCODE", 10708 + 35559, True),
]
N = NormalDist()


def se(n, f=F):
    return 1.0 / sqrt(2 * f * (1 - f) * n)


def main(saida):
    k58 = N.inv_cdf(1 - 5e-8 / 2) + N.inv_cdf(0.80)
    k05 = N.inv_cdf(1 - 0.05 / 2) + N.inv_cdf(0.80)
    out = {"freq_alelo": F, "margem_equivalencia_dp": MARGEM,
           "k_5e8": round(k58, 4), "k_005": round(k05, 4), "coortes": {}}
    for chave, nome, n, na_meta in COORTES:
        s = se(n)
        out["coortes"][chave] = {
            "nome": nome, "n": n, "entra_na_meta_primaria": na_meta,
            "erro_padrao_dp": round(s, 5),
            "mde_5e8_dp": round(s * k58, 4),
            "mde_005_dp": round(s * k05, 4),
            "meia_largura_ic95_dp": round(1.96 * s, 4),
            "cabe_na_margem": bool(1.96 * s < MARGEM),
        }
    out["se_ages_no_arquivo"] = 0.0198  # erro-padrao observado em rs2267161, ja publicado
    if saida:
        Path(saida).write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=1, ensure_ascii=False))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--saida")
    main(p.parse_args().saida)
