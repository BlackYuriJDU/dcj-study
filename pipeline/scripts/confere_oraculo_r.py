#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
confere_oraculo_r.py — compara uma execução real do `coloc.abf` (R) com a
implementação do projeto, em modo estrito (issue #12).

Usado pelo workflow `.github/workflows/oraculo-r.yml` logo depois de
`Rscript pipeline/scripts/coloc_crosscheck_R.R`. Falha (código 1) se:
  - a saída do R não trouxer `input_md5=` no cabeçalho ou as colunas ref/alt;
  - o MD5 registrado não for o da entrada atual, ou um alelo divergir;
  - alguma variante da entrada faltar na saída do R;
  - a diferença máxima de SNP.PP.H4, variante a variante, passar de TOL;
  - PP.H3 ou PP.H4 do resumo do R (6 casas no cabeçalho) diferir do projeto
    em mais de 1e-6 (issue #13: com PP.H4 ≈ 0, o SNP.PP.H4 sozinho não
    confere a conclusão).

Uso (na raiz do repositório):
    python pipeline/scripts/confere_oraculo_r.py [saida_r] [entrada]
"""
import csv
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / "pipeline" / "lib"))
sys.path.insert(0, str(BASE / "pipeline" / "scripts"))
import coloc_abf as C  # noqa: E402
from crosscheck_coloc_R import ler_entrada, ler_saida_r  # noqa: E402

ENTRADA = BASE / "pipeline" / "data" / "stx6_crosscheck_input.tsv"
SAIDA_R = BASE / "pipeline" / "data" / "stx6_crosscheck_colocR_output.tsv"
TOL = 1e-12


def conferir(saida_r=SAIDA_R, entrada=ENTRADA, tol=TOL):
    """Devolve (diferença máxima, PP.H4 do projeto); levanta SystemExit se
    qualquer conferência falhar."""
    texto = Path(saida_r).read_text(encoding="utf-8")
    cabecalho = " ".join(l for l in texto.splitlines() if l.startswith("#"))
    if "input_md5=" not in cabecalho:
        raise SystemExit(f"[ERRO] {saida_r}: sem input_md5 no cabeçalho; não "
                         "dá para provar que a saída é desta entrada.")
    corpo = [l for l in texto.splitlines() if not l.startswith("#")]
    colunas = next(csv.reader(corpo[:1], delimiter="\t"), [])
    if not {"ref", "alt"} <= set(colunas):
        raise SystemExit(f"[ERRO] {saida_r}: sem colunas ref/alt.")
    r = ler_saida_r(saida_r, entrada=entrada)      # MD5, alelos, repetidas
    pos, tg, te = ler_entrada(entrada)
    faltam = [p for p in pos if p not in r]
    if faltam:
        raise SystemExit(f"[ERRO] {len(faltam)} variante(s) da entrada sem "
                         f"saída do R (ex.: {faltam[0]}).")
    res = C.coloc(tg, te, "cc", "quant", sdY2=1.0)
    dif = max(abs(a - r[p]) for a, p in zip(res["snp_pp_h4"], pos))
    if not dif <= tol:
        raise SystemExit(f"[ERRO] diferença máxima por variante {dif:.3e} > "
                         f"{tol:g} entre o projeto e o coloc.abf do R.")
    import re
    for h in (3, 4):
        m = re.search(rf"PP\.H{h}=([0-9.eE+-]+)", cabecalho)
        if m is None:
            raise SystemExit(f"[ERRO] {saida_r}: sem PP.H{h} no cabeçalho.")
        if abs(float(m.group(1)) - res["pp"][h]) > 1e-6:
            raise SystemExit(f"[ERRO] PP.H{h}: R {m.group(1)} × projeto "
                             f"{res['pp'][h]:.6f}.")
    return dif, res["pp"][4]


def main() -> None:
    args = sys.argv[1:]
    saida = Path(args[0]) if args else SAIDA_R
    entrada = Path(args[1]) if len(args) > 1 else ENTRADA
    dif, h4 = conferir(saida, entrada)
    print(f"[ok] coloc.abf (R) × projeto: diferença máxima {dif:.2e} "
          f"(tolerância {TOL:g}); PP.H4 do projeto {h4:.6f}")


if __name__ == "__main__":
    main()
