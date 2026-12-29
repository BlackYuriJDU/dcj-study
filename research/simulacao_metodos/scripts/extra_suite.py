"""Extra, fora do PLANO.md: a suíte tests/ do repositório pega cada erro plantado?

Copia o repositório para uma pasta temporária por versão, aplica a troca na cópia e roda o pytest nela. Nada muda no
repositório. Ficam de fora tests/test_simulacao_metodos.py, que importa os mutantes, e tests/test_docs_i18n.py, que
conta os testes coletados e por isso reprovaria junto. Uso: python extra_suite.py"""
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import sim_comum as K
import mutantes as M

TROCAS = {"certo": (), "a": ((M.ABF, M.TROCA_A),), "b": ((M.ABF, M.TROCA_B),),
          "c": tuple((M.ABF, t) for t in M.TROCA_C), "d": ((M.SUSIE, M.TROCA_D),), "e": ((M.TIPOS, M.TROCA_E),)}
FORA = shutil.ignore_patterns(".git", ".venv", "node_modules", "_cache", "__pycache__", ".pytest_cache")


def rodar(v, pasta):
    raiz = Path(pasta) / v
    shutil.copytree(K.RAIZ, raiz, ignore=FORA, symlinks=True)
    for arq, (velho, novo) in TROCAS[v]:
        p = raiz / arq.relative_to(K.RAIZ)
        txt = p.read_text(encoding="utf-8")
        if txt.count(velho) != 1:
            raise SystemExit(f"{v}: trecho não aparece exatamente uma vez")
        p.write_text(txt.replace(velho, novo), encoding="utf-8")
    p = subprocess.run([sys.executable, "-m", "pytest", "tests/", "-q", "-p", "no:cacheprovider", "--tb=no", "-rfE",
                        "--ignore=tests/test_simulacao_metodos.py",
                        "--ignore=tests/test_bateria_simulada.py",  # veio depois, por causa deste resultado
                        "--ignore=tests/test_docs_i18n.py"], cwd=raiz, capture_output=True, text=True)
    s = p.stdout
    if p.returncode not in (0, 1) or not re.search(r"\d+ passed.* in ", s):     # 1 = rodou até o fim, com falhas
        raise SystemExit(f"{v}: pytest não terminou (código {p.returncode})\n{s[-500:]}\n{p.stderr[-500:]}")
    conta = {q: int((re.search(rf"(\d+) {q}", s.splitlines()[-1]) or [0, 0])[1]) for q in ("failed", "passed", "error")}
    return v, conta["passed"], conta["failed"] + conta["error"], re.findall(r"^(?:FAILED|ERROR) (\S+)", s, re.M)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as pasta, ThreadPoolExecutor(3) as ex:
        saida = list(ex.map(lambda v: rodar(v, pasta), TROCAS))
    with open(K.RESULTADOS / "extra_suite_atual.tsv", "w", encoding="utf-8") as fh:
        fh.write("versao\tpassam\tfalham\ttestes_que_falham\n")
        for v, ok, ruim, nomes in saida:
            fh.write(f"{v}\t{ok}\t{ruim}\t{','.join(sorted({n.split('::')[0] for n in nomes}))}\n")
            print(v, ok, ruim)
