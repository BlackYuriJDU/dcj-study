"""Peças comuns da simulação de métodos (PLANO.md): região, gerador, sementes, intervalos e execução retomável.

Rótulo de tudo que sai daqui: simulação de métodos. Dados 100% sintéticos; de real, só o LD e os n versionados.
"""
import csv
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"                       # BLAS com 1 thread: mesma soma em qualquer máquina

import numpy as np  # noqa: E402
from scipy.stats import beta as _beta  # noqa: E402

RAIZ = Path(__file__).resolve().parents[3]
AQUI = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(RAIZ / "pipeline/lib"), str(RAIZ / "pipeline/scripts"), str(AQUI / "scripts")]
import coloc_abf as C  # noqa: E402
import susie_rss as S  # noqa: E402
from coloc_susie_stx6 import ler_ld  # noqa: E402

# Fumaça: sementes e pasta próprias, para testar o código sem ver nem gravar resultado do plano.
FUMACA = os.environ.get("SIM_FUMACA")
RESULTADOS = Path(FUMACA) if FUMACA else AQUI / "resultados"
CACHE = RESULTADOS / "_cache" if FUMACA else AQUI / "_cache"
_DESLOCA = 900 if FUMACA else 0

N_GWAS, N_CASOS, N_CONTROLES = 17_679, 4_110, 13_569
N2 = (2_156, 4_000)
P12 = (1e-5, 5e-6, 1e-6)
FAIXAS = (("0", 0.0, 0.01), ("0.2", 0.15, 0.25), ("0.5", 0.45, 0.55), ("0.8", 0.75, 0.85), ("0.95", 0.93, 0.97))
LAMBDAS = (3.0, 4.0, 5.0, 6.0, 8.0)
MAF_MIN = 0.05
P_TROCA = 107 / 295
W1, W2 = C.W_CASO_CONTROLE, C.SD_PRIOR_QUANT ** 2
PROC = os.cpu_count() or 1


class Regiao:
    """LD, frequências e erros-padrão das 388 variantes; candidatas a causal por faixa de r²."""

    def __init__(self):
        ld = ler_ld()
        self.ld, self.chaves = ld, list(ld)
        dos = np.array(list(ld.values()), dtype=float)
        R = np.corrcoef(dos)
        self.R = (R + R.T) / 2
        np.fill_diagonal(self.R, 1.0)
        self.p = len(R)
        w, U = np.linalg.eigh(self.R)
        k = w > 1e-8
        self.L = U[:, k] * np.sqrt(w[k])
        self.f = dos.mean(axis=1) / 2
        h = 2 * self.f * (1 - self.f)
        phi = N_CASOS / N_GWAS
        self.ep1 = 1 / np.sqrt(h * N_GWAS * phi * (1 - phi))
        self.ep2 = {n: 1 / np.sqrt(h * n) for n in N2}
        ok = np.minimum(self.f, 1 - self.f) >= MAF_MIN
        self.comuns = np.flatnonzero(ok)
        self.parceiras = []
        r2 = self.R ** 2
        for _, a, b in FAIXAS:
            B = (r2 >= a) & (r2 < b) & ok[:, None] & ok[None, :]
            np.fill_diagonal(B, False)
            self.parceiras.append({int(i): np.flatnonzero(B[i]) for i in np.flatnonzero(B.any(axis=1))})
        self.primeiras = [np.array(sorted(d)) for d in self.parceiras]

    def z(self, rng, c, lam):
        ruido = self.L @ rng.standard_normal(self.L.shape[1])
        return ruido if lam == 0 else lam * self.R[:, c] + ruido

    def grade(self, rng, hip, faixa, l1, l2):
        """(c1, c2, z1, z2) com λ fixo. hip 0–4; faixa só vale em H3."""
        if hip == 3:
            c1 = int(rng.choice(self.primeiras[faixa]))
            c2 = int(rng.choice(self.parceiras[faixa][c1]))
        else:
            c1 = c2 = int(rng.choice(self.comuns))
        return c1, c2, self.z(rng, c1, l1 if hip in (1, 3, 4) else 0), self.z(rng, c2, l2 if hip in (2, 3, 4) else 0)

    def prior(self, rng, hip, n2):
        """(c1, c2, z1, z2) com causais uniformes nas 388 e β ~ N(0, W): o modelo do coloc.abf."""
        c1 = int(rng.integers(self.p))
        c2 = c1
        if hip == 3:
            c2 = int(rng.integers(self.p - 1))
            c2 += c2 >= c1
        b1, b2 = rng.standard_normal(2) * np.sqrt([W1, W2])
        l1 = b1 / self.ep1[c1] if hip in (1, 3, 4) else 0
        l2 = b2 / self.ep2[n2][c2] if hip in (2, 3, 4) else 0
        return c1, c2, self.z(rng, c1, l1), self.z(rng, c2, l2)

    def tracos(self, z1, z2, n2):
        """[(β, EP)] dos dois traços, como o coloc.abf do repositório recebe."""
        e2 = self.ep2[n2]
        return (list(zip((z1 * self.ep1).tolist(), self.ep1.tolist())), list(zip((z2 * e2).tolist(), e2.tolist())))


def rng_de(bloco, *ids):
    return np.random.default_rng([bloco + _DESLOCA, *map(int, ids)])


def lbf(traco, w, mod=C):
    return [mod.log_abf(b, s, w) for b, s in traco]


def pi_priori(p, p12, p1=1e-4, p2=1e-4):
    """Probabilidade a priori de H0…H4 numa região de p variantes, com os priors por variante do coloc."""
    w = np.array([1.0, p * p1, p * p2, p * (p - 1) * p1 * p2, p * p12])
    return w / w.sum()


def ic(x, n, a=0.05):
    """Intervalo exato de Clopper-Pearson."""
    return (0.0 if x == 0 else float(_beta.ppf(a / 2, x, n - x + 1)),
            1.0 if x == n else float(_beta.ppf(1 - a / 2, x + 1, n - x)))


# ------------------------------------------------------------------ execução retomável
_G = {}


def regiao():
    if "r" not in _G:
        _G["r"] = Regiao()
    return _G["r"]


def _inicio():
    regiao()


def fmt(x):
    if isinstance(x, (float, np.floating)):
        return f"{x:.10g}"
    if isinstance(x, (list, tuple, np.ndarray)):
        return ",".join(fmt(y) for y in x)
    return str(x)


def ler_tsv(p):
    with open(p, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _troca(destino, cab, linhas):
    """Grava num arquivo ao lado e troca de uma vez: queda no meio não apaga o que já existia."""
    tmp = destino.with_suffix(".tmp")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cab)
        w.writerows([r[c] for c in cab] for r in linhas)
    os.replace(tmp, destino)


def pedido(arg, plano):
    """Tamanho pedido na linha de comando. Fora da fumaça só vale o do plano: teste curto não vira resultado."""
    n = int(arg) if arg else plano
    if n != plano and not FUMACA:
        sys.exit(f"o plano fixa {plano}; para testar com {n}, use SIM_FUMACA=<pasta>")
    return n


def executar(nome, campos, chave, tarefas, funcao, proc=PROC):
    """Roda `funcao(tarefa)` → [linhas] em paralelo e acrescenta a resultados/<nome>.tsv.

    Retomável: a tarefa cuja chave já está completa no arquivo não roda de novo. `chave` são as colunas que a
    identificam; tarefa = tupla cujos primeiros elementos são esses valores. Durante a rodada só a última linha de
    cada tarefa leva fim = "."; queda no meio da escrita descarta a tarefa inteira na retomada. No fim o arquivo é
    reescrito em ordem, então o conteúdo não depende da ordem nem do número de processos."""
    destino = RESULTADOS / f"{nome}.tsv"
    destino.parent.mkdir(parents=True, exist_ok=True)
    linhas = []
    if destino.exists():
        velhas = ler_tsv(destino)
        if velhas and set(velhas[0]) - {None} != {*campos, "fim"}:
            sys.exit(f"{destino} tem outras colunas: apague-o antes de rodar de novo")
        linhas = [r for r in velhas if None not in r and None not in r.values() and r["fim"] in (".", "+")]
    feitas = {tuple(r[c] for c in chave) for r in linhas if r["fim"] == "."}
    linhas = [r for r in linhas if tuple(r[c] for c in chave) in feitas]
    cab = [*campos, "fim"]
    falta = [t for t in tarefas if tuple(map(fmt, t[:len(chave)])) not in feitas]
    print(f"{nome}: {len(tarefas)} tarefas, {len(falta)} a fazer, {proc} processos", flush=True)
    t0 = time.time()
    _troca(destino, cab, linhas)               # o que já estava pronto nunca fica só na memória
    with open(destino, "a", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if falta:
            with Pool(proc, initializer=_inicio) as pool:
                for k, novas in enumerate(pool.imap_unordered(funcao, falta), 1):
                    w.writerows([*(fmt(r[c]) for c in campos), "." if r is novas[-1] else "+"] for r in novas)
                    fh.flush()
                    if k % max(1, len(falta) // 20) == 0:
                        print(f"  {k}/{len(falta)} em {time.time() - t0:.0f} s", flush=True)
    ordem = {tuple(map(fmt, t[:len(chave)])): i for i, t in enumerate(tarefas)}
    linhas = [r for r in ler_tsv(destino) if tuple(r[c] for c in chave) in ordem]
    linhas.sort(key=lambda r: ordem[tuple(r[c] for c in chave)])
    _troca(destino, cab, [{**r, "fim": "."} for r in linhas])
    print(f"{nome}: pronto, {len(linhas)} linhas, {time.time() - t0:.0f} s", flush=True)
    return destino


# ------------------------------------------------------------------ SuSiE com o produto matriz-vetor em NumPy
_MATVEC_LIB = S._matvec
_mv = {}


def _matvec_np(M, v):
    if _mv.get("ref") is not M:                # guarda a referência: o id não pode ser reaproveitado
        _mv["ref"], _mv["A"] = M, np.array(M)
    return (_mv["A"] @ np.array(v)).tolist()


def ajustar(z, R, n, rapido=True):
    """run_susie da lib, sem alteração, trocando só `_matvec` por NumPy quando `rapido`."""
    S._matvec = _matvec_np if rapido else _MATVEC_LIB
    try:
        return S.run_susie(z.tolist() if hasattr(z, "tolist") else z, R, n, L=10)
    finally:
        S._matvec = _MATVEC_LIB


def ajustar_com_teto(z, R, n, rapido=True):
    """Os dois primeiros passos do run_susie (100 e 10.000 iterações). Devolve (ajuste, "") ou (None, motivo da falha)."""
    S._matvec = _matvec_np if rapido else _MATVEC_LIB
    try:
        for teto in (100, 10_000):
            f = S.susie_rss(z.tolist(), R, n, L=10, max_iter=teto)
            if f["converged"]:
                return f, ""
        return None, "não convergiu em 10.000 iterações"
    except ValueError as e:
        return None, str(e)[:40]
    finally:
        S._matvec = _MATVEC_LIB
