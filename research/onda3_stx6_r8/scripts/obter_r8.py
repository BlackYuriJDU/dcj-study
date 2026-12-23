"""Baixa dos parquets r8 as janelas do PLANO.md e grava caches no formato dos demais do projeto
(pos_b38, ref, alt, rsid, p, beta, se, maf; efeito = ALT; sem cabeçalho) e dados/proveniencia.tsv.

Precisa de pyarrow e rede; não é usado pelos testes. Uso: python3 -I obter_r8.py [QTD ...]"""
import datetime
import hashlib
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parquet_r8 as P  # noqa: E402

DADOS = Path(__file__).resolve().parents[1] / "dados"
JANELA = ("1", 180_930_000, 181_132_000)
STX6, KIAA1614, SONDA = "ENSG00000135823", "ENSG00000135835", "ILMN_2157951"
MACROMAP = {  # dataset: (condição, n) — metadata r8, commit 7a5b65b
    "QTD001055": ("CIL 24 h", 175), "QTD001061": ("CIL 6 h", 177), "QTD001067": ("repouso 24 h", 193),
    "QTD001073": ("repouso 6 h", 187), "QTD001079": ("IFNβ 24 h", 195), "QTD001085": ("IFNβ 6 h", 187),
    "QTD001091": ("IFNγ 24 h", 195), "QTD001097": ("IFNγ 6 h", 192), "QTD001103": ("IL4 24 h", 194),
    "QTD001109": ("IL4 6 h", 199), "QTD001115": ("LPS+IL10 24 h", 187), "QTD001121": ("LPS+IL10 6 h", 195),
    "QTD001127": ("MBP 24 h", 174), "QTD001133": ("MBP 6 h", 181), "QTD001139": ("Pam3CSK4 24 h", 199),
    "QTD001145": ("Pam3CSK4 6 h", 193), "QTD001151": ("poli I:C 24 h", 193), "QTD001157": ("poli I:C 6 h", 173),
    "QTD001163": ("precursor dia 0", 187), "QTD001169": ("precursor dia 2", 197), "QTD001175": ("R848 24 h", 195),
    "QTD001181": ("R848 6 h", 192), "QTD001187": ("LPS 24 h", 191), "QTD001193": ("LPS 6 h", 188)}
# dataset: (study, estudo, condição, n, traços {nome: id})
CONJ = {q: ("QTS000059", "MacroMap", c, n, {"stx6": STX6}) for q, (c, n) in MACROMAP.items()}
CONJ.update({
    "QTD001030": ("QTS000058", "Nassiri", "repouso", 177, {"stx6": STX6}),
    "QTD001036": ("QTS000058", "Nassiri", "IFNγ 24 h", 139, {"stx6": STX6}),
    "QTD001042": ("QTS000058", "Nassiri", "LPS 24 h", 176, {"stx6": STX6}),
    "QTD000081": ("QTS000010", "Fairfax", "repouso", 420, {"stx6": SONDA}),
    "QTD000082": ("QTS000010", "Fairfax", "IFNγ 24 h", 370, {"stx6": SONDA}),
    "QTD000083": ("QTS000010", "Fairfax", "LPS 2 h", 256, {"stx6": SONDA}),
    "QTD000084": ("QTS000010", "Fairfax", "LPS 24 h", 325, {"stx6": SONDA}),
    "QTD000069": ("QTS000007", "CEDAR", "repouso", 286, {"stx6": SONDA}),
    "QTD000752": ("QTS000042", "Kim-Hellmuth", "repouso", 96, {"stx6": SONDA}),
    "QTD000756": ("QTS000042", "Kim-Hellmuth", "LPS 90 min", 96, {"stx6": SONDA}),
    "QTD000755": ("QTS000042", "Kim-Hellmuth", "LPS 6 h", 96, {"stx6": SONDA}),
    "QTD000021": ("QTS000002", "BLUEPRINT", "repouso", 191, {"stx6": STX6}),
    "QTD000409": ("QTS000024", "Quach", "repouso", 200, {"stx6": STX6}),
    "QTD000504": ("QTS000026", "Schmiedel", "repouso", 91, {"stx6": STX6}),
    "QTD000609": ("QTS000038", "OneK1K", "repouso (CD14)", 560, {"stx6": STX6}),
    "QTD000603": ("QTS000037", "Perez", "repouso", 165, {"stx6": STX6}),
    # Adendo 1 do plano: micróglia de iPSC (metadata r8 de 12/2026)
    "QTD000763": ("QTS000043", "Perez-Alcantara", "micróglia sem estímulo", 208, {"stx6": STX6}),
    "QTD000759": ("QTS000043", "Perez-Alcantara", "micróglia IFNγ", 211, {"stx6": STX6}),
    "QTD000761": ("QTS000043", "Perez-Alcantara", "micróglia LPS", 207, {"stx6": STX6}),
    "QTD000762": ("QTS000043", "Perez-Alcantara", "micróglia sem estímulo, em proliferação", 149, {"stx6": STX6}),
    "QTD000760": ("QTS000043", "Perez-Alcantara", "micróglia LPS, em proliferação", 131, {"stx6": STX6}),
    "QTD000051": ("QTS000005", "BrainSeq", "córtex DLPFC", 479, {"stx6": STX6, "kiaa1614": KIAA1614}),
    "QTD000075": ("QTS000008", "CommonMind", "córtex DLPFC", 586, {"stx6": STX6, "kiaa1614": KIAA1614}),
    "QTD000434": ("QTS000025", "ROSMAP", "córtex DLPFC", 560, {"stx6": STX6, "kiaa1614": KIAA1614}),
    "QTD000176": ("QTS000015", "GTEx v10", "córtex frontal", 268, {"stx6": STX6, "kiaa1614": KIAA1614}),
    "QTD000166": ("QTS000015", "GTEx v10", "cerebelo", 263, {"stx6": STX6, "kiaa1614": KIAA1614}),
})


def baixar(q):
    qts, estudo, cond, n, tracos = CONJ[q]
    linhas, info = P.ler_janela(qts, q, *JANELA)
    out = []
    for nome, alvo in tracos.items():
        sel = sorted((r["position"], r["ref"], r["alt"], str(r["rsid"]).strip(), r["pvalue"], r["beta"], r["se"], r["maf"])
                     for r in linhas if r["molecular_trait_id"] == alvo)
        arq = DADOS / f"r8_{q}_{nome}.tsv"
        txt = "\n".join("\t".join(map(str, s)) for s in sel)
        arq.write_text(txt, encoding="utf-8")
        out.append([q, qts, estudo, cond, str(n), nome, alvo, arq.name, str(len(sel)),
                    hashlib.sha256(txt.encode()).hexdigest(), info["url"], str(info["tamanho"]), info["modificado"],
                    datetime.date.today().isoformat()])
    print(q, estudo, cond, "linhas:", [o[8] for o in out], f"{info['bytes_baixados'] / 1e6:.0f} MB", flush=True)
    return out


def main():
    DADOS.mkdir(exist_ok=True)
    prov = DADOS / "proveniencia.tsv"
    cab = ("dataset\tstudy\testudo\tcondicao\tn_metadata\ttraco\tid_traco\tarquivo\tlinhas\tsha256\turl\tbytes_origem\t"
           "last_modified\tbaixado_em")
    antigas = {}
    if prov.exists():
        for linha in prov.read_text(encoding="utf-8").splitlines()[1:]:
            f = linha.split("\t")
            antigas[(f[0], f[5])] = f
    # sem argumentos, baixa só o que falta (dá para retomar depois de uma falha de rede)
    alvo = sys.argv[1:] or [q for q in CONJ if any((q, t) not in antigas for t in CONJ[q][4])]
    falhas = []
    with ThreadPoolExecutor(8) as ex:
        for fut in as_completed({ex.submit(baixar, q): q for q in alvo}):
            try:
                for r in fut.result():
                    antigas[(r[0], r[5])] = r
            except OSError as e:
                falhas.append(str(e))
                continue
            prov.write_text(cab + "\n" + "\n".join("\t".join(antigas[k]) for k in sorted(antigas)) + "\n", encoding="utf-8")
    if falhas:
        raise SystemExit("[ERRO] faltou baixar (rode de novo):\n" + "\n".join(falhas))


if __name__ == "__main__":
    main()
