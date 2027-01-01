"""Todo número decimal da prosa do plano, conferido contra o código e o artefato.

Os guardas do `tests/test_liquor_stx6.py` protegem os números que eu *sabia* que
existiam. Este script pergunta o contrário: **quais números estão publicados sem
que nada olhe para eles.** Foi essa pergunta que achou o erro 51 — "subestima o
MDE em mais de 0,02 DP", quando a diferença é 0,0191 — depois de onze rodadas de
revisão não o acharem.

O que ele NÃO faz: dizer que um número está certo. Ele diz que existe, ou não
existe, uma origem calculável para o valor publicado. Um número com origem pode
estar no lugar errado do texto, e é para isso que servem os guardas de associação.

Uso:
    .venv/bin/python -I research/liquor_stx6/scripts/numeros_sem_origem.py [saida.json]
"""

import json
import re
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
BRACO = AQUI.parent
sys.path.insert(0, str(AQUI))
import poder as PD  # noqa: E402

N1, N2 = 126, 42
GL = PD._gl(N1, N2)

# Números que não são calculáveis por construção, com o motivo de cada um.
# Declarar a isenção é o ponto: uma lista vazia aqui esconderia o problema.
ISENTOS = {
    "0,05": "nível de significância declarado, não um resultado",
    "0,01": "rótulo de P nos exemplos de conversão",
    "0,001": "rótulo de P nos exemplos de conversão",
    "1,1": "mediana publicada por Mammana 2025 (atraso início→punção no MM(V)1)",
    "8,0": "mediana publicada por Mammana 2025 (atraso início→punção no MV2K)",
    "4,2": "versão do OlinkAnalyze usada pelos autores",
    "0,80": "poder-alvo declarado",
    "0,20": "valor ilustrativo de R2g, escolhido e declarado",
    "0,10": "valor ilustrativo de R2g, escolhido e declarado",
}


def origens():
    """Tudo que o código deste braço sabe calcular, achatado em um conjunto."""
    vals = set()

    def achata(o):
        if isinstance(o, dict):
            for v in o.values():
                achata(v)
        elif isinstance(o, list):
            for v in o:
                achata(v)
        elif isinstance(o, (int, float)) and not isinstance(o, bool):
            vals.add(float(o))

    for nome in ("poder.json", "estrutura.json"):
        caminho = BRACO / "resultados" / nome
        if caminho.exists():
            achata(json.loads(caminho.read_text(encoding="utf-8")))

    f0 = PD.fator(N1, N2)
    tc = PD._t_critico(PD.ALFA_PRIMARIO, 1, GL)
    lim = PD.limiar_tost(PD.ALFA_PRIMARIO, 1, GL)
    vals |= {f0, tc, lim, 0.445 / f0, 0.445 / f0 - tc}
    for t in (1.5, 2.0, 3.0, 10.0, -10.0):
        vals |= {(t - tc) * f0, (t + tc) * f0, t + tc, t - tc}
    for lados in (1, 2):
        vals |= {PD.mde(N1, N2, PD.ALFA_PRIMARIO, lados, r2g=r) for r in PD.R2G_ILUSTRATIVOS}
        vals |= {PD.mde(N1, N2, PD.ALFA_PRIMARIO / PD.ENSAIOS, lados)}
        vals |= {PD.mde(84, 42, PD.ALFA_PRIMARIO / PD.ENSAIOS, lados), PD.mde(84, 42, PD.ALFA_PRIMARIO, lados)}
    vals |= {PD.d_de_p(p, N1, N2) for p in (0.05, 0.01, 0.001, 1e-5)}
    vals |= {PD.poder_para(N1, N2, d, PD.ALFA_PRIMARIO, 1, r2g=r)
             for d in (0.2, 0.3, 0.4, 0.445, 0.5, 0.6) for r in PD.R2G_ILUSTRATIVOS}
    vals |= {PD.inflacao(r) for r in PD.R2G_ILUSTRATIVOS}

    # A aproximação normal, que o §6 cita para mostrar por que NÃO é usada.
    from scipy import stats
    for lados in (1, 2):
        for alfa in (PD.ALFA_PRIMARIO, PD.ALFA_PRIMARIO / PD.ENSAIOS):
            z = stats.norm.isf(alfa / lados) + stats.norm.isf(1 - PD.PODER_ALVO)
            vals.add(float(z) * f0)

    # Um número do outro braço é citação, e a origem dele é o artefato dele.
    resumo = BRACO.parent / "proteina_gal3st1" / "resultados" / "resumo.json"
    if resumo.exists():
        achata(json.loads(resumo.read_text(encoding="utf-8")))

    # O texto mostra percentuais, e as duas formas contam como origem. Nada é arredondado
    # aqui: quem arredonda é `varrer`, na precisão em que cada número foi escrito.
    return {abs(v) for v in vals} | {abs(v) * 100 for v in vals}


def tem_origem(numero, conhecidos):
    """O número escrito é algum valor conhecido, formatado nas MESMAS casas decimais?

    A versão anterior aceitava qualquer valor a menos de 5e-4, e com isso uma origem de
    três casas (0,445) validava um número de quatro (0,4454). `numero` vem sem sinal.
    """
    casas = len(numero.split(",")[1])
    return any(f"{abs(c):.{casas}f}".replace(".", ",") == numero for c in conhecidos)


def varrer(texto, conhecidos):
    achados, sem_origem = {}, []
    # O sinal entra na captura: "−0,027" é um número publicado como qualquer outro, e
    # a primeira versão deste varredor o pulava pelo lookbehind — o mesmo tipo de buraco
    # que o erro 41 abriu nos guardas.
    for m in re.finditer(r"(?<![\d,.])([+\-−]?)(\d+,\d+)(?![\d])", texto):
        achados.setdefault(m.group(1) + m.group(2),
                           texto[max(0, m.start() - 80):m.end() + 30])
    for num, ctx in sorted(achados.items()):
        nu = num.lstrip("+-\u2212")
        if nu in ISENTOS:
            continue
        if tem_origem(nu, conhecidos):
            continue
        sem_origem.append({"numero": num, "contexto": " ".join(ctx.split())})
    return achados, sem_origem


def main(destino=None):
    texto = (BRACO / "PRE_REGISTRO.md").read_text(encoding="utf-8")
    achados, sem_origem = varrer(texto, origens())
    saida = {
        "o_que_e": ("todo número decimal da prosa do PRE_REGISTRO conferido contra o que o código "
                    "deste braço calcula; não diz que o número está certo, diz que tem origem"),
        "decimais_no_plano": len(achados),
        "isentos_declarados": ISENTOS,
        "sem_origem": sem_origem,
    }
    if destino:
        Path(destino).write_text(json.dumps(saida, ensure_ascii=False, indent=2) + "\n",
                                 encoding="utf-8")
    print(f"{len(achados)} decimais; {len(ISENTOS)} isentos declarados; "
          f"{len(sem_origem)} sem origem")
    for item in sem_origem:
        print(f"  {item['numero']:>10}  …{item['contexto'][:90]}…")
    return saida


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
