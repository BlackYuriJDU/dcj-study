#!/usr/bin/env python3
"""Poder, efeito mínimo detectável e margem de equivalência da Camada A.

Não lê dado nenhum do estudo: só os tamanhos de grupo publicados. Serve para que
o `PRE_REGISTRO.md` só contenha número impresso por código, antes de o dado ser lido.

A primeira versão deste arquivo errava duas coisas, achadas por revisão antes do
merge e registradas em `CORRECOES.md`:

1. **O erro-padrão estava no modelo errado.** Num modelo com covariáveis, o
   erro-padrão do coeficiente de grupo não é `s * sqrt(1/n1 + 1/n2)` — esse é o
   do contraste sem ajuste. O certo é `s * sqrt([(X'X)^-1]_gg)`, que vale

       s * sqrt((1/n1 + 1/n2) / (1 - R2g)),

   onde `R2g` é o R² de regredir o indicador de grupo sobre idade e sexo. Se
   casos e controles diferem em idade ou sexo, `R2g > 0` e o erro-padrão é
   maior. O artigo não publica `R2g`, então o fator de inflação
   `1/sqrt(1 - R2g) >= 1` é **desconhecido**, e todo efeito em desvios-padrão
   derivado do P publicado é uma **cota inferior** de `|d|`, não uma igualdade.

2. **Os quantis eram da normal.** Agora são da **t** com os graus de liberdade
   do modelo, e o poder vem da **t não central**, que é a distribuição certa.

O que sobrevive intacto, e é o ponto que salva o braço: **o veredito de
equivalência não depende do fator desconhecido.** O efeito estimado em DP e a
margem declarada carregam os dois o mesmo fator, ele cancela, e o TOST fica
valendo só por graus de liberdade, alfa e poder (`limiar_tost`). O que o fator
afeta é a comparação do `d` daqui com um `d` de outra plataforma — ou seja, a
ponte de escala da Subida 1, que por isso tem de carregar a cota.

Uso: .venv/bin/python -I research/liquor_stx6/scripts/poder.py [saida.json]
Grava `../resultados/poder.json` (ou o caminho dado) e imprime o resumo.
"""

import json
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import integrate, optimize, stats

AQUI = Path(__file__).resolve().parent
SAIDA = AQUI.parent / "resultados" / "poder.json"

# Bentivenga 2026 (doi:10.1186/s40478-025-02168-9): 42 por subtipo e 42 controles.
GRUPOS = {"MM(V)1": 42, "VV2": 42, "MV2K": 42, "CTRL": 42}
CASOS = GRUPOS["MM(V)1"] + GRUPOS["VV2"] + GRUPOS["MV2K"]
ENSAIOS = 797          # linhas do painel; é este o universo de testes do Bonferroni
PROTEINAS_DISTINTAS = 796   # 797 menos a NPPB, que tem dois ensaios
PODER_ALVO = 0.80
ALFA_PRIMARIO = 0.05          # unilateral: a direção é prevista antes
COVARIAVEIS = 3               # grupo, idade, sexo (mais o intercepto)
# R2g plausíveis para mostrar a ordem de grandeza da inflação. Não são estimativas:
# o artigo não publica o R2 de grupo sobre idade e sexo.
R2G_ILUSTRATIVOS = (0.0, 0.05, 0.10, 0.20)


def _gl(n1, n2):
    """Graus de liberdade do resíduo: n - 1 - (grupo, idade, sexo)."""
    return n1 + n2 - 1 - COVARIAVEIS


def fator_sem_ajuste(n1, n2):
    """Fator SE/s do contraste SEM ajuste. O ajustado é este vezes inflacao(R2g)."""
    return (1 / n1 + 1 / n2) ** 0.5


def inflacao(r2g):
    """Quanto a colinearidade de grupo com idade e sexo aumenta o erro-padrão."""
    if not 0 <= r2g < 1:
        raise ValueError("R2g tem de estar em [0, 1)")
    return (1 - r2g) ** -0.5


def fator(n1, n2, r2g=0.0):
    """Fator SE/s do coeficiente de grupo no modelo ajustado."""
    return fator_sem_ajuste(n1, n2) * inflacao(r2g)


def _t_critico(alfa, lados, gl):
    return float(stats.t.isf(alfa / lados, gl))


def _cauda_nct(tc, gl, ncp):
    """P(T > tc) para T t não central, pela representação T = (Z + ncp)/sqrt(V/gl).

    Condicionando em V: P = E_V[Phi(ncp - tc*sqrt(V/gl))], integrado na densidade
    de qui-quadrado. Vale onde `scipy.stats.nct` devolve NaN — e devolve: a cauda
    inferior do nct com não-centralidade alta, que é justamente o termo bilateral
    do caso Bonferroni, sai NaN. Onde o nct é finito os dois batem em 10 casas, e
    é assim que o teste confere esta rota.
    """
    lo, hi = stats.chi2.ppf(1e-13, gl), stats.chi2.isf(1e-13, gl)

    def dentro(v):
        return stats.norm.cdf(ncp - tc * (v / gl) ** 0.5) * stats.chi2.pdf(v, gl)

    return float(integrate.quad(dentro, lo, hi, limit=400)[0])


def _poder_do_ncp(ncp, alfa, lados, gl):
    """Poder de um t não central com este parâmetro de não-centralidade."""
    tc = _t_critico(alfa, lados, gl)
    p = _cauda_nct(tc, gl, ncp)
    if lados == 2:
        # P(T < -tc) é a mesma integral com o sinal da não-centralidade trocado.
        p += _cauda_nct(tc, gl, -ncp)
    return p


@lru_cache(maxsize=None)      # função pura e cara: a raiz de uma integral
def limiar_tost(alfa, lados, gl, poder=PODER_ALVO):
    """Não-centralidade que dá o poder pedido: número puro, sem escala.

    É esta a quantidade que torna o TOST imune ao fator desconhecido. O limite
    superior do IC de `d` é `(t_obs + t_crit) * fator`, a margem declarada é
    `limiar_tost * fator`, e o veredito compara os dois nas DUAS caudas: o fator
    cancela em ambas, e equivalência passa a ser `abs(t_obs) + t_crit < limiar_tost`,
    que só depende de graus de liberdade, alfa e poder. Sem o valor absoluto, efeito
    grande na direção oposta passaria como equivalência.
    """
    def falta(ncp):
        return _poder_do_ncp(ncp, alfa, lados, gl) - poder
    return float(optimize.brentq(falta, 1e-9, 50.0, xtol=1e-12))


def mde(n1, n2, alfa, lados, poder=PODER_ALVO, r2g=0.0):
    """Menor diferença em desvios-padrão detectável com o poder pedido.

    Com `r2g = 0` é a **cota inferior** do MDE: o desenho real, se grupo estiver
    associado a idade ou sexo, detecta menos do que isto.
    """
    return limiar_tost(alfa, lados, _gl(n1, n2), poder) * fator(n1, n2, r2g)


def poder_para(n1, n2, d, alfa, lados, r2g=0.0):
    """Poder de ver uma diferença de d desvios-padrão. Com r2g = 0, é o teto."""
    return _poder_do_ncp(d / fator(n1, n2, r2g), alfa, lados, _gl(n1, n2))


def d_de_p(p_bilateral, n1, n2, r2g=0.0):
    """Cota inferior de |d| a partir do P publicado, com igualdade só se R2g = 0.

    A tabela suplementar 3 publica beta e P, não o erro-padrão. De
    `t_obs = beta / SE` e `SE = s * fator(n1, n2, R2g)` sai

        |d| = |beta| / s = t_obs * fator(n1, n2, R2g),

    com `t_obs = t^-1(1 - P/2)` nos graus de liberdade do modelo e o sinal vindo
    do beta. Como `R2g` não é publicado e `inflacao(R2g) >= 1`, o valor com
    `r2g = 0` é o menor `|d|` compatível com o P publicado.
    """
    t_obs = float(stats.t.isf(p_bilateral / 2, _gl(n1, n2)))
    return t_obs * fator(n1, n2, r2g)


def margem_de_equivalencia(n1, n2, r2g=0.0):
    """Delta declarado: o MDE do desenho, expresso em desvios-padrão.

    Atenção à unidade, que é onde mora o erro fácil. A margem que cancela no
    TOST é `limiar_tost * fator(r2g)`, e esse produto CRESCE com `r2g`: vale
    0,445 DP em `r2g = 0` e 0,497 DP em `r2g = 0,20`. Então passar no teste
    invariante demonstra que o efeito é menor que o que o desenho detecta a 80%
    de poder — um número >= 0,445 DP —, e não que é menor que 0,445 DP.

    Equivalência contra uma margem fixa em DP não é executável com o que o artigo
    publica, porque exigiria `fator(r2g)`. Como `fator(r2g) >= fator(0)`, só uma
    direção é afirmável em DP, e em AMBAS as caudas: se
    `(t_obs + t_crit) * fator(0) >= 0,445` OU `(t_obs - t_crit) * fator(0) <= -0,445`,
    então equivalência a 0,445 DP está excluída para qualquer `r2g`. O inverso não vale.
    Só a cauda alta deixaria `t_obs = -10` — IC90 de [-2,08; -1,49] DP, fora da margem
    por qualquer `r2g` — como "não excluída".
    `equivalencia_a_margem_fixa` implementa exatamente essa assimetria.
    """
    return mde(n1, n2, ALFA_PRIMARIO, 1, r2g=r2g)


def equivalencia_invariante(t_obs, n1, n2, alfa=ALFA_PRIMARIO, poder=PODER_ALVO):
    """A regra executável: `|t_obs| + t_crit < limiar`. Não precisa de `r2g`.

    O valor absoluto é o TOST inteiro, e não um detalhe. Equivalência exige que o
    IC90 caiba dentro de (-margem, +margem), o que são DUAS condições:

        superior:  (t_obs + t_crit) * fator <  limiar * fator
        inferior:  (t_obs - t_crit) * fator > -limiar * fator

    O fator cancela nas duas, e juntas viram `|t_obs| + t_crit < limiar`. Só a
    primeira, que é como esta regra foi congelada na 3ª redação, aceita efeito
    grande na direção OPOSTA: com `t_obs = -10` dá `-8,35 < 2,50` e declararia
    equivalência para um IC90 de [-2,08; -1,49] DP, inteiramente fora da margem.
    Como a hipótese primária é direcional (mais sintaxina-6 em doentes), a queda é
    justamente o desfecho contrário interessante, e o erro o apagaria.
    """
    gl = _gl(n1, n2)
    tc = _t_critico(alfa, 1, gl)
    return bool(abs(t_obs) + tc < limiar_tost(alfa, 1, gl, poder))


def veredito(t_obs, n1, n2, alfa=ALFA_PRIMARIO, poder=PODER_ALVO,
             percentil=None, controle_positivo=None):
    """Os quatro estados possíveis. Três não bastam, por causa da direção.

    A hipótese primária é direcional, então um efeito grande no sentido contrário
    não é "efeito detectado" (o p unilateral na direção prevista não passa) nem
    "limite estreito" (o TOST não passa). Com três estados ele cairia em
    "indeterminado", que o subdeclara. Por isso existe o quarto.

    `percentil` e `controle_positivo` são as outras duas condições que o §10 exige
    para o estado positivo. Sem `percentil` a função devolve "indeterminado" no lugar
    dele; sem `controle_positivo` verdadeiro ou falso ela levanta, porque o §8 manda
    conferir o controle antes de ler qualquer outra coisa.
    """
    # §8 manda o braço PARAR se o controle positivo falhar, e diz que nada mais é
    # interpretado. O portão estava só dentro do ramo positivo: com o controle reprovado
    # e t_obs = 0 a função devolvia "limite estreito", que o §7 autoriza ler como "o
    # efeito é menor que o detectável", e com t_obs = -2 devolvia "efeito na direcao
    # contraria" — leituras que a parada proíbe. Agora a parada precede a tabela inteira,
    # com estado próprio: "indeterminado" seria uma leitura do dado, e o ponto é que
    # leitura nenhuma acontece.
    # Erro 106: `is False` deixava passar `np.False_`, que é o que `(beta > 0).all()` devolve, e a
    # função lia o desfecho com o controle reprovado. Sem conferir o controle, também não se lê.
    if not isinstance(controle_positivo, (bool, np.bool_)):
        raise TypeError(f"confira o controle positivo antes de ler o desfecho: {controle_positivo!r}")
    if not controle_positivo:
        return "parado pelo controle positivo"
    gl = _gl(n1, n2)
    tc = _t_critico(alfa, 1, gl)
    lim = limiar_tost(alfa, 1, gl, poder)
    if t_obs > tc:
        # §10 exige TRÊS condições para este estado, não só significância:
        # p unilateral < 0,05 E percentil >= 90 entre as 797 E controle positivo
        # passou. O controle já foi conferido acima; sem o percentil o estado não pode
        # ser devolvido — senão o código prometeria mais que o plano congelado.
        if percentil is not None and percentil >= 90:
            return "efeito na direcao prevista"
        return "indeterminado"
    if abs(t_obs) + tc < lim:
        return "limite estreito"
    if -t_obs > tc:
        return "efeito na direcao contraria"
    return "indeterminado"


def equivalencia_a_margem_fixa(t_obs, n1, n2, margem_dp, alfa=ALFA_PRIMARIO):
    """Veredito em DP com `r2g` desconhecido. Três estados, nunca dois.

    Devolve "excluida" quando nem no melhor caso (`r2g = 0`) o IC cabe na margem:
    aí a conclusão vale para qualquer `r2g`. Excluída é a equivalência, não o zero nem o
    efeito: o IC90 pode cruzar a margem, e até cobrir o zero (§5 do plano). Devolve "indeterminada" quando cabe
    em `r2g = 0` mas deixaria de caber para algum `r2g` plausível — que é o caso
    geral, e o motivo de este braço não prometer um limite fixo em DP.
    """
    gl = _gl(n1, n2)
    tc = _t_critico(alfa, 1, gl)
    f0 = fator(n1, n2, 0.0)
    # As DUAS caudas, de novo. A 1ª versão desta função tinha só a superior, e foi
    # escrita no mesmo commit que corrigiu a cauda única em `equivalencia_invariante`:
    # com t_obs = -10 devolvia "indeterminada" para um IC90 de [-2,08; -1,49] DP,
    # que está fora da margem por qualquer R2g. O erro é "cota" ser uma distância
    # com sinal, e não um módulo.
    superior = (t_obs + tc) * f0
    inferior = (t_obs - tc) * f0
    fora = superior >= margem_dp or inferior <= -margem_dp
    return "excluida" if fora else "indeterminada"


def comparacoes():
    linhas = []
    for nome, n1, n2 in (
        ("sCJD vs CTRL (primário)", CASOS, GRUPOS["CTRL"]),
        ("MM(V)1 vs CTRL", GRUPOS["MM(V)1"], GRUPOS["CTRL"]),
        ("VV2 vs CTRL", GRUPOS["VV2"], GRUPOS["CTRL"]),
        ("MV2K vs CTRL", GRUPOS["MV2K"], GRUPOS["CTRL"]),
        ("VV2 vs MM(V)1", GRUPOS["VV2"], GRUPOS["MM(V)1"]),
        ("MV2K vs MM(V)1", GRUPOS["MV2K"], GRUPOS["MM(V)1"]),
        ("MV2K vs VV2", GRUPOS["MV2K"], GRUPOS["VV2"]),
    ):
        gl = _gl(n1, n2)
        linhas.append({
            "comparacao": nome, "n1": n1, "n2": n2, "graus_de_liberdade": gl,
            "fator_se_sobre_s_sem_ajuste": round(fator_sem_ajuste(n1, n2), 6),
            "limiar_tost_unilateral_0_05": round(limiar_tost(ALFA_PRIMARIO, 1, gl), 4),
            "mde_unilateral_0_05": round(mde(n1, n2, ALFA_PRIMARIO, 1), 3),
            "mde_bilateral_0_05": round(mde(n1, n2, 0.05, 2), 3),
            # Os dois lados, rotulados. §4 declara o primário UNILATERAL, então o
            # Bonferroni comparável é o unilateral; o bilateral fica porque uma
            # varredura das 797 convencionalmente o usaria. Uma coluna só,
            # chamada "Bonferroni 797", trocava de lado sem dizer.
            "mde_bonferroni_797_unilateral": round(mde(n1, n2, 0.05 / ENSAIOS, 1), 3),
            "mde_bonferroni_797_bilateral": round(mde(n1, n2, 0.05 / ENSAIOS, 2), 3),
            "margem_de_equivalencia": round(margem_de_equivalencia(n1, n2), 3),
        })
    return linhas


def _poder_br(d, r2g):
    """Poder do primário com vírgula decimal, para as frases que vão no JSON."""
    p = poder_para(CASOS, GRUPOS["CTRL"], d, ALFA_PRIMARIO, 1, r2g=r2g)
    return f"{p:.3f}".replace(".", ",")


def main(destino=None):
    primario = (CASOS, GRUPOS["CTRL"])
    gl_primario = _gl(*primario)
    saida = {
        "grupos": GRUPOS, "casos": CASOS,
        "ensaios_no_painel": ENSAIOS,
        "proteinas_distintas_no_painel": PROTEINAS_DISTINTAS,
        "comparacoes_na_tabela": 7, "poder_alvo": PODER_ALVO,
        "alfa_primario_unilateral": ALFA_PRIMARIO,
        "covariaveis_do_modelo": ["grupo diagnóstico", "idade", "sexo"],
        "distribuicao": "t e t não central com os graus de liberdade do modelo",
        "linhas": comparacoes(),
        "poder_no_primario_se_o_efeito_for": {
            str(d): round(poder_para(*primario, d, ALFA_PRIMARIO, 1), 3)
            for d in (0.2, 0.3, 0.4, 0.5, 0.6)
        },
        "fator_de_inflacao_desconhecido": {
            "o_que_e": ("1/sqrt(1 - R2g), com R2g o R² de regredir o indicador de grupo "
                        "sobre idade e sexo; mede o quanto a covariável aumenta o erro-padrão"),
            "publicado": False,
            "efeito": ("multiplica MDE, margem e qualquer |d| derivado do P; por isso os "
                       "valores aqui, calculados com R2g = 0, são cota inferior de |d| e do MDE"),
            "atencao_o_poder_vai_na_direcao_oposta": (
                "a tabela de poder em um efeito VERDADEIRO fixo é cota SUPERIOR, não valor "
                "exato: a não-centralidade é d/(fator(0)*inflacao(R2g)) e CAI com R2g. Com "
                f"R2g = 0,20 o poder em 0,3 DP cai de {_poder_br(0.3, 0.0)} para "
                f"{_poder_br(0.3, 0.20)} e em 0,4 DP de {_poder_br(0.4, 0.0)} "
                f"para {_poder_br(0.4, 0.20)}, e o desenho deixa de ver 0,445 DP a 80% "
                f"({_poder_br(0.445, 0.20)}). Estender a "
                "frase 'cota inferior' a esta tabela conclui o OPOSTO do verdadeiro."
            ),
            "poder_sob_esses_r2g": {
                str(d): {
                    str(r): round(poder_para(*primario, d, ALFA_PRIMARIO, 1, r2g=r), 3)
                    for r in R2G_ILUSTRATIVOS
                }
                for d in (0.2, 0.3, 0.4, 0.445, 0.5)
            },
            "ilustracao": {str(r): round(inflacao(r), 3) for r in R2G_ILUSTRATIVOS},
            "mde_primario_sob_esses_r2g": {
                str(r): round(mde(*primario, ALFA_PRIMARIO, 1, r2g=r), 3) for r in R2G_ILUSTRATIVOS
            },
        },
        "conversao_npx_para_desvio_padrao": {
            "formula": ("|d| = t^-1(1 - P/2) * sqrt((1/n1 + 1/n2) / (1 - R2g)), "
                        "com o sinal do beta e os graus de liberdade do modelo"),
            "o_desvio_padrao_e": "residual do modelo com idade, sexo e grupo, não o bruto da amostra",
            "e_cota_inferior": True,
            "por_que": "R2g não é publicado e 1/sqrt(1 - R2g) >= 1",
            "exemplos_de_p_no_primario": {
                str(p): round(d_de_p(p, *primario), 3) for p in (0.05, 0.01, 0.001, 1e-5)
            },
        },
        "equivalencia": {
            "delta_declarado": round(margem_de_equivalencia(*primario), 3),
            "delta_e_uma_cota_inferior": True,
            "delta_por_r2g": {
                str(r): round(margem_de_equivalencia(*primario, r2g=r), 3)
                for r in R2G_ILUSTRATIVOS
            },
            "de_onde_vem": "é o MDE do desenho a 80% de poder, em DP, e cresce com r2g",
            "o_que_um_passa_autoriza": ("o efeito e menor que o que este desenho detecta a 80% "
                                        "de poder, numero >= 0,445 DP; NAO que e menor que 0,445 DP"),
            "margem_fixa_em_dp_e_executavel": False,
            "por_que_nao": ("exigiria fator(r2g), e nem r2g nem o erro-padrao do coeficiente sao "
                            "publicados; so a exclusao e afirmavel em DP, nunca a equivalencia"),
            "procedimento": "TOST com dois testes unilaterais a 0,05, equivalente ao IC90",
            "regra_executavel": "abs(t_obs) + t_crit < limiar_tost",
            "por_que_o_valor_absoluto": ("o TOST sao DUAS condicoes, uma por cauda; so a superior "
                                         "aceitaria efeito grande na direcao oposta como equivalencia"),
            "estados_do_veredito": ["parado pelo controle positivo",
                                    "efeito na direcao prevista", "limite estreito",
                                    "efeito na direcao contraria", "indeterminado"],
            "regra": "sem este teste, a palavra 'nulo forte' não pode ser escrita no relatório",
            "limiar_invariante": round(limiar_tost(ALFA_PRIMARIO, 1, gl_primario), 4),
            "por_que_invariante": ("efeito e margem carregam o mesmo fator desconhecido, ele "
                                   "cancela nas duas caudas, e o veredito vira "
                                   "abs(t_obs) + t_crit < limiar_tost"),
        },
    }
    alvo = Path(destino) if destino else SAIDA
    alvo.parent.mkdir(parents=True, exist_ok=True)
    alvo.write_text(json.dumps(saida, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for L in saida["linhas"]:
        print(f"{L['comparacao']:24s} n={L['n1']}+{L['n2']:<3d} gl={L['graus_de_liberdade']:<3d}"
              f" MDE >= {L['mde_unilateral_0_05']:.3f} DP (unilateral)"
              f"  Bonferroni 797: >= {L['mde_bonferroni_797_unilateral']:.2f} uni /"
              f" {L['mde_bonferroni_797_bilateral']:.2f} bi")
    print("poder no primário por tamanho de efeito (teto, R2g=0):",
          saida["poder_no_primario_se_o_efeito_for"])
    print("margem de equivalência no primário: >=",
          saida["equivalencia"]["delta_declarado"], "DP; limiar invariante do TOST:",
          saida["equivalencia"]["limiar_invariante"])
    print("cota inferior de |d| implicada por p:",
          saida["conversao_npx_para_desvio_padrao"]["exemplos_de_p_no_primario"])
    print("inflação se R2g for:", saida["fator_de_inflacao_desconhecido"]["ilustracao"],
          "-> MDE", saida["fator_de_inflacao_desconhecido"]["mde_primario_sob_esses_r2g"])


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
