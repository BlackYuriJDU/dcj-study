#!/usr/bin/env python3
"""Planta erros nos arquivos do braço e confere que o guarda de cada um reprova.

Teste verde prova que o texto bate com o código, não que o guarda morde: a suíte estava
verde com oito erros conhecidos dentro. Cada entrada de `MUTACOES` é um erro plausível,
aplicado numa CÓPIA temporária do repositório; roda-se só o guarda que devia pegá-lo.
Guarda que passa com o erro dentro é furo, vai para `CORRECOES.md` e é consertado.

Cada entrada: (guarda, arquivo, trecho, troca). Mutação em `poder.py` regera o
`poder.json` antes do teste: sem isso a fixture acusaria o JSON velho, e não o guarda.

Uso: .venv/bin/python -I research/liquor_stx6/scripts/mutacoes.py [saida.json] [filtro]
Sem saída, só imprime. Leva cerca de um minuto em quatro processos.
"""

import json
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[3]
TESTE = "tests/test_liquor_stx6.py"
PLANO = "research/liquor_stx6/PRE_REGISTRO.md"
SELO = "research/liquor_stx6/CONGELAMENTO.md"
PODER = "research/liquor_stx6/scripts/poder.py"
ESTRUTURA = "research/liquor_stx6/scripts/estrutura.py"
VARREDURA = "research/liquor_stx6/scripts/numeros_sem_origem.py"
ARTEFATO = "research/liquor_stx6/resultados/estrutura.json"
FONTES = "research/liquor_stx6/dados/FONTES.tsv"
ARTE = "research/programa/ARTE_PREVIA.md"
RESUMO = "research/proteina_gal3st1/resultados/resumo.json"
COPIAR = ("research/liquor_stx6", "research/programa", "research/proteina_gal3st1", "tests")

MUTACOES = [
    # --- texto do plano contra o código
    ("test_todo_numero_da_prosa_tem_origem_declarada", PLANO,
     "O número de referência é 0,445 DP, não zero.",
     "O número de referência é 0,445 DP (0,123 no subtipo), não zero."),
    ("test_todo_numero_da_prosa_tem_origem_declarada", TESTE,
     '"1,49": ("-(-10 + t_crit)', '"1,49": ("-(-10 - t_crit)'),
    ("test_todo_ic90_escrito_bate_ponta_a_ponta_com_o_recalculado", PLANO,
     "daria IC90 de [−2,08; −1,49] DP", "daria IC90 de [−1,49; −2,08] DP"),
    ("test_nenhum_numero_do_plano_fica_sem_origem_no_codigo", VARREDURA,
     "== numero for c in conhecidos)",
     "== numero or abs(float(numero.replace(',', '.')) - abs(c)) < 5e-4 for c in conhecidos)"),
    ("test_nenhum_numero_do_plano_fica_sem_origem_no_codigo", PLANO,
     "| 0,4 DP | 72,3% |", "| 0,4 DP | 77,7% |"),
    ("test_a_citacao_do_braco_de_proteina_bate_com_o_artefato_daquele_braco", PLANO,
     "IC +0,0759 a +0,1668", "IC +0,1668 a +0,0759"),
    ("test_a_citacao_do_braco_de_proteina_bate_com_o_artefato_daquele_braco", PLANO,
     "PP.H4 0,9795", "PP.H4 0,9796"),
    ("test_os_exemplos_numericos_da_prosa_sao_recalculados", PLANO,
     "subestima o MDE em 0,019 DP", "subestima o MDE em 0,021 DP"),
    ("test_os_exemplos_numericos_da_prosa_sao_recalculados", PLANO,
     "dá `−8,35 < 2,50`", "dá `−8,53 < 2,50`"),
    ("test_a_aritmetica_escrita_no_plano_fecha_em_dois_passos", PLANO,
     "**797 linhas + 31 fatias extras = 828 ensaios**",
     "**770 linhas + 31 fatias extras = 828 ensaios**"),
    ("test_os_confundidores_declarados_entram_no_plano", PLANO,
     "mediana 1,1 mês no MM(V)1 contra 8,0 no MV2K", "mediana 8,0 meses no MM(V)1 contra 1,1 no MV2K"),
    # --- congelamento e declaração de exposição
    ("test_o_plano_esta_congelado_por_sha256", PLANO, "Regra dura:", "Regra  dura:"),
    ("test_a_exposicao_parcial_esta_declarada_em_todas_as_copias", ARTE,
     "vira controle de especificidade pré-declarado. Nenhum valor dela foi lido.",
     "vira controle de especificidade pré-declarado. Nenhuma célula de log2FC, beta, P ou Q foi lida."),
    ("test_a_exposicao_parcial_esta_declarada_em_todas_as_copias", PLANO,
     "5'-NT e AARSD1**, na comparação", "e 5'-NT**, na comparação"),
    ("test_as_duas_copias_concordam_sobre_o_artefato", PLANO,
     "**Li, mas não está no artefato:**", "**Li, e está no artefato:**"),
    ("test_as_duas_copias_concordam_sobre_o_artefato", SELO,
     "si não está no artefato**", "si está no artefato**"),
    ("test_o_plano_nao_declara_o_proprio_numero_de_redacao", PLANO,
     "Rótulo: **extensão**.", "Rótulo: **extensão**. Esta é a décima terceira redação."),
    ("test_o_plano_nao_declara_o_proprio_numero_de_redacao", PLANO,
     "Rótulo: **extensão**.", "Rótulo: **extensão**. Vale a 13ª redação."),
    # --- desenho, poder e escala
    ("test_os_grupos_sao_os_publicados", PODER, '"MV2K": 42, "CTRL"', '"MV2K": 41, "CTRL"'),
    ("test_os_grupos_sao_os_publicados", PLANO, "**126 casos** e **42 controles**",
     "**128 casos** e **40 controles**"),
    ("test_o_mde_bate_com_a_t_nao_central_do_scipy", PODER, "COVARIAVEIS = 3 ", "COVARIAVEIS = 0 "),
    ("test_o_mde_bate_com_a_t_nao_central_do_scipy", PLANO,
     "| subtipo vs subtipo | 42 + 42 | 80 | 0,547 DP | 1,070 DP | 1,113 DP |",
     "| subtipo vs subtipo | 42 + 42 | 80 | 0,547 DP | 1,113 DP | 1,070 DP |"),
    ("test_o_mde_de_bonferroni_bate_por_simulacao", PODER,
     '"mde_bonferroni_797_bilateral": round(mde(n1, n2, 0.05 / ENSAIOS, 2), 3)',
     '"mde_bonferroni_797_bilateral": round(mde(n1, n2, 0.05 / ENSAIOS, 1), 3)'),
    ("test_o_poder_bate_por_simulacao_e_o_texto_cita_o_numero_impresso", PLANO,
     "| 0,2 DP → **30%** |\n| 0,3 DP → **51%** |", "| 0,2 DP → **51%** |\n| 0,3 DP → **30%** |"),
    ("test_o_poder_bate_por_simulacao_e_o_texto_cita_o_numero_impresso", PODER,
     "stats.norm.cdf(ncp - tc * (v / gl) ** 0.5)", "stats.norm.cdf(ncp - tc * 1.0)"),
    ("test_os_quantis_sao_da_t_e_nao_da_normal", PODER,
     "return float(stats.t.isf(alfa / lados, gl))", "return float(stats.norm.isf(alfa / lados))"),
    ("test_a_conversao_de_npx_para_dp_e_cota_inferior", PODER,
     "stats.t.isf(p_bilateral / 2, _gl(n1, n2))", "stats.t.isf(p_bilateral, _gl(n1, n2))"),
    ("test_a_conversao_de_npx_para_dp_e_cota_inferior", PLANO,
     "| p = 0,05 | 0,352 DP |\n| p = 0,01 | 0,464 DP |",
     "| p = 0,05 | 0,464 DP |\n| p = 0,01 | 0,352 DP |"),
    ("test_o_fator_ajustado_bate_com_a_matriz_de_desenho", PODER,
     "return (1 - r2g) ** -0.5", "return (1 - r2g) ** -1.0"),
    ("test_a_inflacao_desconhecida_esta_declarada_no_plano", PLANO,
     "| 0,10 | 1,054 | 0,469 DP |", "| 0,10 | 1,054 | 0,497 DP |"),
    ("test_a_inflacao_desconhecida_esta_declarada_no_plano", PLANO,
     "| 0,3 DP | 51,3% | **44,2%** |\n| 0,4 DP | 72,3% | **63,9%** |",
     "| 0,3 DP | 51,3% | **63,9%** |\n| 0,4 DP | 72,3% | **44,2%** |"),
    ("test_a_inflacao_desconhecida_esta_declarada_no_plano", PODER,
     "{_poder_br(0.3, 0.20)} e em 0,4", "{_poder_br(0.3, 0.10)} e em 0,4"),
    # --- equivalência e veredito
    ("test_a_decisao_do_tost_e_a_regra_certa_pela_arvore_e_pelo_comportamento", PODER,
     "if abs(t_obs) + tc < lim:", "if abs(t_obs) + tc <= lim:"),
    ("test_a_decisao_do_tost_e_a_regra_certa_pela_arvore_e_pelo_comportamento", PODER,
     "if abs(t_obs) + tc < lim:", "if abs(t_obs + tc) < lim:"),
    ("test_toda_regra_errada_do_tost_reprova", TESTE,
     "_GRADE = [k / 2 for k in range(-16, 17)]", "_GRADE = [k / 2 for k in range(0, 17)]"),
    ("test_toda_grafia_equivalente_do_tost_passa", TESTE,
     "assert _tabela_da_arvore(nos[0]) == REGRA_TOST, (",
     "assert ast.unparse(nos[0]).startswith('abs(t_obs) + tc <'), ("),
    ("test_nenhuma_copia_ensina_o_tost_sem_valor_absoluto", PODER,
     "equivalência passa a ser `abs(t_obs) + t_crit < limiar_tost`",
     "equivalência passa a ser `abs(t_obs + t_crit) < limiar_tost`"),
    ("test_nenhuma_copia_ensina_o_tost_sem_valor_absoluto", PLANO,
     "inferior:  (t_obs - t_crit) · fator  >  -limiar · fator",
     "inferior:  (t_obs - t_crit) · fator  <  -limiar · fator"),
    ("test_nenhuma_copia_ensina_o_tost_sem_valor_absoluto", PLANO,
     "| `\\|t_obs\\| + t_crit < 2,4968`", "| `\\|t_obs\\| + t_crit < 2,9468`"),
    ("test_a_regra_de_equivalencia_tem_as_duas_caudas", PODER,
     "return bool(abs(t_obs) + tc <", "return bool(t_obs + tc <"),
    ("test_o_veredito_de_equivalencia_e_invariante_ao_fator_desconhecido", PODER,
     '"limiar_invariante": round(limiar_tost(ALFA_PRIMARIO, 1,',
     '"limiar_invariante": round(limiar_tost(ALFA_PRIMARIO, 2,'),
    ("test_o_veredito_de_equivalencia_e_invariante_ao_fator_desconhecido", PODER,
     "return mde(n1, n2, ALFA_PRIMARIO, 1, r2g=r2g)", "return mde(n1, n2, ALFA_PRIMARIO, 1)"),
    ("test_a_margem_invariante_nao_e_a_margem_fixa_em_dp", PODER,
     "return mde(n1, n2, ALFA_PRIMARIO, 1, r2g=r2g)", "return mde(n1, n2, ALFA_PRIMARIO, 1)"),
    ("test_a_margem_fixa_exclui_nos_dois_lados", PODER,
     "fora = superior >= margem_dp or inferior <= -margem_dp", "fora = superior >= margem_dp"),
    ("test_o_veredito_em_dp_so_exclui_nunca_demonstra", PODER,
     'return "excluida" if fora else "indeterminada"', 'return "excluida" if fora else "equivalente"'),
    ("test_a_equivalencia_tem_margem_declarada", PLANO,
     '**"nulo forte" não pode aparecer no relatório**', '**"nulo forte" pode aparecer no relatório**'),
    ("test_a_equivalencia_tem_margem_declarada", PODER,
     '"delta_declarado": round(margem_de_equivalencia(*primario), 3)',
     '"delta_declarado": round(margem_de_equivalencia(*primario, r2g=0.2), 3)'),
    ("test_o_veredito_positivo_exige_as_tres_condicoes_do_plano", PODER,
     "percentil >= 90 and", "percentil >= 80 and"),
    ("test_o_veredito_positivo_exige_as_tres_condicoes_do_plano", PODER,
     "percentil >= 90 and controle_positivo:", "percentil >= 90:"),
    ("test_o_veredito_tem_quatro_estados_e_separa_a_direcao_contraria", PODER,
     "if -t_obs > tc:", "if -t_obs > 2 * tc:"),
    ("test_o_veredito_tem_tres_estados_e_uma_regra_de_parada", PLANO,
     "**e** percentil ≥ 90 entre os 797", "**e** percentil ≥ 80 entre os 797"),
    ("test_o_veredito_tem_tres_estados_e_uma_regra_de_parada", PLANO,
     "**por último** a linha da sintaxina-6", "**primeiro** a linha da sintaxina-6"),
    ("test_a_direcao_contraria_nao_afirma_efeito_fora_da_margem", PLANO,
     "isto *não* diz que o efeito está fora da margem", "isto diz que o efeito está fora da margem"),
    # --- desfecho, controles e linguagem
    ("test_um_desfecho_primario_com_direcao_e_alfa_declarados", PLANO,
     "**Teste:** unilateral, α = 0,05", "**Teste:** bilateral, α = 0,05"),
    ("test_um_desfecho_primario_com_direcao_e_alfa_declarados", PLANO,
     "O produto é um número", "O resultado demonstra causalidade. O produto é um número"),
    ("test_os_controles_estao_declarados_antes", PLANO,
     "| NEFL (neurofilamento leve) | P07196 |", "| NEFL (neurofilamento leve) | P10636 |"),
    ("test_os_controles_estao_declarados_antes", PLANO,
     "| P07196 | Neuro Exploratory |\n| MAPT (tau) | P10636 | Neurology |",
     "| P10636 | Neuro Exploratory |\n| MAPT (tau) | P07196 | Neurology |"),
    ("test_os_controles_estao_declarados_antes", PLANO,
     "as três com beta > 0 e **q < 0,05**", "duas das três com beta > 0 e **q < 0,05**"),
    ("test_nenhuma_copia_atribui_causa_a_falha_do_controle_positivo", PLANO,
     "**nada mais é interpretado** — e o critério, sozinho, não diz por quê:",
     "**nada mais é interpretado**, porque a extração está errada:"),
    # --- estrutura dos anexos e cegueira do código
    ("test_a_aritmetica_dos_828_ensaios_fecha", ARTEFATO, '"Neurology": 90', '"Neurology": 91'),
    ("test_o_inv_confere_a_estrutura_dos_anexos", ARTEFATO, '"VV2 vs CTRL": 797', '"VV2 vs CTRL": 796'),
    ("test_o_conjunto_de_ensaios_e_conferido_por_selo_e_nao_por_contagem", ESTRUTURA, None, None),
    ("test_uma_troca_de_ensaio_muda_o_selo", ESTRUTURA,
     '.join(sorted(identificadores))', '.join(sorted(set(identificadores)))'),
    ("test_nenhum_valor_de_desfecho_sai_na_estrutura", ESTRUTURA,
     "        ident = t(r[0])\n", "        ident = t(r[0]); print(r[4:5])\n"),
    ("test_nenhum_valor_de_desfecho_sai_na_estrutura", ESTRUTURA,
     "for nome, i in col.items() if nome in IDENTIFICACAO}", "for nome, i in col.items()}"),
    ("test_pedir_uma_coluna_de_desfecho_levanta", ESTRUTURA,
     '"p-value", "q-valueb"}', '"p-value"}'),
    ("test_as_fontes_tem_sha256_e_nada_grande_versionado", PLANO,
     "`07c7d8db…`", "`e01fa7ae…`"),
    # --- segunda leva, plantada depois de consertados os furos da primeira
    ("test_a_exposicao_parcial_esta_declarada_em_todas_as_copias", SELO,
     "e **depois** de 12 células de desfecho de três outras proteínas\n(4E-BP1, 5'-NT e AARSD1, em "
     "`CJD vs CTRL`) terem sido impressas por acidente em 31/12/2026",
     "e sem que desfecho algum tivesse sido visto\n(4E-BP1, 5'-NT e AARSD1 inclusive)"),
    ("test_os_exemplos_numericos_da_prosa_sao_recalculados", PLANO,
     "em todo `t_obs` entre 0,843 e 1,654", "em todo `t_obs` entre 1,654 e 0,843"),
    ("test_o_poder_bate_por_simulacao_e_o_texto_cita_o_numero_impresso", PLANO,
     "um nulo aqui **não exclui** um", "um nulo aqui **exclui** um"),
    ("test_as_clausulas_de_decisao_do_plano_estao_inteiras", PLANO,
     "- **Comparação:** `CJD vs CTRL` — **126 contra 42**.",
     "- **Comparação:** `VV2 vs CTRL` — **42 contra 42**."),
    ("test_as_clausulas_de_decisao_do_plano_estao_inteiras", PLANO,
     "O log2FC bruto\n  entra como secundário, nunca como primário.",
     "O log2FC bruto\n  entra como primário se for mais claro."),
    ("test_as_clausulas_de_decisao_do_plano_estao_inteiras", PLANO,
     "primeiro os três controles positivos, depois a\n   distribuição dos 797, depois a sintaxina-16,",
     "primeiro a sintaxina-16, depois a\n   distribuição dos 797, depois os três controles positivos,"),
    ("test_o_inv_confere_a_estrutura_dos_anexos", PLANO,
     "proteínas; a sintaxina-6 **não** está nela", "proteínas; a sintaxina-6 está nela"),
    ("test_o_veredito_positivo_exige_as_tres_condicoes_do_plano", PODER,
     "    if controle_positivo is False:\n", "    if controle_positivo is False and t_obs > 0:\n"),
    ("test_o_mde_bate_com_a_t_nao_central_do_scipy", PODER,
     "PODER_ALVO = 0.80", "PODER_ALVO = 0.70"),
    ("test_as_clausulas_de_decisao_do_plano_estao_inteiras", PLANO,
     "calculado aqui é uma **cota inferior** de `|d|`", "calculado aqui é uma **cota superior** de `|d|`"),
    ("test_as_clausulas_de_decisao_do_plano_estao_inteiras", PLANO,
     "**0,445 DP se `R2g = 0`, e mais que isso se `R2g > 0`**",
     "**0,445 DP se `R2g = 0`, e menos que isso se `R2g > 0`**"),
    ("test_as_clausulas_de_decisao_do_plano_estao_inteiras", PLANO,
     '**Não** autoriza "o efeito é menor que 0,445 DP"', 'Autoriza também "o efeito é menor que 0,445 DP"'),
    ("test_as_fontes_tem_sha256_e_nada_grande_versionado", FONTES,
     "anexo3_painel\t40478_2025_2168_MOESM3_ESM.xlsx", "anexo3_painel\t40478_2025_2168_MOESM4_ESM.xlsx"),
]


def _troca_selo(pasta):
    """Um selo de comparação alterado no artefato: a contagem continua 797."""
    p = pasta / ARTEFATO
    d = json.loads(p.read_text(encoding="utf-8"))
    selos = d["anexos"][1]["selo_do_conjunto_por_comparacao"]
    selos["CJD vs CTRL"] = "0" * 64
    p.write_text(json.dumps(d, ensure_ascii=False), encoding="utf-8")


def roda(mutacao):
    nome, arquivo, de, para = mutacao
    with tempfile.TemporaryDirectory() as tmp:
        pasta = Path(tmp)
        for origem in COPIAR:
            shutil.copytree(RAIZ / origem, pasta / origem,
                            ignore=shutil.ignore_patterns("__pycache__"))
        if de is None:
            _troca_selo(pasta)
        else:
            alvo = pasta / arquivo
            texto = alvo.read_text(encoding="utf-8")
            if texto.count(de) != 1:
                raise SystemExit(f"{nome}: o trecho aparece {texto.count(de)} vezes em {arquivo}: {de!r}")
            alvo.write_text(texto.replace(de, para), encoding="utf-8")
        if arquivo == PODER:
            subprocess.run([sys.executable, "-I", str(pasta / PODER)], check=True, capture_output=True)
        r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                            f"{TESTE}::{nome}"], cwd=pasta, capture_output=True, text=True)
    if r.returncode not in (0, 1) or not re.search(r"\d+ (passed|failed)", r.stdout):
        raise SystemExit(f"{nome}: o pytest não rodou\n{r.stdout[-800:]}{r.stderr[-400:]}")
    return {"guarda": nome, "arquivo": ARTEFATO if de is None else arquivo,
            "de": de or "o selo de CJD vs CTRL", "para": para or "outro selo, mesma contagem",
            "reprovou": r.returncode == 1}


def main(destino=None, filtro=""):
    escolhidas = [m for m in MUTACOES if filtro in m[0]]
    with ThreadPoolExecutor(4) as grupo:
        linhas = list(grupo.map(roda, escolhidas))
    for linha in linhas:
        if not linha["reprovou"]:
            print(f"FURO  {linha['guarda']}: {' '.join(linha['para'].split())[:90]}")
    print(f"{len(linhas)} mutações, {sum(m['reprovou'] for m in linhas)} reprovadas, "
          f"{len({m['guarda'] for m in linhas})} guardas")
    if destino:
        Path(destino).write_text(json.dumps(linhas, ensure_ascii=False, indent=2) + "\n",
                                 encoding="utf-8")
    return linhas


if __name__ == "__main__":
    main(*(a or None if i == 0 else a for i, a in enumerate(sys.argv[1:3])))
