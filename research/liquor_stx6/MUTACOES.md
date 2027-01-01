# Mutações plantadas nos guardas da Camada A

Gerado por `scripts/mutacoes.py --grava`; não edite à mão. Cada linha é um erro plausível,
plantado sozinho numa cópia do repositório. **Agora** roda só o guarda da linha. **Antes** é a
suíte inteira do braço no commit `d3bccf7`, menos o guarda do sha256 do plano; "não se aplica"
quer dizer que o trecho não existia lá, ou que o erro é plantado no próprio arquivo de teste.

**122 de 122 reprovam agora**, em 53 guardas. Antes, 43 das 89 aplicáveis passavam despercebidas.

O que a tabela não prova: que não exista um erro em que ninguém pensou. Ela foi escrita por quem
escreveu os consertos.

| Guarda | Arquivo | Trecho certo | Erro plantado | Antes | Agora |
|---|---|---|---|---|---|
| `todo_numero_da_prosa_tem_origem_declarada` | `PRE_REGISTRO.md` | O número de referência é 0,445 DP, não zero. | O número de referência é 0,445 DP (0,123 no subtipo), não zero. | reprovava | reprova |
| `todo_numero_da_prosa_tem_origem_declarada` | `test_liquor_stx6.py` | "1,49": ("-(-10 + t_crit) | "1,49": ("-(-10 - t_crit) | não se aplica | reprova |
| `todo_ic90_escrito_bate_ponta_a_ponta_com_o_recalculado` | `PRE_REGISTRO.md` | daria IC90 de [−2,08; −1,49] DP | daria IC90 de [−1,49; −2,08] DP | **passava** | reprova |
| `nenhum_numero_do_plano_fica_sem_origem_no_codigo` | `numeros_sem_origem.py` | == numero for c in conhecidos) | == numero or abs(float(numero.replace(',', '.')) - abs(c)) < 5e-4 for c in conhecidos) | não se aplica | reprova |
| `nenhum_numero_do_plano_fica_sem_origem_no_codigo` | `PRE_REGISTRO.md` | ¦ 0,4 DP ¦ 72,3% ¦ | ¦ 0,4 DP ¦ 77,7% ¦ | reprovava | reprova |
| `a_citacao_do_braco_de_proteina_bate_com_o_artefato_daquele_braco` | `PRE_REGISTRO.md` | IC +0,0759 a +0,1668 | IC +0,1668 a +0,0759 | **passava** | reprova |
| `a_citacao_do_braco_de_proteina_bate_com_o_artefato_daquele_braco` | `PRE_REGISTRO.md` | PP.H4 0,9795 | PP.H4 0,9796 | reprovava | reprova |
| `os_exemplos_numericos_da_prosa_sao_recalculados` | `PRE_REGISTRO.md` | subestima o MDE em 0,019 DP | subestima o MDE em 0,021 DP | reprovava | reprova |
| `os_exemplos_numericos_da_prosa_sao_recalculados` | `PRE_REGISTRO.md` | dá −8,35 < 2,50 | dá −8,53 < 2,50 | reprovava | reprova |
| `a_aritmetica_escrita_no_plano_fecha_em_dois_passos` | `PRE_REGISTRO.md` | **797 linhas + 31 fatias extras = 828 ensaios** | **770 linhas + 31 fatias extras = 828 ensaios** | reprovava | reprova |
| `os_confundidores_declarados_entram_no_plano` | `PRE_REGISTRO.md` | mediana 1,1 mês no MM(V)1 contra 8,0 no MV2K | mediana 8,0 meses no MM(V)1 contra 1,1 no MV2K | reprovava | reprova |
| `o_plano_esta_congelado_por_sha256` | `PRE_REGISTRO.md` | Regra dura: | Regra␣␣dura: | reprovava | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `ARTE_PREVIA.md` | vira controle de especificidade pré-declarado. Nenhum valor da sintaxina-16 foi lido. | vira controle de especificidade pré-declarado. Nenhuma célula de log2FC, beta, P ou Q foi lida. | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `PRE_REGISTRO.md` | 5'-NT e AARSD1**, na comparação | e 5'-NT**, na comparação | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `ARTE_PREVIA.md` | a identificação das 80 proteínas do MOESM7 | a estrutura do MOESM7 | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `ARTE_PREVIA.md` | Nenhum valor da sintaxina-16 foi lido. | Nenhum valor dela foi lido. | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `PRE_REGISTRO.md` | Os valores não são transcritos aqui, | Numa delas o log2FC cai. Os valores não são transcritos aqui, | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `ESCADA.md` | Não cego, e isso se declara. | Não cego, e isso se declara. O braço do líquor continua cego. | **passava** | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `PROGRAMA.md` | O risco que matava esta camada não se realizou. | O risco que matava esta camada não se realizou. A cegueira permanece intacta. | **passava** | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `PROGRAMA.md` | O risco que matava esta camada não se realizou. | O risco que matava esta camada não se realizou. Nenhuma célula de desfecho foi extraída. | **passava** | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `ARTE_PREVIA.md` | Nenhum valor da sintaxina-16 foi lido. | Nenhum dos números de resultado chegou até nós. | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `CHANGELOG.md` | - **INV da Camada A rodado antes | - Nenhum anexo de desfecho foi aberto antes do plano. ⏎ - **INV da Camada A rodado antes | **passava** | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `CONGELAMENTO.md` | Tudo está registrado em | Nenhuma célula de desfecho foi vista. Tudo está registrado em | **passava** | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `ARTE_PREVIA.md` | Foram abertos logo depois, em ⏎ 31/12/2026, para o INV de §5.1; | Não foram abertos; | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `PRE_REGISTRO.md` | Os valores não são transcritos aqui, | Uma delas tinha P = 0,05. Os valores não são transcritos aqui, | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `PRE_REGISTRO.md` | Os valores não são transcritos aqui, | Duas tinham beta positivo. Os valores não são transcritos aqui, | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `CONGELAMENTO.md` | Foram lidas também, de propósito, as colunas de identificação das 80 proteínas ⏎ candidatas do MOESM7, | Foi lida também a estrutura do MOESM7, | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `CONGELAMENTO.md` | prova só a sequência do que foi **versionado** | prova que o plano é anterior à **análise** | não se aplica | reprova |
| `as_duas_copias_concordam_sobre_o_artefato` | `PRE_REGISTRO.md` | **Li, mas não está no artefato:** | **Li, e está no artefato:** | **passava** | reprova |
| `as_duas_copias_concordam_sobre_o_artefato` | `CONGELAMENTO.md` | si não está no artefato** | si está no artefato** | reprovava | reprova |
| `o_plano_nao_declara_o_proprio_numero_de_redacao` | `PRE_REGISTRO.md` | Rótulo: **extensão**. | Rótulo: **extensão**. Esta é a décima terceira redação. | reprovava | reprova |
| `o_plano_nao_declara_o_proprio_numero_de_redacao` | `PRE_REGISTRO.md` | Rótulo: **extensão**. | Rótulo: **extensão**. Vale a 13ª redação. | **passava** | reprova |
| `os_grupos_sao_os_publicados` | `poder.py` | "MV2K": 42, "CTRL" | "MV2K": 41, "CTRL" | reprovava | reprova |
| `os_grupos_sao_os_publicados` | `PRE_REGISTRO.md` | **126 casos** e **42 controles** | **128 casos** e **40 controles** | reprovava | reprova |
| `o_mde_bate_com_a_t_nao_central_do_scipy` | `poder.py` | COVARIAVEIS = 3 | COVARIAVEIS = 0 | reprovava | reprova |
| `o_mde_bate_com_a_t_nao_central_do_scipy` | `PRE_REGISTRO.md` | ¦ subtipo vs subtipo ¦ 42 + 42 ¦ 80 ¦ 0,547 DP ¦ 1,070 DP ¦ 1,113 DP ¦ | ¦ subtipo vs subtipo ¦ 42 + 42 ¦ 80 ¦ 0,547 DP ¦ 1,113 DP ¦ 1,070 DP ¦ | **passava** | reprova |
| `o_mde_de_bonferroni_bate_por_simulacao` | `poder.py` | "mde_bonferroni_797_bilateral": round(mde(n1, n2, 0.05 / ENSAIOS, 2), 3) | "mde_bonferroni_797_bilateral": round(mde(n1, n2, 0.05 / ENSAIOS, 1), 3) | reprovava | reprova |
| `o_poder_bate_por_simulacao_e_o_texto_cita_o_numero_impresso` | `PRE_REGISTRO.md` | ¦ 0,2 DP → **30%** ¦ ⏎ ¦ 0,3 DP → **51%** ¦ | ¦ 0,2 DP → **51%** ¦ ⏎ ¦ 0,3 DP → **30%** ¦ | não se aplica | reprova |
| `o_poder_bate_por_simulacao_e_o_texto_cita_o_numero_impresso` | `poder.py` | stats.norm.cdf(ncp - tc * (v / gl) ** 0.5) | stats.norm.cdf(ncp - tc * 1.0) | reprovava | reprova |
| `os_quantis_sao_da_t_e_nao_da_normal` | `poder.py` | return float(stats.t.isf(alfa / lados, gl)) | return float(stats.norm.isf(alfa / lados)) | reprovava | reprova |
| `a_conversao_de_npx_para_dp_e_cota_inferior` | `poder.py` | stats.t.isf(p_bilateral / 2, _gl(n1, n2)) | stats.t.isf(p_bilateral, _gl(n1, n2)) | reprovava | reprova |
| `a_conversao_de_npx_para_dp_e_cota_inferior` | `PRE_REGISTRO.md` | ¦ p = 0,05 ¦ 0,352 DP ¦ ⏎ ¦ p = 0,01 ¦ 0,464 DP ¦ | ¦ p = 0,05 ¦ 0,464 DP ¦ ⏎ ¦ p = 0,01 ¦ 0,352 DP ¦ | reprovava | reprova |
| `o_fator_ajustado_bate_com_a_matriz_de_desenho` | `poder.py` | return (1 - r2g) ** -0.5 | return (1 - r2g) ** -1.0 | reprovava | reprova |
| `a_inflacao_desconhecida_esta_declarada_no_plano` | `PRE_REGISTRO.md` | ¦ 0,10 ¦ 1,054 ¦ 0,469 DP ¦ | ¦ 0,10 ¦ 1,054 ¦ 0,497 DP ¦ | reprovava | reprova |
| `a_inflacao_desconhecida_esta_declarada_no_plano` | `PRE_REGISTRO.md` | ¦ 0,3 DP ¦ 51,3% ¦ **44,2%** ¦ ⏎ ¦ 0,4 DP ¦ 72,3% ¦ **63,9%** ¦ | ¦ 0,3 DP ¦ 51,3% ¦ **63,9%** ¦ ⏎ ¦ 0,4 DP ¦ 72,3% ¦ **44,2%** ¦ | **passava** | reprova |
| `a_inflacao_desconhecida_esta_declarada_no_plano` | `poder.py` | {_poder_br(0.3, 0.20)} e em 0,4 | {_poder_br(0.3, 0.10)} e em 0,4 | não se aplica | reprova |
| `a_decisao_do_tost_e_a_regra_certa_pela_arvore_e_pelo_comportamento` | `poder.py` | if abs(t_obs) + tc < lim: | if abs(t_obs) + tc <= lim: | **passava** | reprova |
| `a_decisao_do_tost_e_a_regra_certa_pela_arvore_e_pelo_comportamento` | `poder.py` | if abs(t_obs) + tc < lim: | if abs(t_obs + tc) < lim: | reprovava | reprova |
| `toda_regra_errada_do_tost_reprova` | `test_liquor_stx6.py` | _GRADE = [k / 2 for k in range(-16, 17)] | _GRADE = [k / 2 for k in range(0, 17)] | não se aplica | reprova |
| `regra_do_tost_incompleta_ou_em_outra_grafia_reprova` | `test_liquor_stx6.py` | if "t_obs" not in pecas or "¦" in ( | if "t_obs" not in pecas: ⏎␣␣␣␣␣␣␣␣␣␣␣␣␣continue ⏎␣␣␣␣␣␣␣␣␣if "¦" in ( | não se aplica | reprova |
| `regra_do_tost_incompleta_ou_em_outra_grafia_reprova` | `test_liquor_stx6.py` | if not _COMPARA & set(pecas): ⏎ | if not _COMPARA & set(pecas) or not {"t_crit", "t_critico"} & set(pecas): ⏎ | não se aplica | reprova |
| `regra_do_tost_incompleta_ou_em_outra_grafia_reprova` | `test_liquor_stx6.py` | if re.search(r"t_obs¦t_crit", perto): | if re.search(r"t_obs.*t_crit", perto): | não se aplica | reprova |
| `nenhuma_copia_ensina_o_tost_sem_valor_absoluto` | `PRE_REGISTRO.md` | O número de referência é 0,445 DP, não zero. | O número de referência é 0,445 DP, não zero. Basta (t_obs + t_crit) × fator(0) < 0,445. | **passava** | reprova |
| `nenhuma_copia_ensina_o_tost_sem_valor_absoluto` | `PRE_REGISTRO.md` | O número de referência é 0,445 DP, não zero. | O número de referência é 0,445 DP, não zero. Em resumo, ¦t_obs¦ < 2,4968 basta. | **passava** | reprova |
| `nenhuma_copia_ensina_o_tost_sem_valor_absoluto` | `PRE_REGISTRO.md` | O número de referência é 0,445 DP, não zero. | O número de referência é 0,445 DP, não zero. Use ¦t_obs¦ + t_crit < limiar_tost(0,05, 2, 164). | **passava** | reprova |
| `nenhuma_copia_ensina_o_tost_sem_valor_absoluto` | `PRE_REGISTRO.md` | O número de referência é 0,445 DP, não zero. | O número de referência é 0,445 DP, não zero. Use ¦t_obs¦ + t_crit < limiar / 2. | **passava** | reprova |
| `nenhum_numero_entra_na_prosa_sem_passar_pelo_inventario` | `PRE_REGISTRO.md` | O número de referência é 0,445 DP, não zero. | O número de referência é 0,445 DP, não zero. O efeito foi 2. | **passava** | reprova |
| `nenhum_numero_entra_na_prosa_sem_passar_pelo_inventario` | `PRE_REGISTRO.md` | O número de referência é 0,445 DP, não zero. | O número de referência é 0,445 DP, não zero. Saiu p = 0.04. | **passava** | reprova |
| `nenhum_numero_entra_na_prosa_sem_passar_pelo_inventario` | `PRE_REGISTRO.md` | O número de referência é 0,445 DP, não zero. | O número de referência é 0,445 DP, não zero. O efeito foi 0,3 DP. | **passava** | reprova |
| `todo_comando_escrito_roda_da_raiz` | `ESCADA.md` | -I research/liquor_stx6/scripts/mutacoes.py --grava | -I liquor_stx6/scripts/mutacoes.py --grava | não se aplica | reprova |
| `as_decisoes_mudam_exatamente_na_fronteira` | `poder.py` | if t_obs > tc: | if t_obs > 1.974535: | **passava** | reprova |
| `as_decisoes_mudam_exatamente_na_fronteira` | `poder.py` | if -t_obs > tc: | if t_obs < -1.974535: | **passava** | reprova |
| `as_decisoes_mudam_exatamente_na_fronteira` | `poder.py` | superior = (t_obs + tc) * f0 | tc = _t_critico(alfa, 2, gl) ⏎␣␣␣␣␣superior = (t_obs + tc) * f0 | **passava** | reprova |
| `as_decisoes_mudam_exatamente_na_fronteira` | `poder.py` | superior = (t_obs + tc) * f0 | tc = _t_critico(2 * alfa, 1, gl) ⏎␣␣␣␣␣superior = (t_obs + tc) * f0 | **passava** | reprova |
| `as_decisoes_mudam_exatamente_na_fronteira` | `poder.py` | return t_obs * fator(n1, n2, r2g) | return t_obs * fator(n1, n2, r2g) * inflacao(r2g) | **passava** | reprova |
| `toda_grafia_equivalente_do_tost_passa` | `test_liquor_stx6.py` | assert _tabela_da_arvore(nos[0]) == REGRA_TOST, ( | assert ast.unparse(nos[0]).startswith('abs(t_obs) + tc <'), ( | não se aplica | reprova |
| `nenhuma_copia_ensina_o_tost_sem_valor_absoluto` | `poder.py` | equivalência passa a ser abs(t_obs) + t_crit < limiar_tost | equivalência passa a ser abs(t_obs + t_crit) < limiar_tost | **passava** | reprova |
| `nenhuma_copia_ensina_o_tost_sem_valor_absoluto` | `PRE_REGISTRO.md` | inferior:␣␣(t_obs - t_crit) · fator␣␣>␣␣-limiar · fator | inferior:␣␣(t_obs - t_crit) · fator␣␣<␣␣-limiar · fator | **passava** | reprova |
| `nenhuma_copia_ensina_o_tost_sem_valor_absoluto` | `PRE_REGISTRO.md` | ¦ \¦t_obs\¦ + t_crit < 2,4968 | ¦ \¦t_obs\¦ + t_crit < 2,9468 | reprovava | reprova |
| `nenhuma_copia_ensina_o_tost_sem_valor_absoluto` | `poder.py` | equivalência passa a ser abs(t_obs) + t_crit < limiar_tost | equivalência é (t_obs + t_crit < limiar_tost) or (t_obs - t_crit > -limiar_tost) | reprovava | reprova |
| `nenhuma_copia_ensina_o_tost_sem_valor_absoluto` | `PRE_REGISTRO.md` | OU ⏎ (t_obs − t_crit) | E ⏎ (t_obs − t_crit) | **passava** | reprova |
| `a_regra_de_equivalencia_tem_as_duas_caudas` | `poder.py` | return bool(abs(t_obs) + tc < | return bool(t_obs + tc < | reprovava | reprova |
| `o_veredito_de_equivalencia_e_invariante_ao_fator_desconhecido` | `poder.py` | "limiar_invariante": round(limiar_tost(ALFA_PRIMARIO, 1, | "limiar_invariante": round(limiar_tost(ALFA_PRIMARIO, 2, | reprovava | reprova |
| `o_veredito_de_equivalencia_e_invariante_ao_fator_desconhecido` | `poder.py` | return mde(n1, n2, ALFA_PRIMARIO, 1, r2g=r2g) | return mde(n1, n2, ALFA_PRIMARIO, 1) | reprovava | reprova |
| `a_margem_invariante_nao_e_a_margem_fixa_em_dp` | `poder.py` | return mde(n1, n2, ALFA_PRIMARIO, 1, r2g=r2g) | return mde(n1, n2, ALFA_PRIMARIO, 1) | reprovava | reprova |
| `a_margem_fixa_exclui_nos_dois_lados` | `poder.py` | fora = superior >= margem_dp or inferior <= -margem_dp | fora = superior >= margem_dp | reprovava | reprova |
| `o_veredito_em_dp_so_exclui_nunca_demonstra` | `poder.py` | return "excluida" if fora else "indeterminada" | return "excluida" if fora else "equivalente" | reprovava | reprova |
| `a_equivalencia_tem_margem_declarada` | `PRE_REGISTRO.md` | **"nulo forte" não pode aparecer no relatório** | **"nulo forte" pode aparecer no relatório** | reprovava | reprova |
| `a_equivalencia_tem_margem_declarada` | `poder.py` | "delta_declarado": round(margem_de_equivalencia(*primario), 3) | "delta_declarado": round(margem_de_equivalencia(*primario, r2g=0.2), 3) | reprovava | reprova |
| `o_veredito_positivo_exige_as_tres_condicoes_do_plano` | `poder.py` | percentil >= 90: | percentil >= 80: | não se aplica | reprova |
| `o_veredito_positivo_exige_as_tres_condicoes_do_plano` | `poder.py` | if not controle_positivo: ⏎ | if controle_positivo is False: ⏎ | não se aplica | reprova |
| `o_veredito_tem_quatro_estados_e_separa_a_direcao_contraria` | `poder.py` | if -t_obs > tc: | if -t_obs > 2 * tc: | reprovava | reprova |
| `o_veredito_tem_tres_estados_e_uma_regra_de_parada` | `PRE_REGISTRO.md` | **e** percentil ≥ 90 entre os 797 | **e** percentil ≥ 80 entre os 797 | **passava** | reprova |
| `o_veredito_tem_tres_estados_e_uma_regra_de_parada` | `PRE_REGISTRO.md` | **por último** a linha da sintaxina-6 | **primeiro** a linha da sintaxina-6 | reprovava | reprova |
| `a_direcao_contraria_nao_afirma_efeito_fora_da_margem` | `PRE_REGISTRO.md` | isto *não* diz que o efeito está fora da margem | isto diz que o efeito está fora da margem | reprovava | reprova |
| `um_desfecho_primario_com_direcao_e_alfa_declarados` | `PRE_REGISTRO.md` | **Teste:** unilateral, α = 0,05 | **Teste:** bilateral, α = 0,05 | reprovava | reprova |
| `um_desfecho_primario_com_direcao_e_alfa_declarados` | `PRE_REGISTRO.md` | O produto é um número | O resultado demonstra causalidade. O produto é um número | **passava** | reprova |
| `os_controles_estao_declarados_antes` | `PRE_REGISTRO.md` | ¦ NEFL (neurofilamento leve) ¦ P07196 ¦ | ¦ NEFL (neurofilamento leve) ¦ P10636 ¦ | reprovava | reprova |
| `os_controles_estao_declarados_antes` | `PRE_REGISTRO.md` | ¦ P07196 ¦ Neuro Exploratory ¦ ⏎ ¦ MAPT (tau) ¦ P10636 ¦ Neurology ¦ | ¦ P10636 ¦ Neuro Exploratory ¦ ⏎ ¦ MAPT (tau) ¦ P07196 ¦ Neurology ¦ | **passava** | reprova |
| `os_controles_estao_declarados_antes` | `PRE_REGISTRO.md` | as três com beta > 0 e **q < 0,05** | duas das três com beta > 0 e **q < 0,05** | **passava** | reprova |
| `nenhuma_copia_atribui_causa_a_falha_do_controle_positivo` | `PROGRAMA.md` | O risco que matava esta camada não se realizou. | Se o controle positivo falhar, é porque a extração está errada. | **passava** | reprova |
| `nenhuma_copia_atribui_causa_a_falha_do_controle_positivo` | `PROGRAMA.md` | O risco que matava esta camada não se realizou. | A extração errada explica a parada pelo controle positivo. | **passava** | reprova |
| `nenhuma_copia_atribui_causa_a_falha_do_controle_positivo` | `PRE_REGISTRO.md` | **nada mais é interpretado** — e o critério, sozinho, não diz por quê: | **nada mais é interpretado**, porque a extração está errada: | **passava** | reprova |
| `os_dois_limiares_nao_se_confundem` | `CORRECOES.md` | 2,4968 é o do ⏎ > TOST invariante | 2,4976 é o do ⏎ > TOST invariante | não se aplica | reprova |
| `a_aritmetica_dos_828_ensaios_fecha` | `estrutura.json` | "Neurology": 90 | "Neurology": 91 | reprovava | reprova |
| `o_inv_confere_a_estrutura_dos_anexos` | `estrutura.json` | "VV2 vs CTRL": 797 | "VV2 vs CTRL": 796 | reprovava | reprova |
| `o_conjunto_de_ensaios_e_conferido_por_selo_e_nao_por_contagem` | `estrutura.json` | o selo sha256 de CJD vs CTRL | outro selo, com a contagem ainda em 797 | reprovava | reprova |
| `uma_troca_de_ensaio_muda_o_selo` | `estrutura.py` | .join(sorted(identificadores)) | .join(sorted(set(identificadores))) | **passava** | reprova |
| `anexo_ausente_nao_vira_confirmacao` | `estrutura.py` | return selos["anexo3_painel"] == selos["anexo4_diferencial"] | return selos["anexo3_painel"] == selos["anexo3_painel"] | não se aplica | reprova |
| `anexo_ausente_nao_vira_confirmacao` | `estrutura.py` | if faltam: ⏎ | if len(faltam) == 1: ⏎ | não se aplica | reprova |
| `primeira_coluna_de_desfecho_levanta` | `estrutura.py` | if nome_id not in IDENTIFICACAO: ⏎␣␣␣␣␣␣␣␣␣raise CegueiraViolada( | permitidas.setdefault(nome_id, 0) ⏎␣␣␣␣␣if not nome_id: ⏎␣␣␣␣␣␣␣␣␣raise CegueiraViolada( | não se aplica | reprova |
| `anexo_trocado_interrompe_mesmo_sem_asserts` | `estrutura.py` | if hashlib.sha256(bruto).hexdigest() != fonte["sha256"]: | assert hashlib.sha256(bruto).hexdigest() == fonte["sha256"] ⏎␣␣␣␣␣␣␣␣␣if False: | não se aplica | reprova |
| `nenhum_valor_de_desfecho_sai_na_estrutura` | `estrutura.py` | ident = t(r[0]) ⏎ | ident = t(r[0]); print(r[4:5]) ⏎ | reprovava | reprova |
| `nenhum_valor_de_desfecho_sai_na_estrutura` | `estrutura.py` | for nome, i in col.items() if nome in IDENTIFICACAO} | for nome, i in col.items()} | reprovava | reprova |
| `pedir_uma_coluna_de_desfecho_levanta` | `estrutura.py` | "p-value", "q-valueb"} | "p-value"} | reprovava | reprova |
| `as_fontes_tem_sha256_e_nada_grande_versionado` | `PRE_REGISTRO.md` | 07c7d8db… | e01fa7ae… | reprovava | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `CONGELAMENTO.md` | e **depois** de 12 células de desfecho de três outras proteínas ⏎ (4E-BP1, 5'-NT e AARSD1, em CJD vs CTRL) ... | e sem que desfecho algum tivesse sido visto ⏎ (4E-BP1, 5'-NT e AARSD1 inclusive) | não se aplica | reprova |
| `os_exemplos_numericos_da_prosa_sao_recalculados` | `PRE_REGISTRO.md` | em todo t_obs entre 0,843 e 1,654 | em todo t_obs entre 1,654 e 0,843 | **passava** | reprova |
| `o_poder_bate_por_simulacao_e_o_texto_cita_o_numero_impresso` | `PRE_REGISTRO.md` | um nulo aqui **não exclui** um | um nulo aqui **exclui** um | reprovava | reprova |
| `as_clausulas_de_decisao_do_plano_estao_inteiras` | `PRE_REGISTRO.md` | - **Comparação:** CJD vs CTRL — **126 contra 42**. | - **Comparação:** VV2 vs CTRL — **42 contra 42**. | **passava** | reprova |
| `as_clausulas_de_decisao_do_plano_estao_inteiras` | `PRE_REGISTRO.md` | O log2FC bruto ⏎␣␣␣entra como secundário, nunca como primário. | O log2FC bruto ⏎␣␣␣entra como primário se for mais claro. | **passava** | reprova |
| `as_clausulas_de_decisao_do_plano_estao_inteiras` | `PRE_REGISTRO.md` | primeiro os três controles positivos, depois a ⏎␣␣␣␣distribuição dos 797, depois a sintaxina-16, | primeiro a sintaxina-16, depois a ⏎␣␣␣␣distribuição dos 797, depois os três controles positivos, | **passava** | reprova |
| `o_inv_confere_a_estrutura_dos_anexos` | `PRE_REGISTRO.md` | proteínas; a sintaxina-6 **não** está nela | proteínas; a sintaxina-6 está nela | reprovava | reprova |
| `o_veredito_positivo_exige_as_tres_condicoes_do_plano` | `poder.py` | if not controle_positivo: ⏎ | if not controle_positivo and t_obs > 0: ⏎ | não se aplica | reprova |
| `o_mde_bate_com_a_t_nao_central_do_scipy` | `poder.py` | PODER_ALVO = 0.80 | PODER_ALVO = 0.70 | reprovava | reprova |
| `as_clausulas_de_decisao_do_plano_estao_inteiras` | `PRE_REGISTRO.md` | calculado aqui é uma **cota inferior** de ¦d¦ | calculado aqui é uma **cota superior** de ¦d¦ | **passava** | reprova |
| `as_clausulas_de_decisao_do_plano_estao_inteiras` | `PRE_REGISTRO.md` | **0,445 DP se R2g = 0, e mais que isso se R2g > 0** | **0,445 DP se R2g = 0, e menos que isso se R2g > 0** | **passava** | reprova |
| `as_clausulas_de_decisao_do_plano_estao_inteiras` | `PRE_REGISTRO.md` | **Não** autoriza "o efeito é menor que 0,445 DP" | Autoriza também "o efeito é menor que 0,445 DP" | **passava** | reprova |
| `as_fontes_tem_sha256_e_nada_grande_versionado` | `FONTES.tsv` | anexo3_painel	40478_2025_2168_MOESM3_ESM.xlsx | anexo3_painel	40478_2025_2168_MOESM4_ESM.xlsx | **passava** | reprova |
| `a_escada_repete_o_selo_e_nao_traz_medida_sem_codigo` | `ESCADA.md` | 6e0090ea31f3 | e5e5992bcdbb | não se aplica | reprova |
| `a_escada_repete_o_selo_e_nao_traz_medida_sem_codigo` | `ESCADA.md` | pareceu variar várias vezes ⏎ de uma coorte para outra | varia 8,1 vezes ⏎ de uma coorte para outra | não se aplica | reprova |
| `a_exposicao_parcial_esta_declarada_em_todas_as_copias` | `ESCADA.md` | **Cegueira da Camada A: parcial, com exposição declarada.** | **Cegueira**: intacta. | não se aplica | reprova |
