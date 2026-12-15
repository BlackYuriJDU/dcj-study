# F0b — Os alelos de risco de sCJD mudam a duração ou a idade de início? Plano fixado antes dos dados

**Data:** 15/12/2026 · **Estado:** plano escrito e commitado **antes** de baixar as estatísticas de GCST90435377 e GCST90435378. Nenhum valor desses arquivos foi visto.

**Exposição prévia:** o resumo e o texto completo de Hummerich et al. 2024 (PMC11280162) foram lidos (ver [`../f0_gwas_maior/NOTA.md`](../f0_gwas_maior/NOTA.md)). O artigo diz que não há evidência de efeito de STX6 ou GAL3ST1 sobre os fenótipos, mas não traz os betas nem os IC por variante desses loci. Os índices de PDIA4 e BMERB1 vêm da tabela S1 de Küçükali 2025, cujos valores de p e OR do GWAS caso-controle foram vistos.

## Porta de valor

| Campo | Resposta |
|---|---|
| Pergunta | Os alelos de risco de sCJD em STX6, GAL3ST1, PDIA4 e BMERB1 mudam a duração clínica ou a idade de início? Que efeito o n de cerca de 3.770 casos exclui? |
| O que cada resposta muda | Efeito excluído dentro da margem: genética de suscetibilidade, não de progressão; um alvo nesses genes seria preventivo. Efeito detectado: o locus também modifica o curso da doença, o que contradiz a leitura de Hummerich 2024 e é relevante para ensaios em pacientes. Inconclusivo: registra o limite. |
| Efeito plausível × MDE | O códon 129 tem beta aditivo de 0,34 DP (Hummerich 2024). Com n = 3.770 e frequência alélica de 0,2 a 0,4, o EP esperado por alelo fica entre 0,023 e 0,029 DP. O MDE (80%, α = 0,05) fica entre 0,066 e 0,081 DP, ou seja, de um quinto a um quarto do efeito do códon 129. **Passa.** |
| Novidade | Hummerich 2024 não publica IC nem teste de equivalência por locus. É uma extensão quantitativa, não uma descoberta. |
| Destino | E (exploratório); passa a P se entrar no manuscrito |
| Limite de rodadas | 2 |

## Dados

- GCST90435377 (duração clínica) e GCST90435378 (idade de início), estatísticas completas do GWAS Catalog, baixadas com MD5 conferido contra o `md5sum.txt` do diretório e SHA-256 registrado. O arquivo grande não é versionado. O extrato das variantes usadas é versionado com o SHA-256 do arquivo de origem.
- Fenótipos transformados para distribuição aproximadamente normal pelos autores. O beta é lido em DP do fenótipo transformado. Se as colunas do arquivo não permitirem essa leitura (por exemplo, sem `beta` ou `standard_error`), a análise usa só z e p, declara isso no relatório, e o critério de equivalência passa a z (abaixo).

## Variantes (fixadas aqui)

| Locus | Variante | Fonte da escolha |
|---|---|---|
| PRNP (controle positivo) | rs1799990 | Códon 129. Tem de reproduzir p ≈ 3,45×10⁻³⁶ e beta ≈ 0,34 na duração (Hummerich 2024). Se não reproduzir, **nada** é reportado antes de achar a causa |
| STX6 | rs3747957 | Índice de Jones 2020 e Küçükali 2025 (S1) |
| GAL3ST1 | rs2267161 | Índice (S1) |
| PDIA4 (subgenômico) | rs9065 | Índice (S1) |
| BMERB1 (subgenômico) | rs6498552 | Índice (S1) |

**Alelo de referência:** o **alelo de risco** do GWAS caso-controle (OR > 1), harmonizado por posição, REF e ALT (GRCh38 nos dois lados, ou rsID mais alelos se o arquivo não trouxer GRCh38). Variante ausente: usar o proxy com maior r² ≥ 0,8 no 1000G EUR, declarado no relatório. Sem proxy, o locus fica "não avaliável".

## Análises e regras de decisão

| # | Análise | Regra |
|---|---|---|
| D1 | Beta por alelo de risco, IC 95%, p, para cada locus de risco × {duração, início}: 4 loci × 2 fenótipos = 8 testes | "Detectado" se q de BH < 0,05 na família de 8 |
| D2 | Equivalência: margem **±0,10 DP por alelo** (cerca de 30% do efeito aditivo do códon 129) | "Efeito excluído" se o IC 95% (mais conservador que os 90% do TOST) ficar inteiro dentro de ±0,10. Caso contrário, "não detectado; MDE = x". Nunca "sem efeito" fora dessa regra |
| D3 | Controle positivo rs1799990 | Reproduz se p < 10⁻³⁰ e beta com o sinal e a ordem de grandeza publicados |

Se o arquivo não tiver beta: D2 usa z, com margem equivalente a 0,10 DP convertida por `z_margem = 0,10 / EP_esperado`, e o EP esperado é calculado de n e da frequência do alelo, declarado no relatório.

## O que este plano NÃO pode concluir

- **Viés de evento índice.** Os dados são só de casos. Um alelo de risco pode se associar à progressão por seleção (condicionar no adoecimento). Com OR de 0,84 a 1,19, esse viés é pequeno, mas um efeito pequeno detectado não pode ser separado dele.
- Os casos de Hummerich se sobrepõem aos de Jones 2020 (mesmo consórcio). Não é replicação do risco.
- Genética ao longo da vida não equivale a intervenção farmacológica depois do início.
- Nada sobre causalidade ou clínica.
