# Nota de reanálise STX6 × mieloides estimulados — plano de análise (fixado antes de rodar A–D)

**Data:** 14/12/2026 · **Base:** `main` em aace0ef · **Estado:** plano escrito e commitado antes de qualquer
execução das análises A–D abaixo. Os resultados de E4b (`../RELATORIO.md`, ABF e coloc.susie com L = 10,
cobertura 0,95, pureza 0,5) já são conhecidos; este plano não é um pré-registro cego. Ele fixa as perguntas,
os conjuntos, as regras de decisão e os limiares antes de ver os números novos.

## 0. Declaração de HARKing e pós-hoc

- O bloco estimulado foi escolhido depois de ver o Open Targets 26.12 (RELATORIO §0). Nada nesta nota
  transforma esse bloco em confirmatório.
- A hipótese "eQTL de resposta" nasceu dos próprios dados de E4b. A nota pode no máximo **testar se ela
  sobrevive a tentativas de refutação**; não pode "confirmá-la".
- Qualquer análise que não esteja listada aqui e for feita depois entra na nota marcada como **pós-plano**.

## 1. Pergunta (PECO) e critérios FINER

- **P:** europeus do GWAS de sCJD GCST90001389 (n 17.679); doadores dos estudos de eQTL de monócitos e
  macrófagos do eQTL Catalogue r8 (Fairfax, Nedelec, Alasoo, Quach) e cérebro (CommonMind, ROSMAP, BrainSeq).
- **E:** alelo de risco no sinal de 1q25 (líder b37 180.961.245, alelo A, p 7,5×10⁻⁹).
- **C:** alelo de não risco; e, para a interação, a mesma pessoa/conjunto sem estímulo.
- **O:** expressão de STX6 (z do eQTL) e probabilidade posterior de variante causal compartilhada (PP.H4).
- **FINER:** factível só com dados públicos já em cache; interessante porque inverte o sentido entre cérebro e
  célula estimulada; novo só se a literatura (E) não descrever isso; ético (dados agregados públicos);
  relevante porque decide se a nota curta deve dizer "eQTL de resposta" ou "achado de um conjunto".

## 2. Perguntas e regras de decisão

| # | Pergunta | Análise | Regra (fixada aqui) |
|---|---|---|---|
| Q1 | A colocalização do Fairfax LPS 2 h é robusta às escolhas do SuSiE? | **A**: grade L ∈ {5, 10}, cobertura ∈ {0,95; 0,99}, pureza mínima ∈ {0,5; 0 (sem filtro)}, p12 ∈ {10⁻⁵; 5×10⁻⁶; 10⁻⁶}, em todos os 19 conjuntos com pares (3 cérebro + 16 mieloides). | **Robusta** se PP.H4 máximo ≥ 0,8 em todas as 24 configurações; **frágil** se < 0,8 em alguma; **sem resposta** se algum traço não tem conjunto credível. A mesma regra classifica cada conjunto. |
| Q2 | Em IFNγ, Salmonella e Listeria, o eQTL no líder do GWAS é um sinal próprio ou sombra de outra variante? | **B**: análise condicional de uma variante por vez (estilo COJO, z e LD do painel): z do eQTL no líder do GWAS condicionado ao líder do eQTL (e a cada líder de CS do eQTL), e z do eQTL no líder do eQTL condicionado ao líder do GWAS. Controle positivo: Fairfax LPS 2 h e cérebro. | \|z_cond(líder GWAS)\| ≥ 3 → **efeito próprio** no líder do GWAS; < 2 → **explicado por outra variante**; entre 2 e 3 → **indeterminado**. |
| Q3 | Se a variante causal fosse a mesma, o SuSiE recuperaria H4 com esses n e esse LD? (a queda ABF→SuSiE é informativa?) | **C**: simulação com LD do painel e n real. S1: variante causal do eQTL sorteada pela PIP do conjunto credível do GWAS; λ = z observado do eQTL no líder do GWAS. S2: variante causal = líder do eQTL observado, λ = z observado nele. 200 réplicas por conjunto e cenário em Fairfax LPS 2 h (controle), IFNγ, Listeria e Salmonella. O ajuste do GWAS é o real. | Poder = fração de S1 com PP.H4 máx ≥ 0,8. **Queda informativa** se poder ≥ 0,8 (o nulo observado pesa contra variante comum); **queda não informativa** se poder < 0,5 (resultado vira "indeterminado", não "refutado"); entre 0,5 e 0,8, **parcialmente informativa**. Falso positivo = fração de S2 com PP.H4 ≥ 0,8; deve ser ≤ 0,05 para a regra valer. |
| Q4 | O efeito no líder do GWAS depende do estímulo (eQTL de resposta)? | **D**: z_int = (b_estim − b_naive)/√(se²_estim + se²_naive − 2ρ·se_estim·se_naive) no líder do GWAS, por estudo: Fairfax (naive × LPS 2 h, LPS 24 h, IFNγ), Nedelec (naive × Listeria, Salmonella), Alasoo (naive × IFNγ, Salmonella), Quach (naive × LPS 6 h): 8 contrastes. ρ ∈ {0; 0,3; 0,5} e ρ estimado pela correlação dos z em variantes com \|z\| < 2 nos dois conjuntos. | **Interação** se \|z_int\| ≥ 3,0 (≈ Bonferroni para 8 contrastes) com ρ = 0, que é conservador para ρ > 0. Dois estudos com \|z_int\| ≥ 3 e o mesmo sentido → "eQTL de resposta replicado"; um → "de um estudo". |
| Q5 | Isso já foi descrito? | **E**: PubMed + OpenAlex: STX6 com monocyte/macrophage/microglia/LPS/interferon/response eQTL/context-specific; e Küçükali 2025, Jones 2020 e 2024, Fairfax 2014, Nedelec 2016 lidos para essa pergunta. | Alegação de novidade só se nenhuma fonte primária descrever o eQTL de resposta de STX6 ligado ao risco de sCJD. Open Targets já mostra a colocalização (RELATORIO §3): a novidade possível é só a análise escrita. |

## 3. Detalhes técnicos fixados

- Entrada: os mesmos arquivos de E4b (`../dados/`, `../dados_estimulados/`, caches cerebrais de `pipeline/data`),
  a mesma harmonização (`pipeline/lib/harmoniza.py`), offset b38→b37 constante e LD de 503 europeus do 1000G
  (`pipeline/data/ld_1000g_eur_stx6.tsv.gz`). n do metadata r8 (para o Fairfax e o Nedelec é o n real dos arquivos;
  o cérebro GTEx fica fora, como em E4b §5b).
- SuSiE-RSS e coloc.susie: `pipeline/lib/susie_rss.py` (conferido contra susieR 0.14.2 / coloc 5.2.3).
- Condicional (B): z_j|l = (z_j − r_jl·z_l)/√(1 − r²_jl), r do painel. Com |r| > 0,95 a condicional não é
  definida e a variante é reportada como "em LD perfeito".
- Simulação (C): z ~ N(λ·R[:, c], R), R com reforço diagonal de 10⁻⁶ para a decomposição. Semente fixa 20261214.
- Interação (D): β e EP no alelo de risco; os β do eQTL Catalogue estão em escala de expressão normalizada por
  conjunto, então o contraste compara efeitos padronizados dentro do mesmo estudo; o sentido é o que importa.

## 4. Relato

- Itens STREGA aplicáveis a reanálise de estatística resumida (fontes, build, alelos, LD, QC, n, testes múltiplos).
- Cada alegação com tipo (reprodução, reanálise, extensão, hipótese) e certeza estilo GRADE
  (alta, moderada, baixa, muito baixa), com as razões de rebaixamento (pós-hoc, um estudo, LD de painel,
  microarray de uma sonda, sobreposição de doadores).
- Revisão adversária independente (red team) antes de abrir o PR; pacote cego para o Claude Science
  (conferência independente pelo Arthur), sem gabarito.
- Nada é publicado sem o Arthur aprovar.
