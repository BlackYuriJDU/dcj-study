# Revisão adversarial independente (Red Team / MAD)

Um agente revisor separado leu apenas as tabelas 01–08 e o plano, sem ver o raciocínio da análise, e listou problemas por gravidade. Abaixo, o que ele levantou e o que foi feito.

| # | Objeção do revisor | Resposta |
|---|---|---|
| 1 | O teste estímulo × repouso usava condicionamento assimétrico, e os betas não estão em SD comum (o se observado fica em 0,70–0,85 do esperado). | **Aceita.** Padronizei por condição (SD_y = mediana de se·√(2n·p(1−p))) e passei a usar como principal o condicionamento **comum** às quatro condições (tabelas 10 e 11). |
| 2 | O ρ estimado em 129 variantes de um só locus não mede sobreposição de amostras; a matriz é incoerente. | **Aceita.** O teste principal agora usa ρ = 0. Como as quatro condições vêm dos mesmos 432 doadores, a sobreposição real é positiva e ρ = 0 torna o teste conservador. Os p com ρ estimado ficam como exploratórios (tabelas 07 e 08). |
| 3 | O LD de referência pode não representar o Fairfax: z conjunto de ±13 no COJO do IFNγ. | **Parcialmente aceita.** O λ fica entre 0,003 e 0,012 e o kriging não marca nenhuma variante (tabela 13). Ainda assim, a inflação do COJO mostra instabilidade, e o modelo do IFNγ fica declarado como não resolvido. |
| 4 | No LPS 2 h, a variante 180940588 contraria a ideia de "sinal único". | **Aceita como ressalva.** Condicionada no líder, essa variante tem z de −3,37 no LPS 2 h (p ≈ 7e-4) e r² = 0,60 com o líder (tabela 12). Isso sugere um 2º sinal fraco ou um efeito de LD, mas ele não passa do limiar do COJO (1e-4). O coloc do LPS 2 h não muda. |
| 5 | O repouso condicionado não é informativo, e não uma prova de ausência. | **Aceita.** A redação passou a ser "não detectado". |
| 6 | O controle negativo era fraco, com variantes sem LD com o líder. | **Aceita.** Acrescentei um controle pareado em LD (r² de 0,1 a 0,6 com o líder; tabela 14): o z no líder muda pouco, como esperado. |
| 7 | A sonda HT-12 pode conter um SNP. | **Não verificável** com estes arquivos, porque falta a sequência da sonda. Fica como limitação. |
| 8 | Há vários caminhos possíveis, e o conjunto de condicionamento não foi pré-especificado. | **Aceita.** O conjunto comum foi escolhido depois de ver os dados (risco de HARKing). Isso fica declarado, e todas as versões estão nas tabelas. |
| 9 | Há variantes palindrômicas entre os sinais do COJO (180981696 G/C). | **Aceita como ressalva.** Esse sinal só aparece no COJO instável do IFNγ e não entra nas conclusões. |
| 10 | O Nedelec é de ancestralidade mista, então nenhuma condicional dele vale. | **Aceita.** |
