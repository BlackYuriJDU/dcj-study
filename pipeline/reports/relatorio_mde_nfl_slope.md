# MDE do NfL em sCJD como função da correlação intra-sujeito

*`relatorio_mde_nfl_slope.md` — gerado por `pipeline/scripts/mde_nfl_slope.py` em 2026-10-28. Reprocessa o item R2 do relatório de biomarcadores sem adicionar nenhum dado novo.*

## 1. O que foi resolvido e o que não foi

**Resolvido (negativo):** a referência *Millesi 2024, Sci Transl Med* — citada como alvo da v2 do relatório anterior — **não existe**. Busca no PubMed por autor `Millesi` combinado a CJD, príon ou neurofilamento retorna 0 resultados. O item é encerrado como referência fantasma, não como pendência.

**Resolvido (positivo):** o Thompson 2018 publica o sub-estudo longitudinal (6 pacientes, 16 amostras, 49–685 dias) **apenas como Figura 4**, sem valores por paciente, sem slope e sem tempo de duplicação. Não há, portanto, o que extrair do texto — a lacuna é tipográfica, não de acesso.

**Não resolvido, e agora com nome:** o SD do slope de NfL em sCJD continua sem publicação. O que segue mostra quanto essa ausência custa.

## 2. Dispersão de base

Da mediana e do IQR de Thompson (296,6 pg/mL; IQR 193–436), assumindo log-normalidade:

```
sigma_log(NfL) = ln(436/193) / 1.349 = 0.6041
```

## 3. A suposição que estava implícita

O cálculo anterior usava `MDE = 2,80 · sigma · sqrt(2/n)` com sigma = 0.604. Para um desenho longitudinal, a dispersão que importa é a da **mudança intra-sujeito**:

```
sigma_delta = sigma_log * sqrt(2(1 - rho))
```

onde `rho` é a correlação entre baseline e follow-up. Igualar `sigma_delta = sigma_log` exige **rho = 0,5**. Ou seja: o número anterior (+61% com n=25) vale *se e somente se* a correlação intra-sujeito for 0,50 — e isso nunca foi dito.

Verificação: com rho=0,50, o MDE em n=25 reproduz 1.614 — idêntico ao antigo (1.614). A conta antiga estava certa para rho=0,5, e só para rho=0,5.

## 4. Sensibilidade

Razão de NfL detectável (α=0,05 bilateral, poder 80%, 1:1):

| rho | sigma_delta | n=25 | n=50 | n=100 | n/braço p/ −30% | n/braço p/ −50% |
|---|---|---|---|---|---|---|
| 0.00 | 0.854 | 97% | 61% | 40% | 91 | 24 |
| 0.25 | 0.740 | 80% | 51% | 34% | 68 | 18 |
| 0.50 | 0.604 | 61% | 40% | 27% | 46 | 12 |
| 0.75 | 0.427 | 40% | 27% | 18% | 23 | 6 |
| 0.90 | 0.270 | 24% | 16% | 11% | 10 | 3 |

Leitura: a escolha de rho move o n necessário para detectar −30% de **10 a 91 por braço** — um fator de 9. É esse intervalo, e não um número único, que a literatura atual não permite fechar.

## 5. O que isso implica para ION717 / PRiSM

- Com rho=0,5 (a suposição antiga, agora explícita), −30% de NfL é detectável com ~46 por braço.
- Se a correlação for baixa (rho=0), sobe para ~91 por braço.
- Se for alta (rho=0,9, plausível num biomarcador de curso lento), cai para ~10.

O campo não pode escolher entre esses cenários com dados públicos. Enquanto não houver SD de slope publicado, qualquer cálculo de poder para NfL como endpoint farmacodinâmico carrega essa incerteza — e declará-la é mais útil do que fingir um número.

## 6. O que fecharia a lacuna

1. **Digitalização da Figura 4 de Thompson 2018** — 6 trajetórias, 16 pontos. Dá um SD de slope com n=6: grosseiro, mas é o único público, e seria honestamente rotulado como tal.
2. **Release público de `mgh_prnp_freeze2`** (Minikel) — dados longitudinais reais, hoje sob pedido a investigadores qualificados.
3. **Coorte longitudinal ≥50 pacientes** com NfL seriado (R2 original).

## 7. Repro

```bash
python3 pipeline/scripts/mde_nfl_slope.py
```

Saída: este arquivo + `pipeline/data/mde_nfl_slope.json`.

## 8. Fontes

- Thompson AGB et al. *Neurofilament light chain and tau concentrations are increased in sporadic Creutzfeldt-Jakob disease and reflect rate of disease progression.* J Neurol Neurosurg Psychiatry 2018. PMID [29487167](https://pubmed.ncbi.nlm.nih.gov/29487167/) · [PMC6109239](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6109239/)
- Busca de verificação: PubMed, autor `Millesi` × {Creutzfeldt-Jakob, prion, neurofilament} → 0 resultados (2026-10-28).
