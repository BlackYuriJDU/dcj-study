# Códon 129 com contagens publicadas: o teto de prevenção se mantém

**Data:** 23/12/2026 · **Issue:** #76 · **Plano:** [PLANO.md](PLANO.md), commitado antes de rodar · **Rótulo:** extensão (troca de uma entrada).
Sem revisão humana.

## 1. Resposta curta

- Trocar os riscos modelados por genótipos contados (309 casos e 970 controles do Reino Unido) quase não muda o resultado. O 1% de maior risco tem
  **2,17 vezes** o risco médio (IC 95% 1,96 a 2,87; antes 2,07), e um ensaio de 5 anos nesse grupo precisaria de **1,6 milhão** de pessoas (1,2 a 1,8 milhão).
  Pela regra do plano, a conclusão **se mantém**: não dá para recrutar um ensaio de prevenção da sCJD só por genótipo.
- Os riscos do modelo sombra (MM 2,62; VV 3,10) caem dentro dos IC contados, e as contagens preveem os dois z do GWAS. O modelo é compatível com
  genótipos observados.
- **Isto não é uma amostra independente do GWAS.** Os casos vêm da vigilância do Reino Unido, que também contribuiu para o GWAS.

## 2. Resultados

| Controles | MM contra MV (IC 95%) | VV contra MV (IC 95%) | modelo sombra (2,62; 3,10) nos IC? |
|---|---|---|---|
| somados (970) | 2,81 (2,06 a 3,84) | 3,44 (2,29 a 5,17) | sim; sim |
| só UK DNA (192) | 2,69 (1,79 a 4,05) | 5,18 (2,70 a 9,94) | sim; sim |
| só doadores escoceses (778) | 2,85 (2,07 a 3,91) | 3,17 (2,09 a 4,81) | sim; sim |

| Riscos do códon 129 | RR médio no 1% de maior risco (IC 95%) | participantes, em milhões (IC 95%) | AUC |
|---|---|---|---|
| modelo sombra (publicado) | 2,07 | 1,68 | 0,632 |
| **contagens, controles somados** | **2,17 (1,96 a 2,87)** | **1,60 (1,21 a 1,77)** | 0,641 |
| contagens, só UK DNA | 3,15 (2,06 a 5,26) | 1,10 (0,66 a 1,69) | 0,658 |
| contagens, só doadores escoceses | 2,08 (1,94 a 2,69) | 1,67 (1,29 a 1,79) | 0,638 |

| Controles somados: z que o GWAS deveria ver | previsto (IC 95%) | observado |
|---|---|---|
| aditivo do rs1799990 (alelo Val) | −6,7 (−14,7 a 1,9) | −7,9 |
| modelo heterozigoto, em módulo | 26,6 (20,1 a 32,7) | 24,8 |

- **A sensibilidade que não passa.** Com só os 192 controles UK DNA, a estimativa vai a 3,15 e o IC desce a 0,66 milhão de participantes. São 15 pessoas VV nesse
  grupo, e o artigo não acha diferença entre os dois grupos de controle (p 0,185). Mesmo ali o ensaio pediria centenas de milhares de pessoas.
- O z aditivo é previsto com muita folga: MM e VV têm riscos parecidos, então quase tudo se cancela no modelo aditivo.

## 3. Limites

- Provável sobreposição de casos com o GWAS. Isto tira a dependência do **modelo**, não a da **amostra**.
- Um país, 309 casos sequenciados (o artigo os compara com os 647 da vigilância: p 0,582). Razão de chances usada como risco relativo, o que vale para doença rara.
- O item 1 do plano não era cego: as razões de chances já tinham sido vistas. As contas do teto e do modelo sombra, não.
- *STX6*, *GAL3ST1*, risco de vida e incidência são os do cálculo original, com os mesmos limites. Nada aqui é risco individual.
- A frequência do alelo de risco do *GAL3ST1* herdada do cálculo original é a do outro alelo (`CORRECOES.md`, 23/12/2026). Com a certa, o RR do 1% de maior risco vai de
  2,17 a 2,15; a conclusão não muda.

## 4. Fonte e reprodução

Bishop et al. 2009, BMC Med Genet 10:146, Tabelas 2 e 3 ([doi:10.1186/1471-2350-10-146](https://doi.org/10.1186/1471-2350-10-146), PMC2806268; localizado pelo PubMed).

```bash
.venv/bin/python -I research/onda3_codon129_contagens/scripts/analise.py   # segundos, sem o GWAS
```
