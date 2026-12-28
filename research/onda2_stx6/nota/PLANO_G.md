# Plano G: a segunda sonda de STX6 no microarray, fixado antes de rodar o coloc.susie

**Data:** 28/12/2026. **Por quê:** a plataforma Illumina HT-12 mede STX6 com **duas** sondas, ILMN_2157951 e
ILMN_1777915. Todas as análises do Fairfax, do Kim-Hellmuth e do CEDAR neste repositório usam só a primeira (a
mesma do Open Targets), e nenhum texto dizia que havia outra. A omissão foi achada em 28/12/2026, numa auditoria dos
dados contra as fontes, depois da versão 1 do manuscrito (doi:10.5281/zenodo.25619566).

## O que já tinha sido visto quando este plano foi escrito

Não é uma análise cega. Na auditoria, `../scripts/stx6_mieloide_vs_cerebro.py` já tinha rodado com a segunda sonda no
Fairfax (coloc ABF de um sinal, p12 10⁻⁵; z no líder do GWAS, alelo de risco):

| Fairfax | PP.H3 | PP.H4 | z no líder |
|---|---|---|---|
| repouso | 0,999 | 0,000 | −3,64 |
| IFNγ 24 h | 0,021 | 0,979 | −7,42 |
| LPS 2 h | 0,022 | 0,965 | −4,27 |
| LPS 24 h | 0,027 | 0,471 | −2,75 |

**Não** tinham sido vistos: nenhum resultado de SuSiE, coloc.susie, condicional, simulação ou contraste com esta
sonda; a posição da sonda no gene; nada dela no CEDAR nem no Kim-Hellmuth.

## Papel da segunda sonda

Análise de **sensibilidade**. A sonda principal continua a ILMN_2157951, escolhida antes; ela não é trocada, qualquer que
seja o resultado. As duas sondas vêm das mesmas pessoas e dos mesmos chips: concordância entre elas não é replicação.

## Perguntas e regras (as mesmas do `PLANO.md`, sem mudar limiar)

- **G1 (primária).** A grade de 24 configurações (análise A) no Fairfax LPS 2 h, com a segunda sonda. **Robusta** se
  PP.H4 ≥ 0,8 nas 24; **frágil** se < 0,8 em alguma; **sem resposta** se falta conjunto credível em alguma. A mesma
  regra classifica as outras três condições.
  - Se robusta: o manuscrito diz que a colocalização do LPS 2 h se mantém com as duas sondas.
  - Se frágil ou sem resposta: o manuscrito diz, no resumo e na conclusão, que ela depende da sonda.
- **G2.** Condicional no líder do GWAS (análise B) nas quatro condições: |z| ≥ 3 efeito próprio; < 2 explicado por outra
  variante; entre 2 e 3 indeterminado.
- **G3.** Poder (análise C, cenário S1, 200 réplicas, mesma semente) no LPS 2 h e no IFNγ, com o z desta sonda. Um
  resultado sem colocalização só pesa contra a variante comum se o poder for ≥ 0,8.
- **G4.** Contrastes estímulo − repouso (análise D) nos três pares do Fairfax: interação se |z| ≥ 3 com ρ = 0.
- **G5.** O teste pós-hoc do RELATORIO §5c (condicionamento comum em 180.994.590 + 181.012.797, SD_y, Benjamini-Hochberg em
  três contrastes) repetido sem mudar nada. **Sustenta** o da primeira sonda se o contraste LPS 2 h − repouso tiver o mesmo
  sentido e p BH < 0,05.
- **G6.** Posição da sonda e variantes dentro dela (`e_sonda.py`): há variante com MAF ≥ 1% no 1000G? Se houver, a sonda
  fica marcada como suspeita e o r² dessa variante com o líder do GWAS é relatado.
- **G7.** Release 8: a segunda sonda no Fairfax, no CEDAR e no Kim-Hellmuth (n = 96, alelos documentados). Descritivo: z no
  líder, PP.H4 do ABF e coloc.susie padrão (L = 10, cobertura 0,95, pureza 0,5, p12 5×10⁻⁶). **Previsão:** no Kim-Hellmuth,
  z negativo no líder depois do LPS (90 min e 6 h).

O arquivo original do Kim-Hellmuth (n = 134, três de cerca de 1,4 GB) não é relido para esta sonda; o release 8 traz o
mesmo estudo com 96 pessoas.

## Relato

Tudo o que está em G1–G7 entra no relatório e no manuscrito, favorável ou não. O que for feito fora desta lista entra
marcado como **pós-plano**.
