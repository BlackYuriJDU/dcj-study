# rs17327121 no cerebelo: genes vizinhos e transcritos de PRNP — plano (fixado antes dos dados)

**Data:** 23/12/2026 · **Base:** `main` em c5bac8c · **Issue:** #77. **Estado:** escrito e commitado **antes** de ler
qualquer valor de rs17327121 em outro gene ou em transcritos de PRNP.

## 1. Pergunta

`../onda2_prnp/RELATORIO.md` usa rs17327121 (b37 chr20:4.594.532, alelo T, r² 0,003 com o códon 129) como instrumento da
expressão de PRNP no cerebelo e deixa por conferir a ausência de pleiotropia. (Q1) A variante também muda a expressão dos
vizinhos? (Q2) O efeito em PRNP é do gene inteiro ou de um transcrito, exon ou junção?

## 2. Dados

eQTL Catalogue r8 de verdade (`eQTL/r8/sumstats/`, parquet, 09/2026), GTEx **v10** cerebelo: expressão QTD000166 (n 263),
exon QTD000167, transcrito QTD000168, txrevise QTD000169, junções (leafcutter) QTD000170; e hemisfério cerebelar QTD000161
(276). O projeto usou o v8 (n 209, z de PRNP −11,18). O v10 inclui os doadores do v8, e o hemisfério vem em boa parte das
mesmas pessoas: nenhum dos dois é replicação independente. Janela: chr20:4.419.354–4.969.354 (b38), a mesma do projeto. O
alvo em b38 é 4.613.886.

## 3. Testes e regras

- **Q0 (controle positivo).** rs17327121 em PRNP no v10: z < −5 com o alelo T. Se falhar, para tudo.
- **Q1 (confirmatório).** z bicaudal de rs17327121 em PRND, RASSF2 e SLC23A2 no cerebelo (QTD000166). Bonferroni com 3 testes
  (p < 0,0167). Com 2p(1−p) ≈ 0,48 e n 263, o efeito mínimo detectável com poder 0,8 é ≈ 0,29 SD (o efeito em PRNP é 0,72). Gene sem
  linhas no arquivo (não expresso) é "não testável", não "sem efeito".
  - p < 0,0167: há associação com o vizinho. Segue-se coloc ABF (p12 = 5×10⁻⁶) entre o eQTL do vizinho e o de PRNP:
    PP.H4 ≥ 0,8 = mesmo sinal (**pleiotropia por variante compartilhada**); PP.H3 ≥ 0,8 = **sinais diferentes**, LD parcial; resto,
    indeterminado.
  - p ≥ 0,0167: reporta-se o IC 95%. **Sem pleiotropia relevante nesse gene** só se o IC couber em ±0,29 SD; senão, indeterminado.
- **Q1b (exploratório).** Todos os outros genes da janela, Benjamini-Hochberg; e o hemisfério cerebelar, como consistência.
- **Q2 (exploratório).** Nos arquivos `.cc` (só os traços com sinal em cis de cada grupo; ausência ali **não** prova ausência de
  efeito), os traços de PRNP em exon, transcrito, txrevise e leafcutter: z de rs17327121, Bonferroni dentro de cada método, e coloc
  ABF com o eQTL do gene. **Efeito do gene inteiro** se os exons de PRNP testados forem no mesmo sentido (T baixa); **de
  transcrito** se houver sentidos opostos com p corrigido < 0,05.
- **Consequência para a razão de Wald.** Pleiotropia em Q1 vira ressalva do instrumento em `onda2_prnp`; ausência com IC estreito
  retira parte da ressalva só para esses genes. A razão não é recalculada aqui.

## 4. Já visto

Todo o `onda2_prnp` (só PRNP, nível de gene, v8). Metadados e nomes de arquivos do r8. Nenhum valor de outro gene ou de transcritos.

## 5. Limites

Associação com expressão em tecido pós-morte não é efeito na proteína nem causalidade. O que sair desta lista entra como
**pós-plano**.
