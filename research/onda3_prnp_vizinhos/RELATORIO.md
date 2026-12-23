# rs17327121 no cerebelo não é um instrumento específico de PRNP

**Data:** 23/12/2026 · **Issue:** #77 · **Plano:** [PLANO.md](PLANO.md), commitado antes dos dados · **Rótulo:** extensão.
Sem revisão humana.

## 1. Resposta curta

- **A variante mexe em vários genes ao mesmo tempo.** No GTEx v10, o alelo T que baixa PRNP no cerebelo (z −15,32) baixa
  também SLC23A2 (z −8,51), com a mesma variante no topo e PP.H4 1,00. No hemisfério cerebelar o mesmo vale para SLC23A2,
  RASSF2 (z −6,36) e PRND (z −12,91), todos com PP.H4 1,00.
- **Consequência.** A razão de Wald de [`../onda2_prnp/`](../onda2_prnp/RELATORIO.md) supunha um instrumento sem pleiotropia, "o que
  não foi verificado". Foi verificado agora, e a suposição **falha**. O OR de 0,93 a 0,94 por DP não pode ser lido como efeito
  da expressão de PRNP. Continua valendo o que não depende dela: a variante não mostra associação clara com sCJD.
- **O eQTL em si se confirma** no v10, com efeito em PRNP de −0,97 SD (IC 95% −1,10 a −0,85). Não é replicação: o v10 inclui os
  doadores do v8.

## 2. Resultado por gene (Q0 e Q1)

Efeito por cópia do alelo T, em SD. Confirmatório: PRND, RASSF2 e SLC23A2 no **cerebelo**, p < 0,0167. O hemisfério cerebelar é
consistência: são em boa parte as mesmas pessoas.

<!-- tabela:genes -->
| Tecido | Gene | z do alelo T | p | efeito em SD (IC 95%) | coloc com PRNP: PP.H3 / PP.H4 | Classe |
|---|---|---|---|---|---|---|
| cerebelo | SLC23A2 | −8,51 | 2,6×10⁻¹⁵ | −0,67 (−0,83 a −0,52) | 0,00 / 1,00 | pleiotropia por variante compartilhada |
| cerebelo | RASSF2 | −4,64 | 6,0×10⁻⁶ | −0,40 (−0,57 a −0,23) | 0,26 / 0,73 | associado, coloc indeterminado |
| cerebelo | PRNP | −15,32 | 1,0×10⁻³⁶ | −0,97 (−1,10 a −0,85) | — | controle positivo |
| cerebelo | PRND | — | — | — | — | não testável (sem linhas) |
| hemisfério cerebelar | SLC23A2 | −7,05 | 1,9×10⁻¹¹ | −0,58 (−0,74 a −0,42) | 0,00 / 1,00 | pleiotropia por variante compartilhada |
| hemisfério cerebelar | RASSF2 | −6,36 | 1,0×10⁻⁹ | −0,53 (−0,70 a −0,37) | 0,00 / 1,00 | pleiotropia por variante compartilhada |
| hemisfério cerebelar | PRND | −12,91 | 3,0×10⁻²⁹ | −0,90 (−1,03 a −0,76) | 0,00 / 1,00 | pleiotropia por variante compartilhada |
| hemisfério cerebelar | PRNP | −12,37 | 1,9×10⁻²⁷ | −0,88 (−1,01 a −0,74) | — | controle positivo |
<!-- fim:genes -->

- **PRND não é testável no cerebelo** (sem linhas no arquivo), então o teste confirmatório dele não existe. O resultado do
  hemisfério é forte, mas secundário.
- **RASSF2 no cerebelo** está associado (p 6,0×10⁻⁶), e a colocalização com PRNP fica em PP.H4 0,73, abaixo da regra de 0,8:
  indeterminado. No hemisfério passa.
- **Exploratório.** Entre os outros genes da janela, TMEM230 e o lncRNA ENSG00000278595 seguem o mesmo padrão nos dois tecidos
  (q ≤ 2,3×10⁻⁴; PP.H4 ≥ 0,97). Todos no mesmo sentido: T baixa. É o padrão de uma variante reguladora regional, não de um
  efeito próprio de PRNP. Qual elemento ela altera não foi testado.

## 3. Transcritos de PRNP (Q2)

<!-- tabela:transcritos -->
| Método | Traço | variantes | z do alelo T | p | efeito em SD | coloc com o gene: PP.H3 / PP.H4 |
|---|---|---|---|---|---|---|
| exon | `ENSG00000171867.18_20_4699216_4701588` | 2444 | −15,11 | 5,0×10⁻³⁶ | −0,97 | 0,00 / 1,00 |
<!-- fim:transcritos -->

Só um exon de PRNP aparece no arquivo `.cc`, com o mesmo sinal do gene. Não há traço de PRNP em transcrito, txrevise nem
leafcutter do cerebelo, embora outros genes da janela apareçam ali. A pergunta "gene inteiro ou transcrito?" fica **sem resposta**
com estes arquivos: ausência no `.cc` não prova ausência de efeito.

## 4. Limites

- Um consórcio só (GTEx). Falta um conjunto de cerebelo independente.
- O ABF supõe uma variante causal por gene. PP.H4 1,00 aqui vem de o topo ser exatamente a mesma variante nos dois genes.
- Pleiotropia horizontal ou vertical não se distingue com estes dados. Para o instrumento basta que ela exista.
- Expressão de RNA em tecido pós-morte não é proteína. Nada aqui é causal nem clínico.

## 5. Desvios do plano

Nenhum nas regras. O leitor de parquet teve uma versão com parada antecipada que devolveu 0 linhas para o cerebelo. Isso foi
percebido porque PRNP não podia estar vazio; o leitor foi corrigido e tudo foi baixado de novo antes da análise.

## 6. Reprodução

```bash
python3 -I research/onda3_prnp_vizinhos/scripts/obter_r8.py   # rede e pyarrow; cerca de 5 min
python3 -I research/onda3_prnp_vizinhos/scripts/analise.py    # segundos, dos caches versionados
python3 -I research/onda3_stx6_r8/scripts/tabelas.py          # tabelas deste texto
```
