# O nosso fine-mapping e a nossa colocalização contra os números de Küçükali 2025

*23/12/2026. Rótulo: **reprodução**. Conferência feita depois de conhecer os dois lados, sem plano prévio. A primeira versão, do mesmo dia, dizia "12 dos 13": contava a faixa do cérebro
em bloco duas vezes, uma por tecido.*

**Pergunta.** Küçükali et al. analisaram o mesmo GWAS com outro programa (FINEMAP) e publicaram números por locus. Os nossos batem?

**Resposta.** Os 11 valores pontuais comparáveis batem. A faixa que o artigo dá para o cérebro em bloco contém o nosso ROSMAP, e contém o nosso GTEx
frontal só quando usamos o arquivo mais novo. Gene a gene, o depósito do artigo conta a mesma história que a nossa nos três loci, com uma ressalva sobre o *KIAA1614*.

<!-- tabela -->
| Item | Artigo | Aqui | Bate? |
|---|---|---|---|
| STX6: SNPs com p ≤ 5e-8 | 23 | 23 | sim |
| STX6: tamanho do conjunto credível de 95% | 22 | 22 | sim |
| STX6: maior probabilidade posterior (%) | 5,7 | 5,8 | sim |
| GAL3ST1: SNPs com p ≤ 5e-8 | 2 | 2 | sim |
| GAL3ST1: probabilidade de rs2267158 (%) | 57,8 | 57,8 | sim |
| GAL3ST1: probabilidade de rs2267161 (%) | 42,2 | 42,2 | sim |
| PRNP: SNPs com p ≤ 5e-8 | 16 | 16 | sim |
| PRNP: tamanho do conjunto credível de 95% | 4 | 4 | sim |
| PRNP: maior probabilidade posterior (%) | 29,8 | 29,8 | sim |
| PRNP: menor probabilidade no conjunto (%) | 18,3 | 18,3 | sim |
| STX6 × oligodendrócito (Bryois): PP.H4 (%) | 97,7 | 97,8 | sim |
<!-- fim -->

"Bate" = diferença de até uma unidade na última casa publicada.

**A faixa do cérebro em bloco.** O artigo dá PP.H4 de *STX6* entre 94,3% e 98,0% em 10 regiões. Os métodos listam 6 do AMP-AD (ROSMAP entre elas) e 4 do GTEx v8 (córtex frontal
entre elas).

| Conjunto daqui | PP.H1 | PP.H3 | PP.H4 | Na faixa? |
|---|---|---|---|---|
| ROSMAP DLPFC (n 560) | 0,0 | 2,1 | 97,9 | sim |
| GTEx v8, córtex frontal (n 175) | 25,2 | 4,6 | 70,2 | não |
| GTEx v10, córtex frontal (n 268) | 0,0 | 2,2 | 97,8 | sim |

## O que isso mostra

- **Confirma por fora as duas correções de hoje** ([`CORRECOES.md`](../../CORRECOES.md)). No *GAL3ST1* o artigo resolve o sinal em duas variantes comuns, rs2267158 e rs2267161, com as
  mesmas probabilidades que temos. O nosso texto dizia que a primeira estava fora do 1000 Genomes. No *STX6*, as 22 variantes do conjunto de 95%
  têm todas r² ≥ 0,8 com o líder, então esse cluster não podia ter só 90,5% da massa.
- **O artigo já estava na nossa lista de referências.** Comparar com ele antes teria pego o erro em agosto.
- *KIAA1614*: o artigo descreve a evidência para outros genes do locus, *KIAA1614* entre eles, como limitada. É o que achamos (PP.H3 0,9997). Jiang 2024 o põe entre os candidatos mais
  fortes, por outro método, e essa discordância continua.

## O que não bate

O córtex frontal do GTEx v8 dá 70,2% aqui e pelo menos 94,3% no artigo. O que falta no nosso número é poder, não concordância: 25,2% vão para "não há eQTL detectável" (H1) e só
4,6% para "variantes diferentes" (H3). Com mais pessoas (GTEx v10, arquivo do release 8 do eQTL Catalogue baixado na onda 3), o mesmo tecido dá 97,8%.

O artigo já chega lá com o v8: no depósito, o córtex frontal do GTEx v8 é justamente o menor valor da faixa, 94,3%, com só 0,6% em H1. Não é o desvio-padrão suposto para a
expressão: com o estimado, o nosso cai para 60,6%. A janela maior do artigo (4.228 variantes) também não explica, porque os dois discordam na força do eQTL (H1), não em qual
variante. O artigo usa os eQTL do próprio GTEx e nós os do eQTL Catalogue, com outra normalização. É a explicação mais provável, mas não a testamos com os arquivos do GTEx. A
meta-análise das cinco coortes não depende disso (PP.H4 0,98 sem os dois GTEx).

## Gene a gene, no depósito do artigo

Os autores depositaram o PP.H4 de todos os genes ([doi:10.5281/zenodo.12507355](https://doi.org/10.5281/zenodo.12507355), CC BY 4.0). As linhas de cinco genes dos três loci estão em
`dados/deposito_loci.tsv`: 11 conjuntos de tecido em bloco ou microglia, 13 de tipos celulares e 1 de proteína. Gene ausente de um conjunto não foi testado lá.

| Gene | PP.H4 no depósito (%) | Aqui |
|---|---|---|
| *STX6* | 94,3 a 98,0 nas 10 regiões em bloco; 97,7 no oligodendrócito; 99,2 na proteína (ROSMAP); até 36,8 nos outros 13 conjuntos | 98,0 na meta; 97,8 no oligodendrócito; até 58,9 nos outros tipos |
| *KIAA1614* | **97,8** no temporal da Mayo, 84,7 e 72,7 em dois córtices do GTEx v8; 0,0 no ROSMAP; 4,1 a 54,9 nas outras seis regiões | 80,9 no GTEx frontal; 0,0 no ROSMAP e na meta |
| *GAL3ST1* | no máximo 8,6 em 13 conjuntos | sem eQTL testado |
| *TCN2* | no máximo 34,1; 0,0 no ROSMAP (H3 100,0) | sem eQTL testado |
| *PRNP* | no máximo 30,2 em RNA; 41,1 na proteína, com H1 de 58,2 | sem colocalização (onda 2) |

- ***KIAA1614* não está descartado.** O resumo do artigo chama a evidência de limitada, e na soma das coortes ela é. Mas em três das dez regiões o PP.H4 passa de 70%, e num deles chega ao
  mesmo nível do *STX6*. A leitura "o sinal aponta para o *STX6*" vem da meta-análise e do modelo de vários sinais, não de todos os tecidos.
- ***GAL3ST1* não colocaliza com expressão em lugar nenhum.** Combina com o sinal passar por uma variante que muda a proteína (rs2267161), e não pela quantidade de RNA. É ausência de
  prova, não prova de ausência: em 12 dos 13 conjuntos a maior parte da massa está em "não há eQTL detectável" (H1).

## Limites

- É o **mesmo** GWAS. Concordar mostra que as contas estão certas, não que o achado se repete em outras pessoas.
- Os dois métodos supõem coisas parecidas quando há um só sinal forte no locus, então a concordância era esperada.
- Da parte por gene, só os cinco genes dos três loci foram comparados. O TWAS e o PWAS do depósito não foram usados.

## Fonte e reprodução

Küçükali F et al., *Brain* 2025 ([doi:10.1093/brain/awaf032](https://doi.org/10.1093/brain/awaf032), PMC12404779; localizado pelo PubMed). Trechos copiados em `dados/artigo.tsv`.

```bash
.venv/bin/python -I research/comparacao_kucukali_2025/scripts/comparar.py   # segundos; precisa do GWAS (make dados-gwas)
python3 -I research/comparacao_kucukali_2025/scripts/deposito.py PASTA      # segundos; PASTA com os zips do Zenodo (MD5 conferido)
```
