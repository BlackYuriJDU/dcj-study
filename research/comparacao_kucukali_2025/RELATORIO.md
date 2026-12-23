# O nosso fine-mapping e a nossa colocalização contra os números de Küçükali 2025

*23/12/2026. Rótulo: **reprodução**. Conferência feita depois de conhecer os dois lados, sem plano prévio.*

**Pergunta.** Küçükali et al. analisaram o mesmo GWAS com outro programa (FINEMAP) e publicaram números por locus. Os nossos batem?

**Resposta.** Batem 12 dos 13 comparáveis. O que não bate é o PP.H4 de *STX6* no córtex frontal do GTEx.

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
| STX6 × ROSMAP DLPFC: PP.H4 (%) | 94,3 a 98,0 | 97,9 | sim |
| STX6 × GTEx córtex frontal: PP.H4 (%) | 94,3 a 98,0 | 70,2 | não |
<!-- fim -->

"Bate" = diferença de até uma unidade na última casa publicada, ou dentro da faixa publicada.

## O que isso mostra

- **Confirma por fora as duas correções de hoje** ([`CORRECOES.md`](../../CORRECOES.md)). No *GAL3ST1* o artigo resolve o sinal em duas variantes comuns, rs2267158 e rs2267161, com as
  mesmas probabilidades que temos. O nosso texto dizia que a primeira estava fora do 1000 Genomes. No *STX6*, as 22 variantes do conjunto de 95%
  têm todas r² ≥ 0,8 com o líder, então esse cluster não podia ter só 90,5% da massa.
- **O artigo já estava na nossa lista de referências.** Comparar com ele antes teria pego o erro em agosto.
- *KIAA1614*: o artigo descreve a evidência para outros genes do locus, *KIAA1614* entre eles, como limitada. É o que achamos (PP.H3 0,9997). Jiang 2024 o põe entre os candidatos mais
  fortes, por outro método, e essa discordância continua.

## O que não bate

O artigo relata PP.H4 de 94,3% a 98,0% em 10 coortes de cérebro em bloco, e a lista de arquivos depositados inclui o córtex frontal do GTEx v8. Aqui esse tecido dá 70,2% (n 175). Não é o
desvio-padrão suposto para a expressão: com o estimado, cai para 60,6%. Hipóteses não testadas: o artigo usa os eQTL do próprio GTEx, e nós os do eQTL Catalogue, com outra
normalização; ou a faixa não inclui esse tecido. A meta-análise das cinco coortes não depende dele (PP.H4 0,98 sem os dois GTEx).

Para fechar: os resultados por gene estão em [doi:10.5281/zenodo.12507354](https://doi.org/10.5281/zenodo.12507354). Não os abrimos, porque a rede desta sessão não alcança o Zenodo.

## Limites

- É o **mesmo** GWAS. Concordar mostra que as contas estão certas, não que o achado se repete em outras pessoas.
- Os dois métodos supõem coisas parecidas quando há um só sinal forte no locus, então a concordância era esperada.
- Só os números do texto principal entraram; as tabelas suplementares não foram lidas.

## Fonte e reprodução

Küçükali F et al., *Brain* 2025 ([doi:10.1093/brain/awaf032](https://doi.org/10.1093/brain/awaf032), PMC12404779; localizado pelo PubMed). Trechos copiados em `dados/artigo.tsv`.

```bash
.venv/bin/python -I research/comparacao_kucukali_2025/scripts/comparar.py   # segundos; precisa do GWAS (make dados-gwas)
```
