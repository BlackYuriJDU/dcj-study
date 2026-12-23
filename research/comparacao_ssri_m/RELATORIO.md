# Comparação com uma análise pública independente do GSE124571 (ssri-m)

Rótulo: **descritivo**. Data: 2026-12-16. Nada aqui muda número publicado do dcj-study.

Reprodução: `python3 -I research/comparacao_ssri_m/scripts/compara.py` (grava `resultados/comparacao.json`). Teste: `tests/test_comparacao_ssri_m.py`.

## O que foi comparado

O repositório público [`ssri-m/Systems-Biology-of-Creutzfeldt-Jakob-Disease`](https://github.com/ssri-m/Systems-Biology-of-Creutzfeldt-Jakob-Disease) (Sai Srinivas Murala, licença MIT, lido no commit `303a2d8`) analisa o mesmo GSE124571 do censo ([`research/censo/GSE124571/`](../censo/GSE124571/RELATORIO.md)) com limma, e segue para enriquecimento, rede STRING, estruturas, variantes e um escore integrado. O dossiê de auditoria já o citava como referência de organização.

Aqui se confere a expressão diferencial dele contra a do censo, usando a matriz de série já versionada no censo e as funções do próprio censo (`analise.py`, `estat.py`). Do repositório ssri-m entram só tabelas copiadas, com sha256 em [`dados/MANIFESTO.tsv`](dados/MANIFESTO.tsv) e a licença em [`dados/LICENSE_ssri-m.txt`](dados/LICENSE_ssri-m.txt).

## Duas diferenças de método

1. **Sem log2.** A matriz do GEO está em escala linear (máximo 29702.66), e o limma foi aplicado direto nela. A coluna `logFC` da tabela do ssri-m vai de −7595.6 a 11028.1: é diferença de intensidade, não log2. O filtro |logFC| > 1 não corta nada: 100% dos 2560 genes da lista passam nele.
2. **Réplica técnica contada como caso.** A anotação de amostras do ssri-m põe GSM3536990 (`replicate sCJD_2`) no grupo sCJD, com 11 casos. O censo usa o doador como unidade (10 × 10) e deixa a réplica fora.

## Efeito de cada diferença

Mesmo teste e mesmo critério do censo para todos os cenários: Welch por sonda, BH sobre as 24.525 sondas com Symbol, gene passa se alguma sonda tem q < 0,05 (genes com sondas que passam em direções opostas são excluídos, como no censo). Não é uma reprodução do limma do ssri-m; serve para separar o peso de cada escolha.

| Escala | sCJD | Genes com q < 0,05 |
|---|---|---|
| linear | 11 (com a réplica) | 1559 |
| linear | 10 | 137 |
| log2 | 11 (com a réplica) | 2443 |
| **log2** | **10 (censo)** | **923** |

- Contar a réplica como caso aumenta muito a contagem nas duas escalas: a réplica é quase idêntica ao original (r = 0,9955 no censo) e reduz artificialmente a variância do grupo sCJD.
- No critério correto (log2, 10 × 10), 858 dos 2560 genes do ssri-m passam e 1702 não passam.
- Com o filtro de efeito do censo (|Δlog2| ≥ log2 1,5), passam 447 genes, o mesmo número do relatório do censo; 430 deles estão na lista do ssri-m.
- A direção concorda em 857 dos 858 genes em comum. A exceção é MAP4: o ssri-m resume cada gene pela sonda de maior média, e o critério aqui usa a sonda de menor p.

**Leitura.** A direção dos efeitos do ssri-m é confiável; a contagem de genes não é. A lista de 2560 genes, o ranking e o escore integrado do ssri-m não entram no dcj-study como resultado.

## Reaproveitado: contexto estrutural de PRNP

Do mesmo repositório vêm as tabelas de pLDDT e DSSP do modelo AlphaFold de PRNP (UniProt P04156), copiadas sem mudança. Uso só descritivo, como contexto para [`research/onda2_prnp`](../onda2_prnp/RELATORIO.md):

- Códon 129: pLDDT 85.12, DSSP `E` (fita β), dentro do domínio globular.
- pLDDT médio: 40.1 nos resíduos 23–120 (região N-terminal flexível) e 83.7 nos resíduos 121–230 (domínio globular).

Nada disso diz algo sobre risco ou mecanismo; é a posição do polimorfismo na estrutura prevista.

## Limites

- O teste é Welch por sonda, não o limma do ssri-m; os números da tabela não reproduzem os 2560 dele, só mostram o efeito de cada escolha.
- As tabelas do ssri-m foram geradas com consultas ao vivo a bancos externos (STRING, UniProt, AlphaFold); as cópias aqui valem para o commit `303a2d8`.
- Os dois pontos de método foram descritos ao autor do ssri-m na issue [ssri-m#1](https://github.com/ssri-m/Systems-Biology-of-Creutzfeldt-Jakob-Disease/issues/1).
