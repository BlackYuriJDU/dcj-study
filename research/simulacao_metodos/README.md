# Simulação de métodos

Validação das ferramentas de colocalização deste repositório em **dados 100% sintéticos**, com verdade conhecida.
O que sai daqui descreve o método (`coloc.abf`, SuSiE-RSS, `coloc.susie`), nunca a doença, o gene ou um paciente.

- [`PLANO.md`](PLANO.md): perguntas, desenho e critérios, congelados por sha256 antes de simular (o hash está em `tests/test_simulacao_metodos.py`).
- [`ADENDOS.md`](ADENDOS.md): o que se esclareceu ou mudou depois, com data.
- [`RELATORIO.md`](RELATORIO.md) ([resumo em inglês](RELATORIO.en.md)): resultados da fase 1 (erros plantados e calibração) e da fase 2 (LD de painel e n errado).
- [`artigo/manuscrito.md`](artigo/manuscrito.md): rascunho de artigo em inglês, não revisado por humano, não submeter.
- [`resultados/`](resultados/): tabelas TSV, `resumo.json` e `resumo_fase2.json`, com os critérios aplicados. [`figuras/`](figuras/): PNG.
- [`proposta_testes/`](proposta_testes/): primeira proposta de testes, guardada como registro. A versão adotada é [`tests/test_bateria_simulada.py`](../../tests/test_bateria_simulada.py).
- [`../../verificacao/11-simulacao-metodos/`](../../verificacao/11-simulacao-metodos/): conferência cega da fase 1, rodada em 28/12/2026; os 133 valores comparados ficaram dentro da tolerância.
  A mensagem que abre a conferência está em `ABERTURA.md`, na mesma pasta.

## Refazer

```sh
sh research/simulacao_metodos/scripts/rodar.sh          # fase 1 inteira; retomável
cd research/simulacao_metodos/scripts
../../../.venv/bin/python resumo.py && ../../../.venv/bin/python figuras.py
sh rodar_fase2.sh                                       # fase 2 inteira, cerca de 1 h; retomável
../../../.venv/bin/python resumo_fase2.py && ../../../.venv/bin/python figuras_fase2.py
../../../.venv/bin/python extra_suite.py                # extra: a suíte atual contra cada erro plantado
../../../.venv/bin/python extra_v8.py                   # extra: a verificação proposta pela conferência cega
```

As sementes são fixas e cada repetição tem a sua, então o resultado não depende da ordem nem do número de processos. Para refazer do zero, apague `resultados/` e `_cache/`.
De real, a simulação usa só o LD versionado (`pipeline/data/ld_1000g_eur_stx6.tsv.gz`) e os tamanhos de amostra publicados.
