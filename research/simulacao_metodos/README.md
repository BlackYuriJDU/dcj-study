# Simulação de métodos

Validação das ferramentas de colocalização deste repositório em **dados 100% sintéticos**, com verdade conhecida.
O que sai daqui descreve o método (`coloc.abf`, SuSiE-RSS, `coloc.susie`), nunca a doença, o gene ou um paciente.

- [`PLANO.md`](PLANO.md): perguntas, desenho e critérios, congelados por sha256 antes de simular (o hash está em `tests/test_simulacao_metodos.py`).
- [`ADENDOS.md`](ADENDOS.md): o que se esclareceu ou mudou depois, com data.
- [`RELATORIO.md`](RELATORIO.md) ([resumo em inglês](RELATORIO.en.md)): resultados da fase 1 (erros plantados e calibração).
- [`resultados/`](resultados/): tabelas TSV e `resumo.json`, com os critérios aplicados. [`figuras/`](figuras/): PNG.
- [`proposta_testes/`](proposta_testes/): testes sugeridos para `tests/`. Não rodam no `make test`.
- [`../../verificacao/11-simulacao-metodos/`](../../verificacao/11-simulacao-metodos/): pacote da conferência cega, preparado e ainda não rodado.

A fase 2 (painel de LD diferente, n errado) está no plano e não foi rodada.

## Refazer

```sh
sh research/simulacao_metodos/scripts/rodar.sh          # fase 1 inteira; retomável
cd research/simulacao_metodos/scripts
../../../.venv/bin/python resumo.py && ../../../.venv/bin/python figuras.py
../../../.venv/bin/python extra_suite.py                # extra: a suíte atual contra cada erro plantado
```

As sementes são fixas e cada repetição tem a sua, então o resultado não depende da ordem nem do número de processos. Para refazer do zero, apague `resultados/` e `_cache/`.
De real, a simulação usa só o LD versionado (`pipeline/data/ld_1000g_eur_stx6.tsv.gz`) e os tamanhos de amostra publicados.
