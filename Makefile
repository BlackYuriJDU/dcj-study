# dcj-study — alvos de reprodução. Tudo roda dentro do ambiente virtual .venv.
#
#   make install        cria .venv e instala requirements.txt (versões fixadas)
#   make test           suíte de testes (nenhum teste pode ser pulado)
#   make dados-gwas     baixa o GWAS (188 MB) do GWAS Catalog e confere o MD5
#   make relatorios     regenera TODOS os relatórios e figuras das análises
#                       (= relatorios-offline + relatorios-gwas + relatorios-rede)
#   make pdf            regenera o PDF do preprint
#   make pdf-stx6       gera o PDF da nota STX6 × mieloides
#   make pdf-sulfatideo gera a figura e o PDF do artigo do sulfatídeo
#   make revisao        para revisores: refaz a coloc do STX6 (cérebro e mieloides)
#                       e falha se algum número divergir do que está versionado
#   make clean          remove só derivados não versionados (nunca dados)

PY := .venv/bin/python
S  := pipeline/scripts

# `make` sem alvo mostra esta ajuda (antes criava o .venv sem avisar).
.DEFAULT_GOAL := help

help:
	@sed -n '2,/^$$/p' $(firstword $(MAKEFILE_LIST)) | sed 's/^# \{0,1\}//'
	@echo 'Outros alvos: contagem, corpus, aceite, conferir-dados, dados-ld, poder-susie, relatorios-offline, relatorios-gwas, relatorios-rede.'
	@echo 'Detalhes: docs/en/developers.md'

.PHONY: help install test dados-gwas dados-ld relatorios-susie poder-susie relatorios-offline-base conferir-dados relatorios relatorios-offline \
        relatorios-gwas relatorios-rede pdf pdf-stx6 pdf-sulfatideo corpus aceite revisao clean contagem

install:
	python3 -m venv .venv
	.venv/bin/pip install -r requirements.txt

test:
	$(PY) -m pytest tests/ -q -rs

# Depois de acrescentar ou remover testes: reescreve a contagem do núcleo em
# NUCLEO_ESPERADO, nos READMEs e nos guias (ver tests/test_docs_i18n.py).
contagem:
	$(PY) -I $(S)/atualiza_contagem_testes.py

dados-gwas:
	$(PY) $(S)/obter_gwas.py

conferir-dados:
	$(PY) $(S)/obter_gwas.py --conferir
	$(PY) $(S)/registra_proveniencia_qtl.py

# --- Só dados versionados: não precisa de rede nem do GWAS -------------------
# relatorios-offline = relatorios-offline-base + SuSiE; o alvo completo
# (relatorios) roda a base e só UMA vez o SuSiE, depois das exportações.
relatorios-offline: relatorios-offline-base
	$(PY) $(S)/coloc_susie_stx6.py

relatorios-offline-base:
	$(PY) $(S)/analise_gse160208.py
	$(PY) $(S)/analise_gse140069.py
	$(PY) $(S)/analise_gse140069_idade.py
	$(PY) $(S)/analise_integrada_cerebro_sangue.py
	$(PY) $(S)/gera_figuras.py
	$(PY) $(S)/ancestralidade_eas.py

# --- Precisa do arquivo do GWAS (make dados-gwas); sem rede ------------------
relatorios-gwas:
	$(PY) $(S)/obter_gwas.py --conferir
	$(PY) $(S)/qc_gwas_gcst90001389.py
	$(PY) $(S)/clumping_descoberta.py
	$(PY) $(S)/coloc_stx6_eqtl.py
	$(PY) $(S)/coloc_meta_stx6.py
	$(PY) $(S)/coloc_kiaa1614.py
	$(PY) $(S)/coloc_sqtl_stx6.py
	$(PY) $(S)/confere_n_qtl_e_gwas.py
	$(PY) $(S)/gera_figuras_v2.py

# --- Precisa do GWAS E de rede (Ensembl REST, NCBI E-utilities) --------------
# finemap_ld.py reescreve relatorio_finemap_loci.md e relatorio_lambda_gc.md;
# crosscheck_coloc_R.py vem por último porque cita a massa do fine-mapping.
# A primeira passada fixa ALL: um LD_POP exportado no shell faria as duas rodarem em EUR.
relatorios-rede:
	LD_POP=1000GENOMES:phase_3:ALL $(PY) $(S)/finemap_ld.py
	LD_POP=1000GENOMES:phase_3:EUR $(PY) $(S)/finemap_ld.py
	$(PY) $(S)/valida_offset_grch38_grch37.py
	$(PY) $(S)/crosscheck_coloc_R.py

# Dosagens 1000G EUR para o LD de referência do SuSiE-RSS (issue #10). O
# arquivo gerado é versionado; este alvo só refaz o download e o recorte.
dados-ld:
	$(PY) $(S)/obter_ld_1000g.py

# O relatório SuSiE lê kiaa1614_crosscheck_input.tsv (regravado por
# relatorios-gwas) e stx6_crosscheck_input.tsv (regravado por
# relatorios-rede): no alvo completo ele roda uma vez, depois dos dois.
relatorios-susie: relatorios-gwas relatorios-rede
	$(PY) $(S)/coloc_susie_stx6.py

relatorios: relatorios-offline-base relatorios-gwas relatorios-rede relatorios-susie

# Simulação de poder para um 2º sinal no GWAS (2.000 ajustes SuSiE-RSS,
# ~10 min com 4 processos). Fora de `relatorios` por ser lenta; o TSV e o
# relatório gerados são versionados e conferidos em tests/test_susie_rss.py.
poder-susie:
	$(PY) $(S)/poder_segundo_sinal_stx6.py

pdf:
	$(PY) $(S)/gera_preprint_pdf.py

pdf-stx6:
	$(PY) $(S)/gera_preprint_pdf.py preprint/stx6_mieloide/manuscript.md preprint/stx6_mieloide/manuscript.pdf

# Figura 1 e PDF com linhas numeradas, como o PCI Genomics pede
pdf-sulfatideo:
	$(PY) -I research/sulfatideo_cerebro/scripts/figura_regional.py
	$(PY) $(S)/gera_preprint_pdf.py preprint/sulfatideo/manuscript.md preprint/sulfatideo/manuscript.pdf --linhas

# --- Para revisores (REVIEW.md): precisa do GWAS (baixado aqui) e não de rede -
# Refaz a meta-coloc cerebral do STX6 (§4.6), a do KIAA1614 e a tabela do STX6
# em células mieloides (research/onda2_stx6), e confere contra os
# arquivos do commit atual (HEAD), numa worktree temporária. Só a data
# AAAA-MM-DD pode mudar. Não escreve no checkout (verificacao/scripts/revisao.sh).
revisao: dados-gwas
	sh verificacao/scripts/revisao.sh $(PY)

# Camada de evidência: valida o ledger e o manifesto de release.
corpus:
	node corpus/validation/validate.mjs
	node corpus/validation/make_release.mjs --check

# Alvo de aceite das análises com número (registry em pipeline/acceptance/).
aceite:
	node pipeline/acceptance/run.mjs

# `clean` NÃO apaga nada versionado. Até 2026-11 este alvo fazia
# `rm -f pipeline/data/eqtl_*.tsv`, o que destruía caches versionados cuja
# origem é um servidor remoto. O GWAS baixado também fica: para removê-lo,
# apague pipeline/data/GCST90001389_buildGRCh37.tsv.gz à mão.
clean:
	find . -name __pycache__ -type d -not -path './.venv/*' -prune -exec rm -rf {} +
	rm -rf .pytest_cache
	rm -f *.tbi pipeline/data/*.part pipeline/data/offset_ensembl_cache.json
