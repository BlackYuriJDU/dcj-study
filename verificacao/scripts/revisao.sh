#!/bin/sh
# Alvo `make revisao` (ver REVIEW.md). Refaz as análises do STX6 e confere com
# os arquivos do commit atual (HEAD). Só a data AAAA-MM-DD dos relatórios é
# ignorada.
#
# Tudo roda numa worktree temporária e privada do HEAD (git worktree, em
# mktemp -d). O checkout do usuário não é escrito; dele só se lê o GWAS
# completo (ignorado pelo git), que entra na worktree por link simbólico.
# A worktree é removida na saída, com sucesso ou não.
#
# Uso: sh verificacao/scripts/revisao.sh <python>
set -eu
RAIZ=$(git rev-parse --show-toplevel)
# Variáveis herdadas do git (p. ex. GIT_INDEX_FILE num hook) fariam a worktree
# temporária escrever no índice ou no repositório do usuário.
unset GIT_DIR GIT_WORK_TREE GIT_INDEX_FILE GIT_COMMON_DIR GIT_OBJECT_DIRECTORY \
	GIT_ALTERNATE_OBJECT_DIRECTORIES GIT_PREFIX
PY=${1:-.venv/bin/python}
case $PY in /*) ;; */*) PY=$RAIZ/$PY ;; esac
GWAS=pipeline/data/GCST90001389_buildGRCh37.tsv.gz
REV=$(git rev-parse HEAD)
TMP=$(mktemp -d)
WT=$TMP/wt

limpar() {
	cd "$RAIZ"
	git -C "$RAIZ" worktree remove --force "$WT" 2>/dev/null || true
	git -C "$RAIZ" worktree prune 2>/dev/null || true
	rm -rf "$TMP"
}
trap limpar EXIT
trap 'exit 130' INT TERM

git -C "$RAIZ" worktree add -q --detach "$WT" "$REV"
ln -s "$RAIZ/$GWAS" "$WT/$GWAS"
cd "$WT"
# O GWAS precisa ser exatamente o arquivo fixado (MD5 em pipeline/lib/gwas_fonte.py).
"$PY" pipeline/scripts/obter_gwas.py --conferir

data() { sed -E 's/20[0-9]{2}-[0-9]{2}-[0-9]{2}/AAAA-MM-DD/g'; }

"$PY" pipeline/scripts/coloc_meta_stx6.py
"$PY" pipeline/scripts/coloc_kiaa1614.py
"$PY" pipeline/scripts/confere_n_qtl_e_gwas.py
for f in pipeline/reports/relatorio_coloc_meta_stx6.md \
	pipeline/reports/relatorio_conferencia_n_qtl_gwas.md \
	pipeline/reports/relatorio_coloc_kiaa1614.md \
	pipeline/data/kiaa1614_crosscheck_input.tsv; do
	git show "$REV:$f" | data > "$TMP/versionado"
	data < "$f" > "$TMP/novo"
	diff -u "$TMP/versionado" "$TMP/novo" || { echo "revisao: $f difere de $REV" >&2; exit 1; }
done

(cd research/onda2_stx6 && "$PY" -I scripts/stx6_mieloide_vs_cerebro.py dados dados_estimulados) > "$TMP/resultado_novo.tsv"
cmp research/onda2_stx6/resultado.tsv "$TMP/resultado_novo.tsv"
(cd research/onda2_stx6 && "$PY" -I scripts/coloc_susie_estimulados.py dados dados_estimulados) > "$TMP/resultado_susie_novo.tsv"
cmp research/onda2_stx6/resultado_susie.tsv "$TMP/resultado_susie_novo.tsv"
(cd research/onda2_stx6 && "$PY" -I scripts/condicional_fairfax.py dados_estimulados) > "$TMP/resultado_condicional_novo.tsv"
cmp research/onda2_stx6/resultado_condicional.tsv "$TMP/resultado_condicional_novo.tsv"

"$PY" -I verificacao/scripts/concordancia.py > "$TMP/concordancia.md"
echo "revisao: todos os números conferem com o commit $REV."
