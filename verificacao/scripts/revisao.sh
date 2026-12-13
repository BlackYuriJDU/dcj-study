#!/bin/sh
# Alvo `make revisao` (ver REVIEW.md). Refaz as análises do STX6 e confere com
# os arquivos do commit atual (HEAD), não com o índice nem com a árvore de
# trabalho. Só a data AAAA-MM-DD dos relatórios é ignorada.
#
# Os scripts do pipeline escrevem em caminhos versionados. Por isso o alvo
# recusa rodar se esses arquivos tiverem mudanças locais, e os devolve ao
# estado do HEAD ao sair, com sucesso ou não. Não edite esses arquivos
# enquanto o alvo roda. Arquivos temporários ficam num
# diretório privado (mktemp -d), apagado na saída.
#
# Uso: sh verificacao/scripts/revisao.sh <python>
set -eu
PY=${1:-.venv/bin/python}
case $PY in /*) ;; */*) PY=$(pwd)/$PY ;; esac
S=pipeline/scripts
REV=$(git rev-parse HEAD)
TOCADOS="pipeline/reports/relatorio_coloc_meta_stx6.md
pipeline/reports/relatorio_coloc_kiaa1614.md
pipeline/data/kiaa1614_crosscheck_input.tsv"

# Uma execução por checkout: mkdir é atômico.
TRAVA="$(git rev-parse --git-dir)/dcj-revisao.lock"
if ! mkdir "$TRAVA" 2>/dev/null; then
	echo "revisao: outra execução está em andamento ($TRAVA)." >&2
	exit 2
fi
trap 'rmdir "$TRAVA"' EXIT

# Recusa se houver mudanças no índice ou na árvore de trabalho desses arquivos,
# porque a limpeza os devolve ao HEAD nos dois lugares.
# shellcheck disable=SC2086
if ! git diff --cached --quiet HEAD -- $TOCADOS || ! git diff --quiet -- $TOCADOS; then
	echo "revisao: há mudanças locais em arquivos que o alvo reescreve:" >&2
	git diff --stat HEAD -- $TOCADOS >&2
	echo "Faça commit ou stash antes de rodar." >&2
	exit 2
fi

TMP=$(mktemp -d)
limpar() {
	# shellcheck disable=SC2086
	git checkout -q "$REV" -- $TOCADOS
	rm -rf "$TMP"
	rmdir "$TRAVA"
}
trap limpar EXIT
trap 'exit 130' INT TERM

data() { sed -E 's/20[0-9]{2}-[0-9]{2}-[0-9]{2}/AAAA-MM-DD/g'; }

"$PY" "$S/coloc_meta_stx6.py"
"$PY" "$S/coloc_kiaa1614.py"
for f in $TOCADOS; do
	git show "$REV:$f" | data > "$TMP/versionado"
	data < "$f" > "$TMP/novo"
	diff -u "$TMP/versionado" "$TMP/novo" || { echo "revisao: $f difere de $REV" >&2; exit 1; }
done

git show "$REV:research/onda2_stx6/resultado.tsv" > "$TMP/resultado_versionado.tsv"
(cd research/onda2_stx6 && "$PY" -I scripts/stx6_mieloide_vs_cerebro.py dados dados_estimulados) > "$TMP/resultado_novo.tsv"
cmp "$TMP/resultado_versionado.tsv" "$TMP/resultado_novo.tsv"

"$PY" -I verificacao/scripts/concordancia.py > "$TMP/concordancia.md"
echo "revisao: todos os números conferem com o commit $REV."
