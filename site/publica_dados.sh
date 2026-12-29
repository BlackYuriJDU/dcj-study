#!/bin/sh
# Grava o site.json gerado de um commit na branch site-dados (só esse arquivo) e
# diz em $GITHUB_OUTPUT se publicou. Roda no CI, depois dos testes (ci.yml).
# Uso: sh site/publica_dados.sh COMMIT ARQUIVO_JSON
set -eu
commit=$1
json=$2
branch=site-dados

responde() { echo "publicou=$1" >> "${GITHUB_OUTPUT:-/dev/null}"; echo "$2"; }

pai=
if git ls-remote --exit-code --heads origin "$branch" >/dev/null; then
  git fetch -q origin "+refs/heads/$branch:refs/remotes/origin/$branch"
  pai=$(git rev-parse "refs/remotes/origin/$branch")
  # Dois merges seguidos: um CI mais lento não pode trocar dados novos por antigos.
  no_ar=$(git show "$pai:site.json" | python3 -I -c 'import json,sys; print(json.load(sys.stdin)["commit"])')
  if [ "$no_ar" != "$commit" ] && git merge-base --is-ancestor "$commit" "$no_ar" 2>/dev/null; then
    responde nao "site-dados já tem um commit mais novo ($no_ar); nada a fazer"
    exit 0
  fi
fi

blob=$(git hash-object -w "$json")
arvore=$(printf '100644 blob %s\tsite.json\n' "$blob" | git mktree)
novo=$(git -c user.name='github-actions[bot]' \
  -c user.email='41898282+github-actions[bot]@users.noreply.github.com' \
  commit-tree "$arvore" ${pai:+-p "$pai"} -m "Dados do site: $commit")
git push -q origin "$novo:refs/heads/$branch"
responde sim "site-dados atualizada com os dados de $commit"
