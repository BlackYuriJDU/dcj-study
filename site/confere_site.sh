#!/bin/sh
# Compara o commit que o site mostra (versao.json) com o da branch site-dados.
# Se diferem, chama o Deploy Hook de novo e espera; sai 1 se o site continua atrasado.
# Uso: HOOK=... sh site/confere_site.sh [ENDERECO_DO_SITE] [ENDERECO_DOS_DADOS]
set -eu
site=${1:-https://lithofoundation.org/versao.json}
dados=${2:-https://raw.githubusercontent.com/BlackYuriJDU/dcj-study/site-dados/site.json}

le() { curl --fail --silent --show-error --location --retry 3 "$1" \
  | python3 -I -c 'import json,sys; print(json.load(sys.stdin)["commit"])'; }

esperado=$(le "$dados")
no_ar=$(le "$site")
if [ "$no_ar" = "$esperado" ]; then echo "site em dia: $no_ar"; exit 0; fi
if [ -z "${HOOK:-}" ]; then
  echo "::notice::site em $no_ar e dados em $esperado; VERCEL_DEPLOY_HOOK não configurado"
  exit 0
fi
echo "site em $no_ar, dados em $esperado: pedindo nova montagem"
curl --fail --silent --show-error --retry 3 --output /dev/null -X POST "$HOOK"
i=0
while [ "$i" -lt "${TENTATIVAS:-10}" ]; do
  sleep "${ESPERA:-30}"
  no_ar=$(le "$site")
  if [ "$no_ar" = "$esperado" ]; then echo "site em dia: $no_ar"; exit 0; fi
  i=$((i + 1))
done
echo "::error::o site continua em $no_ar; a pesquisa está em $esperado. Veja o log da montagem na Vercel."
exit 1
