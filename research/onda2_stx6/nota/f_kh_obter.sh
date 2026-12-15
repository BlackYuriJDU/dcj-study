#!/bin/bash
# Plano F: baixa os resultados nominais do FastQTL do Kim-Hellmuth 2017 (ArrayExpress E-MTAB-5631, ~1,4 GB cada)
# em 16 partes com retomada e guarda só as linhas da sonda de STX6 (ILMN_2157951) em bruto/stx6_{cond}.txt.
# Em 14/12/2026 o nominal_lps90 inteiro deu erro de CRC no gzip; o bloco da sonda veio completo e íntegro
# (4.377 linhas, mesmos rsids e na mesma ordem do controle e do LPS 6 h, 5 campos por linha).
set -u
B=https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/631/E-MTAB-5631/Files
AQUI=$(cd "$(dirname "$0")" && pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT  # limpa o temporário também nas saídas por falha
declare -A SHA=([ctrl]=6034b4ca [lps90]=96eeaff5 [lps6h]=a993b608)  # prefixos do bloco obtido em 14/12/2026
mkdir -p "$AQUI/bruto"
for c in ctrl lps90 lps6h; do
  out=$TMP/nominal_$c.txt.gz
  size=$(curl -sSI "$B/nominal_$c.txt.gz" | awk 'tolower($1)=="content-length:"{print $2+0}')
  [ "${size:-0}" -gt 0 ] || { echo "$c: sem Content-Length; nada foi alterado" >&2; exit 1; }
  n=16; part=$(( (size + n - 1) / n ))
  for i in $(seq 0 $((n-1))); do
    s=$((i*part)); e=$((s+part-1)); [ $e -ge $size ] && e=$((size-1))
    ( f=$out.p$i; want=$((e-s+1))
      for t in $(seq 1 30); do
        have=$( [ -f $f ] && stat -c %s $f || echo 0 ); [ $have -ge $want ] && break
        curl -sS -m 900 -r $((s+have))-$e "$B/nominal_$c.txt.gz" >> $f 2>/dev/null
      done ) &
  done
  wait
  cat $(for i in $(seq 0 $((n-1))); do echo $out.p$i; done) > $out || { echo "$c: partes faltando" >&2; exit 1; }
  rm -f $out.p*
  [ "$(stat -c %s $out)" -eq "$size" ] || { echo "$c: download incompleto; nada foi alterado" >&2; exit 1; }
  # o lps90 tem erro de CRC no fim do gzip; por isso o bloco é validado pelo SHA-256, não pelo status do zcat
  zcat $out 2>/dev/null | grep -F ILMN_2157951 > $TMP/stx6_$c.txt
  got=$(sha256sum $TMP/stx6_$c.txt | cut -c1-8)
  [ "$got" = "${SHA[$c]}" ] || { echo "$c: SHA-256 do bloco $got difere de ${SHA[$c]}; nada foi alterado" >&2; exit 1; }
  # cópia para o mesmo diretório e rename atômico: quem lê bruto/ nunca vê um bloco pela metade
  # cópia temporária única por execução, no mesmo diretório (mv atômico); mktemp cria 600, então
  # devolvemos o modo que um arquivo novo teria sob o umask de quem roda (666 & ~umask)
  novo=$(mktemp "$AQUI/bruto/.stx6_$c.txt.XXXXXX") || { echo "$c: falha ao criar temporário em bruto/" >&2; exit 1; }
  modo=$(printf '%o' $(( 0666 & ~0$(umask) )))
  { cp "$TMP/stx6_$c.txt" "$novo" && chmod "$modo" "$novo" && mv -f "$novo" "$AQUI/bruto/stx6_$c.txt"; } \
    || { rm -f "$novo"; echo "$c: falha ao gravar em bruto/" >&2; exit 1; }
  echo "$c: $(wc -l < "$AQUI/bruto/stx6_$c.txt") linhas, SHA-256 confere"
  rm -f $out
done
