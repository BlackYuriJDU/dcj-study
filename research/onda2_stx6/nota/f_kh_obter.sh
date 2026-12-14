#!/bin/bash
# Plano F: baixa os resultados nominais do FastQTL do Kim-Hellmuth 2017 (ArrayExpress E-MTAB-5631, ~1,4 GB cada)
# em 16 partes com retomada e guarda só as linhas da sonda de STX6 (ILMN_2157951) em bruto/stx6_{cond}.txt.
# Em 14/12/2026 o nominal_lps90 inteiro deu erro de CRC no gzip; o bloco da sonda veio completo e íntegro
# (4.377 linhas, mesmos rsids e na mesma ordem do controle e do LPS 6 h, 5 campos por linha).
set -u
B=https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/631/E-MTAB-5631/Files
AQUI=$(cd "$(dirname "$0")" && pwd)
TMP=$(mktemp -d)
mkdir -p "$AQUI/bruto"
for c in ctrl lps90 lps6h; do
  out=$TMP/nominal_$c.txt.gz
  size=$(curl -sSI "$B/nominal_$c.txt.gz" | awk 'tolower($1)=="content-length:"{print $2+0}')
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
  cat $(for i in $(seq 0 $((n-1))); do echo $out.p$i; done) > $out && rm -f $out.p*
  zcat $out 2>/dev/null | grep -F ILMN_2157951 > "$AQUI/bruto/stx6_$c.txt"
  echo "$c: $(wc -l < "$AQUI/bruto/stx6_$c.txt") linhas"
  rm -f $out
done
rmdir "$TMP"
