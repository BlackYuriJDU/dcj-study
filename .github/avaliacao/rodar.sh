# rodar.sh <regras antigas> <agente novo>
set -u
A=.github/avaliacao
for n in 1 2; do
  for v in antigo sem_agente agente; do
    cp -r head "head_${v}_$n"
    case $v in
      antigo) m=$A/antigo; g=$A/$1 ;;
      sem_agente) m=$A/novo; g=- ;;
      agente) m=$A/novo; g=$A/$2 ;;
    esac
    python3 $A/avaliar.py "$m" "$g" "$PWD/head_${v}_$n" "$PWD/saida/${v}_$n.json" > "saida/${v}_$n.log" 2>&1 &
  done
  wait
done
tail -n 4 saida/*.log
