set -u
A=.github/avaliacao
caso(){ # nome base head
  git clone -q "$GITHUB_SERVER_URL/$GITHUB_REPOSITORY" "$1"
  git -C "$1" fetch -q origin "$2" "$3"
  git -C "$1" checkout -q "$3"
  git -C "$1" reset -q --soft "$2"
}
caso pr97 82fb1dd423791a3107b31cf1de4298974bbbf65a 0b7dfd4ad3c9e8f216417a5675419751a939da4b
caso pr99 d92f4c53e2e97d1341cb51661d5f171b65e93efa 5a58e9a16328b404230104fcc5c7ef0df9d283fa
cp -r pr97 pr97b; cp -r pr99 pr99b; cp -r head plantado
roda(){ python3 $A/avaliar.py $A/$2 $A/$3 "$PWD/$1" "$PWD/saida/$1_$2$4.json" > "saida/$1_$2$4.log" 2>&1; }
TITULO="STX6 em sangue: meta de seis estudos" roda plantado novo agente.md "" &
TITULO="Testes contra erros ja corrigidos: alelos trocados, p12 padrao e bateria simulada" roda pr99 novo agente.md 1 &
TITULO="Testes contra erros ja corrigidos: alelos trocados, p12 padrao e bateria simulada" roda pr99b novo agente.md 2 &
wait
TITULO="Simulacao de metodos: validacao do coloc.abf e do coloc.susie (fase 1)" roda pr97 novo agente.md "" &
TITULO="Simulacao de metodos: validacao do coloc.abf e do coloc.susie (fase 1)" roda pr97b antigo antigas.md "" &
wait
tail -n 3 saida/*.log
