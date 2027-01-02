# Congelamento do pré-registro

O `PRE_REGISTRO.md` desta pasta foi congelado antes de qualquer arquivo do Fenland ou do deCODE ser
aberto, e antes de qualquer cálculo nas janelas.

```
sha256  3d3c14824d00a77e287282c113a5499ac3aa075b9ef661c497664904c129adcc  PRE_REGISTRO.md
```

Ao contrário do braço anterior, o plano fica **público antes do dado**: este commit entra na `main`
por PR e nenhum arquivo das duas coortes é aberto antes do merge. A hora que vale é a do merge, não a
do commit local.

Qualquer desvio posterior fica em `EMENDAS.md`, datado, com o que já havia sido visto na hora da
decisão.

O hash mudou uma vez, em 2/1/2027, ainda antes do merge e antes de qualquer dado das duas coortes ser
aberto: uma segunda conferência mostrou que o plano afirmava escalas que a fonte não sustenta. O texto
dizia que o AGES aplicou Box-Cox "e escalonamento" e que o Fenland usa normal inversa por postos; nos
métodos, o AGES tem a frase do Box-Cox e nada sobre padronização, e a transformação do Fenland está no
material suplementar, que não foi lido. A §6 passou a dizer isso. Nenhum número da tabela de precisão
mudou.

O hash mudou uma segunda vez, no mesmo dia e ainda antes do merge e de qualquer dado, depois da
revisão automática do PR: a §8 decidia só dois desfechos (colocalização indeterminada com o intervalo
dentro ou fora da margem) e deixava em aberto o que dizer se PP.H4 ou PP.H3 passasse de 0,8, o que
vale quando as escalas diferem e a meta sai em z, e qual intervalo decide sem o deCODE. Cada um desses
casos agora tem a sua regra e o seu intervalo nomeados. A §6 passou a fixar também o que entra na
colocalização variante por variante, inclusive como o z vira (beta, erro-padrão) quando as escalas
diferem, para que essa conversão não seja escolhida depois. Nenhum número da tabela de precisão mudou.

E uma terceira vez, no mesmo dia e pelo mesmo motivo: a revisão apontou que duas escolhas da rodada
anterior ainda podiam cair depois do dado. A frequência usada na reconstrução do par (beta,
erro-padrão) só estava definida quando as coortes discordassem em mais de 0,02; agora é sempre a média
ponderada por n. E quando as duas coortes estiverem em DP por transformações diferentes, o intervalo
que decide passou a ser o da coorte de maior n, com os dois sempre relatados e a camada em aberto se
discordarem. Nenhum número da tabela de precisão mudou.
