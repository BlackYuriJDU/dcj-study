# Congelamento do pré-registro

O `PRE_REGISTRO.md` desta pasta foi congelado antes de qualquer arquivo do Fenland ou do deCODE ser
aberto, e antes de qualquer cálculo nas janelas.

```
sha256  a2d0d80ea7d3a0253687404a72511b464ff73947a0e999473b3e398eb7130278  PRE_REGISTRO.md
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
