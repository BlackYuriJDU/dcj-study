# Congelamento do pré-registro

O `PRE_REGISTRO.md` desta pasta foi congelado antes de qualquer arquivo do Fenland ou do deCODE ser
aberto, e antes de qualquer cálculo nas janelas.

```
sha256  75075b4bab33f02daf866aa1881fce95eaa1f74403fc97807e65143a97c7c5a7  PRE_REGISTRO.md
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
