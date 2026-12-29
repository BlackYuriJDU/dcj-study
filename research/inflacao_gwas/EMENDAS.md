# Emendas ao plano

## Emenda 1 (29/12/2026, antes de projetar os z da sCJD): a base principal passa a ser "todos"

**O que eu já tinha visto:** controles e simulações com as duas bases. Nenhum u² da sCJD.

O plano previa as duas bases juntas e, se elas não passassem na validação, a base "todos" sozinha. Elas não passaram nos controles reais: o melhor ajuste tem χ² de 57 (canhotismo) e 64 (nascimento, coordenada norte), quando a simulação dá no máximo 36 no percentil 95. Os SNPs comuns são um subconjunto dos outros, a covariância fica quase singular e erros pequenos do desajuste de LD são amplificados. Com a base "todos" sozinha, os mesmos controles têm χ² de 7,9 e 1,8, dentro da simulação (percentil 95 de até 16).

- **Principal:** base "todos". As duas juntas e a "comum" viram sensibilidade; elas **não** derrubam o veredito se o ajuste livre delas tiver χ² acima de 36 (não descrevem os dados), e isso é dito.
- **Exigência nova:** se o ajuste livre do principal na sCJD tiver χ² > 16, o veredito é "indeterminado", porque o modelo não descreve os dados.

## Emenda 2 (29/12/2026, depois do resultado): a regra de sensibilidade tinha um defeito

**O que eu já tinha visto ao escrever isto:** o principal (h²min = 4,37, c = 0,058 no modelo só com inflação) e todas as sensibilidades, menos a dos SNPs de array.

Duas sensibilidades não repetem o "técnico" do principal:

- **só SNPs comuns**: h²min = 0,43, "indeterminado";
- **só λ ≥ 0,1**: h²min = 1,85, "ambos" (ganho de 7,7 com genética).

Pela letra da regra, **o veredito formal é "indeterminado"**. Ele fica registrado assim e não é trocado.

O defeito: eu não medi o poder de cada sensibilidade antes de exigir que todas repetissem o principal. Medi agora, na simulação que já existia: com deriva de 0,062 e nenhuma genética, a base só de SNPs comuns rejeita a genética em **0 de 20** réplicas (h²min mediana de 0,50). Sem as direções de variância pequena, que quase não existem nela, o teste não separa nada. A regra, portanto, não permitiria "técnico" nem se ele fosse verdadeiro.

**Análises posteriores** (`scripts/ataques.py`, rótulo "posterior aos dados"): erro sistemático de até 2% por faixa no desajuste de LD; o perfil observado em Lewy no lugar do desajuste calculado; ruído próprio de cada SNP; 100 réplicas por cenário, inclusive com a composição da amostra errada (85% e 55% noroeste); os loci e a replicação. Nenhuma delas muda o veredito formal.

**Acréscimo do mesmo dia:** refiz a conta do poder da base comum com 100 réplicas e a gravei em `resultados/simulacao_comum.json`, porque as 20 primeiras não tinham arquivo. Com inflação plana de 0,062, ela rejeita a genética em 1 de 100 (h²min mediana de 0,52). A conclusão é a mesma.
