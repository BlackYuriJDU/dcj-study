# Emendas ao pré-registro

O pré-registro (`PRE_REGISTRO.md`, SHA-256 em `CONGELAMENTO.md`) foi congelado e publicado no
commit a54175e antes de qualquer colocalização ou randomização mendiana ser calculada.
Toda mudança posterior fica aqui, com a data e com o que eu já tinha visto quando a fiz.

## 1 — 21/12/2026: orientação dos alelos na análise condicional

**O que mudou.** A análise condicional aproximada (`scripts/condicional.py`), que checa o
pressuposto de uma única variante causal do coloc ABF, foi reescrita para reorientar todos os
z pelo alelo ALT do painel europeu do 1000 Genomas antes de condicionar.

**Por quê.** A primeira versão calculava r a partir das dosagens do painel, mas usava cada z no
alelo de efeito do próprio GWAS, que nem sempre é o ALT do painel. Com os sinais em convenções
diferentes, a fórmula `z_cond = (z_j - r*z_l)/sqrt(1-r²)` devolvia valores absurdos: o pior caso
foi a variante b37 22:30.953.295, com r = +0,958 em relação à líder e z aparente de sentido
oposto, o que produziu |z_cond| = 71,6. Isso não é um sinal secundário, é uma troca de sinal.

**O que eu já tinha visto quando corrigi.** A saída errada, ou seja, |z_cond| máximo de 3,02 na
sCJD e 71,6 no sulfatídeo do plasma, e as cinco piores variantes de cada traço. Não tinha visto
nenhum resultado condicional correto. A correção foi feita porque o valor é impossível, não
porque mudava uma conclusão: nenhuma conclusão tinha sido escrita a partir dela.

**Efeito na conclusão.** Depois da correção, o |z_cond| máximo é 3,02 na sCJD (1.516 variantes
testadas) e 4,44 no sulfatídeo do plasma (2.559), ou seja, o risco não tem sinal secundário no
locus e o sulfatídeo tem um sinal fraco e independente (r = -0,02 com a líder) a 236 kb, em
rs1040422, que não tem efeito nenhum no risco (p = 0,89). Guardo as duas saídas em
`resultados/condicional.json`.

**Para quem for refazer.** A versão errada está no histórico do git; a correta é a que está em
`scripts/condicional.py`. Quem usar a fórmula com um painel de referência precisa alinhar o
alelo de efeito de cada GWAS ao alelo contado nas dosagens, inclusive nas variantes palindrômicas.

## 2 — 21/12/2026: análise condicional no lugar do coloc.susie

**O que mudou.** O pré-registro previa repetir H1 com `coloc.susie` para o caso de mais de um
sinal causal. Usei no lugar a análise condicional aproximada acima.

**Por quê.** O `coloc.susie` do pacote R precisa de uma matriz de LD completa da janela e do
pacote `susieR`, e não há R neste ambiente. A análise condicional responde à mesma pergunta
para o caso de um sinal secundário, que é o que interessa aqui: se nenhum dos dois traços
mantém sinal depois de condicionar na líder, o pressuposto de uma única variante causal do
coloc ABF se sustenta.

**Limitação que isso deixa.** A análise condicional aproximada testa um sinal secundário por
vez e usa um painel de 503 pessoas no lugar da amostra do estudo, então erra mais em variantes
raras. Ela não substitui o `coloc.susie` quando há três ou mais sinais. Quem tiver R deve
refazer H1 com `coloc.susie` e a LD do mesmo painel.
