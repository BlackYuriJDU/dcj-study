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

## 3 — 23/12/2026: desvio não declarado, `coloc.susie` e correções do texto

Revisão feita antes de levar esta frente para a `main`, com todos os resultados de 21/12 já vistos.

1. **Desvio que faltava declarar.** O pré-registro fixa a poda da MR em r² < 0,001; a análise usou r² < 0,01. As
   duas versões estão agora no relatório e em `resultados/reanalise.json`. A conclusão não muda.
2. **`coloc.susie` feito.** A emenda 2 trocou o `coloc.susie` pré-registrado pela análise condicional porque não havia R.
   Com R 4.5.3, coloc 5.2.3 e susieR 0.14.2, ele foi rodado como pré-registrado e confirma H1. A análise condicional
   fica como segunda rota.
3. **Refutação 2 e parte de H7 feitas** com o depósito de Küçükali 2025, em vez do eQTL Catalogue r8.
4. **Erros do texto, corrigidos.** A razão de Wald em cis é de rs2267158 (posição 30.950.360 em `mr_cis.json`), e o
   texto dizia rs2267161. As duas variantes não estão no promotor: rs2267158 fica depois do fim do gene e
   rs2267161 é missense. "Ninguém tinha testado" passou a citar Küçükali 2025, que já relata a associação com sulfatídeo.
5. **Frase errada no pré-registro.** O item 4 das refutações diz que o arquivo da sCJD tem "276 SNPs com alelo trocado". Não
   tem: a coluna de frequência é a do alelo menor (ver `CORRECOES.md`). O pré-registro fica como foi congelado. A regra
   que ele tirou daí, usar as frequências do 1000 Genomas, continua certa.
6. **Sinal trocado no cérebro.** `coloc_cerebro.json` trazia z = +0,87 e direção discordante. Refeito do mesmo arquivo (SHA-256
   igual), o z é -0,87, concordante e sem significância; a frequência do alelo de efeito bate com a do 1000 Genomas. O PP.H4 não muda,
   porque o ABF usa z². Não achei a causa da troca no script versionado, que dá o sinal certo.
7. **Análises acrescentadas depois de ver os resultados**, e por isso exploratórias: z recuperado do p, MR sem dois
   cromossomos e a comparação da razão de Wald entre os dois sinais do sulfatídeo.
8. **MR rebaixada para exploratória** no relatório e no `FINDINGS.md`, porque depende de dois instrumentos.

## 4 — 24/12/2026: o que a conferência cega 10 achou

A conferência (`../../verificacao/10-sulfatideo-gal3st1/`) recebeu os dados e as perguntas, sem o gabarito. Confirmou H1, os
conjuntos credíveis, o `coloc.susie` e a randomização mendeliana. O que mudou aqui por causa dela:

1. **Erro nosso no cérebro.** O W = 0,2² do coloc é em desvios-padrão, e o beta do sulfatídeo cerebral não está nessa escala (um
   desvio-padrão vale cerca de 0,22). O prior ficou 4,5 vezes mais largo que o declarado. Na escala certa, PP.H1 passa de 0,96
   para 0,89 e PP.H4 de 0,0061 para 0,025. O teste continua indeciso. O valor antigo fica em `resultados/coloc_cerebro.json` e em
   `publicado`, no `reanalise.json`; o certo é `em_desvios_padrao`.
2. **Razão de Wald com os sinais ajustados um pelo outro.** O gabarito usava efeitos sem ajuste. A diferença entre os dois sinais
   fica um pouco maior (p = 0,008 em vez de 0,012). Continua exploratória: a conferência calculou só 56% de poder.
3. **O instrumento palindrômico do chr17 pode ser conferido pela LD**, ao contrário do que o relatório dizia. As 81 vizinhas
   concordam com a orientação dele.
