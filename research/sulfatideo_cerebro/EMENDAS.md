# Emendas ao pré-registro

`PRE_REGISTRO.md` (SHA-256 em `CONGELAMENTO.md`) foi congelado e publicado no commit 40d4f7c antes
de baixar qualquer GWAS de imagem e antes de qualquer cálculo desta frente. Toda mudança posterior
fica aqui, com a data e com o que eu já tinha visto quando a fiz.

## 1 — 23/12/2026: um valor visto ao conferir o formato dos arquivos

Para descobrir a ordem das colunas dos arquivos harmonizados do GWAS Catalog, consultei uma janela
de teste e vi uma linha inteira: rs1460784 em GCST90004385 (ProbtrackX ICVF fma), com alelo de
efeito G, beta -0,0092095, erro-padrão 0,010289, p 0,371. Ou seja, vi um dos seis valores de H8a
em UGT8 antes de rodar o painel, por acidente de inspeção de formato. Não vi nenhum outro, e não
mudei nada do plano depois disso. Registro porque esse valor é um dos que o teste primário usa.

## 2 — 23/12/2026: a ordem das colunas muda de arquivo para arquivo

**O que mudou.** `scripts/imagem.py` passou a ler o cabeçalho de cada arquivo harmonizado por uma
requisição de faixa e a mapear as colunas pelo nome, em vez de usar posições fixas.

**Por quê.** GCST90004330 devolveu zero variantes com a leitura por posição. O arquivo tem 16
colunas com o rsID na décima, e não na décima sexta como GCST90004385. Com posições fixas, o campo
lido como rsID era o código de harmonização, então nenhuma variante casava.

**O que eu já tinha visto quando corrigi.** Que aquele arquivo devolvia zero, e duas linhas cruas
dele, usadas para descobrir a ordem das colunas. Nenhum resultado.

## 3 — 23/12/2026: análise condicional no lugar do coloc.susie

Igual à emenda 2 de `../sulfatideo_gal3st1/EMENDAS.md`, e pela mesma razão: não há R neste
ambiente. O pré-registro já previa a análise condicional aproximada para esta frente, então aqui
isto é só o registro de que ela cumpre o papel de checar mais de um sinal causal, com as mesmas
limitações: testa um sinal secundário por vez e usa um painel de 503 pessoas.

## 4 — 24/12/2026: o `coloc.susie` da frente do GAL3ST1 foi feito depois, na `main`

A emenda 3 acima trocou o `coloc.susie` pela análise condicional por falta de R. Depois desta frente
ser escrita, a frente do GAL3ST1 foi revista e integrada à `main`, e lá o `coloc.susie` foi rodado
como pré-registrado (R 4.5.3, coloc 5.2.3, susieR 0.14.2) e confirma H1 com PP.H4 = 0,9991.

As janelas de imagem **não** foram refeitas com `coloc.susie`. Então, para a imagem, o que existe
continua sendo o coloc ABF de variante única mais a análise condicional aproximada, e a conclusão de
UGT8 permanece como está: direção certa, sem colocalização, com mais de um sinal na janela.

## 5 — 24/12/2026: recortes de imagem versionados e `coloc.susie` nas janelas de imagem

**O que muda.** (a) Os recortes dos seis GWAS de imagem não estavam no repositório, então ninguém podia refazer H8a, H8b e
H8c sem baixá-los. Agora estão em `dados/pares_imagem_*.tsv.gz`, extraídos de novo na fonte por outro código
(`scripts/prepara_pares_imagem.py`), que casa por rsID e, quando o rsID falta, por posição. Por isso o número de pares muda.
(b) O `coloc.susie` passa a ser rodado também nas janelas de imagem, porque o coloc ABF supõe um sinal por janela e a
análise condicional já mostrou mais de um em UGT8.

**O que eu já tinha visto.** Todos os resultados de H8a, H8b e H8c, a análise condicional de UGT8 e o `coloc.susie` do
GAL3ST1 no sangue. Portanto (b) é uma checagem **posterior aos resultados**, não um teste pré-registrado. Nenhum
`coloc.susie` de imagem foi rodado antes desta emenda ser publicada.

**Como.** Igual a `../sulfatideo_gal3st1/scripts/coloc_susie.R`: susieR 0.14.2 e coloc 5.2.3, L = 10, cobertura 0,95, LD de
503 europeus do 1000 Genomas, z do sulfatídeo recuperado do p, imagem com desvio-padrão 1 e n = 20.859 (ICVF) ou 20.860
(MD). Janelas GAL3ST1, UGT8 e FADS1/2; em PRNP nenhum traço de imagem tem |z| que permita um conjunto crível. Pares:
sulfatídeo × cada traço nas três janelas, e risco × cada traço em GAL3ST1.

**Como vou ler, decidido antes de rodar.**

- Sinal compartilhado: um par de conjuntos críveis com PP.H4 ≥ 0,8 em p12 = 1e-5, dizendo também o valor em 1e-6.
- Traço de imagem sem conjunto crível: **indeciso**, não negativo.
- GAL3ST1: a leitura atual se mantém se o conjunto da líder (rs2267158 e rs2267161) der PP.H4 ≥ 0,8 nos seis traços, contra
  o risco e contra o sulfatídeo. Se falhar em algum, o relatório e o artigo passam a dizer em quais.
- UGT8 continua como sugestão se a imagem não tiver conjunto crível. Se tiver, vale o PP.H4 do par, para qualquer lado.
- FADS1/2: PP.H4 ≥ 0,8 com a direção invertida reforça que o nível de sulfatídeo não prevê a direção.

### 5a — 24/12/2026, depois de rodar: o que saiu e um desvio achado no caminho

1. **Tudo reproduz.** Os 56 PP e os 32 z das líderes, refeitos de recortes baixados de novo, batem com os de 21 a 23/12. A maior
   diferença em qualquer PP é 0,014, em UGT8, porque agora entram variantes sem rsID.
2. **Desvio não declarado.** A seção 5 do plano manda descartar as palindrômicas com MAF entre 0,42 e 0,58. Nenhum script
   fazia isso, e ninguém tinha declarado. Agora saem (14 em GAL3ST1, 33 em UGT8, 8 em FADS1/2 e 29 em PRNP). O maior efeito em
   qualquer PP é 0,012 (`coloc_com_ambiguas` em `resultados/reanalise_imagem.json`), porque o coloc ABF usa z².
   A primeira rodada do `coloc.susie` ainda as incluía; refeita sem elas, os conjuntos e as leituras são os mesmos.
3. **`coloc.susie`, lido pela regra de cima.** GAL3ST1: PP.H4 ≥ 0,8 nos seis traços, contra o risco e contra o sulfatídeo; a
   leitura se mantém. UGT8: imagem sem conjunto crível, indeciso. FADS1/2: sem conjunto crível em cinco traços e com um
   sinal diferente no sexto; o reforço que eu esperava para "o nível não prevê a direção" **não veio**, e o relatório foi
   rebaixado.
4. **UGT8 na imagem, lido nos seis traços.** O relatório chamava de segundo sinal um |z| condicional de 3,03 num traço só, tamanho
   que em GAL3ST1 foi lido como nada. Nos seis traços, o pico chega a 4,39 e é quase sempre a mesma variante dentro de UGT8,
   diferente da líder do sulfatídeo. Fica como indício, sem conjunto crível.
