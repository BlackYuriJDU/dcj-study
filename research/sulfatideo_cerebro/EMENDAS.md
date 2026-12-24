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
