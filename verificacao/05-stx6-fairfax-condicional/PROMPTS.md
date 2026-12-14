# Conferência cega no Claude Science: STX6 no Fairfax, análise condicional e efeito por estímulo

Anexe `dados/` e cole o prompt. Este pacote não traz gabarito; ele fica guardado à parte e só é aberto depois.

## Arquivos
- `gwas_stx6.tsv`: GWAS de sCJD GCST90001389 (GRCh37; 4.110 casos e 13.569 controles; n = 17.679), chr1:180,90–181,10 Mb. Use `beta` e `standard_error`.
- `eqtl_QTD*_stx6.tsv`: eQTL de STX6, eQTL Catalogue r8, **GRCh38**, sem cabeçalho (pos_b38, ref, alt, rsid, p, beta, se, maf; efeito = ALT). Conjuntos: QTD000081 Fairfax monócito em repouso (420), QTD000083 Fairfax LPS 2 h (256), QTD000082 Fairfax IFNγ 24 h (370), QTD000084 Fairfax LPS 24 h (325), QTD000389 Nedelec macrófago com Salmonella (167).
- `ld_1000g_eur_stx6.tsv.gz`: dosagens 0/1/2 do alelo ALT em 503 europeus do 1000 Genomes fase 3 (GRCh37), uma variante por linha (coluna `dosagens`, um caractere por pessoa).

## Prompt

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Contexto: o líder do GWAS de doença de Creutzfeldt-Jakob esporádica em STX6 é GRCh37 chr1:180961245. Em monócitos do Fairfax, o eQTL de STX6 pode ter mais de um sinal, e só alguns deles coincidem com o GWAS.

1. Converta o eQTL de GRCh38 para GRCh37, harmonize com o GWAS pelos dois alelos e fique só com as variantes que têm genótipo no painel.
2. Para cada conjunto, descubra quantos sinais independentes o eQTL tem e quais variantes os lideram, usando o método que achar melhor (análise condicional passo a passo tipo GCTA-COJO, SuSiE, etc.). Diga se algum desses sinais é o do GWAS.
3. Para cada conjunto, condicione o eQTL nos sinais que NÃO são o do GWAS e refaça o coloc.abf contra o GWAS (p1 = p2 = 1e-4; p12 = 5e-6 e 1e-5). Inclua um controle negativo que mostre que o seu condicionamento não altera o sinal quando não deveria.
4. Estime o efeito do eQTL na variante líder do GWAS em cada condição do Fairfax (repouso, LPS 2 h, IFNγ 24 h, LPS 24 h), sem e com o condicionamento do item 3, e teste se ele difere entre os estímulos e o repouso. Diga quais pressupostos o seu teste exige e se o resultado é conservador ou liberal.
5. Interprete: o efeito no líder do GWAS depende do estímulo? O IFNγ 24 h tem um sinal que colocaliza com o GWAS? O que se pode e o que não se pode afirmar com estatísticas resumidas e LD de referência?

Aponte qualquer problema nos dados ou no método.
```
