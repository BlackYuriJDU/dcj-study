# Conferência cega no Claude Science: replicação do eQTL de STX6 em monócitos com LPS (Kim-Hellmuth 2017) e checagem da sonda

Anexe `dados/` e cole o prompt. Este pacote não traz gabarito; ele fica guardado à parte e só é aberto depois.

## Arquivos
- `gwas_stx6.tsv`: GWAS de sCJD GCST90001389 (GRCh37; 4.110 casos e 13.569 controles; n = 17.679), chr1:180,90–181,10 Mb. Use `beta` e `standard_error`.
- `kh_nominal_{ctrl,lps90,lps6h}.txt`: linhas da sonda ILMN_2157951 (STX6) da saída nominal do FastQTL de Kim-Hellmuth et al. 2017 (ArrayExpress E-MTAB-5631), monócitos em repouso, LPS 90 min e LPS 6 h, n = 134 por condição. Sem cabeçalho: sonda, rsid, distância ao TSS, p nominal, inclinação. **O arquivo não diz qual alelo é o efetivo.**
- `eqtl_catalogue/eqtl_QTD*_stx6.tsv`: eQTL de STX6 de outros estudos, eQTL Catalogue r8, **GRCh38**, sem cabeçalho (pos_b38, ref, alt, rsid, p, beta, se, maf; efeito = ALT). Úteis para mapear rsid → posição e alelos e como referência. QTD000083 = Fairfax monócito LPS 2 h (n 256); QTD000081 = Fairfax repouso (n 420); QTD000409 = Quach monócito repouso; QTD000021 = BLUEPRINT monócito.
- `ld_1000g_eur_stx6.tsv.gz`: dosagens 0/1/2 do alelo ALT em 503 europeus do 1000 Genomes fase 3 (GRCh37), uma variante por linha (coluna `dosagens`, um caractere por pessoa). Sem rsid.

## Prompt

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados (e, no item 1, com recursos públicos de anotação) e mostre o código.

Contexto: o líder do GWAS de doença de Creutzfeldt-Jakob esporádica em STX6 é GRCh37 chr1:180961245. No Fairfax (monócitos com LPS 2 h, microarray Illumina HT-12, sonda ILMN_2157951) o eQTL de STX6 colocaliza com o GWAS. Queremos saber se isso se replica num estudo independente.

1. A sonda ILMN_2157951 contém alguma variante comum (MAF ≥ 1% em europeus) que possa criar um falso eQTL por hibridização? Ache a sequência e as coordenadas da sonda e diga como checou.
2. Leve os dados do Kim-Hellmuth para GRCh37 e para os alelos do painel. Calcule um erro padrão a partir de p e da inclinação, e diga como.
3. Descubra a qual alelo se refere a inclinação do Kim-Hellmuth. Use um critério que não dependa do resultado que queremos testar, e diga o quanto a sua conclusão é segura (inclusive o sinal global).
4. Em cada condição, rode SuSiE-RSS + coloc.susie (L = 10, cobertura 0,95, pureza 0,5, p1 = p2 = 1e-4, p12 = 5e-6) e coloc.abf contra o GWAS. Dê o z do eQTL na variante líder do GWAS, orientado ao alelo de risco do GWAS, e o sentido em relação ao Fairfax LPS 2 h.
5. Com n = 134, qual a chance de detectar a colocalização se o efeito verdadeiro for o do Fairfax LPS 2 h? Faça uma simulação.
6. Teste se o efeito no líder do GWAS difere entre LPS e repouso. Diga os pressupostos.
7. Interprete: o achado do Fairfax se replica? O que se pode e o que não se pode afirmar?

Aponte qualquer problema nos dados ou no método.
```
