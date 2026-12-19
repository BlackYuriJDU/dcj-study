# Conferência cega no Claude Science: colocalização do risco de sCJD com o eQTL de STX6 em 8 tipos celulares do cérebro (Bryois 2022)

Anexe `dados/` e este `PROMPTS.md` (as descrições dos arquivos abaixo fazem parte da tarefa) e cole o prompt. Este pacote não traz gabarito; ele fica guardado à parte e só é aberto depois.

## Arquivos
- `gwas_stx6.tsv`: GWAS de sCJD GCST90001389 (GRCh37; 4.110 casos e 13.569 controles; n = 17.679), chr1:180,90–181,10 Mb. Use `beta` e `standard_error`.
- `bryois_<tipo>_<gene>.tsv`: eQTL de STX6 e KIAA1614 em 8 tipos celulares do córtex (Bryois et al. 2022, Zenodo 6104982), mesma janela. Sem cabeçalho: pos_b37, ref (outro alelo), alt (alelo testado; efeito = ALT), rsid, p, beta, coluna 7, maf. A coluna 7 é um erro padrão que nós derivamos; ignore-a e derive o seu. O Zenodo não publica erro padrão nem n por tipo celular; use n = 192 doadores para todos os tipos e diga o que muda se esse número estiver errado. Dois arquivos estão vazios: o Bryois não testou STX6 em pericitos nem KIAA1614 em micróglia.
- `ld_1000g_eur_stx6.tsv.gz`: dosagens 0/1/2 do alelo ALT em 503 europeus do 1000 Genomes fase 3 (GRCh37), uma variante por linha (coluna `dosagens`, um caractere por pessoa). Sem rsid.

## Prompt

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Contexto: o líder do GWAS de doença de Creutzfeldt-Jakob esporádica em STX6 é GRCh37 chr1:180961245. Küçükali et al. 2025 atribuíram o sinal ao STX6 em oligodendrócitos. Queremos saber se isso se reproduz nos dados públicos do Bryois e se a especificidade de tipo celular se sustenta.

1. Harmonize cada arquivo de eQTL com o GWAS e com o painel de LD (posição e os dois alelos). Quantas variantes sobram? Derive o erro padrão do eQTL a partir de p e beta e diga como.
2. Para STX6 em cada tipo celular, rode coloc.abf contra o GWAS (p1 = p2 = 1e-4; p12 = 1e-5 e também 5e-6; GWAS caso-controle, eQTL quantitativo com sdY = 1). Dê PP.H3 e PP.H4.
3. Rode SuSiE-RSS em cada traço (L = 10, cobertura 0,95, pureza 0,5) com o LD do painel e coloc.susie (p1 = p2 = 1e-4, p12 = 5e-6). Quantos conjuntos credíveis em cada traço? Qual o maior PP.H4? Repita com n = 100 no eQTL.
4. Classifique cada tipo com esta regra: colocaliza se PP.H4 ≥ 0,8 no coloc.abf (p12 = 1e-5) e no coloc.susie; discordante se só um passar; não colocaliza se PP.H3 ≥ 0,8; senão, indeterminado.
5. Dê o z do eQTL de STX6 na variante líder do GWAS, orientado ao alelo que aumenta o risco, em cada tipo, e corrija o p bicaudal desses z por Benjamini-Hochberg entre os tipos testados.
6. Controle negativo: repita 2 a 4 para KIAA1614. Em algum tipo ele passa perto da regra? Quanto se parecem os z de STX6 e de KIAA1614 na janela, em cada tipo?
7. Nos tipos que não colocalizam, a ausência é falta de sinal ou falta de poder? Simule com este desenho: mantenha o ajuste real do GWAS; sorteie a variante causal c pela PIP do conjunto credível do GWAS; gere o z do eQTL como z ~ N(λ·R[:, c], R) com o LD do painel e n = 192; λ igual ao |z| observado no líder e também 6 e 8; 200 réplicas. Conte em quantas o coloc.susie dá PP.H4 ≥ 0,8.
8. Interprete: o achado de oligodendrócitos se reproduz? A especificidade se sustenta? O que se pode e o que não se pode afirmar?

Aponte qualquer problema nos dados ou no método.
```
