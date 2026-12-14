# Plano (PS + DECOMP), escrito antes de computar

**Pergunta (PECO):** Em monócitos do Fairfax (P), o genótipo no líder do GWAS de sCJD (chr1:180961245, E) altera a expressão de STX6 (O) de forma diferente conforme o estímulo (LPS 2 h, IFNγ 24 h, LPS 24 h) em relação ao repouso (C)? Esse sinal é o mesmo do GWAS?
**FINER:** factível só com estatísticas-resumo e LD de referência; relevante para o mecanismo (cérebro × imunidade).

**Hipóteses concorrentes (ToT)**
- H_a: o sinal do líder existe em todas as condições, com o mesmo efeito, e é mascarado pelo sinal 180994590 no repouso.
- H_b: o sinal do líder é induzido ou ampliado por estímulo (interação genótipo × ambiente).
- H_c: as diferenças entre condições são ruído, n desigual ou artefato de LD de referência e normalização do microarray.
- H_d: o sinal no IFNγ é outra variante em LD parcial com o líder (181012797), e não o do GWAS.

**Decomposição (Least-to-Most)**
1. QC e harmonização.
2. Contar sinais por dois métodos independentes (COJO-like passo a passo e SuSiE-RSS), conferindo a autoconsistência (SC).
3. Condicionar nos sinais que não são do GWAS e refazer o coloc.abf, com controles negativos.
4. Efeito no líder com e sem condicionamento; teste de diferença com ajuste para sobreposição de amostras; correção de BH.
5. Verificação (CoVe), busca de evidência externa sobre o desenho do Fairfax (RAG) e revisão adversarial independente (Red Team).
