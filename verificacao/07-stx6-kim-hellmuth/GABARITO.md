# GABARITO (não enviar). Fonte: dcj-study PR #39, research/onda2_stx6/nota/, commit b19d409

1. Sonda: GGCTTTTCAATTCTGTGGACTTTGTACCATTTGGCTTCACCTTGTACTGC, fita −, GRCh37 chr1:180.942.365–180.942.414 (casamento exato no Ensembl GRCh37). 16 variantes catalogadas, nenhuma com MAF ≥ 0,01 (só rs190781131 no 1000G, ALL 0,0002). e_sonda.py.
2. rsid → alelos via caches do eQTL Catalogue: 267 variantes no painel. SE = |inclinação| / |Φ⁻¹(p/2)|.
3. Codificação: inclinação por alelo MENOR do painel EUR. λ (ALT / MENOR): ctrl 0,3115/0,0255; lps90 0,5238/0,0355; lps6h 0,8751/0,2431. Inverter só a faixa 0,4–0,6 piora (0,2567/0,1624/0,8491). Sinal global não identificável pelo λ; apoio: r com Quach 0,565 (BLUEPRINT 0,142); inverter o bloco do líder (21 var., |r| ≥ 0,99) piora λ (0,1093/0,2944/0,5920). r com Fairfax (MENOR): 0,612/0,806/0,768.
4. z no líder (alelo de risco): ctrl −1,61; lps90 −2,64; lps6h −2,97 (mesmo sentido do Fairfax LPS 2 h, negativo). coloc.susie: ctrl e lps90 sem CS do eQTL; lps6h SuSiE falha (variância do prior grande demais). ABF PP.H4 (sdY estimado, prior W = (0,15·sdY)²): 0,061/0,195/0,295 (corrigido após o CodeRabbit no PR #39, antes de o pacote rodar). Veredito do plano: "sem resposta".
5. Poder (S1, n 134, λ 4,040, 200 rep.): PP.H4 susie ≥ 0,8 em 0,430 (IC 0,363–0,499); ABF 0,650; sem CS do eQTL em 0,560.
6. Interação lps90 − ctrl: z −1,27 (ρ 0,5: −1,74), p 0,203, padronizada −0,72; lps6h − ctrl −1,16 (padronizada −0,95). Não passa |z| ≥ 3.
7. Sentido replica (condicional à codificação inferida); colocalização sem resposta por poder baixo; não há evidência de interação. Condicional pós-plano em 180994590: z −1,15/−2,44/−2,45.
Tolerâncias: z e λ ±0,05; poder ±0,07 (Monte Carlo).
