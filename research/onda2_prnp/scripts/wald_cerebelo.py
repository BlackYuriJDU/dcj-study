"""Razão de Wald para o instrumento cerebelar de PRNP (rs17327121, alelo T), a partir da saída
de impg_alvo.py.  β_GWAS = z_escala_verdadeira × EP_ref; EP = EP_imp × EP_ref; EP_ref = 0,0262
(mediana do EP do GWAS para MAF ≈ 0,4 na janela). Delta de 2ª ordem inclui o EP do eQTL.
Uso: python3 -I wald_cerebelo.py z_escala_verdadeira EP_imp"""
import sys, math
from scipy.stats import norm
zt, ept = float(sys.argv[1]), float(sys.argv[2])
EP_REF, BE, SE_E = 0.0262, -0.723324, 0.0646782     # eQTL Catalogue QTD000166, alelo T
b, se = zt*EP_REF, ept*EP_REF
w = b/BE; sw = math.sqrt(se**2/BE**2 + (b**2/BE**4)*SE_E**2)
print(f"log-OR por DP={w:.4f} EP={sw:.4f} OR={math.exp(w):.3f} IC95=[{math.exp(w-1.96*sw):.3f},{math.exp(w+1.96*sw):.3f}] p={2*norm.sf(abs(w/sw)):.3f}")
