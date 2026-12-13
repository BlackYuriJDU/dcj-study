"""Para cada arquivo de eQTL de PRNP (GRCh38): líder do eQTL, z no códon 129 (rs1799990,
chr20:4699605 GRCh38), LD com o 129 no 1000G EUR, z do líder condicionado no 129 e vice-versa
(aproximação de sumstats: z_a|b = (z_a - r z_b)/sqrt(1-r^2)), e o resíduo do GWAS (modelo
sombra) no líder do eQTL.  Uso: python3 -I eqtl_vs_129.py hap.tsv sombra_por_snp.tsv arq..."""
import sys, numpy as np, pandas as pd
OFF = -19354      # b37 = b38 + OFF, conferido em rs1799990 e rs2093390
hp, sp = sys.argv[1:3]
h = pd.read_csv(hp, sep='\t'); hap = h.iloc[:,4:].to_numpy(np.int8); dose = (hap[:,0::2]+hap[:,1::2]).astype(float)
pos2i = {p:i for i,p in enumerate(h.pos)}
s = pd.read_csv(sp, sep='\t').set_index('pos')
i129 = pos2i[4680251]
def r(i, j):
    return np.corrcoef(dose[i], dose[j])[0,1]
cols = ['trait','chr','pos','ref','alt','variant','ma','maf','p','beta','se','type','ac','an','r2','obj','gene','tpm','rsid']
for f in sys.argv[3:]:
    e = pd.read_csv(f, sep='\t', names=cols)
    e['z'] = e.beta/e.se; e['pos37'] = e.pos + OFF
    e = e[e.pos37.isin(pos2i)]
    # alinhar alelo alt com 1000G
    e = e[[ (h.ref[pos2i[p]]==a and h.alt[pos2i[p]]==b) for p,a,b in zip(e.pos37,e.ref,e.alt)]]
    L = e.loc[e.z.abs().idxmax()]
    z129 = e.loc[e.pos37==4680251,'z']
    z129 = float(z129.iloc[0]) if len(z129) else np.nan
    rr = r(pos2i[int(L.pos37)], i129)
    zl_c = (L.z - rr*z129)/np.sqrt(1-rr**2); z129_c = (z129 - rr*L.z)/np.sqrt(1-rr**2)
    res = s.loc[int(L.pos37)] if int(L.pos37) in s.index else None
    print(f"{f.split('_')[0]}\tn_var={len(e)}\tlider={L.rsid} b38:{L.pos} z={L.z:.2f} p={L.p:.2e}\tz129={z129:.2f}\tr(lider,129)={rr:.3f} r2={rr**2:.3f}"
          f"\tz_lider|129={zl_c:.2f}\tz129|lider={z129_c:.2f}"
          + (f"\tGWAS no lider: z={res.z_alt:.2f} sombra={res.z_sombra:.2f} resid_pad={res.resid_pad:.2f}" if res is not None else "\tGWAS: ausente"))
