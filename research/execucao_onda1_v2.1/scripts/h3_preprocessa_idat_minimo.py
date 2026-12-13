"""H3: pré-processamento mínimo e independente dos IDATs do GSE156994 (Illumina 450K).
Por que não methylprep: a versão 1.7.1 quebra com pandas 3 (DataFrame.append). Aqui só o leitor de IDAT dele é usado.
Passos por amostra: (1) intensidades M/U pelo manifesto GPL13534 v1.1; (2) fundo por canal = percentil 5 das
intensidades fora da banda (out-of-band) das sondas tipo I; (3) viés de corante: canal vermelho escalado pela razão
média(NORM_C,NORM_G verde)/média(NORM_A,NORM_T vermelho); (4) beta = M/(M+U+100); intensidade total < 1000 -> NaN.
Não aplica BMIQ nem ComBat (os betas dos autores, ChAMP+BMIQ+ComBat+RefBase, ficam como comparação).
Uso: python h3_preprocessa_idat_minimo.py DIR_IDAT MANIFESTO_LIMPO_CSV SAIDA_PARQUET"""
import pathlib, sys, os, glob, re, numpy as np, pandas as pd
from multiprocessing import Pool
from methylprep.files import IdatDataset
from methylprep.models import Channel
idat_dir, man_path, out = sys.argv[1], sys.argv[2], sys.argv[3]
lines = open(man_path).read().split('\n')
ic = [k for k, l in enumerate(lines) if l.startswith('[Controls]')][0]
man = pd.read_csv(man_path, nrows=ic - 1, usecols=['IlmnID', 'AddressA_ID', 'AddressB_ID', 'Infinium_Design_Type', 'Color_Channel'],
                  dtype={'AddressA_ID': 'Int64', 'AddressB_ID': 'Int64'})
ctrl = pd.DataFrame([l.split(',')[:4] for l in lines[ic + 1:] if l.strip()], columns=['addr', 'type', 'color', 'ext'])
ctrl['addr'] = ctrl.addr.astype(int)
t2 = man[man.Infinium_Design_Type == 'II']; t1r = man[(man.Infinium_Design_Type == 'I') & (man.Color_Channel == 'Red')]
t1g = man[(man.Infinium_Design_Type == 'I') & (man.Color_Channel == 'Grn')]
norm_g = ctrl[ctrl.type.isin(['NORM_C', 'NORM_G'])].addr.values; norm_r = ctrl[ctrl.type.isin(['NORM_A', 'NORM_T'])].addr.values
def proc(base):
    G = IdatDataset(base + '_Grn.idat.gz', Channel.GREEN, verbose=False).probe_means['mean_value']
    R = IdatDataset(base + '_Red.idat.gz', Channel.RED, verbose=False).probe_means['mean_value']
    oob_g = np.concatenate([G.reindex(t1r.AddressA_ID.astype(int)).values, G.reindex(t1r.AddressB_ID.astype(int)).values])
    oob_r = np.concatenate([R.reindex(t1g.AddressA_ID.astype(int)).values, R.reindex(t1g.AddressB_ID.astype(int)).values])
    bg_g, bg_r = np.nanpercentile(oob_g, 5), np.nanpercentile(oob_r, 5)
    Gc = (G - bg_g).clip(lower=1); Rc = (R - bg_r).clip(lower=1)
    k = np.nanmean(Gc.reindex(norm_g).values) / np.nanmean(Rc.reindex(norm_r).values)
    Rc = Rc * k
    parts = []
    U = Rc.reindex(t2.AddressA_ID.astype(int)).values; Mv = Gc.reindex(t2.AddressA_ID.astype(int)).values
    parts.append(pd.DataFrame({'M': Mv, 'U': U}, index=t2.IlmnID.values))
    parts.append(pd.DataFrame({'U': Rc.reindex(t1r.AddressA_ID.astype(int)).values, 'M': Rc.reindex(t1r.AddressB_ID.astype(int)).values}, index=t1r.IlmnID.values))
    parts.append(pd.DataFrame({'U': Gc.reindex(t1g.AddressA_ID.astype(int)).values, 'M': Gc.reindex(t1g.AddressB_ID.astype(int)).values}, index=t1g.IlmnID.values))
    d = pd.concat(parts)
    b = d.M / (d.M + d.U + 100); b[(d.M + d.U) < 1000] = np.nan
    gsm = os.path.basename(base).split('_')[0]
    return gsm, b.astype('float32'), dict(gsm=gsm, bg_g=bg_g, bg_r=bg_r, dye_k=k, n_nan=int(b.isna().sum()))
if __name__ == '__main__':
    bases = sorted(set(re.sub(r'_(Grn|Red)\.idat\.gz$', '', f) for f in glob.glob(os.path.join(idat_dir, 'GSM*_*.idat.gz'))))
    with Pool(4) as p:
        res = p.map(proc, bases)
    B = pd.concat({g: b for g, b, _ in res}, axis=1)
    B.to_parquet(out)
    qc_path = pathlib.Path(out).with_name(pathlib.Path(out).stem + '_qc.tsv')   # sempre distinto da saída dos betas
    pd.DataFrame([q for _, _, q in res]).to_csv(qc_path, sep='\t', index=False)
    print(B.shape)
