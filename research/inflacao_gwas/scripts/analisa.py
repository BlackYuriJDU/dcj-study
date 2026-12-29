"""P1: ajuste, calibração, regra do veredito e tentativas de derrubar, só a partir das somas por bloco versionadas.
Uso: python -I analisa.py dados/p1_blocos.npz dados/totais.json resultados/p1.json"""
import json, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import modelo as M

NGW = {'scjd': 17679, 'idade': 3767, 'duracao': 3773, 'crohn': 40266, 'als': 80610, 'lbd': 6618}
CAL = ('idade', 'duracao')
EXC = .062


def razoes(d, alvo, cal, fora=None):
    """F do alvo (dividido pela calibração, se houver) e covariância por jackknife de blocos, com a calibração dentro do jackknife."""
    nm = list(d['nomes']); q = nm.index(alvo); cs = [nm.index(c) for c in cal]; num = d['num']; k = np.isfinite(num[:, [q] + cs, 0]).all(1)
    if fora is not None:
        k &= ~fora
    n, D = num[k], d['den'][k]; T, DT = n.sum(0), D.sum(0); B = len(n)
    def r(t, dd):
        f = t[..., q, :] / dd
        return f if not cs else f / np.mean([t[..., c, :] / dd for c in cs], 0)
    J = r(T - n, DT - D); J = J - J.mean(0)
    return r(T, DT), (B - 1) / B * J.T @ J, k


def desenho(d, tot, k, N):
    S = d['S'][k].sum(0) / d['den'][k].sum(0)[:, None]; c = np.array(tot['classes'])
    X = N * S / c[None]
    return X[:, :12], X[:, 12:13], (N * S[:, :12].sum(1) / c[:12].sum())[:, None]                       # livre, 1/l, uniforme


def ajuste(d, tot, alvo, cal=(), fora=None, fx=None, teto=M.H2_MAX, boot=0, extra=False):
    F, V, k = razoes(d, alvo, cal, fora); L, U1, U = desenho(d, tot, k, NGW[alvo]); s = slice(None) if fx is None else fx
    F, L, U1, U, V = F[s], L[s], U1[s], U[s], V[s][:, s]; um = np.ones(1); T = (d['n'][k].sum(0) / d['den'][k].sum(0))[s] if extra else None
    r = M.perfil(F, V, L, np.ones(12), teto, extra=T); q0 = r['Q']
    out = dict(F=F.tolist(), ep=np.sqrt(np.diag(V)).tolist(), a=r['a'], ic=r['ic'], Q=q0, gl=len(F), h2_livre=r['h2'], h2_classes=r['h2_classes'].tolist(), z2_a1=r['Q_a1'] - q0, blocos=int(k.sum()))
    if extra:
        out['t'] = float(r['t'])
    for nome, X in (('uniforme', U), ('1/l', U1)):
        qa, a, h, _ = M.ajusta(F, V, X, um, teto); q1, _, h1, _ = M.ajusta(F, V, X, um, teto, a=1.); c = M.perfil(F, V, X, um, teto)
        out[nome] = dict(a=a, ic=c['ic'], h2=float(h[0]), Q=qa, Q_a1=q1, h2_a1=float(h1[0]), previsto_a1=(1 + X[:, 0] * h1[0]).tolist(), previsto=(a + X[:, 0] * h[0]).tolist())
    q1, _, h1, _ = M.ajusta(F, V, L, np.ones(12), teto, a=1.); out['genetica_livre_a1'] = dict(Q=q1, h2=float(h1.sum()), previsto=(1 + L @ h1).tolist())
    Vi = np.linalg.inv(V); a0 = float(Vi.sum(1) @ F / Vi.sum()); out['so_inflacao'] = dict(a=a0, Q=float((F - a0) @ Vi @ (F - a0)))
    out['ganho_livre_sobre_uniforme'] = out['uniforme']['Q'] - q0
    if boot:                                                    # a genética além da uniforme é necessária? bootstrap paramétrico sob a + uniforme
        rng = np.random.default_rng(1); C = np.linalg.cholesky(V); m = np.array(out['uniforme']['previsto']); g = []
        for _ in range(boot):
            f = m + C @ rng.standard_normal(len(m)); g.append(M.ajusta(f, V, U, um, teto)[0] - M.ajusta(f, V, L, np.ones(12), teto)[0])
        out['p_alem_da_uniforme'] = float((1 + np.sum(np.array(g) >= out['ganho_livre_sobre_uniforme'])) / (boot + 1))
    return out


def veredito(r, cal_ok, val_ok, ex=EXC):
    lo, hi = r['ic'][0] - 1, r['ic'][1] - 1; alem = r['p_alem_da_uniforme'] < .05
    if not (cal_ok and val_ok):
        return 'indeterminado'
    if lo > 0 and alem:
        return 'ambos'
    if lo > ex / 2 and not alem:
        return 'técnico'
    if hi < ex / 2 and r['z2_a1'] < 3.841:
        return 'genético'
    return 'indeterminado'


if __name__ == '__main__':
    d = np.load(sys.argv[1]); d = {k: d[k] for k in d.files}; tot = json.load(open(sys.argv[2])); nm = [str(x) for x in d['nomes']]; res = {}
    cal = tuple(c for c in CAL if c in nm); res['bruto'] = {g: ajuste(d, tot, g, boot=300 if g == 'scjd' else 0) for g in nm}
    if cal:
        res['calibrado'] = ajuste(d, tot, 'scjd', cal, boot=1000); p = res['calibrado']
        s = res['sensibilidade'] = {}
        for c in cal:
            s[f'calibrado só por {c}'] = ajuste(d, tot, 'scjd', (c,))
        s['sem a faixa 0,3–0,5'] = ajuste(d, tot, 'scjd', cal, fx=slice(1, None)); s['só autovalor acima de 0,8'] = ajuste(d, tot, 'scjd', cal, fx=slice(2, None)); s['sem a faixa acima de 16'] = ajuste(d, tot, 'scjd', cal, fx=slice(0, 7))
        s['h2 de suscetibilidade até 0,5'] = ajuste(d, tot, 'scjd', cal, teto=M.H2_MAX / 2); s['sem teto de h2'] = ajuste(d, tot, 'scjd', cal, teto=1e9); s['com artefato por SNP'] = ajuste(d, tot, 'scjd', cal, extra=True)
        cr = d['bloco'] // 1000; m2 = np.arange(len(cr)) % 2 == 0; s['blocos pares'] = ajuste(d, tot, 'scjd', cal, fora=~m2); s['blocos ímpares'] = ajuste(d, tot, 'scjd', cal, fora=m2)
        l = {int(c): ajuste(d, tot, 'scjd', cal, fora=cr == c)['a'] for c in range(1, 23)}; res['sem_um_cromossomo'] = l
        cok = all(not (res['bruto'][c]['ic'][0] > 1 + EXC / 2 or res['bruto'][c]['ic'][1] < 1 - EXC / 2) for c in cal); res['controle_ok'] = cok; res['veredito_da_regra'] = veredito(p, cok, True)
    json.dump(res, open(sys.argv[3], 'w'), indent=1, ensure_ascii=False)
    f = lambda n, r: print(f"{n:34s} a {r['a']:.4f} [{r['ic'][0]:.4f}; {r['ic'][1]:.4f}] Q {r['Q']:.1f} dQ(a=1) {r['z2_a1']:.1f} h2 {r['h2_livre']:.2f} | unif a {r['uniforme']['a']:.4f} [{r['uniforme']['ic'][0]:.4f}; {r['uniforme']['ic'][1]:.4f}] h2 {r['uniforme']['h2']:.3f} Q {r['uniforme']['Q']:.1f} | 1/l a {r['1/l']['a']:.4f} Q {r['1/l']['Q']:.1f} Q(a=1) {r['1/l']['Q_a1']:.1f}", r.get('p_alem_da_uniforme', ''))
    for g in nm:
        f(g, res['bruto'][g]); print('   F', np.round(res['bruto'][g]['F'], 3))
    if cal:
        f('CALIBRADO', p); print('   F', np.round(p['F'], 3), 'ep', np.round(p['ep'], 3)); [f(k, v) for k, v in s.items()]; print('sem um cromossomo', min(l.values()), max(l.values()), 'controle ok', cok, '| VEREDITO DA REGRA:', res['veredito_da_regra'], '| só inflação', p['so_inflacao'])
