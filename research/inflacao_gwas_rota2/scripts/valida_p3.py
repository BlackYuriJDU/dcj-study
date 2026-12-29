"""Validação do P3 por contagens simuladas: 3 populações com misturas diferentes em casos e controles, efeito estimado dentro de população
(equivale a ajustar por componentes), frequência combinada, e a mesma conta de `secundarios.py`. SIMULAÇÃO, não é dado real.
Uso: python -I valida_p3.py saida.json"""
import json, sys
import numpy as np

N1 = np.array([1900, 1500, 710]); N0 = np.array([7000, 3000, 3569]); N = (N1 + N0).sum(); P = N1.sum() / N


def simula(m, cen, V, rng):
    p = rng.uniform(.05, .5, m); fp = np.clip(p[:, None] + np.sqrt(.002 * p * (1 - p))[:, None] * rng.standard_normal((m, 3)), .01, .99)
    s = np.sqrt(p * (1 - p))[:, None]; dv = np.sqrt(V) * rng.standard_normal((m, 1)) * s
    d1 = {'genética': 1, 'artefato nos casos': 1, 'artefato nos controles': 0, 'metade em cada lado': .5 ** .5, 'nada': 0}[cen]
    d0 = {'artefato nos controles': 1, 'metade em cada lado': .5 ** .5}.get(cen, 0); dv0 = np.sqrt(V) * rng.standard_normal((m, 1)) * s
    f1 = rng.binomial(2 * N1, np.clip(fp + d1 * dv, .001, .999)) / (2 * N1); f0 = rng.binomial(2 * N0, np.clip(fp + d0 * dv0, .001, .999)) / (2 * N0)
    w = N1 * N0 / (N1 + N0); dl = ((f1 - f0) * w).sum(1) / w.sum(); fb = (f1 * N1 + f0 * N0).sum(1) / N; v0 = 1 / (2 * w.sum())
    ref = np.c_[fp[:, 0], rng.binomial(2 * 100, fp) / 200, np.ones(m)]; W = 1 / s; r = (fb - ref @ np.linalg.lstsq(ref * W, fb * W[:, 0], rcond=None)[0]) / s[:, 0]; dl = dl / s[:, 0]
    x = dl * r; Vh = (dl ** 2).mean() - v0 * 1.0
    return x.mean(), x.std() / np.sqrt(m), Vh


rng = np.random.default_rng(7); res = {}
for cen in ('nada', 'genética', 'artefato nos casos', 'artefato nos controles', 'metade em cada lado'):
    V = 4e-5; c, ep, Vh = simula(600_000, cen, 0 if cen == 'nada' else V, rng); den = V if cen == 'nada' else Vh
    res[cen] = dict(cov=c, ep=ep, z=c / ep, parte_dos_controles=(P * den - c) / den if cen != 'nada' else None, ep_parte=ep / den); print(cen, {k: None if v is None else round(float(v), 8) for k, v in res[cen].items()})
json.dump(res, open(sys.argv[1], 'w'), indent=1, ensure_ascii=False)
