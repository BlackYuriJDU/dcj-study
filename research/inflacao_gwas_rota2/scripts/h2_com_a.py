"""O que sobra da h2 publicada se o intercepto do LDSC for o `a` medido no P1, em vez de 1. Usa as somas por bloco de ../teto_herdabilidade/.
Uso: python -I h2_com_a.py ../teto_herdabilidade/dados/blocos.json resultados/p1.json resultados/h2_com_a.json"""
import importlib.util, json, pathlib, sys

s = importlib.util.spec_from_file_location('ldsc_min', pathlib.Path(__file__).resolve().parents[2] / 'teto_herdabilidade/scripts/ldsc_min.py'); L = importlib.util.module_from_spec(s); s.loader.exec_module(L)


def h2_dado(b, a):
    """O segundo passo do LDSC é linear no intercepto: h2(a) = h2 livre + c·(M/N)·(a livre − a)."""
    e = L.h2_dos_blocos(b); return e['h2'] + b['c'] * b['M'] / b['N'] * (e['a'] - a)


if __name__ == '__main__':
    b = json.load(open(sys.argv[1])); p = json.load(open(sys.argv[2]))['calibrado']; r = {k: h2_dado(b['E1_genoma'], a) for k, a in (('a = 1', 1.), ('a inferior', p['ic'][0]), ('a central', p['a']), ('a superior', p['ic'][1]))}
    r['E2 publicado antes'] = L.h2_dos_blocos(b['E2_genoma'])['h2']; json.dump(r, open(sys.argv[3], 'w'), indent=1, ensure_ascii=False); print(r)
