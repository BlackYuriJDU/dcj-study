"""Casos de sCJD esperados em biobancos com amostra perto do início.

Uso: python poder_preclinico.py <saida.json>
Escreve também <saida>.txt. Fontes e regra em ../PLANO.md.
"""
import json
import math
import sys

# França 1992-2016, mortalidade por sCJD por milhão de pessoas-ano
# (Denouel et al. 2023, Tabela S1), limite inferior da faixa -> taxa.
TAXA_FR = {45: 0.359, 50: 1.096, 55: 2.443, 60: 4.375, 65: 7.307,
           70: 7.881, 75: 8.973, 80: 6.306, 85: 2.514}
DURACAO = 4.1 / 12  # anos do início ao óbito (mediana, Reino Unido)

COORTES = {
    'UK Biobank': dict(n=503_317, faixas={(40, 50): .24, (50, 60): .34, (60, 70): .42}),
    'China Kadoorie Biobank': dict(n=512_891, faixas={
        (30, 40): .152, (40, 50): .298, (50, 60): .307, (60, 70): .179, (70, 80): .064}),
    'CKB ressurvey 2008': dict(n=19_802, faixas={
        (30, 40): .152, (40, 50): .298, (50, 60): .307, (60, 70): .179, (70, 80): .064}),
}


def taxa(idade):
    """Taxa por pessoa-ano; abaixo de 45 usa 45-49 e acima de 89 usa 85-89 (generoso abaixo de 45)."""
    faixa = min(max(int(idade // 5) * 5, 45), 85)
    return TAXA_FR[faixa] * 1e-6


def integral(a0, t0, t1, passo=0.01):
    """Integral da taxa entre t0 e t1 anos após a amostra, para idade a0 na amostra."""
    n = max(1, round((t1 - t0) / passo))
    h = (t1 - t0) / n
    return sum(taxa(a0 + t0 + (i + .5) * h) for i in range(n)) * h


def idades(faixas):
    """Idade uniforme dentro de cada década: pares (idade central do ano, peso)."""
    for (lo, hi), p in faixas.items():
        for a in range(lo, hi):
            yield a + .5, p / (hi - lo)


def esperado_janela(c, janela):
    """Casos com amostra até `janela` anos antes do início = óbitos entre DURACAO e janela+DURACAO."""
    return c['n'] * sum(w * integral(a, DURACAO, janela + DURACAO) for a, w in idades(c['faixas']))


def esperado_seguimento(c, inicios, fim):
    """Óbitos esperados do recrutamento até `fim`, com recrutamento uniforme em `inicios`."""
    tot = 0.0
    for r in inicios:
        tot += sum(w * integral(a, 0, fim - r, passo=0.05) for a, w in idades(c['faixas']))
    return c['n'] * tot / len(inicios)


def pessoas_para(casos, idade, janela):
    """Pessoas amostradas (todas na mesma idade) para esperar `casos` na janela."""
    return casos / integral(idade, DURACAO, janela + DURACAO)


def p_pelo_menos(k, mu):
    """P(X >= k) para X ~ Poisson(mu)."""
    return 1 - sum(math.exp(-mu) * mu ** i / math.factorial(i) for i in range(k))


def teto2(x):
    """Arredonda para cima com 2 algarismos significativos (limite superior não pode baixar)."""
    if x <= 0:
        return 0.0
    e = math.floor(math.log10(x)) - 1
    return math.ceil(x / 10 ** e) * 10 ** e


def main(out):
    res = {'janelas': {}, 'conferencia_ukb': {}, 'escala': {}}
    for j in (2, 5):
        res['janelas'][str(j)] = {k: esperado_janela(c, j) for k, c in COORTES.items()}
        res['janelas'][str(j)]['total'] = sum(res['janelas'][str(j)].values())
    # Recrutamento 2006-2010 (abril/2006 a julho/2010), óbitos censurados em 31/08/2024.
    inicios = [2006.3 + i * (2010.55 - 2006.3) / 40 for i in range(41)]
    esp = esperado_seguimento(COORTES['UK Biobank'], inicios, 2024.67)
    res['conferencia_ukb'] = {'esperado_scjd': esp, 'observado_cid_A81_0': 52,
                              'razao_obs_esp': 52 / esp}
    r = res['conferencia_ukb']['razao_obs_esp']
    res['recalibrado_pior_caso'] = {j: res['janelas'][j]['total'] * max(r, 1) for j in ('2', '5')}
    res['p_ao_menos_20'] = {j: p_pelo_menos(20, res['recalibrado_pior_caso'][j]) for j in ('2', '5')}
    res['amostras_65_para_dobrar'] = {j: pessoas_para(res['janelas'][j]['total'], 65, int(j))
                                      for j in ('2', '5')}
    # Sensibilidade sugerida pela conferência cega 09: sinal detectável 10 anos antes.
    s10 = {k: esperado_janela(c, 10) for k, c in COORTES.items()}
    s10['total'] = sum(s10.values())
    res['sensibilidade_janela_10'] = s10
    for idade in (55, 65, 75):
        res['escala'][str(idade)] = {str(j): pessoas_para(20, idade, j) for j in (2, 5)}
    json.dump(res, open(out, 'w'), indent=2, ensure_ascii=False)
    with open(out.rsplit('.', 1)[0] + '.txt', 'w') as txt:
        def p(s=''):
            print(s)
            txt.write(s + '\n')
        p('Casos de sCJD esperados com amostra guardada antes do início (taxas da França)')
        for j, d in res['janelas'].items():
            p(f'\nJanela de {j} anos:')
            for k, v in d.items():
                p(f'  {k:<24} {v:6.2f}')
        cu = res['conferencia_ukb']
        p(f"\nConferência UK Biobank (seguimento até 31/08/2024): esperado {cu['esperado_scjd']:.1f}"
          f" sCJD vs observado 52 óbitos A81.0 (todas as CJD); razão {cu['razao_obs_esp']:.2f}")
        p('\nPior caso: multiplicar pela razão acima (supõe que todo A81.0 é esporádico):')
        for j in ('2', '5'):
            p(f"  janela {j} anos: {res['recalibrado_pior_caso'][j]:5.2f} casos;"
              f" P(>=20 | Poisson) <= {teto2(res['p_ao_menos_20'][j]):.2g} (limite superior)")
        p('\nPessoas a amostrar (mesma idade) para esperar 20 casos na janela:')
        for idade, d in res['escala'].items():
            p(f"  idade {idade}: 2 anos {d['2']/1e6:5.2f} mi | 5 anos {d['5']/1e6:5.2f} mi")
        a = res['amostras_65_para_dobrar']
        p(f"\nAmostras extras aos 65 para dobrar o total: 2 anos {a['2']/1e3:.0f} mil | 5 anos {a['5']/1e3:.0f} mil")
        p(f"\nSensibilidade (janela de 10 anos, se o sinal existisse tão cedo): total"
          f" {res['sensibilidade_janela_10']['total']:.1f} casos")
        p('(Totais = limite superior de casos distintos: o ressurvey reamostra a linha de base.)')
        f = res['janelas']['2']['total']
        p(f"\nRegra fixada (<20 na janela de 2 anos): {'PARAR -> colaboração' if f < 20 else 'SEGUIR'}")


if __name__ == '__main__':
    main(sys.argv[1])
