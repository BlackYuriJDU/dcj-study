"""Simulação de métodos (research/simulacao_metodos): plano congelado, critérios e números recalculados das tabelas,
e sementes que reproduzem linhas versionadas. A simulação inteira não roda aqui."""
import csv
import hashlib
import inspect
import json
import re
import subprocess
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import pytest

BASE = Path(__file__).resolve().parents[1]
SIM = BASE / "research" / "simulacao_metodos"
RES = SIM / "resultados"
GABARITO = BASE / "verificacao" / "11-simulacao-metodos" / "GABARITO.md"
SHA_FASE2 = "0b1e70430e2f50fca2f7df6b54eaf5f02d77660c059cc94ccd1851897fbd22ea"
SHA_PLANO = "b2e6fafa1f5d8690884f0e7ed595071f5fd970762b4bd2bbb9911e8eb247f937"
sys.path.insert(0, str(SIM / "scripts"))
import sim_comum as K  # noqa: E402
import mutantes as M  # noqa: E402
import numpy as np  # noqa: E402
import resumo as R  # noqa: E402
import resumo_fase2 as F  # noqa: E402
import s2_abf  # noqa: E402
import s2_susie  # noqa: E402
import s3_painel  # noqa: E402
import s4_n  # noqa: E402
import extra_v8  # noqa: E402

FAIXAS = ["0", "0.2", "0.5", "0.8", "0.95"]


def pct(x):
    """Proporção em %, uma casa, meio para cima, vírgula decimal."""
    return str((Decimal(str(round(x, 6))) * 100).quantize(Decimal("0.1"), ROUND_HALF_UP)).replace(".", ",")


def tsv(nome):
    with open(RES / nome, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="module")
def res():
    return json.loads((RES / "resumo.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def rel():
    return (SIM / "RELATORIO.md").read_text(encoding="utf-8")


def test_plano_congelado():
    """O PLANO.md não muda depois do congelamento; mudança entra como adendo datado em ADENDOS.md."""
    assert hashlib.sha256((SIM / "PLANO.md").read_bytes()).hexdigest() == SHA_PLANO
    ad = (SIM / "ADENDOS.md").read_text(encoding="utf-8")
    fase2 = ad.split("## 28/12/2026, detalhamento de S3 e S4, antes de rodar a fase 2\n")[1].split("\n## ")[0].strip()
    assert hashlib.sha256(fase2.encode()).hexdigest() == SHA_FASE2


def test_resumo_e_o_que_as_tabelas_dao(res):
    novo = {"rotulo": "simulação de métodos", "abf_grade": R.grade(), "abf_prior": R.prior(), "susie": R.susie(),
            "conferencias": R.conferencias(), "desvio_susie_e": R.desvio_susie()}
    assert json.loads(json.dumps(novo)) == res


def test_celulas_completas():
    g, s = tsv("s2_abf_grade.tsv"), tsv("s2_susie.tsv")
    assert len(g) == 322 * 3 and {r["n"] for r in g} == {"2000"}
    assert len(s) == 31 * 650 and all(r["fim"] == "." for r in s) and not any(r["erro"] for r in s)


def test_sementes_reproduzem_a_grade_do_coloc_abf():
    """Uma célula inteira (H3, r² 0,5, λ 6 e 5, n₂ 4.000: a pior do critério 1) refeita com o código atual."""
    chave = (3, 2, 3, 2, 1)
    velhas = [r for r in tsv("s2_abf_grade.tsv") if tuple(int(r[c]) for c in s2_abf.CHAVE) == chave]
    novas = s2_abf.celula((*chave, 2000))
    assert len(velhas) == len(novas) == 3
    for v, n in zip(velhas, novas):
        assert (int(v["x80"]), int(v["x90"])) == (n["x80"], n["x90"])
        assert float(v["media_h4"]) == pytest.approx(n["media_h4"], abs=1e-8)


def test_sementes_reproduzem_o_susie_com_a_biblioteca_sem_atalho():
    velhas = {tuple(r[c] for c in s2_susie.CHAVE): r for r in tsv("s2_susie.tsv")}
    for t in ((4, -1, 1, 7), (3, 3, 0, 11)):
        n, v = s2_susie.repeticao(t, rapido=False)[0], velhas[tuple(map(str, t))]
        assert (str(n["n_cs1"]), str(n["n_cs2"])) == (v["n_cs1"], v["n_cs2"])
        for c in ("susie_h4_5e6", "abf_h4_5e6"):
            assert (n[c] == "") == (v[c] == "")
            if v[c]:
                assert float(v[c]) == pytest.approx(n[c], abs=1e-6)


def test_erros_plantados_mudam_o_resultado():
    """Cada mutante ainda se aplica ao código real (senão a importação para) e muda o PP.H4 de uma região sorteada."""
    reg = K.regiao()
    rng = K.rng_de(11, 0)
    _, _, z1, z2 = reg.grade(rng, 3, 2, 4.0, 4.0)
    t1, t2 = reg.tracos(z1, z2, 4_000)
    certo = M.pp_abf(K.C, t1, t2)[4]
    assert all(abs(M.pp_abf(m, t1, t2)[4] - certo) > 1e-4 for m in M.ABF_MUT.values())
    assert M.SUSIE_D.P12_COLOC_SUSIE == 1e-5 and K.S.P12_COLOC_SUSIE == 5e-6
    certo, mut = M.cadeia(reg, rng, z1, z2, 4_000)
    assert len(certo[0]) == reg.p > len(mut[0])


def test_criterios_no_relatorio(res, rel):
    a, s = res["abf_grade"]["criterio1"]["1e5"], res["susie"]["criterio1"]["susie_5e6"]
    assert not a["calibrado"] and not s["calibrado"]
    acima = sum(c["p90"]["taxa"] > 0.05 for c in a["lista_falhas"])
    assert {c["faixa"] for c in a["lista_falhas"]} == {"0.5"} == {c["faixa"] for c in s["lista_falhas"]}
    assert f"{a['falhas']} de {a['celulas']} células falham, todas com r² 0,5. Em {acima} delas" in rel
    assert f"nas outras {a['falhas'] - acima} só o IC passa" in rel
    assert f"{s['falhas']} de {s['celulas']} falham" in rel
    pior = s["lista_falhas"][0]["p90"]
    assert f"{pct(pior['taxa'])}% (IC {pct(pior['ic'][0])} a {pct(pior['ic'][1])}) com n₂ = 2.156" in rel
    assert res["abf_grade"]["criterio1"]["1e6"]["calibrado"] and res["susie"]["criterio1"]["susie_1e6"]["calibrado"]
    assert f"até {pct(a['por_faixa']['0.5']['p90_max'])}% das regiões (`coloc.abf`)" in rel
    assert (f"chega a {pct(a['por_faixa']['0.95']['p90_max'])}% e {pct(s['por_faixa']['0.95']['p90_max'])}%") in rel
    n = [res["abf_grade"]["criterio2"][p]["adequadas"] for p in ("1e5", "5e6", "1e6")]
    assert f"{n[0]} de 50 células com p12 = 10⁻⁵, {n[1]} com 5×10⁻⁶ e {n[2]} com 10⁻⁶" in rel
    assert all(min(l1, l2) >= 5 for l1, l2, _ in res["abf_grade"]["criterio2"]["1e5"]["lista"]) and n[0] == 18
    p = next(c for c in res["abf_grade"]["poder"]["1e5"] if (c["l1"], c["l2"], c["n2"]) == (4, 4, 2156))
    assert f"só passa de 0,8 em {pct(p['p80']['taxa'])}% das regiões" in rel


def test_tabelas_do_relatorio(res, rel):
    c1 = res["abf_grade"]["criterio1"]
    for f in FAIXAS:
        cel = " | ".join(f"{pct(c1[p]['por_faixa'][f]['p90_min'])} a {pct(c1[p]['por_faixa'][f]['p90_max'])}%"
                         for p in ("1e5", "5e6", "1e6"))
        nome = f.replace(".", ",") + (" (fora do critério)" if f in ("0.8", "0.95") else "")
        assert f"| {nome} | {cel} |" in rel
    cel = {(c["cfg"], c["faixa"]): c for c in res["susie"]["celulas"] if c["hip"] in (3, 4)}
    for g, rot in ((2, "4; 4; 2.156"), (0, "6; 6; 2.156"), (1, "8; 8; 2.156"), (3, "6; 6; 4.000"),
                   (4, "5,78; 14,43; 4.000")):
        v = [cel[g, f]["5e6"][m]["p80"]["taxa"] for f in (None, "0.8") for m in ("abf", "susie")]
        assert f"| {rot} | " + " | ".join(f"{pct(x)}%" for x in v) + " |" in rel
    rele = res["susie"]["relevantes"]
    assert f"em {len(rele['5e6'])} das {len(res['susie']['celulas'])} células" in rel and rele["1e6"] == []
    assert all(c["5e6"]["pareada_80"]["dif"] < 0 for c in res["susie"]["celulas"] if c["5e6"]["pareada_80"]["relevante"])
    com = [c for c in res["susie"]["celulas"] if c["hip"]]
    cob = [c[q]["taxa"] for c in com for q in ("cobre1", "cobre2")]
    assert f"contém a causal em {pct(min(cob))}% a {pct(max(cob))}%" in rel
    dois = max(c[q]["taxa"] for c in com for q in ("dois_cs1", "dois_cs2"))
    assert f"no máximo {pct(dois)}% das regiões de qualquer célula" in rel
    assert f"acontece em {pct(cel[2, None]['ambos_cs']['taxa'])}% das regiões H4" in rel


def test_calibracao_sob_o_prior(res, rel):
    pr = res["abf_prior"]
    iguais = [pr[f"{n}|metodo={p}|verdade={p}"] for n in (2156, 4000) for p in ("1e5", "5e6", "1e6")]
    assert all(c["calibrado"] for c in iguais)
    maior = f"{max(c['maior_dif'] for c in iguais):.3f}".replace(".", ",")
    todas = f"{max(abs(b['previsto'] - b['observado']) for c in iguais for b in c['bins']):.3f}".replace(".", ",")
    assert f"nas faixas com precisão para julgar, foi {maior} (limite 0,05). Contando as inconclusivas, chega a {todas}" in rel
    prec, inc = sum(c["precisas"] for c in iguais), sum(c["inconclusivas"] for c in iguais)
    assert f"Das {prec + inc} faixas" in rel and f"{prec} têm precisão para julgar; **{inc} são inconclusivas**" in rel
    err = [pr[f"{n}|metodo=1e5|verdade=1e6"] for n in (2156, 4000)]
    u = [c["bins"][-1]["observado"] for c in err]
    assert f"só {pct(u[0])}% (n₂ = 2.156) e {pct(u[1])}% (n₂ = 4.000)" in rel
    assert f"{max(c['maior_dif'] for c in err):.2f}".replace(".", ",") == "0,52" and "chega a 0,52" in rel


def test_menor_bateria(rel):
    """Refaz a escolha a partir de s1_subconjuntos.tsv e confere a confirmação como publicada, com o alarme falso."""
    boas = []
    for r in tsv("s1_subconjuntos.tsv"):
        m = int(r["baterias"])
        if all(K.ic(int(r[v]), m)[0] >= 0.95 for v in "abcde") and K.ic(int(r["certo"]), m)[1] <= 0.05:
            q = r["bateria"].split("+")
            boas.append((len(q), int(r["n"]), int(r["regioes"]), q))
    esc = json.loads((RES / "s1_escolha.json").read_text())["escolhida"]
    assert min(boas) == (3, esc["n"], esc["regioes"], esc["verificacoes"]) and len(boas) == 26
    assert "Dos 889 subconjuntos avaliados, 26 passam" in rel and len(tsv("s1_subconjuntos.tsv")) == 889
    conf = {r["versao"]: r for r in tsv("s1_confirmacao.tsv") if r["verificacao"] == "V1+V3+V6"}
    assert all(conf[v]["reprovou"] == "100" for v in "abcde") and conf["certo"]["reprovou"] == "1"
    assert float(conf["certo"]["ic_sup"]) > 0.05 and "**não foi confirmado**" in rel
    ad = " ".join((SIM / "ADENDOS.md").read_text(encoding="utf-8").split())
    sup = pct(float(conf["certo"]["ic_sup"]))
    assert f"{conf['certo']['reprovou']} alarme falso em {conf['certo']['baterias']}" in ad and f"(até {sup}%)" in ad
    assert f"IC até {sup}%" in rel


def test_conferencias_e_erro_e(res, rel):
    c = res["conferencias"]
    assert (c["oraculo_r"]["conferem"], c["oraculo_r"]["n"]) == (155, 155) and c["oraculo_r"]["delta_susie_max"] <= 1e-6
    assert (c["lib_pura"]["mesmos_cs"], c["lib_pura"]["n"]) == (62, 62) and c["lib_pura"]["delta_max"] <= 1e-6
    d = {(x["hip"], x["cfg"]): x for x in res["desvio_susie_e"]}
    a, b = d[3, 1], d[3, 2]
    assert (f"{pct(a['mut_80']['taxa'])}% das regiões contra {pct(a['certo_80']['taxa'])}% na versão certa (λ 6; 6) e em "
            f"{pct(b['mut_80']['taxa'])}% contra {pct(b['certo_80']['taxa'])}%") in rel


def test_executor_retoma_sem_tarefa_pela_metade(tmp_path, monkeypatch):
    """Arquivo cortado no meio de uma tarefa de duas linhas: a retomada refaz a tarefa inteira."""
    monkeypatch.setattr(K, "RESULTADOS", tmp_path)
    tarefas = [(k,) for k in range(4)]
    inteiro = K.executar("t", ("k", "i"), ("k",), tarefas, _duas_linhas, 1).read_text()
    assert len(inteiro.splitlines()) == 9
    (tmp_path / "t.tsv").write_text("k\ti\tfim\n2\t0\t+\n2\t1\t.\n0\t0\t+\n0\t")
    assert K.executar("t", ("k", "i"), ("k",), tarefas, _duas_linhas, 1).read_text() == inteiro


def _duas_linhas(t):
    return [{"k": t[0], "i": i} for i in (0, 1)]


def secao(txt, titulo):
    """Trecho entre um título (ou marcador) e o próximo do mesmo tipo."""
    return re.split(r"\n(?=## |p12 = |\(a\) mistura|\(b\) mistura)", txt.split(titulo, 1)[1])[0]


def test_gabarito_cego_vem_das_tabelas():
    inteiro = GABARITO.read_text(encoding="utf-8")
    g = {(float(r["p12"]), float(r["lambda1"]), r["hip"], int(r["faixa"])): r for r in tsv("s2_abf_grade.tsv")
         if r["lambda1"] == r["lambda2"] and r["n2"] == "2156"}
    for p12, rot in ((1e-5, "p12 = 10⁻⁵\n"), (1e-6, "p12 = 10⁻⁶\n")):
        txt = secao(inteiro, rot)
        for lam in (4, 6, 8):
            for h, f in [("3", i) for i in range(5)] + [("4", -1)]:
                r = g[p12, lam, h, f]
                n = int(r["n"])
                cel = []
                for x in (int(r["x80"]), int(r["x90"])):
                    lo, hi = K.ic(x, n)
                    cel.append(f"{pct(x / n)} ({pct(lo)}–{pct(hi)})")
                nome = "H4" if h == "4" else "H3, r² " + FAIXAS[f].replace(".", ",")
                assert f"| {lam} | {nome} | {cel[0]} | {cel[1]} |" in txt


def test_gabarito_prompts_2_a_4(res):
    txt = GABARITO.read_text(encoding="utf-8")

    def ic(c):
        return [100 * c["taxa"], 100 * c["ic"][0], 100 * c["ic"][1]]
    p2 = secao(txt, "## Prompt 2")
    n = 0
    for c in res["susie"]["celulas"]:
        if c["cfg"] in (0, 1) and c["hip"] in (3, 4) and c["faixa"] in (None, "0.5", "0.8", "0.95"):
            m, d = c["5e6"], c["5e6"]["pareada_80"]
            nome = "H4" if c["hip"] == 4 else "H3, r² " + c["faixa"].replace(".", ",")
            ln = next(x for x in p2.splitlines() if x.startswith(f"| {c['l1']:.0f} | {nome} | "))
            lidas = [float(x.replace(",", ".")) for x in re.findall(r"-?\d+,\d", ln.split(nome)[1])]
            espera = [*ic(m["susie"]["p80"]), *ic(m["susie"]["p90"]), *ic(m["abf"]["p80"]), *ic(m["abf"]["p90"]),
                      100 * c["ambos_cs"]["taxa"], *ic({"taxa": d["dif"], "ic": d["ic"]})]
            assert lidas == pytest.approx(espera, abs=0.056)
            n += 1
    assert n == 8
    for rot, ver in (("(a) mistura", "1e5"), ("(b) mistura", "1e6")):
        lidas = [[float(x.replace(",", ".")) for x in ln.strip("| ").split(" | ")]
                 for ln in secao(txt, rot).splitlines() if ln.startswith("| 0,")]
        bins = res["abf_prior"][f"4000|metodo=1e5|verdade={ver}"]["bins"]
        assert len(lidas) == len(bins) == 10
        for a, b in zip(lidas, bins):
            assert a == pytest.approx([b["previsto"], b["observado"], b["meia_ic"]], abs=0.00051)
    des = {(r["mutante"], r["hip"], r["faixa"]): r for r in tsv("s1_desvio.tsv") if r["cfg"] == "2"}
    p4 = secao(txt, "## Prompt 4")
    for v in "abcde":
        ln = next(x for x in p4.splitlines() if x.startswith(f"| {v} | "))
        lidas = [float(x.replace(",", ".")) for x in ln.strip("| ").split(" | ")[1:]]
        r4, r3 = des[v, "4", "-1"], des[v, "3", "3"]
        assert lidas == pytest.approx([float(r4["delta_mediana"]), int(r4["fora_001"]) / 1000,
                                       float(r3["delta_mediana"]), int(r3["fora_001"]) / 1000], abs=0.00051)


def test_tabela_dos_erros_plantados(rel):
    """Medianas, menor n de cada verificação e testes da suíte que falham, como na tabela da seção S1."""
    des, det = tsv("s1_desvio.tsv"), tsv("s1_deteccao.tsv")
    suite = {r["versao"]: int(r["falham"]) for r in tsv("extra_suite_atual.tsv")}
    assert suite["certo"] == 0
    for v in "abcde":
        linha = next(x for x in rel.splitlines() if x.startswith(f"| {v}: ")).split(" | ")
        med = [float(next(r["delta_mediana"] for r in des if (r["mutante"], r["cfg"], r["hip"], r["faixa"]) ==
                          (v, "2", *k))) for k in (("4", "-1"), ("3", "3"))]
        lidas = [float(x.replace("−", "-").replace(",", ".")) for x in linha[1].split("; ")]
        assert lidas == pytest.approx(med, abs=0.0051)
        menor = {}
        for q in (f"V{i}" for i in range(1, 8)):
            falso = {r["n"]: float(r["ic_sup"]) for r in det if (r["verificacao"], r["versao"]) == (q, "certo")}
            ns = [int(r["n"]) for r in det if (r["verificacao"], r["versao"]) == (q, v)
                  and float(r["ic_inf"]) >= 0.95 and falso[r["n"]] <= 0.05]
            if ns:
                menor[q] = min(ns)
        lido = {x.split(" (")[0]: int(x.split("(")[1].rstrip(")").replace(".", "")) for x in linha[2].split(", ")}
        assert lido == menor
        assert int(linha[3].strip(" |*").split()[0]) == suite[v]


def test_resumo_em_ingles_traz_os_mesmos_numeros(res):
    en = (SIM / "RELATORIO.en.md").read_text(encoding="utf-8")
    a, s = res["abf_grade"]["criterio1"]["1e5"], res["susie"]["criterio1"]["susie_5e6"]

    def p(x):
        return pct(x).replace(",", ".")
    p42 = next(c for c in res["abf_grade"]["poder"]["1e5"] if (c["l1"], c["l2"], c["n2"]) == (4, 4, 2156))["p80"]
    for frase in (f"up to {p(a['por_faixa']['0.5']['p90_max'])}% of regions", f"{a['falhas']} of {a['celulas']} cells",
                  f"{p(s['por_faixa']['0.5']['p90_max'])}% with `coloc.susie`", f"{s['falhas']} of {s['celulas']} fail",
                  f"reach {p(a['por_faixa']['0.95']['p90_max'])}% and {p(s['por_faixa']['0.95']['p90_max'])}%",
                  f"in {p(p42['taxa'])}% of regions", "82.5–83.1%", "26 of 60 bins"):
        assert frase in en, frase


@pytest.fixture(scope="module")
def res2():
    return json.loads((RES / "resumo_fase2.json").read_text(encoding="utf-8"))


def test_resumo_da_fase_2_e_o_que_as_tabelas_dao(res2):
    novo = {"rotulo": "simulação de métodos", "s3": F.s3(), "s4": F.s4(), "conferencias": F.conferencias()}
    assert json.loads(json.dumps(novo)) == res2
    assert res2["s3"]["incompletas"] == res2["s4"]["incompletas"] == []
    assert len(tsv("s3_painel.tsv")) == 6 * 650 * 4 and len(tsv("s4_n.tsv")) == 6 * 650


def test_sementes_da_fase_2_reproduzem_as_tabelas():
    """Uma repetição de S3 (LD verdadeiro e painel de 503) e uma de S4 refeitas com o código atual."""
    velhas = {(r["hip"], r["cfg"], r["rep"], r["painel"]): r for r in tsv("s3_painel.tsv")}
    for n in s3_painel.repeticao((3, 2, 2, 5), quais=(0, 2)):
        v = velhas["3", "2", "5", str(n["painel"])]
        assert (str(n["n_cs1"]), str(n["n_cs2"])) == (v["n_cs1"], v["n_cs2"])
        assert (n["susie_h4"] == "") == (v["susie_h4"] == "")
        assert float(v["susie_h4"] or 0) == pytest.approx(float(n["susie_h4"] or 0), abs=1e-6)
    n = s4_n.repeticao((4, -1, 0, 3))[0]
    v = next(r for r in tsv("s4_n.tsv") if (r["hip"], r["cfg"], r["rep"]) == ("4", "0", "3"))
    for c in [x for x in v if x.endswith("_h4")]:
        assert (n[c] == "") == (v[c] == "") and float(v[c] or 0) == pytest.approx(float(n[c] or 0), abs=1e-6)


def test_painel_simulado_tem_o_erro_que_a_teoria_preve():
    """Var(r amostral) = (1 − r²)²/(n − 1), na média dos pares."""
    R0 = K.regiao().R
    iu = np.triu_indices(len(R0), 1)
    for k, n in ((1, 100), (2, 503), (3, 2000)):
        e2 = np.mean([(s3_painel.matriz(4, -1, 2, i, k)[iu] - R0[iu]) ** 2 for i in range(8)], axis=0)
        assert e2.mean() / ((1 - R0[iu] ** 2) ** 2 / (n - 1)).mean() == pytest.approx(1, abs=0.2)


def test_coloc_abf_com_beta_e_ep_nao_usa_n():
    """Com β e EP dados, nenhuma função do coloc.abf recebe tamanho de amostra."""
    for f in (K.C.log_abf, K.C.combinar, K.C.coloc):
        assert not {"n", "N", "n1", "n2", "n_eff"} & set(inspect.signature(f).parameters)


def test_s3_no_relatorio(res2, rel):
    s3 = res2["s3"]
    cel = {(c["hip"], c["cfg"], c["painel"]): c for c in s3["celulas"]}
    for p, nome in ((0, "LD verdadeiro"), (2000, "2.000"), (503, "503"), (100, "100")):
        k = s3["criterio"][str(p)]
        assert k["julgadas"] == 12 and k["adequada"] == (p != 100)
        falso = [" e ".join(pct(cel[h, g, p]["tracos"]["2"]["dois_ou_falha"]["taxa"]) for h in (4, 3)) for g in range(3)]
        cob = " e ".join(pct(cel[h, 2, p]["tracos"]["2"]["cobre_conjunto"]["taxa"]) for h in (4, 3))
        assert (f"| {nome} | {len(k['falham_falso_sinal'])} | {len(k['falham_cobertura'])} | "
                + " | ".join(f"{x}%" for x in (*falso, cob)) + " |") in rel
    alto = max(cel[h, 2, 503]["tracos"]["2"]["dois_ou_falha"]["ic"][1] for h in (4, 3))
    assert f"o IC do falso segundo sinal vai até {pct(alto)}%" in rel
    dif = {c["painel"]: 0 for c in s3["celulas"]}
    for c in s3["celulas"]:
        assert not c["contra_verdadeira"]["p80"]["relevante"]
        dif[c["painel"]] = max(dif[c["painel"]], abs(c["contra_verdadeira"]["p80"]["dif"]))
    assert max(dif, key=dif.get) == 100 and f"a maior é de {pct(dif[100])} ponto, com 100 pessoas" in rel
    pior, p503 = (max((c for c in s3["celulas"] if c["painel"] == p), key=lambda c: c["contra_verdadeira"]["muda_classe"]["x"])
                  for p in (100, 503))
    m, m503 = (c["contra_verdadeira"]["muda_classe"] for c in (pior, p503))
    assert (pior["hip"], pior["cfg"]) == (4, 2)
    assert f"Com {pior['painel']} pessoas, até {m['x']} de 650 regiões trocam de classe ({pct(m['taxa'])}%, eQTL forte e mesma causal)" in rel
    assert f"o PP.H4 muda cerca de {pior['contra_verdadeira']['delta_abs_p95']:.2f} ou mais".replace(".", ",").replace("PP,H4", "PP.H4") in rel
    assert f"Com {p503['painel']} pessoas são no máximo {m503['x']} de 650 ({pct(m503['taxa'])}%)" in rel
    dg = {(c["painel"], c["cfg"], c["hip"], q): x["diagnostico"]["prob_maior"] for c in s3["celulas"]
          for q, x in c["tracos"].items() if "diagnostico" in x}

    def v(x):
        return f"{x:.2f}".replace(".", ",")
    assert f"Nas {len(dg)} combinações" in rel and f"fica entre {v(min(dg.values()))} e {v(max(dg.values()))}" in rel
    assert [k for k in dg if k[0] == 503] == [(503, 2, 4, "2"), (503, 2, 3, "2")]
    assert f"as duas comparações dão {v(dg[503, 2, 4, '2'])} e {v(dg[503, 2, 3, '2'])}" in rel
    assert sum(x["falha"] for c in s3["celulas"] for x in c["tracos"].values()) == 1
    assert "uma única falha em 31.200 ajustes" in rel and 2 * len(tsv("s3_painel.tsv")) == 31_200


def test_s4_no_relatorio(res2, rel):
    s4 = res2["s4"]
    assert s4["controle_delta_max"] == 0 and s4["falhas"] == 0 and len(s4["celulas"]) == 42
    assert not any(c["relevante"] for c in s4["celulas"]) and all(c["muda"]["ic"][1] < 0.05 for c in s4["celulas"])
    linhas = [x.split(" | ") for x in rel.split("## S4. n errado")[1].splitlines() if x.startswith("| `coloc.")]
    ordem = [("susie", v) for v in ("gwas_ef", "eqtl_meio", "eqtl_dobro")]
    ordem += [("abf", v) for v in ("gwas_ef_phi", "gwas_total_05", "eqtl_meio", "eqtl_dobro")]
    assert len(linhas) == len(ordem)
    nomes = {"susie": "`coloc.susie`", "abf": "`coloc.abf`, EP reconstruído", "gwas_ef": "GWAS: efetivo (12.618)",
             "gwas_ef_phi": "GWAS: efetivo, com φ real", "gwas_total_05": "GWAS: total, com φ = 0,5",
             "eqtl_meio": "eQTL: metade (2.000)", "eqtl_dobro": "eQTL: dobro (8.000)"}
    for ln, (m, v) in zip(linhas, ordem):
        assert ln[0] == f"| {nomes[m]}" and ln[1].startswith(nomes[v])
        cs = [c for c in s4["celulas"] if (c["metodo"], c["n_errado"]) == (m, v)]
        pior = [pct(max(c["muda"]["taxa"] for c in cs if c["extra"] == e)) for e in (False, True)]
        assert ln[2:] == [f"{pior[0]}%", f"{pior[1]}% |"]
    pior = max(c["muda"]["taxa"] for c in s4["celulas"])
    assert f"No pior caso, {pct(pior)}% das regiões mudam de classe" in rel
    assert f"no máximo {max(c['muda']['x'] for c in s4['celulas'])} de 650 regiões, abaixo do limite de 5%" in rel
    assert max(c["delta_abs_p95"] for c in s4["celulas"]) < 0.06
    salto = [r for r in tsv("s4_n.tsv") for v in ("eqtl_meio", "eqtl_dobro")
             if abs(float(r[f"susie_{v}_h4"] or 0) - float(r["susie_certo_h4"] or 0)) > 0.05]
    assert len(salto) == 4 and "Em 4 regiões" in rel
    grande = max(c["delta_abs_max"] for c in s4["celulas"] if c["metodo"] == "susie")
    assert f"mudou em até {grande:.2f}".replace(".", ",") in rel
    o = res2["conferencias"]["oraculo_r"]
    assert [(o[k]["conferem"], o[k]["n"]) for k in ("s3", "s4", "s4_abf")] == [(72, 72), (72, 72), (108, 108)]
    assert max(x["delta_max"] for x in o.values()) < 5e-9 and "maior: 5×10⁻⁹" in rel
    lib = res2["conferencias"]["lib_pura"]
    assert (lib["mesmos_cs"], lib["n"]) == (48, 48) and lib["delta_max"] <= 1e-6


def test_resumo_em_ingles_e_artigo_trazem_os_numeros_das_tabelas(res, res2):
    """Rótulos obrigatórios do rascunho e números do resumo, dos resultados e da discussão."""
    en = (SIM / "RELATORIO.en.md").read_text(encoding="utf-8")
    art = (SIM / "artigo" / "manuscrito.md").read_text(encoding="utf-8")
    assert art.startswith("> **Rascunho, não revisado por humano, não submeter.**") and "@@" not in art
    assert "## 5. Limitations" in art and "**Use of AI.** Claude (Anthropic)" in art

    def p(x):
        return pct(x).replace(",", ".")

    def faixa(d):
        return f"{p(d['p90_min'])}–{p(d['p90_max'])}"
    a, s = res["abf_grade"]["criterio1"], res["susie"]["criterio1"]["susie_5e6"]
    for f in FAIXAS:
        nome = f + (" (outside the criterion)" if f in ("0.8", "0.95") else "")
        assert (f"| {nome} | {faixa(a['1e5']['por_faixa'][f])} | {faixa(a['1e6']['por_faixa'][f])} | "
                f"{faixa(s['por_faixa'][f])} |") in art
    cel = {(c["hip"], c["painel"]): c["tracos"]["2"] for c in res2["s3"]["celulas"] if c["cfg"] == 2}
    for k, nome in ((0, "True matrix"), (2000, "Panel, 2,000 people"), (503, "Panel, 503 people"), (100, "Panel, 100 people")):
        v = [" / ".join(p(cel[h, k][x]["taxa"]) for h in (4, 3)) for x in ("dois_ou_falha", "cobre_conjunto")]
        assert f"| {nome} | {v[0]} | {v[1]} |" in art
    k = res2["s3"]["criterio"]["100"]
    assert f"failed {len(k['falham_falso_sinal'])} for false second signals and {len(k['falham_cobertura'])} for coverage" in art
    falso, pior = p(cel[4, 100]["dois_ou_falha"]["taxa"]), p(max(c["muda"]["taxa"] for c in res2["s4"]["celulas"]))
    for t in (en, art):
        assert f"in {falso}% of regions" in t and f"at most {pior}% of regions across PP.H4 = 0.8" in t
    sus = p(max(c["muda"]["taxa"] for c in res2["s4"]["celulas"] if c["metodo"] == "susie"))
    dif = p(max(abs(c["contra_verdadeira"]["p80"]["dif"]) for c in res2["s3"]["celulas"]))
    alto = p(max(cel[h, 503]["dois_ou_falha"]["ic"][1] for h in (4, 3)))
    p42 = next(c for c in res["abf_grade"]["poder"]["1e5"] if (c["l1"], c["l2"], c["n2"]) == (4, 4, 2156))["p80"]
    rele = [c for c in res["susie"]["celulas"] if c["5e6"]["pareada_80"]["relevante"]]
    s3, s4 = res2["s3"]["celulas"], res2["s4"]["celulas"]
    troca = {k: max(c["contra_verdadeira"]["muda_classe"]["x"] for c in s3 if c["painel"] == k) for k in (100, 503)}
    p95 = max(c["contra_verdadeira"]["delta_abs_p95"] for c in s3 if c["painel"] == 100)
    salto = [r for r in tsv("s4_n.tsv") for v in ("eqtl_meio", "eqtl_dobro")
             if (r["susie_certo_cs1"], r["susie_certo_cs2"]) != (r[f"susie_{v}_cs1"], r[f"susie_{v}_cs2"])
             and abs(float(r[f"susie_{v}_h4"] or 0) - float(r["susie_certo_h4"] or 0)) > 0.05]
    grande = max(c["delta_abs_max"] for c in s4 if c["metodo"] == "susie")
    iguais = [res["abf_prior"][f"{n}|metodo={q}|verdade={q}"] for n in (2156, 4000) for q in ("1e5", "5e6", "1e6")]
    prec, inc = sum(c["precisas"] for c in iguais), sum(c["inconclusivas"] for c in iguais)
    dif_prec = max(c["maior_dif"] for c in iguais)
    dif_todas = max(abs(b["previsto"] - b["observado"]) for c in iguais for b in c["bins"])
    o = tsv("oraculo_r_fase2.tsv")
    regioes = {tuple(r["caso"].split("_")[:5]) for r in o}
    assert f"passes all {res2['s3']['criterio']['503']['julgadas']} checks" in en
    painel = en.split("**Panel LD (phase 2).**")[1].split("With 100 people")[1].split("This is the optimistic case")[0]
    assert f"up to {troca[100]} of 650 switch class" in painel and f"among those bins {dif_prec:.3f}; {inc} of {prec + inc} bins" in en
    assert max(c["delta_abs_p95"] for c in s4) < 0.06
    ad = (SIM / "ADENDOS.md").read_text(encoding="utf-8").split("## 29/12/2026, correções de texto")[1].split("\n## ")[0]
    o1, puro = res2["conferencias"], tsv("s3_lib_pura.tsv")
    for frase in (f"com 100 pessoas, até {troca[100]} de 650 trocam de classe",
                  f"({dif_prec:.3f}) é só das faixas com precisão para julgar; entre todas é {dif_todas:.3f}".replace(".", ","),
                  f"As {len(o)} conferências no R são comparações em {len(regioes)} regiões",
                  f"as {o1['lib_pura']['n']} do atalho são em {len({(r['hip'], r['cfg'], r['rep']) for r in puro})}"):
        assert frase in ad, frase
    for frase in (f"in {len(salto)} regions the wrong eQTL n made a credible set appear or vanish, and PP.H4 changed by up to "
                  f"{grande:.2f}", f"With 100 people, up to {troca[100]} of 650 regions switched class", f"changed by about {p95:.2f} or more",
                  f"With 503 people, at most {troca[503]} of 650 switched", f"among the {prec} of {prec + inc} bins precise enough to judge, was "
                  f"{dif_prec:.3f}. The other {inc} were inconclusive, with gaps up to {dif_todas:.3f}",
                  f"All {len(o)} comparisons with R for S3 and S4, across {len(regioes)} simulated regions", "95% of regions moved by less than 0.06",
                  f"For `coloc.susie` the largest was {sus}%", f"P(PP.H4 > 0.8) was {dif} points",
                  f"was already {alto}% against a limit of 5%", f"passed 0.8 in {p(p42['taxa'])}% of regions",
                  f"in {a['1e5']['falhas']} of {a['1e5']['celulas']} cells for `coloc.abf` and {s['falhas']} of {s['celulas']}",
                  f"in {len(rele)} of {len(res['susie']['celulas'])} cells", "82.5–83.1%", "All 155 regions",
                  f"up to {p(a['1e5']['por_faixa']['0.5']['p90_max'])}% of regions for `coloc.abf` and "
                  f"{p(s['por_faixa']['0.5']['p90_max'])}% for `coloc.susie`"):
        assert frase in art, frase


def test_conferencia_cega_concorda_e_os_textos_dizem_o_que_ela_cobre(rel):
    """CONCORDANCIA.md é o que o script gera hoje, sem falha, e as contagens citadas vêm dela."""
    v = BASE / "verificacao"
    r = subprocess.run([sys.executable, "-I", str(v / "scripts" / "concordancia.py")], capture_output=True, text=True,
                       encoding="utf-8", env={"PYTHONIOENCODING": "utf-8"})
    assert r.returncode == 0 and r.stdout == (v / "CONCORDANCIA.md").read_text(encoding="utf-8")
    s = r.stdout.split("## 11 · ")[1].split("\n## ")[0]
    linhas = [x for x in s.splitlines() if x.endswith(("| sim |", "| **não** |"))]
    partes = [sum(x.startswith(i) for x in linhas) for i in ("| coloc.abf p12", "| λ ", "| p12 verdadeiro", "| erro ")]
    assert partes == [72, 40, 1, 20] and len(linhas) == 133
    en = (SIM / "RELATORIO.en.md").read_text(encoding="utf-8")
    art = (SIM / "artigo" / "manuscrito.md").read_text(encoding="utf-8")
    leia = (v / "README.md").read_text(encoding="utf-8")
    assert "As 133 comparações ficaram" in rel and "A fase 2 não foi conferida às cegas" in rel
    assert "all 133 compared values" in en and "All 133 compared values" in art and "were not repeated" in art
    assert "133 values: false colocalization and power for `coloc.abf` (72) and both methods on the same data (40)" in leia
    assert "planted errors (20)" in leia


def test_v8_proposta_pela_conferencia_cega(rel):
    """Extra descritivo: tabela do relatório, frases do artigo e uma bateria refeita no código real."""
    t = {(int(r["n"]), r["versao"]): r for r in tsv("extra_v8.tsv")}

    def taxa(n, v):
        return pct(int(t[n, v]["reprovou"]) / int(t[n, v]["baterias"]))
    for n in (200, 400, 500, 800):
        pior = max((int(t[n, v]["reprovou"]), v) for v in ("certo_abf", "certo_susie"))[1]
        cel = " | ".join(f"{taxa(n, v)}%" for v in (*"abcde", pior))
        assert f"| {n} | {t[n, 'a']['baterias']} | {cel} |" in rel
    for (n, v), r in t.items():
        lo, hi = K.ic(int(r["reprovou"]), int(r["baterias"]))
        assert r["cumpre"] == ("sim" if (hi <= 0.05 if v.startswith("certo") else lo >= 0.95) else "não")
    assert [n for n in extra_v8.NS if all(t[n, v]["cumpre"] == "sim" for v in extra_v8.VERSOES)] == [500, 800, 1000]
    assert [v for v in extra_v8.VERSOES if t[1600, v]["cumpre"] == "não"] == ["certo_abf", "certo_susie"]
    ad = (SIM / "ADENDOS.md").read_text(encoding="utf-8")
    cheia = t[1600, "certo_abf"]
    assert (f"o alarme falso foi {cheia['reprovou']} em {cheia['baterias']} e o limite superior "
            f"({pct(K.ic(int(cheia['reprovou']), int(cheia['baterias']))[1])}%) passa de 5%") in ad and "em 500, 800 e 1.000 regiões" in ad
    assert [v for v in "abcde" if t[400, v]["cumpre"] == "não"] == ["e"] and "Com 400 não alcança o erro (e)" in ad
    art = (SIM / "artigo" / "manuscrito.md").read_text(encoding="utf-8")
    minimo, falso = min(taxa(500, v) for v in "cde").replace(",", "."), t[500, "certo_abf"]["reprovou"]
    assert (f"with 500 regions, caught each error in at least {minimo}% of {t[500, 'e']['baterias']} batteries, "
            f"with {falso} false alarms in 320") in art
    h, pp = zip(*(extra_v8.regiao(q) for q in range(500)))
    pp = np.stack(pp, axis=1)
    rep = {v: bool(extra_v8.reprova(np.array(h), pp[k], 500, 1)[0]) for k, v in enumerate(extra_v8.VERSOES)}
    assert rep == {v: not v.startswith("certo") for v in extra_v8.VERSOES}
