"""Simulação de métodos (research/simulacao_metodos): plano congelado, critérios e números recalculados das tabelas,
e sementes que reproduzem linhas versionadas. A simulação inteira não roda aqui."""
import csv
import hashlib
import json
import re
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
import resumo as R  # noqa: E402
import s2_abf  # noqa: E402
import s2_susie  # noqa: E402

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
    assert f"fração realmente H4 foi {max(c['maior_dif'] for c in iguais):.3f}".replace(".", ",") in rel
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
