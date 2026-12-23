# -*- coding: utf-8 -*-
"""test_consistencia_docs.py — turning the project's consistency rule into a CI gate.

Project rule: after correcting a script, regenerate the derived reports. A stale
report plus a new script is a silent inconsistency. This file turns that rule —
and, since 2026-10-04, a set of scientific-integrity invariants — into gates that
fail the build.

Text files only (tracked in git); large datasets stay out of CI by design.
"""
import json
import re
import subprocess
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
REPORTS = BASE / "pipeline" / "reports"
FIGS = REPORTS / "figuras"
SCRIPTS = BASE / "pipeline" / "scripts"


def ler(rel: str) -> str:
    p = BASE / rel
    assert p.exists(), f"arquivo ausente: {rel}"
    return p.read_text(encoding="utf-8")


# ---------------------------------------------------------------- GSE140069
def test_relatorio_gse140069_e_v4():
    """v4 = v3 + solver por QR, testes não estimáveis e universo declarado.
    As contagens são recalculadas em tests/test_analises_expressao.py; aqui só
    se confere que relatório e script são da mesma versão."""
    txt = ler("pipeline/reports/relatorio_gse140069.md")
    assert "v4" in txt.splitlines()[0] and "v4" in txt.splitlines()[1], \
        "relatório GSE140069 não é v4"
    script = ler("pipeline/scripts/analise_gse140069.py")
    assert "v4" in script[:400], "script analise_gse140069.py não declara v4"
    assert "Universo declarado" in txt


# ---------------------------------------------------------------- coloc STX6
# O teste que havia aqui (test_coloc_meta_tem_h2_e_validacao) exigia as strings
# "0.9950" e "0.994997" nos relatórios: travava o resultado de uma fórmula
# errada (auditoria 2026-11, achado T1). Foi substituído por testes que
# CALCULAM a colocalização e exigem que os relatórios citem o valor calculado:
# tests/test_coloc_abf.py (sintéticos, oráculo do coloc.abf real, âncoras) e
# tests/test_coloc_pipeline.py (harmonização → meta → colocalização).
def test_relatorios_de_coloc_nao_citam_o_resultado_da_formula_antiga():
    for rel in ("pipeline/reports/relatorio_coloc_meta_stx6.md",
                "pipeline/reports/relatorio_coloc_stx6.md",
                "pipeline/reports/relatorio_coloc_sqtl_stx6.md"):
        txt = ler(rel)
        assert "0.9950" not in txt and "0.6654" not in txt, \
            f"{rel} ainda cita H3 da fórmula antiga"
        assert "Bonferroni: limiar H4" not in txt


def test_validacao_eur_existe():
    txt = ler("pipeline/reports/relatorio_finemap_loci_EUR.md")
    assert "phase_3:EUR" in txt
    assert "98.1%" in txt, "massa STX6 (98.1%) ausente no run EUR"   # recalculada em tests/test_finemap_ld.py


def test_offset_genomico_verificado_sem_exagero():
    """O offset GRCh38→GRCh37 de STX6 foi medido em 2026-10-04 contra a API de
    assembly map do Ensembl (relatorio_validacao_offset_genomico.md).

    Isso torna FALSOS os dois extremos que o texto já afirmou em versões
    diferentes: "não foi validado" (docstring de 2026-10-03) e "validado por
    Ensembl MAP" (manuscrito, que sugeria uma validação de cadeia inexistente —
    o parser de chain file próprio foi escrito, provado defeituoso e
    descartado). O que é verdade hoje é estreito: verificação por assembly map,
    sem cadeia. O gate prende os dois lados.
    """
    alvos = [f"pipeline/scripts/{n}" for n in
             ("coloc_stx6_eqtl.py", "coloc_meta_stx6.py",
              "coloc_sqtl_stx6.py", "crosscheck_coloc_R.py")]

    # (1) não afirmar validação por chain/liftOver — nunca foi feita
    for rel in alvos:
        txt = ler(rel)
        for padrao in (r"validad\w*.{0,60}(chain|liftOver)",
                       r"(chain|liftOver).{0,60}validad"):
            assert not re.search(padrao, txt, re.I), \
                f"{rel} afirma validação por chain/liftOver, que não ocorreu"

    # (2) não continuar chamando de suposição não validada — deixou de ser verdade
    for rel in alvos:
        txt = ler(rel)
        assert not re.search(r"n[aã]o (foi )?validad|n[aã]o validada",
                             txt, re.I), \
            f"{rel} ainda chama o offset de não validado"

    # (3) o manuscrito não pode superdeclarar: assembly map não é liftOver
    ms = ler("preprint/manuscrito_preprint.md")
    assert not re.search(r"validad\w*.{0,60}(chain|liftOver)", ms, re.I), \
        "manuscrito afirma validação por chain/liftOver, que não ocorreu"

    # (4) a medição existe e registra o veredito
    rel = ler("pipeline/reports/relatorio_validacao_offset_genomico.md")
    for marca in ("+30,864", "30/30"):
        assert marca in rel, f"marcador da validação ausente no relatório: {marca}"
    # todos os pontos amostrados concordam (n/n), qualquer que seja o n usado
    # na execução (o padrão do script é 41; a versão de 2026-10-04 usou 9)
    m = re.search(r"em (\d+)/(\d+) pontos amostrados", rel)
    assert m and m.group(1) == m.group(2) and int(m.group(1)) >= 9, \
        "relatório do offset não registra concordância em todos os pontos"

    # (5) o manuscrito reflete o estado verificado
    assert "verified this offset against the Ensembl" in ms, \
        "manuscrito não registra a verificação do offset"


def test_cache_ensembl_consistente_com_a_constante():
    """O cache em disco guarda pares b37→b38 do Ensembl; o script regenerate o
    relatório a partir dele.

    Bug real de 2026-10-04: o cache continha pares com delta +30.865 (um +1 a
    mais). Como §1 calcula `p38 - p37` direto, um re-run teria reescrito o
    veredito do relatório de "+30.864, correto" para "+30.865, incorreto" sem
    erro, sem aviso e sem rede — o ensaio inteiro passaria. E o par errado era
    plausível à vista: 180941860→180972725 é o mapeamento *correto* de
    180941861, então a inspeção visual não pegaria.

    O cache é descartável (o script o reconstrói); se um dia for commitado, tem
    de concordar com a constante.
    """
    p = BASE / "pipeline" / "data" / "offset_ensembl_cache.json"
    if not p.exists():
        return                      # cache opcional; o script reconstrói
    d = json.loads(p.read_text(encoding="utf-8"))
    for k, v in d.items():
        assert v is not None, f"cache Ensembl com falha em b37={k}"
        delta = v - int(k)
        assert delta == 30_864, (
            f"cache Ensembl inconsistente com OFFSET_CONSTANTE: b37 {k} -> "
            f"b38 {v} (delta {delta}, esperado 30864). Um re-run trocaria o "
            f"veredito do relatório em silêncio.")


# ---------------------------------------------------------------- figuras
def test_figuras_principais_existem():
    for png in ("volcano_gse160208.png", "volcano_gse140069.png",
                "heatmap_top_genes.png",
                "manhattan_gwas.png", "forest_mirnas.png",
                "coloc_stx6_regional.png"):
        assert (FIGS / png).exists(), f"figura ausente: {png}"


def test_sem_figura_de_timeline_de_caso():
    """Nenhuma figura de timeline clínica pertence à face pública de pesquisa."""
    series = sorted(FIGS.glob("timeline_*.png"))
    assert not series, f"figura de timeline de caso no repo: {[p.name for p in series]}"


# ---------------------------------------------------------------- privacidade
def test_nada_rastreado_esta_no_gitignore():
    """Um arquivo não pode estar versionado E ignorado ao mesmo tempo.

    O .gitignore não age sobre arquivo já rastreado; por isso o gate compara
    as duas listas em vez de confiar no .gitignore.
    """
    ignorados = subprocess.run(
        ["git", "ls-files", "--ignored", "--exclude-standard", "--cached"],
        capture_output=True, text=True, encoding="utf-8", cwd=BASE).stdout
    vazando = sorted(p for p in ignorados.splitlines() if p.strip())
    assert not vazando, (
        f"versionados mas ignorados (o .gitignore não protege estes): {vazando}")


# ---------------------------------------------------------------- citável
def test_citation_tem_doi_e_autor():
    txt = ler("CITATION.cff")
    assert "10.5281/zenodo.22164909" in txt, "DOI-conceito ausente no CITATION.cff"
    assert "Araújo" in txt and "Arthur" in txt


def test_readme_badge_doi():
    for readme in ("README.md", "README.pt-BR.md", "README.es.md"):
        txt = ler(readme)
        assert "zenodo.22164909" in txt, f"badge DOI ausente em {readme}"
        assert not re.search(r"60 miRNAs sig\b", txt), \
            f"número v1 (60 miRNAs sig) voltou ao {readme}"


def test_doi_contaminado_nao_e_anunciado():
    """10.5281/zenodo.22164910 é a versão anterior à limpeza de privacidade.

    O gate é sobre o DOI errado, não sobre o certo: vigiar apenas que o DOI
    válido está presente não impede uma linha desatenta de apontar para o
    antigo.
    """
    contaminado = "22164910"
    docs = sorted(str(p.relative_to(BASE)) for p in (BASE / "docs").rglob("*.md"))
    for rel in ("CITATION.cff", "README.md", "README.pt-BR.md", "README.es.md",
                "preprint/manuscrito_preprint.md", *docs):
        assert contaminado not in ler(rel), (
            f"{rel} anuncia o DOI contaminado (10.5281/zenodo.{contaminado}) "
            f"— resolve para o arquivo anterior à limpeza de privacidade")


# ------------------------------------------------- integridade científica
# Gates adicionados em 2026-10-04 após auditoria que encontrou alegações de
# ineditismo falsas e números atribuídos à variante errada. Cada regra abaixo
# existiu porque o erro correspondente já aconteceu uma vez.

def test_preprint_nao_afirma_ineditismo():
    """rs3747957 e a mediação de expressão por STX6 já foram publicadas [1,4].
    O manuscrito não pode reapresentá-las como descobertas próprias."""
    txt = ler("preprint/manuscrito_preprint.md")
    for proibido in ("previously unreported", "unremarked for five years",
                     "sleep in deposited data"):
        assert proibido not in txt, \
            f"alegação de ineditismo reintroduzida: {proibido!r}"
    # a ressalva do locus chr16 precisa continuar presente, em qualquer redação
    assert re.search(r"not a new locus|as an observation", txt), \
        "ressalva de que chr16 não é locus novo foi removida"


def test_preprint_cita_primeiro_autor_coreto():
    """Jones E é o primeiro autor; Mead S é o último dos 65 (autor sênior)."""
    txt = ler("preprint/manuscrito_preprint.md")
    assert "Jones E" in txt, "citação primária correta (Jones E) ausente"
    assert "Mead S" not in txt, "manuscrito voltou a citar 'Mead S' como primeiro autor"


def test_preprint_referencia_4_completa():
    txt = ler("preprint/manuscrito_preprint.md")
    assert "10.1093/brain/awaf032" in txt, \
        "referência 4 (Brain 2025) sem DOI verificado"


def test_p_eqtl_atribuido_a_variante_certa():
    """O lead (chr1:180,961,245) tem p = 7.60e-47. O valor 6.60e-47 pertence a
    outra variante (180,949,780, mínimo regional). Atribuir o menor ao lead é
    um erro que já ocorreu e foi corrigido uma vez."""
    txt = ler("preprint/manuscrito_preprint.md")
    assert "7.60×10⁻⁴⁷" in txt, "p do eQTL do lead (7.60e-47) ausente"
    # toda menção a 6.60e-47 precisa ser qualificada como mínimo regional, seja
    # antes ("the regional minimum ... reaches p = 6.60e-47") ou depois
    # ("a different variant, at chr1:180,949,780, with p = 6.60e-47")
    qualificadores = ("180,949,780", "regional minimum", "mínimo regional",
                      "different variant", "outra variante")
    for m in re.finditer(r"6\.60×10⁻⁴⁷", txt):
        janela = txt[max(0, m.start() - 220): m.end() + 220]
        assert any(q in janela for q in qualificadores), \
            f"6.60e-47 sem qualificação de mínimo regional: ...{janela[:120]}..."


def test_pvals_de_headline_preservados():
    txt = ler("preprint/manuscrito_preprint.md")
    for pv in ("1.62×10⁻¹⁵", "6.18×10⁻¹⁰", "7.51×10⁻⁹"):
        assert pv in txt, f"p-valor de headline ausente: {pv}"


def test_sqtl_tem_ressalva_de_poder():
    txt = ler("preprint/manuscrito_preprint.md")
    assert "not evidence of absence" in txt, \
        "ressalva de poder do sQTL removida (zero detecção ≠ ausência)"
    assert "exist in any cohort" not in txt, \
        "sQTL: 'exist' (prova negativa) reintroduzido"


# Os testes test_preprint_v04_e_assinado e test_confundimento_idade_atribuido
# exigiam as strings "v0.4", "84 FDR-significant miRNAs" e "97%". Na correção
# de 2026-11 (achados M4 e T3 da auditoria) foram substituídos por
# tests/test_textos.py, que recalcula cada número antes de procurá-lo no
# manuscrito e proíbe a atribuição percentual à idade.


# ---------------------------------------------------------------- scripts
def test_oraculos_estatisticos_disponiveis():
    """test_stats_core.py faz pytest.importorskip("scipy.stats") — sem scipy a
    regressão de welch/tcdf_p/fdr_bh/cohen_d contra as implementações de
    referência é silenciosamente pulada. Este gate falha alto em vez de deixar
    o build verde sem validar o núcleo estatístico."""
    faltando = []
    for mod, pkg in (("scipy.stats", "scipy"), ("statsmodels.stats.multitest",
                                                "statsmodels"), ("numpy", "numpy")):
        try:
            import importlib
            importlib.import_module(mod)
        except ImportError:
            faltando.append(pkg)
    assert not faltando, (
        f"pacotes ausentes: {', '.join(faltando)} — "
        "pip install numpy scipy statsmodels")


def test_finemap_parametriza_populacao():
    txt = ler("pipeline/scripts/finemap_ld.py")
    assert "LD_POP" in txt, "finemap_ld.py perdeu a parametrização de população"
    assert "POP_TAG" in txt, "cache de LD não é chaveado por população"


# ---------------------------------------------------------------- privacidade
def test_arquivos_privados_nao_rastreados():
    """Nenhum arquivo privado pode voltar ao índice do git."""
    import subprocess
    r = subprocess.run(["git", "ls-files"], cwd=BASE, capture_output=True, text=True)
    rastreados = set(r.stdout.split("\n"))
    for proibido in ("pasted.txt", "pasted.png"):
        assert proibido not in rastreados, \
            f"arquivo privado rastreado de novo: {proibido}"
    assert not any(p.startswith("_PRIVADO_/") or p.startswith("dcj-private/") for p in rastreados), \
        "diretório privado rastreado de novo"