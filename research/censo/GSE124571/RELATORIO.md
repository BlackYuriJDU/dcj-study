# Relatório — GSE124571 (Censo PR 1, piloto do Trilho A)

Plano: [`planos/GSE124571.md`](../planos/GSE124571.md), sha256 `321f8b5676da5ebfd3e48f73e447a222041d89d512b2366ac68d5502cb195263` (confere com `PLANO.md`; conferido por teste). Data da análise: 2026-12-15.

Reprodução: `python3 -I research/censo/GSE124571/scripts/analise.py`, depois `python3 -I research/censo/GSE124571/scripts/atlas.py`. Teste: `tests/test_censo_GSE124571.py`. Números em `resultados/resultados.json`.

## Resumo

| Resultado | Rótulo | Estimativa (sCJD − controle, log2) | IC 95% | p / q | Leitura |
|---|---|---|---|---|---|
| **Primário: VPS35** | `reproducao` | −0,685 (FC 0,622) | [−1,246; −0,124] | p = 0,0195 | Reproduz a direção publicada (sCJD < controle); IC exclui 0 |
| VPS26A (família BH) | `descritivo` | +0,057 | [−0,117; 0,230] | q = 0,499 | Não detectado; MDE = 1,325 DP |
| VPS29 (família BH) | `descritivo` | −0,313 | [−0,731; 0,105] | q = 0,259 | Não detectado; MDE = 1,325 DP |

**Teto de evidência:** com 10 × 10 doadores, o MDE é 1,325 DP (0,792 log2 para VPS35). O efeito observado de VPS35 (d = −1,15) fica **abaixo** do MDE. Ele foi detectado, mas num desenho com poder abaixo de 80% para esse tamanho; a estimativa pontual tende a estar inflada (efeito do vencedor), e o IC é largo (vai de −1,25 a −0,12 log2). O dado sustenta "VPS35 menor em sCJD nesta série"; **não** sustenta a magnitude, nem nada sobre mecanismo.

## Desenho e unidade

- 21 amostras no GEO (GPL14951, Illumina HumanHT-12 WG-DASL V4.0 R2): 10 `condition: Control`, 11 `condition: sCJD affected`, das quais `replicate sCJD_2` (GSM3536990, "technical replicate sample") é réplica técnica de `sCJD_2` (GSM3536981).
- **Unidade = doador, n = 20 (10 sCJD, 10 controles).** A réplica técnica fica fora do primário e entra só no QC e na sensibilidade 1, como o plano manda.
- Valores: matriz de série normalizada por quantis (BeadStudio 3.2), em escala linear; a análise usa `log2` do valor (todos > 0). Há uma sonda por gene para VPS35 (ILMN_1761721), VPS26A (ILMN_2344850) e VPS29 (ILMN_1704619), então a regra "média das sondas" do plano não precisou ser aplicada.
- Atlas por amostra: [`ATLAS.tsv`](ATLAS.tsv) (schema de `ATLAS_METADADOS.tsv`). Dados e sha256: [`dados/MANIFESTO.tsv`](dados/MANIFESTO.tsv).

## Desfecho primário

VPS35, teste t de Welch bilateral, α = 0,05:

- Δ = −0,685 log2 (fold change 0,622); IC 95% [−1,246; −0,124]; t = −2,564; gl = 17,99; p = 0,0195.
- d observado = −1,15 (DP combinado 0,597 log2).
- **MDE** (poder 80%, α = 0,05 bilateral, 10 × 10, t de duas amostras como em `TTestIndPower`): **1,325 DP** = 0,792 log2. O plano previa ≈ 1,32 DP; o n de doadores depois do QC é o mesmo (20).
- Critério de reprodução do plano (mesmo sinal e IC 95% excluindo 0): **atendido**.
- Equivalência (Δ = 0,5 DP, TOST de Welch): p = 0,917. Não se aplica à leitura, porque o efeito foi detectado; registrado por completude.

O artigo relata p = 0,006 para VPS35. O método daquela análise não é recuperável aqui (sem texto completo; ver Desvios), então a diferença entre 0,006 e 0,0195 não é interpretada.

## Família pré-declarada (BH em 2 testes)

| Gene | Δ log2 | IC 95% | p | q (BH) |
|---|---|---|---|---|
| VPS26A | +0,057 | [−0,117; 0,230] | 0,499 | q = 0,499 |
| VPS29 | −0,313 | [−0,731; 0,105] | 0,129 | q = 0,259 |

Nenhum dos dois é detectado. Rótulo: "não detectado; MDE = 1,325 DP". O plano não declara margem de equivalência para a família, então a leitura fica em "não detectado".

## Sensibilidades (as 3 do plano)

1. **Réplica técnica como média com `sCJD_2`:** Δ = −0,686; IC 95% [−1,248; −0,124]; p = 0,0195. Igual ao primário.
2. **Ajuste por sexo e idade:** **não realizado.** O GEO só traz `condition`; sexo, idade e lote estão ausentes nos metadados. O plano condiciona o ajuste a metadado do GEO, então o sexo inferido por expressão (abaixo) **não** foi usado como covariável.
3. **Permutação exata** (C(20,10) = 184.756 rearranjos, diferença de médias, bilateral): p = 0,0215.

## QC e confundidores

- **Réplica técnica × original:** r de Pearson (log2, 24.525 sondas) = 0,9955. É a maior correlação da réplica (a segunda é 0,9864; mediana 0,9431). Diferença de VPS35 réplica − original = −0,019 log2.
- **Mapeamento das amostras:** no arquivo bruto (`non-normalized`), as colunas `SAMPLE n` batem 1:1 com os GSM pela `Sample_description` (Spearman normalizado × bruto ≥ 0,9999 na diagonal).
- **Detecção:** VPS35, VPS26A e VPS29 têm Detection Pval < 0,01 em 21 de 21 amostras.
- **Correlação entre doadores:** mediana 0,9588; máximo 0,9958 (CTRL_3 × CTRL_4), **acima** do par réplica-original. Registrado como D1 candidato em [`ACHADOS.md`](ACHADOS.md).
- **Sexo (inferido por expressão, descritivo):** escore = média log2 de 8 sondas de genes do Y (RPS4Y1, DDX3Y, UTY, EIF1AY, USP9Y, ZFY); GPL14951 não tem sonda de XIST. O escore é bimodal (maior intervalo 0,525 log2). Controles 5 M / 5 F; sCJD 4 M / 6 F. A réplica cai no mesmo sexo do original. Não há desbalanço grosseiro, mas o sexo não entrou em ajuste (ver sensibilidade 2).
- **Idade e lote:** ausentes. O confundimento entre condição e lote/chip **não pode ser avaliado** com o que o GEO publica.

## Descritivo (sem FDR, sem inferência)

- **Contagem 333 hDEGs:** o critério do artigo **não é recuperável** (só o resumo é acessível, e ele não traz o critério). A contagem não foi reproduzida.
- Com o critério de recomputação fixado em [`CRITERIO_ASSINATURA.md`](CRITERIO_ASSINATURA.md) (Welch por sonda, BH sobre 24.525 sondas, q < 0,05 e |Δlog2| ≥ log2 1,5): 468 sondas passam, 447 genes (317 super, 130 sub-expressos), 1 gene excluído por direções opostas entre sondas (SYNGR1). **Não comparável** aos 333 (critério diferente).

## Assinatura de tráfego vesicular (congelada para o PR 2)

- Arquivo do plano: [`assinatura_trafego_vesicular.tsv`](assinatura_trafego_vesicular.tsv); cópia idêntica em [`resultados/assinatura_congelada.tsv`](resultados/assinatura_congelada.tsv).
- **sha256 `bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104`** (conferido por teste nos dois caminhos).
- **111 genes** (94 up, 17 down). Por termo (um gene pode ter mais de um): endossomo 14, lisossomo 21, exossomo extracelular 90.
- Universo: 18.415 genes com sonda e Symbol na matriz. Subuniverso com algum dos três termos GO: 2.470.
- Direção = sinal observado em GSE124571 (sCJD − controle), não a direção publicada gene a gene, que não está acessível. A predominância de genes super-expressos é coerente com o resumo do artigo ("mainly up-regulated"), o que é só descritivo.
- Congelada **antes de qualquer download de GSE214373**. O script se recusa a sobrescrever a assinatura se o conteúdo mudar.

## Desvios do plano (declarados)

1. **Assinatura recomputada com critério próprio.** O plano prefere a tabela suplementar do artigo e, na falta dela, o "critério do artigo". O artigo não tem PMC ID (consulta de metadados no PubMed, 2026-12-15), e o resumo não dá o critério. O critério foi fixado e commitado (`CRITERIO_ASSINATURA.md`, commit `8765f42`) antes de qualquer teste por sonda.
2. **Fonte da anotação GO CC (emenda 1, commit `9f4330f`, também antes de qualquer teste por sonda).** A tabela GPL14951 do GEO tem 0 sondas com GO:0070062. A anotação dos três termos vem do `gene2go` do NCBI Gene (sha256 no manifesto), com anotação direta e sem propagação. Na implementação, as linhas com qualificador `NOT` (7 de 3.449) são excluídas, por serem anotações negativas.
3. **Software.** scipy e statsmodels não estão instalados na VM, e a criação do `.venv` (`make install`, só com versões fixadas) foi bloqueada pela política de permissões da sessão. Nenhum pacote foi instalado. Welch, distribuição t, BH, TOST, permutação e poder foram implementados com numpy e a biblioteca padrão (`scripts/estat.py`). O teste confere essas funções contra valores tabelados: t₀,₉₇₅(18) = 2,100922; t₀,₉₇₅(9) = 2,262157; MDE 10 × 10 = 1,3249 DP, o valor de `TTestIndPower`. Depois que o `.venv` foi criado com as versões fixadas (aprovação explícita do usuário em 2026-12-15), o teste passou a conferir também, como segunda rota, p e IC de Welch (`scipy.stats.ttest_ind`), MDE (`TTestIndPower`), TOST (`ttost_ind`), BH (`multipletests`) e a permutação exata (`scipy.stats.permutation_test`); todos coincidem até ≤ 1e-6 (MDE) ou ≤ 1e-12 (demais).
4. **Rede.** `www.ebi.ac.uk` está bloqueado nesta sessão. O plano só exigia o NCBI, que está acessível; nada foi buscado por outra via.

## Limites

- n = 10 por grupo, uma série, um centro, um tecido (córtex frontal), uma plataforma (WG-DASL, desenhada para RNA parcialmente degradado). Diferença de expressão em tecido de autópsia não distingue mudança por célula de mudança de composição celular (perda neuronal, gliose).
- Sem idade, sexo declarado, intervalo post-mortem, RIN ou lote: confundimento não avaliável.
- O primário é **reprodução** de um efeito já publicado e visto antes do pré-registro (`exposicao_previa`); não há afirmação de novidade.
- Nada aqui é causal, mecanístico ou clínico. A assinatura é uma lista para teste cruzado em GSE214373, não um marcador.
