# Códon 129 com contagens publicadas no lugar de riscos modelados — plano (fixado antes de rodar)

**Data:** 23/12/2026 · **Issue:** #76 · **Base:** branch da onda 3, em 25f2275 · **Rótulo:** extensão (troca de uma entrada).

## 1. Pergunta

O teto de prevenção ([`../teto_prevencao/`](../teto_prevencao/RELATORIO.md)) e o modelo sombra ([`../onda2_prnp/`](../onda2_prnp/RELATORIO.md)) usam
riscos do códon 129 ajustados ao próprio GWAS: MM 2,62 e VV 3,10 contra MV. As conclusões se mantêm com genótipos **contados**?

## 2. Dados

Bishop et al. 2009, BMC Med Genet 10:146, Tabela 2 ([doi:10.1186/1471-2350-10-146](https://doi.org/10.1186/1471-2350-10-146), PMC2806268; localizado pelo
PubMed). MM/MV/VV: sCJD do Reino Unido 184/66/59 (309); controles UK DNA 90/87/15 (192); doadores de sangue escoceses 337/344/97 (778). Os controles são
somados (970): o artigo não acha diferença entre eles (p 0,185). Sensibilidade: cada grupo de controle sozinho.

## 3. Análises e regras

1. **Razões de chances** MM e VV contra MV, IC 95% (Woolf). O modelo é **compatível** se 2,62 e 3,10 caem nos IC respectivos.
2. **Teto de prevenção** com as contagens: mesmo código (`teto_genetico.grupos`), riscos = razões de chances (doença rara), frequências = controles somados;
   *STX6* e *GAL3ST1* como no original. Incerteza: 5.000 sorteios das contagens (Dirichlet com a priori de Jeffreys; semente 129).
   **A conclusão se mantém** se, no 1% de maior risco, o limite superior do IC 95% do risco relativo médio for ≤ 3 **e** o limite inferior do número de
   participantes for > 1 milhão. Se só a estimativa pontual cumprir, "mantida, com incerteza". Se nem ela, "não mantida".
3. **Modelo sombra**: com as razões contadas, prever o z aditivo do rs1799990 e o z do modelo heterozigoto no desenho do GWAS (4.110 × 13.569; mesmas
   fórmulas de `sombra_129.py`) e comparar com −7,90 e 24,80. **Compatível** se os dois observados caem nos intervalos de 95% dos mesmos sorteios.

## 4. O que já foi visto

As contagens e as razões de chances somadas (2,81 e 3,44, com IC 2,06–3,84 e 2,29–5,17), calculadas durante a busca. Portanto o item 1 **não é cego**: já se sabe
que passa. Os itens 2 e 3 não foram calculados.

## 5. Limites conhecidos antes

- Os casos são da vigilância do Reino Unido, que também forneceu casos ao GWAS: há provável sobreposição de pessoas. Isto tira a dependência do **modelo**, não a da
  **amostra**.
- Um país; 309 casos. A meta-análise de Kim e Jeong 2021 (PMID 34831353) dá valores maiores, com muita heterogeneidade, e não é usada.
- Nada aqui é risco individual nem orientação clínica.
