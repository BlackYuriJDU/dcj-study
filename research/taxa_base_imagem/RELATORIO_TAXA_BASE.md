# Taxa de base pareada da colocalização com imagem cerebral — relatório

**Classificação:** extensão (controle pré-registrado de uma observação descritiva da onda 1). Não é mecanismo nem descoberta biológica.

**Resultado, em uma frase:** os credible sets do STX6 e do GAL3ST1 do GWAS da sCJD colocalizam com GWAS de imagem cerebral do UK Biobank mais do que credible sets de doença com as mesmas características (P = 0,017; esperado 0,26 de 3, observado 2 de 3), e o resultado passa no critério pré-registrado; o PRNP não colocaliza com imagem.

## 1. Pergunta e pré-registro

`PRE_REGISTRO.md` (SHA-256 `bb241cac…`, commit e24f8b2, 19:20 UTC de 2026-12-11) foi escrito antes de baixar os arquivos do Open Targets: `credible_set` às 19:29, `study` às 19:30 e o último de `colocalisation` às 19:46. O pré-registro declara o que já tinha sido visto: as colocalizações dos três credible sets da sCJD e uma taxa de base descritiva em 5 estudos (relatório da onda 1, §3). **A hipótese nasceu desses mesmos dados**; o teste controla a observação, não a replica.

## 2. Dados e método

- Open Targets Platform 26.12, arquivos públicos do FTP do EBI; SHA-256 e contagens de cada arquivo em `dados/proveniencia.tsv`.
- Estudos de imagem: 10.763 GWAS do UK Biobank de primeiro autor Smith SM (2021) e Fu J (2024) (`dados/estudos_imagem.tsv`).
- Universo: 192.544 credible sets de 32.148 GWAS de doença (nCases > 0), sem a sCJD.
- Colocalização: 204.952.035 pares GWAS–GWAS nas 200 partes; na 26.12 há um único método (COLOC_PIP_ECAVIAR, com h4 e CLPP).
- Y1 = ao menos uma colocalização com imagem, em qualquer direção; Y20 = ao menos 20.
- Logística de Y1 com MAF do líder (spline natural, 3 gl), −log10 p do líder, log do número de variantes do credible set, log do tamanho amostral do estudo, método de fine-mapping e colocalização com algum QTL; P(X ≥ observado) por Poisson-binomial das probabilidades previstas para os 3 credible sets da sCJD.

## 3. Resultados (`dados/resumo_taxa_base.txt`)

| Credible set da sCJD | Colocalizações com imagem | Probabilidade prevista de Y1 | Taxa de Y1 nos 200 vizinhos pareados |
|---|---|---|---|
| STX6 (1:180.992.109; 22 variantes) | 87 (65 Smith + 22 Fu) | 0,160 | 0,090 |
| GAL3ST1 (22:30.554.373; 2 variantes) | 154 (95 + 59) | 0,018 | 0,035 |
| PRNP (20:4.691.661; 4 variantes) | 0 | 0,083 | 0,095 |

- **Primária:** taxa de base 6,46%; esperado 0,26; observado 2; **P = 0,017**.
- **Critério pré-registrado:** primária P ≤ 0,05 ✓; vizinhos abaixo da fração observada (0,667) ✓; sem MHC e MAPT P = 0,017 ✓ → **enriquecimento sustentado**.
- **Sensibilidades pré-registradas:** Y20 P = 0,0003; sem o indicador de QTL P = 0,018; um credible set por região de 1 Mb por estudo P = 0,018.
- **Estrato neurológico/psiquiátrico:** taxa de base 10,5% (contra 6,2% no resto); P = 0,059. Inconclusivo, não evidência de igualdade: são 3 credible sets, a lista de termos é ruidosa (o maior grupo é uma interação AVC × álcool; ficam de fora traços com "insomnia", "brain" e "neurolog") e o P muda com a especificação.

## 4. Revisão crítica independente e checagens pós-hoc

Um revisor independente recontou as colocalizações nas 200 partes (0 divergências em 192.547 credible sets), conferiu o universo (nenhum estudo de imagem vazou) e a Poisson-binomial. Correções aplicadas:

1. **A spline de MAF tinha posto deficiente** (`cr` sem restrição é colinear com o intercepto), então tinha 2 gl e não os 3 do pré-registro. Corrigi com `constraints="center"`. O P primário foi de 0,021 para 0,017. É correção de implementação; os números acima já são os corrigidos.
2. **Os 3 credible sets não são independentes** (mesmo estudo). Com um intercepto aleatório de estudo (τ = 0,45), P = 0,023. Calibração empírica: entre 804 estudos do universo com 3 credible sets, 1,6% atingem P ≤ 0,017 (3,2% entre os de SuSiE-inf, o método da sCJD); o teste está aproximadamente calibrado, um pouco liberal nesse método (`scripts/sens_estudo.py`, `dados/resumo_sens_estudo.txt`).
3. **O segundo critério é quase automático** (os vizinhos teriam de ter taxa acima de 2/3); agora está no código, junto dos outros dois.
4. **O pareamento ignora QTL:** 69% a 78% dos vizinhos têm QTL, o GAL3ST1 da sCJD não tem. Isso pesa a favor do nulo.
5. Proveniência e scripts de redução entraram no repositório.

Checagens pós-hoc (não pré-registradas; `scripts/poshoc.py`, `dados/resumo_poshoc.txt`):
- só colocalizações com h4 ≥ 0,8: P = 0,013 (STX6 tem 86 de 87 com h4 ≥ 0,8, mas CLPP máximo de 0,035; GAL3ST1 tem todas);
- sem estudos com UK Biobank entre as coortes: P = 0,012;
- só estudos do GWAS Catalog: P = 0,017.

O revisor também testou covariáveis regionais (largura do locus, densidade de credible sets de imagem e de GWAS a 1–5 Mb) e só europeus; nenhuma enfraqueceu o resultado. Esse código não está versionado; os números ficam como relato do revisor. Não testados: densidade gênica, genes expressos no cérebro e extensão do LD.

## 5. Leitura

- Os loci de risco da sCJD **STX6 e GAL3ST1 tocam a estrutura cerebral de adultos saudáveis mais do que o esperado** para loci de doença com a mesma frequência, força, tamanho de credible set e tamanho de estudo. O PRNP, o locus de maior efeito, não.
- Isso **não** reabre a hipótese de mielina da onda 1: os dois loci tocam traços diferentes e, onde coincidem, em direções opostas (`research/execucao_onda1_v2.1/RELATORIO.md`, §3, PR #22). O enriquecimento diz que os loci são "de cérebro"; não diz que compartilham mecanismo.
- **Não distingue** a sCJD de doenças neurológicas e psiquiátricas em geral: o poder é mínimo.

## 6. Literatura

PubMed, 2026-12-11, "(Creutzfeldt-Jakob OR prion) AND (STX6 OR GAL3ST1) AND (imaging OR MRI OR white matter OR colocalization OR pleiotropy)": 2 artigos, nenhum sobre imagem.
- Küçükali et al. 2025, *Brain*, doi:10.1093/brain/awaf032: STX6 com expressão de risco em oligodendrócitos; MANF e sulfatídeos.
- Jiang et al. 2024, *Neurobiol Dis*, doi:10.1016/j.nbd.2024.106599: alvos multiômicos (STX6, KIAA1614, XYLT2, PDIA4, FUCA2).

Não encontrei trabalho que teste a pleiotropia dos loci da sCJD com imagem cerebral contra uma taxa de base. Não encontrar não prova que não exista; o próprio BIG40 lista esses loci.

## 7. Limites

- 3 credible sets; o P depende muito de dois deles.
- Hipótese gerada nos mesmos dados; sem replicação independente dentro do Open Targets.
- UK Biobank em todos os estudos de imagem; sobreposição de amostra entre GWAS de doença do UK Biobank e de imagem pode inflar colocalizações desses estudos (retirá-los não mudou o resultado).
- O STX6 colocaliza com CLPP baixo (máximo 0,035): o haplótipo longo dá h4 alto com variante causal mal definida.

## 8. Próximo teste de maior valor

**Replicação fora do UK Biobank:** os líderes do STX6 e do GAL3ST1 (e os alelos de risco fixados na onda 1) em GWAS de imagem que não usam o UK Biobank (ENIGMA/CHARGE: espessura e área cortical, volumes subcorticais, microestrutura da substância branca), pelo OpenGWAS. Se a direção dos efeitos de imagem se repetir, o enriquecimento deixa de depender de uma só coorte; se não, ele fica como propriedade do UK Biobank.

## Reprodução

Ver `README.md`.
