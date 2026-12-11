# Pré-registro — taxa de base pareada da colocalização com imagem cerebral (H2, controle G1)

Escrito em 2026-12-11, antes de abrir os arquivos de colocalização, de credible sets e de estudos do Open Targets 26.12. O SHA-256 deste arquivo fica em `PRE_REGISTRO.sha256`.

## Pergunta

Os credible sets do GWAS da sCJD (Jones et al. 2020, GCST90001389: STX6, GAL3ST1, PRNP) colocalizam com GWAS de imagem cerebral do UK Biobank (BIG40, Smith et al. 2021; Fu et al. 2024) mais do que credible sets de GWAS pareados pelas características que tornam uma colocalização provável?

Classificação: **controle de uma observação descritiva** (relatório da onda 1, §3, Resultado 3). Não é teste de mecanismo e não é descoberta.

## O que já vi (declarado)

- As colocalizações GWAS–GWAS dos três credible sets da sCJD no Open Targets: STX6 com 65 traços BIG40 e 22 de Fu; GAL3ST1 com 95 e 59; PRNP com nenhum (`research/execucao_onda1_v2.1/dados/h2_taxa_base_ot.tsv`).
- Uma taxa de base descritiva em 5 estudos (Alzheimer, Parkinson, ELA, Crohn e a própria sCJD), sem pareamento.
- Nada dos outros credible sets da release 26.12.

## Dados

Open Targets Platform 26.12, arquivos públicos do FTP do EBI: `colocalisation`, `credible_set`, `study`. A versão e o SHA-256 de cada arquivo baixado ficam registrados em `dados/proveniencia.tsv`.

## Definições fixadas

- **Estudos de imagem (lado direito):** estudos GWAS cujo `publicationFirstAuthor` seja "Smith SM" ou "Fu J" e cuja característica seja de imagem cerebral, como no relatório da onda 1. A lista exata de estudos sai do arquivo `study` pelo autor e fica gravada em `dados/estudos_imagem.tsv`.
- **Universo (lado esquerdo):** credible sets de estudos GWAS de **doença** (estudo com `nCases` > 0), excluídos os estudos de imagem e os do UK Biobank de imagem por autor. Um credible set conta uma vez.
- **Desfecho primário Y1:** o credible set tem pelo menos uma linha de colocalização com um estudo de imagem no arquivo do Open Targets, em qualquer direção (esquerda ou direita) e por qualquer método que o Open Targets publique (COLOC ou eCAVIAR), sem limiar adicional. É a mesma regra da onda 1.
- **Desfecho secundário Y20:** pelo menos 20 colocalizações com estudos de imagem.
- **Covariáveis:** MAF do líder (min(f, 1−f), da frequência do alelo de efeito; se faltar, o credible set sai), −log10 p do líder, log do número de variantes no credible set, log do tamanho amostral do estudo, método de fine-mapping, e um indicador de colocalização com qualquer eQTL/sQTL (qualquer tecido) como medida de "locus regulatório".

## Análises

1. **Primária — regressão logística** de Y1 nas covariáveis (MAF em spline natural com 3 gl; demais lineares; método como fator), ajustada no universo **sem** os três credible sets da sCJD. Para cada credible set da sCJD, probabilidade prevista p_i. Teste: P(X ≥ observado) para X ~ Poisson-binomial(p_STX6, p_GAL3ST1, p_PRNP), com o observado contado no próprio arquivo 26.12.
2. **Pareamento:** para cada credible set da sCJD, os 200 vizinhos mais próximos por distância de Mahalanobis nas covariáveis contínuas, no mesmo método de fine-mapping; taxa empírica de Y1 entre os vizinhos.
3. **Estrato neurológico:** a mesma taxa entre credible sets de doenças neurológicas e psiquiátricas (pela área terapêutica do estudo, quando o arquivo trouxer; senão, por lista de termos fixada no script antes de rodar).
4. **Sensibilidades:** (a) sem as regiões do MHC (chr6:25–34 Mb) e do MAPT (chr17:45–47 Mb); (b) Y20 no lugar de Y1; (c) sem o indicador de QTL; (d) um credible set por região de 1 Mb por estudo.

## Critério de decisão

- **Enriquecimento sustentado** se a análise primária der P ≤ 0,05 **e** a taxa dos vizinhos pareados ficar abaixo da fração observada na sCJD **e** a sensibilidade (a) mantiver P ≤ 0,05.
- **Não sustentado** se a análise primária der P > 0,05.
- Qualquer outro caso: **indeterminado**, sem leitura de enriquecimento.

## Limites declarados antes

- São 3 credible sets: o poder é baixo, e um resultado nulo não exclui enriquecimento moderado.
- Colocalizações com traços de imagem são muito correlacionadas entre si; por isso o desfecho primário é binário por credible set.
- O UK Biobank é a mesma população em muitos GWAS; sobreposição de amostra pode criar colocalização espúria de forma diferente entre estudos. Não corrijo isso; fica como limite.
- Enriquecimento, se houver, diz que os loci tocam a estrutura cerebral mais que o esperado; não diz por qual mecanismo nem que isso importa para a sCJD.
