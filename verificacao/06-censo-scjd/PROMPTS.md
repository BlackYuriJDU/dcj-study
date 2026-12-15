# Conferência cega no Claude Science: Censo Público da sCJD (pacote 06)

Monte uma pasta `dados/` com os arquivos abaixo, anexe-a e cole **um prompt por vez**. Abra o `GABARITO.md` só depois das respostas. Todos os arquivos já estão no repositório, byte a byte. A única exceção é o tar do item C, que vem do GEO. O sha256 de cada um está na tabela; confira antes de anexar:

```bash
sha256sum dados/*
```

| Arquivo em `dados/` | Origem no repositório | sha256 |
|---|---|---|
| `GSE124571_series_matrix.txt.gz` | `research/censo/GSE124571/dados/` | `b8fa4e0d3547a9cab27ccdde72cba3cf1833b53d06f694e91f57e29935092b6d` |
| `anotacao_GPL14951.tsv` | `research/censo/GSE124571/dados/` (tabela da plataforma GPL14951 extraída do SOFT do GEO: ID, Symbol, Entrez_Gene_ID) | `1d1702141861c0f9f20d16f44bc7c3b1f05da9d61cc7462406cc830943f5a0c3` |
| `GSE90977_family.soft.gz` | `research/censo/GSE124571/dados/` | `b2fe43a34e20688a48f9aa64850530eea065ff682156ad2dc24f91c2cb932857` |
| `GSE90977_family.xml.tgz` | `research/censo/GSE124571/dados/` | `870f60304b7b8a768335b370e9ba3ed611683b3f7bd8cf42703d450811455471` |
| `assinatura_congelada.tsv` | `research/censo/GSE124571/resultados/` | `bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104` |
| `Homo_sapiens.gene_info.gz` | `research/censo/GSE214373/dados/` | `73d224eae9c0179d579e8592da38458bac8fee97445628719f82f6b85424ad15` |
| `GSE214373_raw_counts.csv.gz` | `research/censo/GSE214373/dados/` | `b9ad74df2099d27701fdb3cfdc9f6615fa6010c0c48805901fe3d8cae04a1b76` |
| `GSE214373_series_matrix.txt.gz` | `research/censo/GSE214373/dados/` | `9a5a879f4b48b0e4bc31c12a19e4966a158b704a5a1c05989c94ff75dbdccab8` |
| `GSE214374_sample_manifest.csv.gz` | `research/censo/GSE214374/dados/` | `b7be35a9d0b0528ee193516f38e419bdbf636b6f72668efdc932c6344e0dfb3c` |
| `GSE214374_processed_data_files.tar.gz` | **não versionado** (69 MB): `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE214nnn/GSE214374/suppl/GSE214374_processed_data_files.tar.gz` | `2bba34dd82676b2ddcbb6936aa287447942af77e64160563f2c0b5d48dd025d2` |

Se o tar for grande demais para anexar, use no lugar dele `GSE214374_pseudobulk_contagens.tsv.gz` (`research/censo/GSE214374/dados/`, sha256 `b9818457a10ca83c73012e43435849a9ce599520ce40537f92aad299d355abb2`) e diga isso na resposta. Nesse caso, o passo 1 do prompt C não é conferido.

## Prompt A: GSE124571 e GSE90977

```
Você é um bioestatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

1. GSE124571 (microarray Illumina, córtex frontal) tem 21 amostras: 10 sCJD, 10 controles e 1 réplica técnica de uma amostra sCJD. Identifique a réplica pelos metadados e deixe-a fora. A matriz da série está em escala linear; use log2 do valor.
2. Para VPS35, VPS26A e VPS29 (sondas pela anotação anexada; com mais de uma sonda, use a média por amostra), calcule sCJD − controle em log2 com t de Welch bilateral e IC 95%. Aplique Benjamini-Hochberg só a VPS26A e VPS29 (2 testes).
3. Para VPS35, dê o d de Cohen (DP combinado) e o menor efeito detectável com poder de 80%, α = 0,05 bilateral, 10 × 10 (t de duas amostras), em DP e em log2.
4. Com os dois arquivos de GSE90977 (SOFT e MINiML), diga qual é a espécie das amostras e quantas são, e se a série pode entrar num censo de sCJD humana.

Aponte qualquer problema que encontrar nos dados ou no método.
```

## Prompt B: GSE214373 e a assinatura congelada

```
Você é um bioestatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Uma assinatura de 111 genes (coluna `direcao`: up ou down) foi congelada antes de olhar GSE214373. Não troque, não acrescente e não retire genes por causa dos dados.

1. Amostras: a coluna da matriz é o prefixo numérico do título da amostra no GEO (por exemplo, `53846_sCJD` → `53846`). Grupo e sexo vêm das características da amostra. Ligue pelo nome, não pela posição.
2. Matriz de contagens brutas: tire o sufixo de versão do ID Ensembl e some linhas que repetem o mesmo ENSG. Tamanho de biblioteca = soma de todas as linhas. Expressão = log2(CPM + 1).
3. Símbolo → Ensembl pelo `Homo_sapiens.gene_info.gz` (tax_id 9606): primeiro igualdade exata em `Symbol`; senão, sinônimo em `Synonyms` só se um único GeneID o tiver. GeneID → todos os `Ensembl:ENSG` de `dbXrefs` que estejam na matriz, com as contagens somadas antes do CPM. Gene sem correspondência fica ausente, sem substituto. Gene com variância zero nos doadores sai. Liste ausentes, sinônimos usados e quantos genes up e down ficaram.
4. Escore por doador: z por gene sobre todos os doadores (média e DP amostral, ddof = 1); escore = média dos z up − média dos z down.
5. sCJD − controle no escore: t de Welch bilateral com IC 95%, permutação exata da diferença de médias (todas as divisões dos doadores) e menor efeito detectável (80%, α = 0,05, t de duas amostras com os n reais), em DP.

Diga o que o resultado permite e o que não permite concluir. Aponte qualquer problema que encontrar nos dados ou no método.
```

## Prompt C: GSE214374 (snRNA-seq) por doador

```
Você é um bioestatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

GSE214374 é snRNA-seq (Parse Evercode) de 26 doadores: 20 post-mortem (10 sCJD, 10 controles) e 6 biópsias. A unidade de análise é o doador. A análise principal usa só os 20 post-mortem.

1. Pseudobulk: no tar, cada doador tem metadados por núcleo, uma matriz de contagens (Matrix Market, linhas = núcleos) e a lista de genes. Ligue cada núcleo ao doador pela coluna de amostra dos metadados por núcleo. Some as contagens de todos os núcleos de cada doador. Diga quantos núcleos cada doador tem. Compare a coluna de poço dos metadados por núcleo com o `Well location` do manifesto e diga o que encontrar.
2. Aplique a assinatura congelada com as mesmas regras do prompt B, passos 2 a 4. Aqui o z por gene usa só os 20 doadores post-mortem.
3. sCJD − controle no escore (20 post-mortem): t de Welch com IC 95%, permutação exata da diferença de médias e menor efeito detectável (80%, α = 0,05, 10 × 10), em DP.
4. Família de 3 testes, com Benjamini-Hochberg entre eles: o mesmo escore restrito aos genes de cada termo da coluna `termos_go` (endossomo, lisossomo, exossomo_extracelular; um gene pode estar em mais de um).
5. Regressão linear: escore ~ grupo + sexo + idade (idade e sexo do manifesto). Dê o coeficiente do grupo com IC 95% e p.
6. Usando o sexo declarado no manifesto, procure doadores cujo XIST e genes do cromossomo Y não batam com ele.

Diga o que o resultado permite e o que não permite concluir, em particular sobre idade e sobre a sobreposição de doadores com GSE214373. Aponte qualquer problema que encontrar nos dados ou no método.
```
