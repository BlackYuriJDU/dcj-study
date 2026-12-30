# Pré-registro: a camada de proteína dos três loci de risco da sCJD

Escrito em 29/12/2026, **antes** de olhar qualquer resultado nas janelas dos loci. Congelado por
sha256 em `CONGELAMENTO.md` antes de rodar.

Rótulo: **extensão** (plano fixado antes dos dados). Colocalização não é mediação; nada aqui vira
causalidade nem clínica.

## 1. A pergunta

O artigo do sulfatídeo (`../../preprint/sulfatideo/manuscript.md`, versão 3, seção 3.7) diz que a
camada da proteína **segue sem teste**: o depósito de Küçükali 2025 não traz proteína de GAL3ST1 e
nós não testamos nenhuma. Existe GWAS público dessa proteína. A pergunta é direta:

> O sinal de risco da sCJD em cada um dos três loci replicados compartilha a variante causal com o
> **nível medido da proteína do próprio gene daquele locus**, em líquor e em soro?

GAL3ST1 é a pergunta em aberto. STX6 e PRNP entram como **calibração**: para eles já existe
colocalização publicada com pQTL de cérebro (depósito de Küçükali 2025, em
`../comparacao_kucukali_2025/dados/deposito_loci.tsv`, versionado neste repositório: STX6
PP.H4 0,9917 e PRNP 0,4107, ambos em ROSMAP DLPFC). Se o painel de fluido não vir sinal nenhum nem
em STX6, um nulo em GAL3ST1 não diz nada.

## 2. O que eu já vi, antes de congelar

- Os metadados dos oito arquivos da tabela abaixo (traço, n, ascendência, build, plataforma, md5
  publicado) e as **primeiras linhas do cromossomo 1** de três deles, só para conferir as colunas.
  Nada nas janelas dos loci.
- Que as quatro medidas de GAL3ST1 disponíveis são **todas de aptâmero (SomaScan)**. Não existe
  GWAS público dessa proteína por Olink ou por espectrometria de massa: procurei por "GAL3ST1" e
  "galactosylceramide sulfotransferase" na lista completa de estudos do GWAS Catalog
  (`gwas-catalog-download-studies-v1.0.3.1.tsv`, release de 29/12/2026) e vieram cinco estudos, os
  quatro abaixo mais Pietzner 2021 (Fenland, SomaScan), que não deposita sumário completo.
- Os líderes da sCJD nas três janelas, que já estão publicados neste repositório: 22:30.950.360
  (z −6,19), 1:180.961.245 (rs11586493, z −5,78) e 20:4.672.307 (rs2093390, z −7,97).
- Em GAL3ST1, o r² entre as duas variantes candidatas (rs2267158 e rs2267161) por população do
  1000 Genomas, pelo Ensembl: EUR 0,926, EAS 0,834, SAS 0,812, AFR 0,758, AMR 0,647.
- Que rs2267161 é p.Val29Met e cai **dentro da hélice transmembrana** 15–35 da proteína, que é de
  membrana tipo II com o domínio catalítico luminal (UniProt Q99999). Logo, o que um ensaio mede no
  soro ou no líquor é uma forma solúvel ou liberada, não a enzima na membrana do Golgi.
- Küçükali 2025 prevê **nulo de expressão** em GAL3ST1 por ser mecanismo de troca de aminoácido, e
  foi o que achamos (eQTL não colocaliza em lugar nenhum, máximo PP.H4 0,086).
- A busca de arte prévia está em `BUSCA.md`, nesta pasta, com os termos e as datas.

**Não vi:** nenhum beta, erro-padrão, p ou z de proteína nas janelas dos três loci, em nenhum dos
oito arquivos.

## 3. Dados, fixados agora

| Papel | Traço | Estudo | Acesso | n | Ascendência | Build | Plataforma |
|---|---|---|---|---|---|---|---|
| **Principal** | GAL3ST1 no líquor | Western 2024 | GCST90427447 | 3.506 | europeia | GRCh38 | SomaScan |
| Segundo | GAL3ST1 no soro | Gudjonsson 2022 | GCST90090264 | 5.353 | islandesa | GRCh37 | SomaScan |
| Calibração | Sintaxina-6 no líquor | Western 2024 | GCST90421275 | 3.506 | europeia | GRCh38 | SomaScan |
| Calibração | STX6 no soro | Gudjonsson 2022 | GCST90086509 | 5.346 | islandesa | GRCh37 | SomaScan |
| Calibração | Proteína priônica no líquor | Western 2024 | GCST90426756 | 3.506 | europeia | GRCh38 | SomaScan |
| Calibração | PRNP no soro | Gudjonsson 2022 | GCST90089487 | 5.351 | islandesa | GRCh37 | SomaScan |
| Só direção | GAL3ST1 no plasma | Surapaneni 2022 (AASK) | GCST90238999 | 466 | afro-americana | GRCh38 | SomaScan |
| Só direção | GAL3ST1 no soro | Kuliesius 2025 (VIKING) | GCST90444010 | 200 | Shetland | GRCh38 | SomaScan |

Risco da sCJD: GCST90001389 (Jones 2020; 4.110 casos, 13.569 controles), pelos extratos já
versionados em `../sulfatideo_gal3st1/dados/pares_*.tsv.gz`, com os alelos orientados pelo alelo de
efeito da sCJD. Sulfatídeo total no plasma: GCST90025214 (Cadby 2022, n = 6.057), do mesmo extrato.

Janelas (GRCh37), as mesmas já usadas no projeto: ±250 kb em torno do líder da sCJD de cada locus.
Conversão para GRCh38 pelo deslocamento por janela já conferido variante a variante por rsID
(`../sulfatideo_gal3st1/scripts/extrai_regiao.py`), reconferido aqui em pelo menos três rsID por
janela antes de qualquer cálculo; se a conferência falhar, a janela sai da análise.

## 4. Hipóteses e limiares

- **P1 (primária).** Risco da sCJD × GAL3ST1 no líquor, coloc ABF na janela do GAL3ST1, priors
  p1 = p2 = 10⁻⁴ e p12 = 10⁻⁵, W de caso-controle 0,2² e quantitativo 0,15² com sdY = 1
  (conferido pelo estimador de sdY do `coloc`). **Compartilhado:** PP.H4 ≥ 0,8. **Variantes
  distintas:** PP.H3 ≥ 0,8. Entre os dois: indeterminado. Sensibilidade em p12 = 5×10⁻⁶ e 10⁻⁶.
- **P2.** O mesmo em GAL3ST1 no soro (n = 5.353).
- **P3 (calibração, declarada como controle).** O mesmo nos quatro arquivos de STX6 e PRNP. Regra
  de leitura fixada agora: se **nenhum** dos seis arquivos de líquor e soro tiver sinal cis
  (|z| ≥ 4 em alguma variante da janela do próprio gene), o painel é cego e todos os nulos saem
  como "indeterminado por falta de sinal", não como ausência.
- **P4 (direção).** Na variante líder conjunta de cada par, e também nas duas candidatas de
  GAL3ST1, o efeito da proteína **por alelo de risco da sCJD**, com IC 95% em desvios-padrão.
  Comparo com a direção do produto da enzima: o alelo de risco **aumenta** o sulfatídeo circulante
  (já publicado por Küçükali 2025 e testado em `../sulfatideo_gal3st1/`).
- **P5 (qual das duas variantes).** Em GAL3ST1, a probabilidade posterior por variante (SNP.PP.H4)
  de rs2267158 contra rs2267161 no par risco × proteína, e a mesma comparação no arquivo
  afro-americano, onde o r² entre elas é 0,758 em vez de 0,926. Declarado desde já como
  **sem poder** para decidir (n = 466): é descrição, não teste.
- **P6 (MDE).** Para cada arquivo, o menor efeito detectável a |z| = 4 na variante líder, dado n e
  a frequência do alelo. Entra no relatório ao lado de todo nulo.

Correção para multiplicidade: a primária é uma só (P1). As seis colocalizações de fluido são
pré-declaradas e relatadas inteiras, com PP.H0 a PP.H4; nenhum p corrigido é calculado em cima de
posteriores bayesianos. Para as comparações de direção de P4 uso Holm dentro de cada gene.

## 5. O que refuta, e o que muda no texto publicado

1. **PP.H4 ≥ 0,8 em GAL3ST1 com o alelo de risco aumentando a proteína:** compatível com mais
   enzima medida junto com mais produto. Não prova mediação e **não exclui o aptâmero** (item 7).
2. **PP.H4 ≥ 0,8 com o alelo de risco diminuindo a proteína, enquanto o produto aumenta:** as duas
   leituras ficam abertas — o aptâmero enxerga pior a forma Met, ou a enzima mais ativa é menos
   abundante. O relatório tem de dizer as duas.
3. **PP.H3 ≥ 0,8:** o sinal da proteína é de outra variante; pesa contra o nível medido da proteína
   estar no caminho.
4. **Sem sinal cis de GAL3ST1 nos dois arquivos principais:** o teste é indeciso, e a seção 3.7 do
   artigo passa de "sem teste" para "testado e indeciso", com o MDE.
5. **Calibração reprovada** (P3): nada se conclui de nenhum nulo.

Em qualquer dos casos, a frase da seção 3.7 do artigo do sulfatídeo que diz que a camada de
proteína segue sem teste **deixa de valer** e é reescrita no mesmo PR, com os números daqui. A
versão 3 ainda não foi depositada, então nenhum DOI carrega a frase antiga; as versões 1 e 2, que
estão no Zenodo, dizem que não existe pQTL de GAL3ST1, erro já registrado em `CORRECOES.md`.

## 6. O que isto não mostra, declarado antes

- **Aptâmero.** Os quatro arquivos de GAL3ST1 são de SomaScan. Um sinal cis cuja líder troca
  aminoácido pode ser de ligação do aptâmero e não de quantidade de proteína, como os próprios
  autores do GWAS do soro advertem. Com dados só de aptâmero isso **não se resolve aqui**, e
  nenhuma conclusão deste pré-registro pode depender de distinguir os dois.
- Proteína em líquor ou em soro não é enzima no cérebro, e GAL3ST1 é proteína de membrana do Golgi:
  o que o ensaio pega é forma solúvel ou liberada.
- Colocalização não é mediação, e variante compartilhada não ordena os fenótipos.
- Tudo é de ascendência europeia, menos o arquivo afro-americano de 466 pessoas.
- O LD de referência, quando usado, são 503 europeus do 1000 Genomas, não a amostra dos estudos.
- O coloc ABF supõe no máximo uma variante causal por traço na janela. Em GAL3ST1 isso já foi
  checado por análise condicional e por `coloc.susie` no sulfatídeo; para a proteína, se houver
  sinal, declaro a mesma checagem como pós-hoc se ela não couber aqui.

## 7. Desvios

Qualquer desvio entra em `EMENDAS.md`, datado, dizendo o que eu já tinha visto quando o decidi.
