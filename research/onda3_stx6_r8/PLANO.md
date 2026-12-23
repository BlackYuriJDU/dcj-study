# STX6 em monócitos e macrófagos estimulados com o eQTL Catalogue r8 completo — plano (fixado antes dos dados)

**Data:** 23/12/2026 · **Base:** `main` em c5bac8c · **Issues:** #75 (dado independente de monócito estimulado) e
#71 (eQTL do Fairfax em repouso). **Estado:** escrito e commitado **antes** de baixar qualquer valor de STX6 dos
conjuntos novos. O que já foi visto está em §5.

## 1. Perguntas

1. **P1 (#75).** O alelo de risco de sCJD em STX6 (rs11586493-G) baixa a expressão de STX6 em células mieloides
   estimuladas em pessoas que não são as do Fairfax 2014?
2. **P2 (#71).** O eQTL do Fairfax em repouso, em outra variante (rs2331902), é real, é artefato do LD de referência
   ou é artefato da sonda do microarray?
3. **P3.** Os resultados de STX6 e KIAA1614 já publicados aqui mudam com os arquivos do release 8 de verdade?

## 2. Por que agora: o release 8 está noutra pasta e em parquet

O projeto baixou tudo de `eQTL/sumstats/` (tabix). O release 8 está em `eQTL/r8/sumstats/`, em parquet, com datas de
09/2026 (GTEx v10) e 11/2026 (demais). Ele tem dois estudos que o projeto nunca usou:

| Estudo | Células | Condições (n) | Doadores |
|---|---|---|---|
| Nassiri 2025 (QTS000058; [doi:10.1038/s41467-025-63624-7](https://doi.org/10.1038/s41467-025-63624-7)) | monócitos CD14+ primários, RNA-seq | repouso QTD001030 (177), IFNγ 24 h QTD001036 (139), LPS 24 h QTD001042 (176) | Oxford Biobank. É do grupo do Fairfax; o artigo chama a coorte de 2014 de "different population" |
| MacroMap 2025 (QTS000059; [doi:10.1038/s41467-025-61670-9](https://doi.org/10.1038/s41467-025-61670-9)) | macrófagos derivados de iPSC, RNA-seq | 24 condições (173 a 199) | HipSci / Cambridge BioResource; o Alasoo 2018 também usa linhagens HipSci |

Nenhum tem monócito primário com LPS por 2 h, a única condição em que o achado do projeto se manteve. O MacroMap testa
se o efeito **se generaliza** a macrófagos com LPS por 6 h; um negativo ali não refuta o achado em monócitos.

## 3. Testes confirmatórios (três, Holm, α = 0,05 na família)

Efeito sempre orientado para o **alelo de risco do GWAS** (T1, T2) ou para o alelo A de rs2331902 (T3), em z = β/EP.
Teste **unicaudal**, porque o Fairfax já fixou o sentido (baixa STX6).

| Teste | Dados | Variante | Hipótese |
|---|---|---|---|
| **T1** LPS precoce | MacroMap LPS 6 h (QTD001193, n 188) | líder do GWAS, rs11586493 | z < 0 |
| **T2** IFNγ 24 h | Nassiri IFNγ (QTD001036, n 139) + MacroMap IFNγ 24 h (QTD001091, n 195), Stouffer com pesos √n | líder do GWAS | z < 0 |
| **T3** repouso | Nassiri repouso (QTD001030, n 177) | rs2331902 (b37 1:180.994.590 G>A) | z < 0 |

Se a variante faltar num conjunto, usa-se a de maior r² com ela no painel EUR (r² ≥ 0,9); se não houver, o teste é "não
executável" e continua contando em Holm.

**Poder** (`scripts/poder.py`, `resultados/poder.tsv`), com o efeito do Fairfax inteiro e pela metade (maldição do
vencedor):

| Teste | direção, α 0,05: inteiro / metade | direção, α 0,0167: inteiro / metade | PP.H4 ≥ 0,8: inteiro / metade |
|---|---|---|---|
| T1 | 0,998 / 0,729 | 0,991 / 0,551 | 0,679 / 0,037 |
| T2 | 1,000 / 0,923 | 1,000 / 0,827 | 0,972 / 0,242 |
| T3 | 0,995 / 0,681 | 0,982 / 0,495 | — |

Consequência declarada antes: **uma colocalização ausente em T1 quase não informa** se o efeito for metade do Fairfax.
O desfecho primário é o sentido do efeito, não o PP.H4.

**Veredito de T1 e T2:**

- **replica:** passa em Holm **e** a colocalização apoia (coloc.susie PP.H4 ≥ 0,8 num par cujo conjunto credível do eQTL
  contém o líder do GWAS; se o SuSiE não der conjunto credível, ABF PP.H4 ≥ 0,8 com p12 = 5×10⁻⁶ conta só como
  "compatível");
- **sentido replica, colocalização sem resposta:** passa em Holm e não cumpre a segunda parte, com PP.H3 < 0,8;
- **sentido replica por outro sinal:** passa em Holm mas PP.H3 ≥ 0,8 (coloc.susie, ou ABF na falta dele);
- **não replica:** não passa e o IC 95% do efeito (em SD) exclui metade do efeito do Fairfax (−0,235 em T1, −0,24 em T2);
- **indeterminado:** o resto.

Em T2 a colocalização é feita na meta de efeito fixo dos dois conjuntos (betas divididos pelo SD do traço estimado por
`coloc_abf.estimar_sdY`) e em cada um separado. A heterogeneidade (Q de Cochran) é reportada; com p < 0,05 o veredito
de T2 passa a ser dado por estudo.

**Doadores em comum (antes de ler T2 e T3).** Fairfax e Nassiri são de Oxford. Mede-se a correlação dos z das variantes
nulas (|z| < 2 nos dois) entre Fairfax repouso e Nassiri repouso em genes de duas janelas de 1 Mb fora de STX6 e PRNP
(chr1:153,0–154,0 Mb e chr19:49,0–50,0 Mb, b38). Controles positivos: Fairfax repouso × Fairfax LPS 24 h e Nassiri
repouso × Nassiri LPS 24 h (mesmos doadores). Controles negativos: Fairfax repouso × BLUEPRINT monócito e Nassiri
repouso × BLUEPRINT. IC por reamostragem dos genes. Se o IC de Fairfax × Nassiri ficar acima dos dois controles
negativos, T2 e T3 são rotulados "mesmo grupo, doadores possivelmente em comum" e **não contam como replicação
independente**; em T2 vale então o MacroMap sozinho.

## 4. Análises secundárias e exploratórias (sem peso confirmatório)

- **S1.** Nassiri LPS 24 h no líder do GWAS. O Fairfax LPS 24 h deu quase nada (0,14 SD), e o poder para isso é 0,37.
- **S2.** Todas as condições do MacroMap e as três do Nassiri, nas duas variantes: z, efeito em SD, IC, coloc ABF e
  coloc.susie; Benjamini-Hochberg sobre as 27 condições em cada variante.
- **S3 (P2, limite que não depende de LD).** Para duas variantes a e c, com qualquer correlação r, o χ² de a condicionado
  em c é no mínimo z_a² − z_c². Então, se √(z_a² − z_c²) ≥ 4 para **todas** as variantes c do conjunto credível do GWAS,
  nenhum erro do painel de LD faz o sinal do repouso ser sombra de uma delas. Aplicado ao repouso e, no sentido inverso
  (c no conjunto do repouso), ao LPS 2 h. Descritivo: os z já eram conhecidos.
- **S4 (P2, sonda).** Efeito de rs2331902 em repouso, em SD, por plataforma. Mesma sonda HT-12: CEDAR CD14+
  (QTD000069, 286) e Kim-Hellmuth (QTD000752, 96). RNA-seq: Nassiri, BLUEPRINT (QTD000021), Quach (QTD000409), Schmiedel
  (QTD000504, 91), OneK1K CD14 (QTD000609), Perez (QTD000603). Metas por plataforma e teste da diferença. **Artefato de
  sonda** se o microarray sem o Fairfax tem IC que exclui zero e o RNA-seq tem IC que inclui zero e exclui metade do
  efeito do Fairfax (−0,35 SD). **eQTL real** se o RNA-seq exclui zero no mesmo sentido.
- **S5 (Kim-Hellmuth).** O catálogo publica os mesmos dados com efeito por ALT, e isso resolve a codificação que o projeto
  teve de inferir (NOTA §5, PR #81). Regra: correlação dos z do catálogo com os do repositório ≥ 0,8 numa codificação e
  < 0,5 na outra decide. Sentido no líder reportado para repouso, LPS 90 min e LPS 6 h. Não é evidência
  nova: são os mesmos doadores.
- **S6 (P3).** Repetir com os parquets r8, mesmos scripts, janela e priors: (a) meta cerebral de cinco conjuntos de
  STX6 e de KIAA1614 (GTEx passa de v8 a v10, 268 e 263); (b) Fairfax ×4 com coloc ABF e coloc.susie. **Estável** se a
  classe não muda: STX6 PP.H4 ≥ 0,8 com p12 = 10⁻⁵ e 10⁻⁶; KIAA1614 sem PP.H4 ≥ 0,8 onde hoje não tem; Fairfax LPS 2 h
  ≥ 0,8 e repouso PP.H3 ≥ 0,8 no coloc.susie. Os números publicados **não** são trocados aqui; se algo mudar de classe, isso vira
  correção em PR próprio.

LD: 503 europeus do 1000G, como no resto do projeto (não é o LD da amostra). λ de discordância z × LD é reportado; com
λ ≥ 0,1 o SuSiE daquele conjunto é marcado como pouco confiável. p12 = 5×10⁻⁶ no coloc.susie e no ABF ao lado dele.

## 5. O que já tinha sido visto

- Todos os resultados do projeto com o release 7: Fairfax ×4 (z no líder, alelo de risco: −3,76, −6,57, −5,58, −1,71;
  rs2331902 em repouso −7,15), os sete conjuntos em repouso sem conjunto credível, Nedelec Salmonella com conjunto
  credível em rs2331902, Quach LPS 6 h, Kim-Hellmuth (z −1,61, −2,64 e −2,97 com a codificação
  inferida; −1,15 no controle condicionado a rs2331902). Os limites de S3 no líder do GWAS foram calculados à mão ao desenhar o teste (6,1 no repouso; 3,9 no
  LPS 2 h).
- Metadados do r8 (nomes, n), a lista de arquivos do FTP e os artigos do Nassiri e do MacroMap (métodos e resultados
  gerais; nenhum cita STX6 no texto principal lido).
- Para validar o leitor de parquet (`scripts/parquet_r8.py`): o Fairfax LPS 2 h (QTD000083), já conhecido. **O r8 não é
  idêntico ao que o projeto usa:** no líder, β 0,302 (EP 0,055) no r8 contra 0,359 (0,064) no cache; z 5,53 contra 5,58.
  Foi isso que motivou P3.
- **Nenhum** valor de STX6 de Nassiri, MacroMap, CEDAR, Schmiedel, do Kim-Hellmuth do catálogo ou do GTEx v10.

## 6. O que este plano não pode concluir

Colocalização não é mediação nem causalidade. Macrófago de iPSC não é monócito nem micróglia. Nada aqui diz se baixar ou
subir STX6 ajudaria alguém. O que for feito fora desta lista entra no relatório como **pós-plano**.

## Adendo 1 (23/12/2026, antes de baixar estes conjuntos e antes de rodar `analise.py`)

O release 8 ganhou em 03/12/2026 a micróglia de iPSC de Perez-Alcantara 2026 (QTS000043;
[doi:10.1038/s41588-026-02843-0](https://doi.org/10.1038/s41588-026-02843-0)), que não estava na metadata do commit
7a5b65b usada para escrever o plano. n da metadata atual (sha256 61aa656f…): sem estímulo QTD000763 (208), IFNγ
QTD000759 (211), LPS QTD000761 (207), todos "nonProlif"; e as versões "Prolif", menores, QTD000762 (149) e QTD000760 (131).
Célula única em pseudobulk, linhagens HipSci: independente do Fairfax, **não** independente do MacroMap.

- **S7.** Líder do GWAS nas três condições "nonProlif", teste **bicaudal**, Bonferroni com 3 (p < 0,0167): no cérebro em bulk o
  alelo de risco sobe STX6 e em monócitos com LPS baixa, então não há sentido previsto. Reportam-se efeito em SD, IC 95%, ABF e
  coloc.susie; as duas "Prolif" entram só como consistência. Com n ≈ 208, o efeito mínimo detectável (poder 0,8) é
  3,24/√(208 × 0,49) = 0,32 SD.
- Não muda a família confirmatória (T1–T3) nem os vereditos dela. As 5 condições não entram no BH de S2.
