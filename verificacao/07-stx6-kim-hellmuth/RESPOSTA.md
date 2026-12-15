# 07 · Replicação do eQTL de STX6 no Kim-Hellmuth 2017 (monócitos com LPS) e checagem da sonda

Os arquivos de GWAS, LD e eQTL Catalogue são idênticos aos dos pacotes anteriores. O alelo de risco do GWAS no líder 180961245 é o **G**, e o z de todas as tabelas está orientado a ele quando indicado.

## 1. A sonda ILMN_2157951 tem SNP comum? **Não.** (tabelas 01 e 02)
- **Sequência e coordenadas:** `GGCTTTTCAATTCTGTGGACTTTGTACCATTTGGCTTCACCTTGTACTGC`, em chr1:180942365–180942414, fita −, na 3'UTR de STX6 (NM_005819). A qualidade da sonda é "Perfect". Fonte: a anotação ReMOAT do pacote Bioconductor illuminaHumanv4.db 1.26.0, cujo campo OverlappingSNP vem vazio.
- **Conferência da posição:** a sequência de referência GRCh37 nessas coordenadas (Ensembl REST, fita −1) é **idêntica** à da sonda, com 0 diferenças.
- **Variantes no intervalo:** o dbSNP via Ensembl GRCh37 lista 16 variantes dentro dos 50 pb, todas raras. Nenhuma tem frequência no 1000G EUR nem no gnomAD-NFE acima de 0; a única com MAF global anotada é rs190781131, com 0,0002. Nenhuma das variantes do painel 1000G nem dos 21 estudos do eQTL Catalogue (que usam MAF ≥ 1%) cai dentro da sonda.
- **Vizinhança:** a variante comum mais próxima é rs883859 (180940588), a cerca de 1,8 kb, fora da sonda.
- **Conclusão:** nada indica um falso eQTL por hibridização causado por SNP na sonda.

## 2. Kim-Hellmuth em GRCh37 e erro padrão (tabela 03)
- Os rsids foram mapeados para posição e alelos GRCh37 pelos arquivos do eQTL Catalogue (liftover hg38→hg19 com a cadeia da UCSC). Rsids multialélicos foram descartados.
- Ficam 368 dos 4.377 rsids na janela, e 266 deles estão no painel.
- **Erro padrão:** se = |inclinação| / Φ⁻¹(1 − p/2). É uma aproximação normal; o FastQTL usa t com cerca de n − 2 − covariáveis graus de liberdade, o que muda pouco o resultado com n = 134.
- **Sinal bruto:** o menor p na janela de ±1 Mb é cerca de 1e-3 nas três condições, com cerca de 4.400 testes. Ou seja, **nenhuma condição tem eQTL significativo** para essa sonda.

## 3. A qual alelo se refere a inclinação? **Ao alelo menor**, com confiança alta (tabelas 04, 04b e 05b)
O critério usa só o LD do painel e não depende do GWAS nem do Fairfax LPS. Sob ruído, os z de duas variantes têm correlação igual ao r do LD entre elas, então os sinais precisam respeitar o LD.
- **Com a inclinação lida como sendo do ALT:** pares com |r| > 0,8 em que as duas variantes têm o mesmo status (ALT menor ou ALT maior) concordam em 97,8–99,7%. Pares com status diferente concordam em só 1–40%.
- **Com a inclinação recodificada para o alelo menor:** a estatística de coerência (Σ r·zᵢzⱼ) fica 2,5–3,6 vezes maior do que com o ALT.
- **Sinal global:** o LD sozinho não decide se é o alelo menor ou o maior. Para isso comparei com estudos de monócitos em **repouso**, que não entram no teste: depois de recodificar, o KH repouso correlaciona positivamente com Fairfax repouso (r = 0,61) e com Quach, que é RNA-seq (r = 0,57). Antes de recodificar, essas correlações eram de cerca de 0,07. Isso fecha com "alelo menor", que também é a convenção do PLINK (A1 = alelo menor).
- **Ressalva:** as 25 variantes com frequência entre 0,45 e 0,55 têm orientação incerta, porque o alelo menor da amostra KH pode diferir do alelo menor europeu. Com elas, o λ do SuSiE no LPS 6 h vai a 0,24; sem elas, cai a 0,002. **A análise principal exclui essas variantes.**
- **No líder:** o A tem frequência 0,57 no painel, então a inclinação do KH no líder é a do **G**, o alelo de risco.

## 4. SuSiE-RSS + coloc (tabelas 06 e 06b; sem as variantes ambíguas)

| Condição | Conjuntos credíveis do eQTL | coloc.abf H4 | coloc.susie | z no líder (alelo G) | Sentido vs Fairfax LPS 2 h (z = −5,58) |
|---|---|---|---|---|---|
| Repouso | 0 | 0,02 | sem conjunto credível | −1,61 | igual |
| LPS 90 min | 0 | 0,20 | sem conjunto credível | −2,64 | igual |
| LPS 6 h | 0 | 0,34 | sem conjunto credível | −2,97 | igual |

- O GWAS domina em todas as condições, com H1 entre 0,62 e 0,97.
- Com o sdY estimado pelos erros-padrão (0,16–0,23), o H4 fica entre 0,06 e 0,30, então nada muda.
- O perfil de z ao longo do locus correlaciona 0,77–0,82 com o do Fairfax LPS 2 h.

## 5. Poder com n = 134 (tabela 07)
- **Cenário simulado:** um sinal causal no líder com o efeito padronizado do Fairfax LPS 2 h (z esperado de −4,04), em 500 simulações z ~ N(Rλ, R).
- **Poder com coloc.abf (H4 > 0,8):** **0,59** (IC 95% de 0,54 a 0,63).
- **Poder com coloc.susie (H4 > 0,8):** **0,38** (IC 0,33 a 0,42).
- **Incerteza do efeito:** incluí-la na simulação muda pouco o poder (0,58 e 0,40).
- **Compatibilidade com o observado:** se o efeito real fosse o do Fairfax, a chance de um z tão fraco quanto o observado seria de 8% no LPS 90 min e de 14% no LPS 6 h. Os tempos de estímulo também diferem dos do Fairfax.

## 6. LPS × repouso no líder (tabela 08)
- **LPS 90 min − repouso:** −0,044 (se 0,034; p = 0,20).
- **LPS 6 h − repouso:** −0,034 (se 0,029; p = 0,25). Nenhuma diferença passa no BH.
- O efeito do G fica mais negativo com o LPS, na mesma direção do Fairfax, mas sem significância.
- **Pressupostos:**
  - Os efeitos das três condições estão na mesma escala (mesma sonda e mesmo pipeline).
  - ρ = 0, embora sejam os mesmos 134 doadores. A covariância positiva que isso ignora torna o teste **conservador**.
  - O se foi derivado de p por aproximação normal.

## 7. Interpretação
- **O que se pode afirmar:**
  - A sonda não tem SNP comum.
  - O Kim-Hellmuth aponta na **mesma direção** do Fairfax: o alelo de risco G reduz STX6 em monócitos, mais com LPS. O perfil de z correlaciona com o do Fairfax.
- **O que não se pode afirmar:** que o achado **se replica**.
  - Não há eQTL significativo, conjunto credível nem colocalização (H4 ≤ 0,34).
  - Com n = 134, o poder era de apenas 38–59%, então a ausência de colocalização não refuta o Fairfax.
  - O resultado é **inconclusivo por falta de poder, com direção concordante**.
- **Problemas encontrados:**
  - O arquivo do KH não traz alelos nem frequências; a orientação foi inferida (alelo menor), e as variantes perto de 0,5 ficam incertas.
  - As condições do estímulo não coincidem com as do Fairfax (90 min e 6 h, contra 2 h).
  - A mesma sonda é usada nos dois estudos, então um artefato de sonda que não fosse um SNP (por exemplo, hibridização cruzada) não seria detectado por esta "replicação". O campo SecondMatches da anotação vem vazio.
