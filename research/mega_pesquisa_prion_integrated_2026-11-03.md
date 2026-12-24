# Mega pesquisa — estudo `prion-integrated` · consulta de 2026-11-03

> Complementa `atualizacao_literatura_2026-11-03.md`. Trilha **pública** apenas; nada sobre paciente real.
> **Nada em `corpus/`, `pipeline/` ou `preprint/` foi alterado.** A seção 6 propõe mudanças; aplicar exige aprovação.

## 0. Como ler (legenda)
| Tipo | Regra de tratamento |
|---|---|
| **NOVO** | Não está no repositório. Entra como evidência externa citada, nunca recalculada, com `track: public`, licença e rótulo de nível. |
| **ATUALIZAÇÃO** | Já conhecido; substitui o anterior só com dual-check. |
| **NEGAÇÃO / DIVERGÊNCIA** | Fonte contradiz o repo (ou fontes contradizem entre si). Triple-check quando possível; nada é aplicado sem decisão. |
| **[INFERIDO]** | Conclusão minha, não declarada por nenhuma fonte. |
| **[1 fonte]** | Só uma fonte independente: não aplicar sem segunda confirmação. |

Nível de leitura: **TC** texto completo · **AB** só abstract/metadados · **REG** registro primário · **SUM** resumo gerado por modelo de uma página web (menos confiável: reler a fonte).

## 1. Resumo executivo
1. **Nenhuma NEGAÇÃO factual dos números do repo foi confirmada.** Os três casos de aparente conflito (licença do CRISPRa, "propagação" no CAD5, "56" no ION717) se resolveram; dois deles pedem correção de rótulo/atualização, não de dado.
2. **Licença do CRISPRa (`crispra-2026`) confirmada como CC BY-NC por 3 fontes**; o único dissidente é um espelho. O gate de 0 símbolos continua correto. O depósito dos dados **não foi localizado** (GitHub 404, plataforma web sem confirmação), então B3 segue aberto.
3. **Rótulo errado no card `cad5-ko`:** a tela mede PrP de **superfície**, não propagação priônica. O finding já diz certo; o card não.
4. **ION717:** o "56" é o enrolamento de 2024 (Regimes 1–2). O ensaio reabriu em março de 2026 com um Regimen 3 aberto; o registro agora mostra 85. O repo já registrava a reabertura na tabela de ensaios; só o resumo executivo dizia "completou o recrutamento" (corrigido em 03/11/2026).
7. **Correção minha (descoberta ao planejar a aplicação):** eu disse que o repo "não rodou colocalização". Isso é falso para o `pipeline/`: ele rodou colocalização do STX6 (relatórios de 26–29/08/2026). Quem diz "nenhum teste de colocalização foi executado" é o **corpus** (`findings/prion-integrated.md`), que não ingeriu esse resultado. É uma contradição interna corpus↔pipeline (tratada na seção 6, M1).
5. **NOVO de alto valor para as lacunas:** colocalização/TWAS/pQTL cerebrais de sCJD já foram publicados (Küçükali 2025; Jiang 2024) e nomeiam STX6, PDIA4, MANF, XYLT2, FUCA2, KIAA1614. Isso muda o que "falta" em C, mas **não** invalida o que o repo afirma sobre a própria análise.
6. **NOVO:** o ensaio ALN-6457 usa **NfL plasmático como desfecho primário**, o que liga diretamente ao estudo `nfl-mde`.

## 2. Dual-check dos números que o repo já usa
| Dado | Repo | Fonte A | Fonte B | Resultado |
|---|---|---|---|---|
| GWAS: variantes | 6.314.492 | GWAS Catalog API (REG) | card do repo | **ATUALIZAÇÃO neutra: confirmado** |
| GWAS: amostra | — | Catalog: 4.110 casos/13.569 controles (descoberta), 1.098/498.016 (replicação); PMID 32949544 | Lancet Neurol (AB): 5.208 casos no total | consistentes (descoberta vs total) |
| Loci | PRNP, STX6, GAL3ST1 | Lancet Neurol (AB): rs1799990 OR 1,23; rs3747957 OR 1,16 p=9,74e-9; rs2267161 OR 1,18 | NCBI Gene e Open Targets listam sCJD para STX6 e GAL3ST1 | **confirmado** |
| GSE160208 | 47 amostras, 800 genes | GEO (REG): 47 = 27 sCJD + 20 CT, NanoString 800 genes, PMID 33375642 | script do repo | **confirmado** |
| CAD5 | 46+/21−, 41+/13−, 23 core (21+/2−), 15/21 GPI | texto completo PMC12894898 (TC): 46/21 validados, 21 positivos + 2 negativos compartilhados, 15 de 21 em GPI | busca web independente: 46/21 e 41/13 | **confirmado** (23 core = 21+2 é termo do repo; o paper diz "21 core positivos e 2 negativos") |
| CRISPRa | 19.839 genes; 22.442; 531; 45/50 | API bioRxiv (REG) | página bioRxiv + espelho | **confirmado** |
| CRISPRa: licença | CC BY-NC | API bioRxiv `cc_by_nc`; página bioRxiv; Europe PMC `cc by-nc` | espelho SciencCast diz "CC BY" | **repo correto (3 contra 1); espelho errado** |

## 3. NEGAÇÕES e divergências (cuidado máximo)
| # | O que diverge | Verificação | Conclusão | Aplicação |
|---|---|---|---|---|
| N1 | Licença do CRISPRa: espelho "CC BY" vs repo "CC BY-NC" | triple-check acima | Repo certo. Nuance **NOVA**: a licença NC é do preprint; o preprint cita "Data Records", GitHub e plataforma `crispr4all` **sem declarar licença dos dados** [SUM, 1 fonte]. A inferência "dados também NC" é **[INFERIDO]** e não deve ser usada para liberar nem para bloquear. | Nenhuma mudança de código. Manter gate. Ler o PDF diretamente e/ou perguntar aos autores. |
| N2 | Card `cad5-ko`: "modificadores de **propagação**" vs paper: regulação de PrP **de superfície** (CRISPR KO em CAD5, sem PrPSc) | texto completo + busca web | **Rótulo do card incorreto.** | Corrigir `title`/`question` de `corpus/studies/cad5-ko.md` (ver seção 6). |
| N3 | ION717 "56 pacientes / completou recrutamento" vs registro n=85 | registro + Cureffi (2026-03-17): 56 inscritos em 2024; reabertura com Regimen 3 | **Sem contradição de dado.** O repo já documentava a reabertura (tabela §2.1 e nota de 26/08); só o resumo executivo estava velho. **Divergência aberta:** a nota de 26/08 fala em "~20 vagas" no Regimen 3 (56+20=76), mas o registro mostra 85; a diferença não está explicada e eu **não** a infiro. | Resumo corrigido. |
| N8 | Corpus: "nenhum teste de colocalização foi executado" vs `pipeline/reports/relatorio_coloc_*stx6*.md` (coloc rodado, validado em R) | leitura dos relatórios | **Contradição interna do repo.** O resultado é dependente de prior: PP.H4=0,000 (H3=0,995) no prior padrão [errado, corrigido na v0.5: H4=0,98; ver `CORRECOES.md`]; H3=0,665 no conservador; `coloc.abf` do R com prior próprio: H4=0,98; os autores do pipeline reportam H3+H4 combinado e dizem que H4 estrito não é afirmável sob LD r²=1,0. | Reescrever a frase do corpus apontando para os relatórios, sem copiar números (M1). |
| N4 | ION717: fim da conclusão primária — Ionis (via Cureffi) "fev/2027" vs registro "2027-04" | duas fontes divergem | **Divergência aberta.** | Registrar ambas; não escolher. |
| N5 | ION717: status — registro (conector) "ativo, sem recrutar" vs listagens de terceiros "recrutando" e CTIS "ativo" | não resolvido | **Divergência aberta** [REG vs agregadores]. | Conferir NCT06153966 diretamente antes de afirmar. |
| N6 | ALN-6457: "pequena molécula" (BiopharmaWatch) vs "siRNA divalente" (CJD Foundation + imprensa) | 2 contra 1 | siRNA é o mais provável; **"com a Alnylam" não confirmado** (10-Q da Alnylam não cita ALN-6457). O prefixo "ALN" sugere Alnylam: **[INFERIDO]**. | Escrever "Regeneron, siRNA divalente (modalidade por fonte secundária)". |
| N7 | Docstring de `analise_gse160208.py` diz "sem teste estatístico formal", mas o código roda Welch + BH-FDR | leitura do script | Inconsistência interna (documentação). | Só corrigir comentário, se aprovado. |

## 4. ATUALIZAÇÕES (substituem o anterior, com dual-check)
- **ION717 / PrProfile (NCT06153966)** [REG + Cureffi]: reaberto em mar/2026; Regimen 3 aberto, sem placebo, não randomizado; sem novos sítios (3 ativos: Cleveland, Tóquio, Yamaguchi, segundo o Cureffi); sem dados de PrP ou eficácia divulgados; Ionis descreve "perfil de segurança encorajador", com a ressalva de que não basta para concluir. Primário: eventos adversos; PrP no LCR é secundário. 13 centros no registro, nenhum na América Latina. A hipótese de que o Regimen 3 é "dose mais alta" é **opinião do autor do blog [1 fonte]**.
- **Broad PRiSM (NCT07444580)** [REG + página CJD Foundation]: recrutando; braço pré-sintomático aberto em 14/10/2026 (página, [1 fonte] para essa data).
- **ALN-6457 (NCT07832370)** [REG + busca]: início previsto 23/10/2026; sCJD e DCJ genética; **primário inclui % de mudança do NfL plasmático**; PrP no LCR e sobrevida em 52 semanas são secundários.
- **Efavirenz fase 3 (NCT07482085)**: recrutando desde 14/04/2026, n=246 [REG, 1 fonte].

## 5. NOVOS achados (como agregar cada um)
### 5.1 Genética humana (para as lacunas 1 e 4)
- **Küçükali et al., Brain 2025 (PMID 39865733, AB)**: TWAS/PWAS + colocalização bayesiana com sumstats do GWAS de sCJD e QTLs cerebrais. Aumento genético da expressão de **STX6** (gene e proteína) associado a risco, específico de oligodendrócitos; **PDIA4** (resposta a proteínas mal dobradas) aumenta risco; **MANF** protetor; 32 genes priorizados em 2 camadas.
- **Jiang et al., Neurobiol Dis 2024 (PMID 38996988, AB)**: MR + colocalização com QTLs de expressão, metilação e pQTL; 23 alvos, 5 mais fortes: **STX6, XYLT2, PDIA4, FUCA2, KIAA1614**.
- **Jones et al., Lancet Neurol 2020**: já base do repo. Além dos 3 loci, PDIA4 e BMERB1 foram significativos em teste gene-a-gene sem replicação.
- **Modelo animal:** *Stx6* nocaute estende a incubação em ~12 dias (RML e ME7), efeito modesto, sem diferença em perda neuronal ou deposição de PrP (Jones 2023, AB). No modelo celular de neuroblastoma, alterar STX6 não modificou propagação (resumo do preprint, AB). Duas leituras diferentes para o mesmo gene: **tratar STX6 como hipótese, não alvo**.
- **Outros (apenas título, AB não lido)**: GWAS de duração/idade de início da sCJD (PLoS One 2024, PMID 39079175); STX6 retarda fibrilação de PrP (eLife 2024, PMID 39109999); rede hierárquica Tfap2c/hnRNP K/mTORC1 na propagação (PLoS Pathog 2026, PMID 42008486).
- **Como agregar:** o `pipeline/` **já rodou** colocalização do STX6 (ver N8); o que o repo não tem é um mapa pQTL priônico dedicado. A literatura acima é **comparação externa** para o resultado de coloc do pipeline e para `dcj-gwas:claim:002` (STX6 90,5%): ambos indicam o mesmo gene, mas por métodos e QTLs diferentes. Sem recalcular.

### 5.2 Perturbação funcional (lacunas 2 e 3)
- **CAD5 (TC)**: triagem primária 119 positivos/29 negativos; validação 46+/21−; **8 positivos compartilhados** entre estados na triagem genômica e 21 na validação; nenhum negativo compartilhado na triagem. Inibidor de HSPA5 (HM03) reduz PrP de superfície. Os autores alertam que modular a âncora GPI **pode não ser viável terapeuticamente**: PrP sem âncora é secretada e ainda forma príons (embora transduza pouca toxicidade). Dois dos 15 genes GPI foram validados aqui como reguladores de PrP, mas em outro estudo (Davis et al.) foram atribuídos à regulação de CD59 e não de PrP: **divergência entre estudos, não resolvida** (o paper apenas a registra). Os depósitos de fastq estão no Mendeley Data.
- **CRISPRa (SUM, reler o PDF)**: o texto cita **GRM1** como maior upregulator no recorte de GPCRs; **PRND** como único enhancer no cromossomo 20 perto de PRNP; FAM210B e HNF4A como enhancers a ~50 Mb. Arquivos suplementares listados incluem "PrPC_Hits_GWAS.xlsx" e a lista de hits (3 planilhas); não achei onde estão hospedados. O texto não menciona GPI, STX6 nem GAL3ST1 [SUM, nos primeiros ~100 mil caracteres].
- **[INFERIDO]** Convergência por via: HSPA5 (CAD5 core, estresse do RE) e PDIA4/MANF (GWAS, resposta a proteínas mal dobradas) tocam o mesmo eixo de proteostase do RE. Isso é hipótese de via, **não** interseção de gene.

### 5.3 Tradução e biomarcadores
- **Pré-clínico (AB):** siRNA divalente 2439-s4 (PrP cerebral a 17% residual em camundongos com PRNP humano; GLP-tox sem achado limitante; IND liberado); base editing (Nat Med 2025: ~50–63% de redução de PrP, +52% de sobrevida); repressor zinc-finger em macaco (preprint); CP3, modulador de splicing derivado de risdiplam (preprint).
- **Segurança de ASO:** toxicidade em camundongos infectados em estágio tardio, dependente do composto (PMID 42856037).
- **Biomarcadores:** NfL/p-tau217 plasmático separa príon de Alzheimer (PMID 42441927); PrP plasmática baixa em D178N/E200K e fraca em sCJD (PMID 42699553). Como o ALN-6457 usa NfL como primário, a pergunta de poder do `nfl-mde` passa a ter um uso concreto **[INFERIDO]**.

## 6. Plano de aplicação ao repositório (nada aplicado)
| Alvo | Mudança proposta | Tipo | Risco | Como verificar |
|---|---|---|---|---|
| `corpus/studies/cad5-ko.md` (`title`, `question`) | "modificadores de propagação" → "reguladores de PrP de superfície em CAD5 (KO)" | Correção de rótulo (N2) | baixo | `corpus/validation/validate.mjs`; grep por "propagação" em claims/findings |
| `research/estado_da_arte_dcj.md` | **Aplicado em 03/11/2026:** resumo executivo, linha do efavirenz, nova linha ALN-6457, nota de divergência de datas do ION717 | Atualização | baixo | dual-check com BioMCP feito |
| `research/verificacao_ensaios_ion717_prism_2026-08-26.md` | **Não alterado:** datado, já consistente com o registro | — | — | — |
| `corpus/findings/prion-integrated.md` | acrescentar bloco "evidência externa de colocalização/TWAS" (Küçükali; Jiang) como **NOVO, externo, não recalculado**; não alterar `numbers.json` | Novo | médio (risco de misturar externo com interno) | cada frase com PMID e rótulo "externo"; `numbers.json` intacto |
| Novos claims candidatos | ex.: `prion-integrated:claim:002` "STX6 e PDIA4 são nomeados por ≥2 análises externas de colocalização"; `limits` explícito | Novo | médio | `evidence.jsonl` com hash do snapshot e `payload:false`; validador fail-closed |
| `corpus/studies/crispra-2026.md` | acrescentar nuance de N1: licença NC confirmada (3 fontes), depósito de dados não localizado | Atualização | baixo | manter metadata-only |
| `pipeline/scripts/analise_gse160208.py` | corrigir docstring (N7) | Documentação | muito baixo | rodar o script e comparar saída |
| Fine-mapping C | **não refazer às cegas**: primeiro comparar com Küçükali/Jiang; se refizer, SuSiE sobre GCST90001389 | Decisão | alto | pré-registrar critério |

## 7. Lacunas e limites da própria pesquisa
- **Fontes que não rodaram:** Elicit (plano sem API); Owkin, BioFlow e versões "plugin" de Wiley/Synapse/bioRxiv/BioRender (sem login); OncoKB, DisGeNET e AlphaGenome (sem chave). BioMCP: PubTator3 expirou e Semantic Scholar falhou na busca de artigos; genes e saúde das APIs funcionaram.
- **Fontes que rodaram com pouco retorno:** Wiley trouxe só 4 artigos de 2022–2023 (uma dispensável); Synapse devolveu apenas dados de camundongo (E-MTAB-76); ChEMBL: PRNP existe como alvo (CHEMBL4869), sem avaliação de bioatividade nesta rodada.
- **Nível de leitura:** a maior parte dos artigos é AB. O texto completo do CAD5 foi lido por trechos; o do paper cross-ômico, parcial. Páginas web foram resumidas por modelo (SUM), inclusive a do CRISPRa; o PDF da CJD Foundation não pôde ser lido.
- **Não verificado:** conteúdo e licença do depósito de dados do CRISPRa; histórico de versões do NCT06153966; se o 85 do registro inclui os 56; localização do GSE124571/GSE214373 no escopo do repo.
- **Fora de escopo por regra do projeto:** notícias sobre acesso compassivo a ALN-6457 no Brasil. Não foram verificadas nem usadas (limites da trilha real).

## 8. Bibliografia (identificador · nível)
GWAS: Jones E et al., Lancet Neurol 2020, PMID 32949544, GCST90001389 (REG) · Küçükali F et al., Brain 2025, 10.1093/brain/awaf032 (AB) · Jiang D et al., Neurobiol Dis 2024, 10.1016/j.nbd.2024.106599 (AB) · Jones E et al., Neurobiol Dis 2023, 10.1016/j.nbd.2023.106363 (AB).
Telas: Beauchemin K, Supattapone S, Sci Rep 2026, 10.1038/s41598-026-37137-2, PMC12894898 (TC) · Trevisan C et al., bioRxiv 2026, 10.64898/2026.03.01.707423 (preprint; REG de licença).
Expressão: GSE160208, PMID 33375642 (REG) · Oberoi RK et al., Int J Mol Sci 2026, 10.3390/ijms27156560 (TC parcial).
Ensaios: NCT06153966, NCT07444580, NCT07832370, NCT07482085 (REG, acesso 2026-11-03) · Cureffi 2026-03-17 (blog, opinião marcada) · CJD Foundation, página de desenvolvimento de fármacos (secundária).
Terapias e biomarcadores: ver `atualizacao_literatura_2026-11-03.md`.
