# Registry de estudos — DCJ

> Um card por estudo. O `biology-lead` roteia toda demanda para `study_id + track + stage + verifier`. O card fixa `study_id` e `track`; o `stage` é do pedido e o `verifier` é escolhido no roteamento. Sem card, não há execução — há criação de card.

## Estudos iniciais

| ID | Trilha | Status | Pergunta | Dados | Licença | Próximo passo |
|---|---|---|---|---|---|---|
| [`dcj-gwas`](dcj-gwas.md) | public | done | Os 3 loci publicados são reproduzidos no QC do mesmo sumstats? | GCST90001389 (6.314.492 variantes) | GWAS Catalog / pública | Manter como verificação; não refazer |
| [`gse160208`](gse160208.md) | public | done | Quais programas transcricionais distinguem cérebro sCJD? | GEO GSE160208 (47 amostras) | GEO / pública | Usar como camada de expressão |
| [`gse140069`](gse140069.md) | public | done | A assinatura de miRNA no sangue sobrevive ao ajuste? | GEO GSE140069 (57 vs. 48) | GEO / pública | Documentar a fragilidade |
| [`crispra-2026`](crispra-2026.md) | public | active | Quais genes modulam a abundância de PrPC? | Trevisan et al. 2026 (preprint bioRxiv; 19.839 genes) | **CC-BY-NC 4.0 → metadata-only** | Metadados e números extraídos; 531 hits bloqueados (0 símbolos) → B3 licença do depósito |
| [`cad5-ko`](cad5-ko.md) | public | active | Quais genes regulam a PrP de superfície em CAD5? | Beauchemin & Supattapone 2026 (Sci Rep; CAD5) | CC BY 4.0 (paper); suplemento a verificar → metadata-only | 8/23 core e 15/21 GPI registrados; suplemento pendente → B3 |
| [`prion-integrated`](prion-integrated.md) | public | active | Quais alvos sobrevivem a GWAS × perturbação? | derivado dos acima | mista, por estudo | B2 concluído: interseção = 1 gene tautológico (PRNP); C pendente |
| [`nfl-mde`](nfl-mde.md) | public | done | Quanto n o ensaio precisa p/ detectar mudança de NfL, e o que falta publicar? | Thompson 2018 (JNNP; 45 vs. 24); longitudinal só na Fig. 4 | pública; PDF não redistribuído | Slope segue não publicado; só dado novo fecha |
| [`sangue-metilacao`](sangue-metilacao.md) | public | done | A assinatura de metilação do sangue da sCJD é específica de prion? | GSE156994 + COVID (GSE179325) + mapa (4 coortes) | GEO / pública | Fechado como negativo de especificidade |

## Legenda

- **Trilha:** `public` (dados públicos/anonimizados), `simulated` (não usado), `real` (não usar sem aprovação; nenhum dado de paciente).
- **Status:** `planned` (só card), `active` (evidência em construção), `done` (evidência validada e registrada).

## Roteamento

1. Identifique o `study_id` pelo pedido. Se não houver card, **crie o card** antes de executar.
2. Confirme `track` e `status`. `planned` não executa análise; só desenho.
3. Confirme a licença no card. Fonte restrita/não comercial = metadata-only.
4. Encaminhe ao `biology-lead` com o card, o critério de pronto e a evidência esperada.
5. Verifique com `control-evidence-ledger` antes de qualquer release.

## Como adicionar um estudo

1. Copie o template de um card existente.
2. Preencha `id`, `title`, `track`, `status`, `question`, `data`, `methods`, `evidence`, `license`, `owner`, `next`.
3. Adicione a linha nesta tabela.
4. Valide: `id` único, `track` válido, `status` válido, `license` explícita.
5. Não adicione dados antes de checar a licença.
