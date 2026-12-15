# Síntese do Censo Público da sCJD (PR 4, 2026-12-15)

O que o censo reavaliou, o que reproduziu, o que não reproduziu e o que não dá para avaliar. Cada número vem de um arquivo versionado e é conferido por `tests/test_censo_sintese.py`. Rótulos e regras: [`PROTOCOLO.md`](PROTOCOLO.md). Nada aqui é causal, mecanístico ou clínico. Nada aqui passou por revisão humana: as revisões independentes foram feitas por IA, e a [issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5) segue aberta.

## Cobertura declarada

O censo cobre o catálogo local ([`../catalogo_datasets_prionicas_CJD.md`](../catalogo_datasets_prionicas_CJD.md)) e as queries congeladas de [`BUSCA.md`](BUSCA.md). Isso não é "todos os dados públicos de sCJD".

- **26 entradas** em [`CATALOGO.json`](CATALOGO.json): classe A 7, B 9, C 10.
- **Classe A** (sCJD humana, dados por doador, acesso aberto):
  - 3 analisadas no censo, cada uma com plano pré-registrado: GSE124571, GSE214373 e GSE214374;
  - 4 já analisadas no repositório antes do censo e não reanalisadas aqui: GSE160208, GSE156994, GSE140069 e GCST90001389.
- **Classe B** (9: supersérie, agregado, referência de tecido normal ou sob pedido): nenhuma tem desfecho confirmatório possível com acesso aberto. Ver [`TRIAGEM.md`](TRIAGEM.md).
- **Classe C** (10), fora do escopo ou dos recursos:
  - 4 de outra espécie: GSE90977, GSE198063, GSE184767 e PXD050656;
  - 4 de príon genético;
  - 1 sem dataset;
  - 1 inviável com os recursos da sessão: PRJEB57720, WGS de 150–250 GB.

Mudaram de classe no PR 4: GSE214374 (B → A), depois que o PR 3b ligou cada núcleo a um doador, e PXD050656 (B → C), que é de ovelha.

## Resultados por dataset

| Dataset | PR | Pergunta (plano) | Resultado | Rótulo | Leitura |
|---|---|---|---|---|---|
| GSE124571 (microarray, 10 × 10) | 1 | VPS35 menor em sCJD, como no artigo | Δ = −0,685 log2, IC 95% [−1,246; −0,124], p = 0,0195; MDE = 1,325 DP | `reproducao` | **Reproduz a direção** publicada. Não sustenta a magnitude: o d observado (−1,15) fica abaixo do MDE |
| GSE124571, família (VPS26A, VPS29) | 1 | — | q = 0,499 e 0,259 | `descritivo` | Não detectado; MDE = 1,325 DP |
| GSE214373 (RNA-seq, 5 × 9) | 2 | Escore da assinatura congelada (110 genes) maior em sCJD | Δ = +0,857, IC 95% [−0,044; 1,759], p = 0,0589; MDE = 1,703 DP; TOST não passou | `extensao` | **Não detectado**; teto de evidência. Não permite dizer "não replica" |
| GSE214374 (snRNA-seq, pseudobulk, 10 × 10 post-mortem) | 3b | O mesmo escore | Δ = +0,720, IC 95% [0,137; 1,303], p = 0,0190; MDE = 1,325 DP | `extensao` | **Concorda** com a assinatura pela regra do plano. Não é replicação independente: 14 dos 20 doadores são os mesmos do PR 2 |
| GSE214374, sensibilidade 2 (grupo + sexo + idade) | 3b | — | +0,501, IC 95% [−0,316; 1,318]; MDE = 1,839 DP | `descritivo` | Não detectado. Com este desenho, o grupo não se separa da idade (AUC 0,91) |
| PXD050656 | 3a | — | — | — | **Não avaliável**: proteômica de ovelha com scrapie, fora do escopo |

## O que reproduziu

- A direção do VPS35 em GSE124571, nos mesmos dados do artigo. É reprodução, não replicação.

## O que não reproduziu ou não foi detectado

- VPS26A e VPS29 em GSE124571 (família do PR 1).
- O escore da assinatura em GSE214373 (PR 2). Com 5 × 9 doadores, o MDE é 1,703 DP. "Não detectado" aqui é teto de evidência, não ausência de efeito.
- O escore da assinatura em GSE214374 ajustado por sexo e idade (sensibilidade 2 do PR 3b).

## O que não se pode afirmar

- **Que a assinatura de tráfego vesicular replica.** O único resultado positivo do escore (GSE214374) vem de 20 doadores post-mortem, dos quais 14 são os mesmos 14 cérebros de GSE214373, e os dois escores correlacionam r = 0,937 nesses 14. Não há série independente que a teste.
- **Que o sinal do escore é da doença e não da idade, do PMI ou do material.** Idade (AUC 0,91) e PMI (AUC 0,81) quase separam os grupos em GSE214374, e poços, núcleos e complexidade das bibliotecas também acompanham o grupo (IMP-011). Com ajuste por idade, nada é detectado.
- **Que o componente up da assinatura acompanha a doença.** Em GSE214374, a maior parte da diferença vem dos 17 genes down. O componente up (93 genes) não foi detectado nos PRs 2 e 3b.
- **Que o escore seja um marcador.** 90 dos 111 genes vêm do termo GO "exossomo extracelular", uma anotação ampla. A assinatura vem de uma única série, com o critério recomputado no PR 1, não o do artigo.
- Nada de causalidade, mediação ou uso clínico.

## Achados por tipo de impacto

Registro completo: [`IMPACTO.md`](IMPACTO.md) (14 itens) e [`ACHADOS_NAO_PRE_ESPECIFICADOS.md`](ACHADOS_NAO_PRE_ESPECIFICADOS.md).

| Tipo | Itens | Estado |
|---|---|---|
| `incoerencia_dado` | IMP-001 a IMP-004, IMP-006, IMP-009, IMP-010 | 1 verificado (IMP-001: GSE90977 é camundongo), 6 candidatos |
| `teto_de_evidencia` | IMP-005, IMP-008, IMP-011, IMP-012 | candidatos |
| `correcao_interna` | IMP-001, IMP-002, IMP-007 | IMP-001 verificado; 2 candidatos |
| `ativo_reutilizavel` | IMP-013 (pseudobulk por doador de GSE214374), IMP-014 (assinatura congelada) | candidatos |
| `padrao_robusto` | nenhum | — |
| `achado_exploratorio` | nenhum (nenhum PR do Trilho B foi aberto) | — |

## O que falta

- **Trilho B:** 3 hipóteses D2 registradas e nenhuma testada; 0 de 3 vagas usadas. Abrir uma depende de pergunta ao mantenedor.
- **IMP-002 (PXD050656):** consultar o PRIDE ou o ProteomeCentral para ter a segunda rota fora do artigo.
- **Verificação cega (PR 5):** um pacote em `verificacao/` para outro sistema refazer os números principais sem acesso ao repositório.
- **Revisão humana:** nenhuma até aqui (issue #5).
- **Entradas herdadas do PR 3b:** a análise do GSE214374 confere por sha256 quatro arquivos vivos do GSE214373 (Emenda G): o script, os escores por doador, o `MAPEAMENTO.md` e o `gene_info`. Qualquer mudança neles, mesmo só de notação, interrompe a análise e os testes do PR 3b. A revisão automática do PR 3b propôs guardar cópias históricas dessas entradas, para desacoplar os dois datasets. A proposta ainda não foi feita.
