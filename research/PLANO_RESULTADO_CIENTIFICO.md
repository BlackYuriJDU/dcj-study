# Plano: fazer a mudança virar resultado científico

**Data:** 15/12/2026 · **Base:** `main` em `f81c3d4` · **Estado:** proposta, nada executado. As decisões marcadas como **[Arthur]** são suas.

## 1. Diagnóstico

### O que mudou

Desde 07/12/2026 entraram **212 commits**, dos quais **42 são merges**. Uma classificação grosseira dos títulos dá:

- cerca de 37 de revisão (CodeRabbit e similares);
- cerca de 38 de documentação, contagens de testes e alinhamento dos READMEs nas três línguas;
- 5 de conferência cega;
- 10 do censo;
- o resto em análise e infraestrutura.

Os números vêm de `git log --since=2026-12-07` com a classificação por regex descrita no fim deste arquivo.

### O que mudou na ciência

- **A manchete é a mesma desde a v0.5 (09/12).** O sinal de STX6 colocaliza com a expressão de STX6 no cérebro (PP.H4 0,98). Isso é **reprodução** de Jones 2020 e Küçükali 2025.
- **Desde então, cada frente caiu num destes três tipos:**
  - *Exclusão ou limite.* KIAA1614 fica excluído. O PRNP se explica só pelo códon 129 (p = 0,78). O poder para achar um segundo sinal fica em 34–75%.
  - *Encolheu sob escrutínio.* No mieloide, passou de 2 estudos para 1 estudo numa condição (Fairfax LPS 2 h). O "eQTL de resposta" é inconclusivo: nenhum dos 8 contrastes chega a |z| ≥ 3.
  - *Viabilidade negativa.* No teto de prevenção, o 1% de maior risco genético tem cerca de 2× o risco médio, e um ensaio precisaria de mais de 1 milhão de pessoas. No #42, há uns 6 casos com sangue na janela de 2 anos.
- **O censo** analisou 3 datasets, de 10 a 20 doadores cada, com MDE de 1,3 a 1,7 DP:
  - O único "concorda" (GSE214374) perde a detecção quando se ajusta por idade.
  - Ele também divide 14 dos 20 doadores com o GSE214373, onde a assinatura não foi detectada.
  - **Nenhuma linha do censo está no `FINDINGS.md`.**
- **Nada saiu do repositório.** O preprint v0.5 e o manuscrito do STX6 mieloide não foram submetidos. A issue #5 (revisão humana) está aberta desde 08/12 e tem 0 comentários.

Exclusões e negativos são ciência, então o ganho não é zero. Mas nenhum resultado desde 09/12 muda o que um pesquisador de príons acredita ou faz.

### Causas

1. **O limite está nos dados, não no esforço.** Os dados humanos públicos de expressão em sCJD estão esgotados. O catálogo tem 26 entradas, e todas as de classe A já foram analisadas. Com 10 a 20 doadores, a resposta honesta é sempre "não detectado; MDE ≈ 1,5 DP", e mais rigor sobre esse n não cria informação. Para detectar 0,5 DP com poder de 80% seriam precisos cerca de 64 doadores por grupo.
2. **O rigor tem custo fixo alto e igual para tudo.** Uma linha exploratória recebe o mesmo tratamento de uma linha de paper: conferência cega, oráculo R, três línguas, hash no corpus e várias rodadas de CodeRabbit sobre a redação. A capacidade vai para o acabamento, não para perguntas novas.
3. **As perguntas vêm do que está disponível ou de achados pós-hoc**, não da consequência. O mieloide nasceu de uma olhada no Open Targets, e as rodadas seguintes só qualificaram o achado.
4. **O trabalho anda locus a locus.** Tudo gira em torno dos 3 loci já publicados. O ativo de maior poder, o GWAS inteiro com 4.110 casos, quase não é usado para descoberta.
5. **Não há retorno de fora.** Sem revisor humano e sem submissão, nada vira resultado reconhecido.
6. **Um plano pronto ficou parado.** O plano dos tipos celulares (`research/onda2_stx6_tipos_celulares/PLANO.md`, congelado em 14/12) é a pergunta mais consequente do repositório. Ele não rodou enquanto o censo rodava.

## 2. Regra nova: porta de valor e rigor proporcional

**Porta de valor.** Cada plano novo abre com cinco linhas, escritas antes de baixar qualquer dado:

1. **Pergunta**, e o que cada resposta possível mudaria (em quem acredita no quê).
2. **Efeito plausível** tirado da literatura, comparado com o **MDE** do n disponível. Se o MDE passar de 1,5× o efeito plausível, a análise **não roda**. Ela vira uma nota de viabilidade de uma página, sem PR próprio.
3. **Novidade**: busca registrada (Jones 2020, Küçükali 2025, Open Targets, PubMed) dizendo o que já foi feito.
4. **Destino**: E (exploratório) ou P (vai para publicação).
5. **Limite de rodadas**: no máximo 2 rodadas de qualificação depois do resultado. Passou disso, o texto congela.

**Rigor proporcional:**

| Exigência | E (exploratório) | P (publicação) |
|---|---|---|
| Plano congelado antes dos dados | sim | sim |
| Teste que recalcula cada número citado | sim | sim |
| `CORRECOES.md` para erros | sim | sim |
| Conferência cega, oráculo R, hash no corpus | não | sim |
| READMEs nas 3 línguas | não (só `FINDINGS.md`, em inglês) | sim, na release |
| CodeRabbit | 1 rodada, só achados numéricos e de código | completo |

**Métrica.** O corpo de cada PR declara: "Muda linha do FINDINGS? nova / número / rótulo / não". A meta é que pelo menos metade dos PRs de análise mude uma linha. A contagem de testes sai dos READMEs e passa a ser gerada no CI: hoje, cada teste novo obriga a editar 6 arquivos.

## 3. Frentes, em ordem de prioridade

### F0. Conferir se existe um GWAS maior (cerca de 1 hora; vem primeiro porque pode reordenar tudo)

- Procurar se Küçükali 2025 ou algum consórcio mais recente depositou estatísticas-resumo com mais de 4.110 casos.
- Conferir o acesso ao GVP000095 (GWAS chinês).
- Se houver n maior, refazer F1 e F2 sobre ele vira a prioridade 1.

### F1. STX6 por tipo celular cerebral (executar o plano congelado; destino P)

- **Por que primeiro:** é a única pergunta em aberto em que qualquer resposta muda a história.
  - Confronta a alegação de Küçükali 2025 de que o efeito é específico de oligodendrócitos.
  - Concilia a direção do cérebro (alelo de risco aumenta STX6) com a do mieloide estimulado (alelo de risco diminui).
  - Sangar 2024 mostra que "menos STX6" não é trivialmente protetor. Por isso, *qual célula e qual direção* é o que importaria para um alvo.
- **Dados:** Bryois 2022 (Zenodo 6104982), com 8 tipos celulares e cerca de 192 doadores. A replicação usa o SingleBrain.
- **Bloqueio:** `zenodo.org` não está na lista de hosts desta sessão. Há duas saídas: um workflow do GitHub, como já foi feito com o eQTL Catalogue, ou você liberar o host. **[Arthur]**
- **Ordem:** primeiro a validação V1 do SE derivado. Só se ela passar vêm Q1 a Q4, como estão no plano.

### F2. Descoberta no GWAS inteiro (destino E, e passa a P se aparecer algo)

- **Pergunta:** que genes, além dos 3 loci, têm sinal de sCJD compartilhado com expressão ou proteína?
- **Análise:**
  - colocalização sistemática de todos os loci com p < 10⁻⁶ contra eQTL cerebral bulk, eQTL por tipo celular (o mesmo dado de F1) e pQTL de plasma ou líquor;
  - SMR/HEIDI como segunda rota;
  - taxa de base pareada, como em `research/taxa_base_imagem/`.
- **Porta de valor antes de rodar:**
  - contar os loci com p < 10⁻⁶;
  - calcular o PP.H4 máximo possível num locus sugestivo;
  - conferir o que Jones 2020 e Küçükali 2025 já fizeram (gene-based, TWAS). Se já fizeram com eQTL bulk, o novo aqui é tipo celular e pQTL.
- **Possível subproduto translacional:** com pQTL de PrP, a expressão de PRNP fora do códon 129 altera o risco? Isso pesa para as terapias de redução de PrP. Hoje a resposta é OR 0,93 a 0,94 por DP, com p de 0,07 a 0,11 (`onda2_prnp`). Só roda se o poder justificar.

### F3. Fechar a linha mieloide como está (destino P, sem análise nova)

- O manuscrito v0.2 já diz o que o dado sustenta: um estudo, uma condição, eQTL de resposta inconclusivo. Os dados públicos de monócitos estimulados também já foram usados (Fairfax, Kim-Hellmuth, Quach, Alasoo, Nedelec).
- Falta só a conferência cega das 4 pendências: a grade SuSiE, as simulações de poder, a checagem da sonda e o Kim-Hellmuth.
- Depois disso, **parar de lapidar**.
- Se F1 mostrar micróglia ou outro tipo, isso entra no texto. Não abre uma rodada nova.

### F4. Fechar o censo com a conclusão que ele tem (PR4, já preparado em `censo/04-sintese`)

- **Conclusão:** um mapa do limite.
  - Os dados públicos humanos de expressão em sCJD têm MDE de pelo menos 1,3 DP.
  - O que existe sustenta uma reprodução direcional (VPS35, n = 20) e nada além disso.
  - Para 0,5 DP seriam precisos cerca de 64 doadores por grupo.
- **FINDINGS:** uma linha nova, de rótulo `descritivo`.
- **Fica de fora:** dataset novo do Trilho A, e qualquer Trilho B sem porta de valor.

### F5. Fonte nova com n grande: epidemiologia agregada (escopo novo) **[Arthur]**

- **Dados:** mortalidade por causa múltipla do CDC WONDER (A81.0, de 1999 em diante) e relatórios anuais do NCJDRSU e da EuroCJD.
- **Pergunta:** o aumento da incidência em idosos é real ou vem de melhor diagnóstico (verificação)? A análise seria por idade, período e coorte.
- **Por que vale olhar:** são milhares de óbitos contra os 10 a 20 doadores do censo.
- **Antes de começar:**
  - busca de novidade, porque há análises publicadas e é preciso ver o que falta;
  - termos de uso do WONDER (supressão de contagens abaixo de 10);
  - host fora da lista desta sessão.

### Parar

- Rodadas novas de qualificação nas linhas que já existem.
- Traduções fora de release.
- Datasets de expressão com menos de 30 doadores por grupo.
- Sincronização manual de contagens de testes.

## 4. Converter em resultado (tudo depende de você)

- **Revisão humana (#5) [Arthur]:** montar uma lista de 5 a 10 geneticistas estatísticos (autores de métodos de colocalização e fine-mapping, grupos de príons) e mandar um pedido curto. Cada um recebe uma das 6 perguntas do `REVIEW.md`, não o repositório inteiro. Eu preparo a lista e o texto; o envio é seu.
- **Um manuscrito com uma tese [Arthur]:**
  - Opção A: unir o preprint v0.5, o mieloide e F1 em um texto sobre o contexto celular do sinal de risco em STX6.
  - Opção B: manter dois textos.
  - Recomendo A se F1 der resultado claro, e B caso contrário.
  - A submissão é sua.

## 5. Cronograma e critério de sucesso

- **Semana 1:**
  - PR pequeno com a porta de valor, o rigor proporcional e a contagem de testes gerada (muda `CLAUDE.md` e a skill do censo);
  - F0;
  - F1, começando por V1 e depois Q1 a Q4;
  - PR4 do censo.
- **Semana 2:**
  - F2, a menos que F0 mude o quadro;
  - F3 com o pacote cego;
  - decisão sobre F5.
- **Sucesso em 2 semanas:**
  - pelo menos 2 linhas novas ou alteradas no `FINDINGS.md` com rótulo `extensao` e poder declarado;
  - pelo menos 1 revisor humano contatado;
  - nenhuma semana com mais de 30% dos commits em sincronização de documentação.

## 6. Decisões que são suas

1. Adotar a porta de valor e o rigor proporcional (isso altera `CLAUDE.md` e `.claude/skills/censo-scdj/SKILL.md`).
2. Liberar `zenodo.org` (e depois o CDC WONDER) ou usar workflows do GitHub.
3. Se F5 (epidemiologia) entra no escopo do projeto.
4. Um manuscrito ou dois; contato com revisores; submissão.

---

**Como recontar o diagnóstico:**

```bash
git log --since=2026-12-07 --format=%h | wc -l            # 212
git log --since=2026-12-07 --merges --format=%h | wc -l   # 42
git log --since=2026-12-07 --format='%s' | awk '
/CodeRabbit|revis/ {c["revisao"]++; next}
/README|guias|Alinha|contagem|Contagem|docs/ {c["docs"]++; next}
/Merge/ {c["merge"]++; next}
/verificac|cega|Conferência|concordancia|Claude Science/ {c["cega"]++; next}
/Censo/ {c["censo"]++; next} {c["outros"]++}
END{for(k in c) print c[k], k}'
```

A regex é grosseira. Por exemplo, "revisão adversária" do manuscrito cai em "revisao". Os números servem de ordem de grandeza, não de medida.
