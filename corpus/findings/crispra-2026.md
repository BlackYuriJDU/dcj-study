# crispra-2026 — finding

## Pergunta

Quais genes, quando ativados, modificam a abundância de PrP^C — e o que disso é utilizável no corpus sem violar a licença?

## O que está estabelecido

- Preprint **Trevisan et al. (2026)**, bioRxiv, postado em 2026-03-02; DOI `10.64898/2026.03.01.707423`; Europe PMC `PPR1221525`; **sem PMID** (não peer-reviewed).
- Tela CRISPRa arrayed, genoma-wide, em células de glioblastoma humano, com leitura quantitativa por TR-FRET.
- Escala publicada: **19.839** genes-alvo, **22.442** perturbações medidas, **531** genes com efeito significativo sobre PrP^C.
- Validação interna: subconjunto curado de **50** candidatos, **45** confirmados (**90%**) por TR-FRET e Western blot.
- Licença **CC BY-NC 4.0**, com `open_access=false` no Europe PMC. O gate do corpus é **metadata-only**.

## O que está sugerido

- A tela é um mapa de regulação da **abundância** de PrP^C em uma única linhagem, com validação interna forte (90%).
- Os 531 hits são hipóteses priorizáveis; a taxa de 90% mede reprodutibilidade do ensaio, não eficácia biológica.

## O que não está sustentado

- Tratar os 531 genes como alvos validados: nenhum foi testado quanto a infectividade ou propagação priônica.
- Qualquer interseção gênica com `dcj-gwas`, `cad5-ko` ou `gse160208`: a lista de hits **não foi extraída** — 0 símbolos disponíveis —, então a interseção não é calculável hoje.
- Citar o preprint como evidência peer-reviewed.

## Evidência (claims)

- `crispra-2026:claim:001` — escala e validação publicadas, como reportadas.
- `crispra-2026:claim:002` — lista de hits indisponível por licença; interseção não calculável.

## Números citados

| number_id | valor | evidence_id |
|---|---|---|
| `crispra-2026:scale:genes` | `19,839` | `crispra-2026:scale:genes` |
| `crispra-2026:scale:perturbations` | `22,442` | `crispra-2026:scale:perturbations` |
| `crispra-2026:hits:531` | `531` | `crispra-2026:hits:531` |
| `crispra-2026:validation:45of50` | `45/50` | `crispra-2026:validation:45of50` |
| `crispra-2026:validation:rate` | `90` | `crispra-2026:validation:rate` |

## Limites e licença

- **CC BY-NC 4.0** → metadata-only. Nenhum payload, nenhuma lista de genes, nenhum uso comercial.
- Linhagem única (glioblastoma humano), superexpressão artificial; não é genética humana nem modelo de príon.
- Preprint sem revisão por pares; pode mudar.
- O abstract afirma que dados brutos e código são públicos; **a licença desses depósitos não foi verificada** e não foi usada.

## Próximo passo

- Verificar, com aprovação, se o depósito de dados tem licença própria e permissiva. Só então a interseção gênica com `cad5-ko` e `dcj-gwas` passa a ser calculável.
- Acompanhar a versão peer-reviewed e re-extrair os números se mudarem.
