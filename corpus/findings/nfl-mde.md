# nfl-mde — finding

## Pergunta

Quanto o tamanho de amostra de um ensaio precisa para detectar mudança de NfL em sCJD — e o que a literatura pública não permite fixar?

## O que está estabelecido

- A dispersão transversal do NfL em sCJD é conhecida e grande: `sigma_log = 0.6041`, derivado do IQR de Thompson 2018 (193–436 pg/mL) sob log-normalidade (`nfl-mde:claim:002`).
- O cálculo antigo de MDE reproduz o modelo longitudinal explícito **exatamente** quando rho=0,50: 1,614 nos dois caminhos. A suposição existia, só não estava escrita (`nfl-mde:claim:002`).
- O sub-estudo longitudinal de Thompson (6 pacientes, 16 amostras, 49–685 dias) está publicado apenas como Figura 4, sem slope e sem valores por paciente (`nfl-mde:claim:004`). A lacuna do slope é **tipográfica**, não de acesso.
- A referência *Millesi 2024, Sci Transl Med* não é localizável: 0 resultados no PubMed para autor × CJD/príon/neurofilamento. Encerrada como fantasma, com a ressalva de base única (`nfl-mde:claim:001`).

## O que está sugerido

- O n por braço para −30% de NfL vai de **10 a 91** conforme rho vai de 0,90 a 0,00 — 46 no cenário 0,50 (`nfl-mde:claim:003`). Um fator de 9 que nenhum dado público resolve.
- Para −50%, a faixa cai para 3–24 por braço (mesma tabela do relatório).
- Declarar rho, ou apresentar a faixa, é mais útil que publicar um n único. O número único carrega uma premissa que o campo nunca mediu.

## O que NÃO está estabelecido

- **O slope real de NfL em sCJD.** Não foi estimado aqui e continua sem publicação. Nada neste finding o substitui.
- **O valor de rho em NfL seriado de sCJD.** Foi varrido, não medido. Sem ele, todo cálculo de poder permanece condicional.
- Qualquer inferência terapêutica: isto é aritmética de desenho, não evidência de eficácia.

## Números citados

| number_id | valor | evidence_id |
|---|---|---|
| `nfl-mde:millesi:pubmed_hits` | `0` | `nfl-mde:millesi:pubmed_hits` |
| `nfl-mde:thompson:patients` | `6` | `nfl-mde:thompson:patients` |
| `nfl-mde:sigma:log` | `0.6041` | `nfl-mde:sigma:log` |
| `nfl-mde:check:rho050_fold` | `1.614` | `nfl-mde:check:rho050_fold` |
| `nfl-mde:mde:n30_rho000` | `91` | `nfl-mde:mde:n30_rho000` |
| `nfl-mde:mde:n30_rho050` | `46` | `nfl-mde:mde:n30_rho050` |
| `nfl-mde:mde:n30_rho090` | `10` | `nfl-mde:mde:n30_rho090` |
| `nfl-mde:sensitivity:n30_range` | `10 a 91` | `nfl-mde:sensitivity:n30_range` |

## Limites e licença

- Todos os números derivam de `pipeline/reports/relatorio_mde_nfl_slope.md`, gerado por `pipeline/scripts/mde_nfl_slope.py`; cada um rastreia linha e hash.
- A dispersão de base vem de um único estudo (45 casos). Não foi feito meta-análise nem pool.
- A transferência de dispersão transversal para mudança longitudinal é uma premissa de modelagem, não um achado.
- Sem dados de paciente; sem payload; PDF de terceiro não redistribuído.

## Próximo passo

- O que fecha de verdade exige dado novo: digitalizar a Figura 4 (n=6, grosseiro, rotulado como tal), obter `mgh_prnp_freeze2`, ou uma coorte longitudinal ≥50 com NfL seriado.
- Não reabrir a busca por "Millesi" sem indício novo de que o artigo existe.
- Usar a faixa 10–91, não o número 46, em qualquer texto que proponha desenho de ensaio com NfL.
