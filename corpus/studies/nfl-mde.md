---
id: nfl-mde
title: "MDE do NfL em sCJD como função da correlação intra-sujeito"
track: public
status: done
question: "Quanto o tamanho de amostra de um ensaio precisa para detectar mudança de NfL em sCJD — e o que a literatura pública não permite fixar?"
data:
  - "Thompson 2018 (JNNP; PMID 29487167 / PMC6109239): 45 sCJD vs 24 controles, soro por Simoa; NfL mediana 296,6 pg/mL, IQR 193–436"
  - "Thompson 2018, sub-estudo longitudinal: 6 pacientes, 16 amostras, 49–685 dias — publicado apenas como Figura 4"
  - "Busca PubMed de verificação: autor Millesi × {Creutzfeldt-Jakob, prion, neurofilament} = 0 resultados"
  - "Sem coleta nova; sem dado de paciente; nenhum payload"
methods:
  - "log-normalidade: sigma_log = ln(Q3/Q1)/1,349"
  - "MDE longitudinal: sigma_delta = sigma_log*sqrt(2(1-rho)); MDE = (z_alpha+z_beta)*sigma_delta*sqrt(2/n)"
  - "Sensibilidade sobre rho em {0; 0,25; 0,50; 0,75; 0,90}; poder 80%; alfa 0,05 bilateral; 1:1"
  - "Verificação de reprodutibilidade do cálculo antigo (2,80*sigma*sqrt(2/n)) contra o modelo explícito"
evidence:
  - "pipeline/reports/relatorio_mde_nfl_slope.md"
  - "pipeline/data/mde_nfl_slope.json"
  - "pipeline/scripts/mde_nfl_slope.py"
  - "nfl-mde:claim:001"
license: "Publica: valores de Thompson 2018 (JNNP) citados como fato numérico; PDF não redistribuído; dados por paciente não existem no texto. Metadado de busca PubMed é público."
owner: "biology-lead"
next: "Lacuna fechada como tipográfica, não de acesso: o SD de slope de NfL em sCJD não é publicado. Pendente só o que exigiria dado novo — digitalização da Figura 4 (WebPlotDigitizer) ou coorte longitudinal ≥50 (R2 original). Não reabrir a busca por Millesi."
---
# nfl-mde — MDE do NfL como função de rho

## Contexto

O relatório de biomarcadores de 2026-08-29 deixou o item R2 aberto: o slope de NfL em sCJD "nunca foi quantificado publicamente". Este estudo fecha o item **sem inventar o slope**. Ele faz duas coisas:

1. **Encerra uma referência fantasma.** O alvo declarado da v2 era *Millesi 2024, Sci Transl Med*. A busca não encontra esse artigo: autor `Millesi` × príon/CJD/neurofilamento retorna 0 resultados. O item não é uma leitura pendente; é uma citação inexistente.
2. **Torna explícita uma suposição que estava escondida.** O cálculo antigo (`MDE = 2,80·sigma·sqrt(2/n)`) só é válido para um desenho longitudinal se a correlação intra-sujeito for 0,50 — e isso nunca foi dito.

## O que está estabelecido

- A dispersão transversal do NfL em sCJD é grande e conhecida: `sigma_log = 0.6041`, derivado do IQR publicado.
- O sub-estudo longitudinal de Thompson existe, mas **só como Figura 4**: 6 pacientes, 16 amostras, sem valores por paciente, sem slope, sem tempo de duplicação. A lacuna é tipográfica.
- O cálculo antigo reproduz exatamente o modelo explícito com rho=0,5 (1,614 em ambos). A conta estava certa, e condicionada.

## O que está sugerido

- O n por braço para detectar −30% de NfL varia de **10 a 91** conforme rho vai de 0,90 a 0,00. É um fator de 9 que nenhum dado público resolve.
- Qualquer cálculo de poder para NfL como endpoint farmacodinâmico deve declarar rho, ou apresentar a faixa.

## Invariantes

- Não estimar o slope real de NfL em sCJD. Ele não é publicado.
- Não tratar a Figura 4 como dado extraído.
- Não reabrir "Millesi" sem evidência nova de que o artigo existe.
- Track `public`; nada de paciente; nenhum payload.

## Próximo passo

Fechar o que só dado novo fecha: (a) digitalizar a Figura 4 (n=6, grosseiro e rotulado como tal); (b) pedir `mgh_prnp_freeze2`; (c) coorte longitudinal ≥50 com NfL seriado.
