# Claims — nfl-mde

Claims atômicos do estudo de MDE do NfL. Cada claim cita `evidence_ids` e `number_ids`; ambos resolvem em `corpus/evidence/evidence.jsonl` e `corpus/numbers.json`.

```json
[
  {
    "claim_id": "nfl-mde:claim:001",
    "study_id": "nfl-mde",
    "track": "public",
    "claim": "A referência 'Millesi 2024, Sci Transl Med', listada como alvo da v2 do relatório de biomarcadores, não existe. Busca no PubMed por autor Millesi combinado a Creutzfeldt-Jakob, príon ou neurofilamento retorna 0 resultados, então o item deixa de ser pendência de leitura e passa a ser referência fantasma.",
    "evidence_ids": [
      "nfl-mde:millesi:pubmed_hits"
    ],
    "number_ids": [
      "nfl-mde:millesi:pubmed_hits"
    ],
    "confidence": "medium",
    "status": "supported",
    "limits": "Ausência de evidência, não evidência de ausência: uma base (PubMed), uma data (2026-10-28), busca por nome de autor sem variantes ortográficas nem iniciais. Um artigo pode existir fora do PubMed, com sobrenome grafado de outro modo, ou ser pré-print não indexado. O que está provado é que a citação, como escrita, não é localizável; e nada neste estudo se apoia nela."
  },
  {
    "claim_id": "nfl-mde:claim:002",
    "study_id": "nfl-mde",
    "track": "public",
    "claim": "O cálculo anterior de MDE para NfL (2,80·sigma·sqrt(2/n), sigma=0,604) só é válido para um desenho longitudinal se a correlação baseline–follow-up for exatamente 0,50. Com rho=0,50 o modelo explícito reproduz 1.614 em n=25, idêntico ao valor antigo; para qualquer outro rho o resultado muda. A suposição nunca foi declarada.",
    "evidence_ids": [
      "nfl-mde:check:rho050_fold",
      "nfl-mde:sigma:log"
    ],
    "number_ids": [
      "nfl-mde:check:rho050_fold",
      "nfl-mde:sigma:log"
    ],
    "confidence": "high",
    "status": "supported",
    "limits": "É uma identidade algébrica, não uma descoberta sobre a doença: sigma_delta = sigma_log exige sqrt(2(1-rho))=1, logo rho=0,5. Mostra o que o número antigo pressupunha, não quanto vale rho em sCJD — que segue sem publicação."
  },
  {
    "claim_id": "nfl-mde:claim:003",
    "study_id": "nfl-mde",
    "track": "public",
    "claim": "Sob o modelo declarado, o n por braço necessário para detectar uma redução de 30% no NfL varia de 10 (rho=0,90) a 91 (rho=0,00), com 46 no cenário implícito rho=0,50 — um fator de 9 entre os extremos. O tamanho de amostra de um ensaio com NfL como endpoint não pode ser fixado em um número único com dados públicos.",
    "evidence_ids": [
      "nfl-mde:mde:n30_rho000",
      "nfl-mde:mde:n30_rho050",
      "nfl-mde:mde:n30_rho090",
      "nfl-mde:sensitivity:n30_range"
    ],
    "number_ids": [
      "nfl-mde:mde:n30_rho000",
      "nfl-mde:mde:n30_rho050",
      "nfl-mde:mde:n30_rho090",
      "nfl-mde:sensitivity:n30_range"
    ],
    "confidence": "high",
    "status": "supported",
    "limits": "Aritmética correta sobre premissas frágeis: sigma_log vem de um único estudo transversal (45 casos), assumindo log-normalidade e transferindo a dispersão transversal para a mudança longitudinal. rho é varrido, não medido. Não é cálculo de poder executável; é uma faixa de sensibilidade."
  },
  {
    "claim_id": "nfl-mde:claim:004",
    "study_id": "nfl-mde",
    "track": "public",
    "claim": "O sub-estudo longitudinal de Thompson 2018 (6 pacientes, 16 amostras, 49–685 dias) é publicado apenas como Figura 4, sem valores por paciente, sem slope e sem tempo de duplicação. O SD do slope de NfL em sCJD não está disponível no texto, então a lacuna é tipográfica e não de acesso.",
    "evidence_ids": [
      "nfl-mde:thompson:patients"
    ],
    "number_ids": [
      "nfl-mde:thompson:patients"
    ],
    "confidence": "high",
    "status": "supported",
    "limits": "Baseado no texto e nas legendas de PMC6109239, não em inspeção independente dos dados brutos. 5 de 6 trajetórias são descritas em prosa; nenhuma em números. A Figura 4 permanece uma fonte recuperável por digitalização — só não é uma tabela."
  }
]
```
