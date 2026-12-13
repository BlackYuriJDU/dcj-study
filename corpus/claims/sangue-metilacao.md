# Claims — sangue-metilacao

Claims atômicos do estudo de especificidade da assinatura de metilação do sangue. Cada claim cita `evidence_ids` e `number_ids`; ambos resolvem em `corpus/evidence/evidence.jsonl` e `corpus/numbers.json`.

```json
[
  {
    "claim_id": "sangue-metilacao:claim:001",
    "study_id": "sangue-metilacao",
    "track": "public",
    "claim": "A hipometilação do AIM2 (cg10636246) não é específica da sCJD: com ajuste por idade, sexo e frações celulares, o Δβ é −0,0438 na sCJD (GSE156994), −0,0373 na COVID grave e −0,0326 na COVID leve (GSE179325, modelo conjunto do teste COVID), e −0,0244 na doença de Still do adulto (GSE229738, um modelo por contraste).",
    "evidence_ids": ["sangue-metilacao:ref:aim2_scjd", "sangue-metilacao:covid:aim2_grave", "sangue-metilacao:covid:aim2_leve", "sangue-metilacao:mapa:aim2_still"],
    "number_ids": ["sangue-metilacao:ref:aim2_scjd", "sangue-metilacao:covid:aim2_grave", "sangue-metilacao:covid:aim2_leve", "sangue-metilacao:mapa:aim2_still"],
    "confidence": "high",
    "status": "supported",
    "limits": "Comparação entre coortes, plataformas (450K e EPIC) e laboratórios diferentes; o GSE156994 foi pré-processado de IDAT sem normalização entre arrays. Os modelos não são idênticos: com um modelo por contraste (research/mapa_especificidade/dados/aim2_mapa.tsv), a COVID grave dá −0,0428. A conclusão é de não especificidade, não de igualdade de efeito."
  },
  {
    "claim_id": "sangue-metilacao:claim:002",
    "study_id": "sangue-metilacao",
    "track": "public",
    "claim": "Um classificador logístico congelado nos 38 CpGs, treinado só no GSE156994, marca como sCJD 82,3% dos pacientes com COVID grave (93/113), 82,0% dos pacientes com doença de Still (41/50) e 77,3% dos pacientes com sepse (17/22). A assinatura, como existe hoje, não serve como teste diagnóstico de doença priônica.",
    "evidence_ids": ["sangue-metilacao:covid:classif_grave", "sangue-metilacao:mapa:classif_still", "sangue-metilacao:mapa:classif_sepse"],
    "number_ids": ["sangue-metilacao:covid:classif_grave", "sangue-metilacao:mapa:classif_still", "sangue-metilacao:mapa:classif_sepse"],
    "confidence": "high",
    "status": "supported",
    "limits": "O classificador foi ancorado na mediana dos saudáveis de cada coorte para atravessar plataformas; sem âncora, as taxas mudam. Na GSE229738, Still e saudáveis estão num arquivo e sepse noutro, sem amostra-ponte."
  },
  {
    "claim_id": "sangue-metilacao:claim:003",
    "study_id": "sangue-metilacao",
    "track": "public",
    "claim": "Com o chip como efeito fixo na sCJD, nenhum dos 38 CpGs passa no critério pré-registrado de sobrevivente (IC do grupo, no sentido da sCJD, abaixo de 50% do |Δβ da sCJD|) contra todas as doenças não priônicas testadas. Os dois candidatos do pré-registro (cg15197458 e cg04757081) caem com o ajuste.",
    "evidence_ids": ["sangue-metilacao:mapa:sobreviventes_chip"],
    "number_ids": ["sangue-metilacao:mapa:sobreviventes_chip"],
    "confidence": "medium",
    "status": "supported",
    "limits": "Os sobreviventes só contra neurodegeneração variam entre 4 e 25 conforme a escala e o ajuste, então esse recorte não é robusto. Ausência de CpG específico nestas coortes não exclui especificidade numa coorte independente processada no mesmo lote."
  }
]
```
