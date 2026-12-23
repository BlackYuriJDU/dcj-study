# STX6 por tipo celular cerebral: o risco de sCJD colocaliza com o eQTL de STX6 só em oligodendrócitos, com o alelo de risco aumentando STX6

**Data:** 18/12/2026 · **Plano:** `PLANO.md` (commitado em 14/12/2026, antes de qualquer dado de análise) ·
**Base:** `main` em 5564f9e · **Tipo:** reprodução independente de uma alegação publicada (Küçükali et al. 2025),
com uma extensão (poder nos tipos negativos). Nada aqui é causal ou clínico.

## 1. Resultado

| Pergunta do plano | Resposta | Natureza | Certeza |
|---|---|---|---|
| Q1. Em quais tipos celulares há colocalização? | Só em **oligodendrócitos**: PP.H4 0,978 (ABF) e 0,957 (coloc.susie). Nos outros 6 tipos testados, PP.H4 de 0,04 a 0,59 e nenhum conjunto credível de eQTL: **indeterminado** pela regra do plano. Pericitos não têm STX6 testado no Bryois | Reprodução | Moderada |
| Q2. A especificidade de oligodendrócitos se sustenta? | **Indeterminada por poder** pela regra fixada: com o efeito observado em cada tipo negativo, o poder fica entre 0 e 0,12. Análise pós-plano: se qualquer outro tipo tivesse, na variante compartilhada, um eQTL com z = 6 (pouco mais da metade do z de oligodendrócitos), o coloc.susie o teria achado em 91–94% das vezes, e com z = 8 em 99–100%. Na escala de z do modelo simulado, os dados tornam improvável nos outros tipos um eQTL com z comparável ao de oligodendrócitos, mas não excluem z menores. Isso não compara tamanhos de efeito biológicos: z depende do n e da normalização de cada tipo | Extensão | Baixa a moderada |
| Q3. Em que sentido? | Em oligodendrócitos, o alelo de risco **aumenta** STX6 (z +10,66 no líder do GWAS), o mesmo sentido do cérebro em bloco (ROSMAP DLPFC +10,0) e o oposto do monócito com LPS (−5,58, `../onda2_stx6/`) | Reprodução | Moderada |
| Q5. Controle negativo KIAA1614 | **Não dispara** pela regra (colocalizar exige PP.H4 ≥ 0,8 nas duas abordagens), mas fica no limite em oligodendrócitos: PP.H4 0,82 no ABF, 0,70 com p12 = 5e-6 e nenhum conjunto credível no coloc.susie. Os z de STX6 e KIAA1614 nessa célula têm correlação de 0,85 na janela (0,24 em neurônios excitatórios, −0,01 em astrócitos) | Controle | — |

## 2. Dados e métodos

- GWAS de sCJD GCST90001389 (GRCh37), MD5 conferido; janela chr1:180,90–181,10 Mb; líder b37 180.961.245.
- eQTL: Bryois et al. 2022 (Zenodo 6104982, CC-BY-4.0), arquivos `<tipo>.1.gz` dos 8 tipos e `snp_pos.txt.gz`
  (posição hg19 e alelo testado), MD5 conferidos contra o registro. Extração e SHA-256 dos arquivos derivados em
  `dados/proveniencia_bryois.tsv` (`scripts/extrai_bryois.py`). 353 variantes por gene na janela, 295 casadas com o
  GWAS pelos dois alelos.
- Erro padrão derivado de p e beta (`se = |beta| / |z|`). V1 (`v1_resultado.tsv`): em três conjuntos cerebrais do
  eQTL Catalogue que publicam o se, o derivado erra em mediana 0,13–0,38% e no máximo 2,4%; o critério do plano era
  5% e 20%. Os p do Bryois têm a mesma precisão (6 algarismos) dos usados em V1.
- coloc ABF e coloc.susie de `pipeline/lib` (`scripts/coloc_tipos_celulares.py`), priors padrão e p12 = 5e-6;
  LD do painel de 503 europeus do 1000G. No coloc.susie entram as 295 variantes, orientadas pelo ALT do painel
  (até 23/12/2026 o script descartava as 107 em que o ALT do Bryois é o REF do painel; achado da conferência cega
  08, ver `CORRECOES.md`). Tabela completa em `resultado_n192.tsv`.
- Poder (`scripts/q4_poder.py`, `q4_poder.tsv`): mesmo desenho da análise C de `../onda2_stx6/nota/`; 200 réplicas
  por tipo e por λ, semente fixa.
- Testes múltiplos: o sentido do efeito no líder recebeu Benjamini-Hochberg sobre os 7 tipos testados.
  Oligodendrócitos: p ≈ 1,6e-26. Neurônios excitatórios (+2,96; q = 0,011) e inibitórios (+2,44; q = 0,034) também
  passam em q < 0,05, no mesmo sentido, mas sem colocalização.

## 3. Tabela

| Tipo celular | PP.H3 | PP.H4 ABF | PP.H4 ABF (p12 5e-6) | PP.H4 coloc.susie | z no líder (alelo de risco) | Classe | Poder com λ observado | Poder com z = 6 |
|---|---|---|---|---|---|---|---|---|
| Oligodendrócitos | 0,022 | **0,978** | 0,956 | **0,957** | **+10,66** | colocaliza | — | — |
| Neurônios excitatórios | 0,058 | 0,589 | 0,418 | sem CS | +2,96 | indeterminado | 0,120 | 0,92 |
| Neurônios inibitórios | 0,024 | 0,314 | 0,186 | sem CS | +2,44 | indeterminado | 0,020 | 0,91 |
| Astrócitos | 0,024 | 0,203 | 0,113 | sem CS | +2,14 | indeterminado | 0,015 | 0,94 |
| OPCs/COPs | 0,024 | 0,151 | 0,082 | sem CS | +1,89 | indeterminado | 0,010 | 0,92 |
| Células endoteliais | 0,024 | 0,113 | 0,060 | sem CS | −1,61 | indeterminado | 0,010 | 0,91 |
| Micróglia | 0,028 | 0,041 | 0,021 | sem CS | +0,31 | indeterminado | 0,000 | 0,92 |
| Pericitos | — | — | — | — | — | não testado | — | — |

## 4. Interpretação

1. O resultado reproduz, com dados e código independentes, a atribuição de Küçükali et al. 2025: o sinal de risco
   de sCJD em 1q25 colocaliza com o eQTL de STX6 em oligodendrócitos, e o alelo de risco aumenta a expressão.
2. A especificidade é mais fraca do que "só oligodendrócitos". Pela regra fixada, os negativos são indeterminados.
   O que os dados sustentam é: nenhum outro tipo tem, nessa variante, um eQTL de STX6 com z comparável ao de
   oligodendrócitos (na escala de z; tamanhos de efeito entre tipos não são comparáveis). Neurônios têm sinais fracos no mesmo sentido.
3. O controle KIAA1614 mostra que, em oligodendrócitos, o mesmo padrão regulatório aparece nos dois genes vizinhos,
   bem mais forte em STX6. A colocalização sozinha não separa os dois genes nessa célula. No cérebro em bloco,
   KIAA1614 era H3 (outra variante).
4. Com o resultado de `../onda2_stx6/`, o quadro fica: o alelo de risco aumenta STX6 em oligodendrócitos e o
   diminui em monócitos com LPS (este último de um estudo só, exploratório). Sangar et al. 2024 (eLife) impedem
   ler qualquer um dos sentidos como protetor ou nocivo.

## 5. Limitações

- O n por tipo celular não está nos arquivos do Zenodo; usei 192 doadores para todos. O coloc.susie e as classes
  não mudam com n = 100 (`resultado_n100.tsv`), e a simulação de poder trabalha na escala de z.
- LD de painel de referência, não da amostra (ROSMAP + Columbia, ancestralidade majoritariamente europeia).
- A grade de λ em Q4 é pós-plano: o plano não fixou o efeito simulado.
- As mesmas ressalvas do GWAS de `CORRECOES.md` valem aqui.
- A replicação no SingleBrain (Zenodo 14908182, 2ª rodada do plano) não foi feita.

## 6. Pendências

- Replicar no SingleBrain, que publica o erro padrão.
- Conferência cega independente feita (`verificacao/08-stx6-tipos-celulares/`, 23/12/2026): reproduziu os números
  e achou o erro de alelos no coloc.susie, já corrigido.
