# Plano F: replicação externa em Kim-Hellmuth et al. (2017), fixado antes de ler os dados

**Data:** 14/12/2026. **Por quê:** o §5 da NOTA diz que o teste de maior valor é replicar a colocalização do
Fairfax LPS 2 h num estudo independente de monócitos com LPS. **Estado dos dados quando este plano foi escrito:**
os arquivos nominais do E-MTAB-5631 estavam sendo baixados e ainda não tinham sido lidos para STX6; nenhuma linha
da sonda tinha sido vista. Este plano vai para o git antes da extração (o commit é a prova de ordem possível aqui;
como nas outras análises, não há como provar cegueira).

## Dados

- Kim-Hellmuth et al. 2017, Nat Commun 8:266 (doi:10.1038/s41467-017-00366-1). 134 homens alemães, monócitos CD14+,
  Illumina HT-12 v4, genótipos imputados no 1000G fase 1 v3, FastQTL nominal. ArrayExpress E-MTAB-5631:
  `nominal_ctrl`, `nominal_lps90`, `nominal_lps6h` (sonda ILMN_2157951, a mesma do Fairfax).
- Formato FastQTL nominal: sonda, rsid, distância, p, inclinação (efeito por cópia do ALT do VCF de genótipos).
  EP = |inclinação / z|, com z = Φ⁻¹(1 − p/2) e o sinal da inclinação.
- Alelos e posição: pelo rsid no painel de 503 europeus do 1000G fase 3 (`pipeline/data/ld_1000g_eur_stx6.tsv.gz`);
  REF/ALT do 1000G fase 1 e fase 3 seguem a referência GRCh37. Variantes sem rsid no painel ficam fora.
- Mesmo GWAS (GCST90001389), mesma janela, mesma harmonização pelos dois alelos (`comum.carregar`).

## Checagens de orientação (antes de interpretar)

1. Os z do KH controle e do Fairfax repouso, nas variantes comuns aos dois, devem ter correlação positiva; idem
   KH LPS 90 min × Fairfax LPS 2 h. Correlação negativa = alelos trocados: parar e investigar.
2. O líder do eQTL de repouso do Fairfax (180.994.590) deve ter o mesmo sinal no KH controle.

## Perguntas e regras (fixadas agora)

- **F1 (primária).** O sinal de sCJD colocaliza com o eQTL de STX6 no KH LPS 90 min? coloc.susie (L = 10,
  cobertura 0,95, pureza 0,5, p1 = p2 = 10⁻⁴, p12 = 5×10⁻⁶), como no §5b. **Replica** se PP.H4 ≥ 0,8.
  **Contradiz** se PP.H3 ≥ 0,8 com o conjunto do eQTL sem o líder do GWAS. **Sem resposta** se o eQTL não tiver
  conjunto credível ou nenhum dos dois limites for atingido. O ABF (p12 = 5×10⁻⁶) é secundário.
- **F2.** Sentido: z do eQTL no líder do GWAS, orientado para o alelo de risco (G). Previsão: negativo.
- **F3.** Mesma pergunta para KH controle (previsão: sem colocalização) e KH LPS 6 h (sem previsão).
- **F4.** Interação LPS 90 min − controle no líder do GWAS, mesma regra de D (|z_int| ≥ 3 com ρ = 0). Pelo
  desenho pareado, ρ > 0 é o esperado e ρ = 0 é conservador se isso valer.
- **Poder (antes dos dados):** `f_poder_kh.py` simula S1 com o LD e o CS do GWAS do Fairfax LPS 2 h, n = 134 e
  λ = z do Fairfax no líder × √(134/256). Se o poder for < 0,5, um "sem resposta" no F1 não conta contra a
  colocalização do Fairfax; só um H3 ≥ 0,8 conta.

## Leitura combinada

O Fairfax LPS 2 h fica "replicado em um estudo independente" só se F1 der ≥ 0,8 e F2 der negativo. Qualquer outro
resultado vai para a nota como está, sem nova especificação. Variações de parâmetros depois de ver o F1 são
pós-plano e marcadas assim.

## Execução e desvios (acrescentado em 14/12/2026, depois de rodar; o plano acima não foi alterado)

1. **Mapeamento rsid → alelos.** O painel do 1000G no repositório não guarda rsid. Os rsids do KH foram levados a
   (posição, REF, ALT) pelos caches do eQTL Catalogue já versionados (`f_kh_converte.py`). A primeira execução, com
   a regra literal do plano, casou 0 variantes; a troca foi feita antes de qualquer resultado. 267 variantes entram.
2. **Checagem de orientação falhou, como o plano previa que poderia.** Com "efeito por ALT", a correlação com o
   Fairfax foi 0,07 (controle) e −0,30 (LPS 90 min). A investigação (`f_kh_diag_alelos.py`) usou um critério que
   não depende do Fairfax nem do GWAS: o λ de discordância entre z e o LD do painel. Com a inclinação lida como
   efeito por cópia do alelo **menor** do painel EUR, o λ cai de 0,31/0,52/0,88 para 0,03/0,04/0,24; inverter só as
   68 variantes com frequência entre 0,4 e 0,6 (o líder tem 0,569) piora o λ (0,26/0,16/0,85), e o z do líder bate
   com o previsto pelas variantes fora dessa faixa (1,61 × 1,66; 2,64 × 2,06; 2,97 × 2,92). A codificação MENOR foi
   adotada; com ela a correlação com o Fairfax fica 0,61/0,81/0,77. A escolha usa os dados do KH, então o risco de
   ter escolhido a codificação que favorece a replicação existe; o λ não olha o sentido do efeito no líder.
3. **SuSiE no LPS 6 h** recusa o ajuste (variância do prior grande demais: z e LD discordam; λ 0,24). Pelo plano,
   isso é "sem resposta".
4. **Arquivo corrompido.** O `nominal_lps90.txt.gz` deu erro de CRC no gzip; o bloco da sonda veio íntegro (ver
   `f_kh_obter.sh`).
5. **Sinal global da codificação (acrescentado após a revisão adversária).** O λ escolhe entre codificações que
   diferem por variante, mas não fixa o sinal global (inverter todos os z não muda o λ). O sinal "por alelo menor"
   vem da convenção do PLINK/FastQTL, que o artigo não declara; dois apoios externos: correlação com Quach
   (QTD000409, controle) 0,57 em 267 variantes (BLUEPRINT 0,14) e, invertendo só o bloco do líder (21 variantes,
   |r| ≥ 0,99), o λ piora (0,03 → 0,11; 0,04 → 0,29; 0,24 → 0,59). O sentido do KH depende dessa inferência e o
   manuscrito diz isso.
