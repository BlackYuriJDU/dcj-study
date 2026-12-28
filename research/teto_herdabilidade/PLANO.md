# Plano: o teto de tudo o que SNPs comuns podem prever na sCJD

Escrito em 28/12/2026, antes de qualquer cálculo com os χ² do GWAS inteiro. O registro é o commit deste arquivo. Mudanças posteriores vão para `EMENDAS.md`; este arquivo não é editado.

## Pergunta

`../teto_prevencao/` conclui que genótipo não basta para escolher quem proteger, mas só com os três loci conhecidos, e declara a lacuna: "estes loci **não limitam** o efeito de SNPs comuns ainda não descobertos". A herdabilidade por SNP dá esse limite sem precisar descobrir os loci. **Se um dia todos os efeitos de SNPs comuns fossem conhecidos sem erro, um ensaio de prevenção recrutado por genótipo seria viável?**

## O que já foi publicado (busca de 28/12/2026: PubMed, OpenAlex, Europe PMC, web)

- Jones 2020 (PMID 32949544): h²SNP 0,26 (DP 0,014; modelo LDAK, SumHer) e 0,24 (DP 0,023; GCTA), "semelhante às doenças neurodegenerativas comuns". Nos trechos lidos do texto principal, a escala (observada ou de suscetibilidade) e a prevalência não são ditas; o apêndice não foi lido.
- Hummerich 2024 (PMC11280162): h²SNP 0,18 a 0,26 no mesmo GWAS, "usando métodos diferentes", também sem escala no trecho lido.
- Não achamos a conversão desse número em capacidade de previsão nem em tamanho de ensaio. A herdabilidade em si é **reprodução**; a escala e o teto são **extensão**.

## O que eu já sabia ao escrever isto

Os valores acima; λGC 1,0587 e os três loci (relatórios deste repositório); e uma conta de guardanapo feita com esses números: h² observada perto de 0,18, RR médio de 8 a 12 no 1% do topo e ensaio de 300 a 400 mil pessoas. Ou seja, **eu espero o resultado "inviável"**. Não calculei χ² médio, LDSC nem SumHer.

## Dados

- GCST90001389 (MD5 no `pipeline/`), 4.110 casos e 13.569 controles; P = 0,2325.
- LD scores 1000G EUR, HapMap3 (Zenodo 18749273, MD5 4fcda12455e3fb76ee20f0a04642889c), com o `w_hm3.snplist`.
- LD scores Pan-UKBB EUR (Zenodo 24426843, MD5 33b7c35e399875d39d6722cb45d6f37b): segundo painel.
- Taggings LDAK-Thin GBR HapMap (genetics.ghpc.au.dk/doug/TaggingFiles).
- Código de comparação: `ldsc` 2.0.1 do PyPI.

## Estimadores

| | LD | Intercepto | Papel |
|---|---|---|---|
| E1 | 1000G EUR | livre | **primário** |
| E2 | 1000G EUR | fixo em 1 | sensibilidade: atribui toda a inflação à genética |
| E3 | Pan-UKBB EUR | livre | outro painel |
| E4 | LDAK-Thin | fixo em 1 | outro modelo de herdabilidade; o mais próximo do publicado |

Filtros: SNPs do HapMap3, casados por posição e alelos, MAF ≥ 0,01, χ² ≤ 80, 200 blocos de jackknife, dois passos com corte 30 (padrão do LDSC). Cada estimador roda no genoma todo e sem a janela do PRNP (chr20, códon 129 ± 1 Mb, GRCh37).

## Da herdabilidade ao teto

1. **Escala log-risco, sem prevalência.** Num caso-controle, a não centralidade de cada SNP é N·P(1−P)·2pq·β². Somando, a variância do escore genético perfeito na população (em log do risco) é σ² = h²obs / [P(1−P)]. Não depende do risco de vida.
2. **Escala de suscetibilidade** (Lee 2011), com K = 1/7.000 (faixa 1/5.000 a 1/10.000), como sensibilidade.
3. O teto combina o genótipo do códon 129 (modelo de `../onda2_prnp/`, inclui a vantagem do heterozigoto, que é não aditiva e fica fora de h²SNP) com um escore log-normal de variância σ² **sem** a janela do PRNP. RR médio do topo, AUC e ensaio calculados como em `../teto_prevencao/` (≥ 65 anos, 5 anos, HR 0,5, 65 eventos).
4. **O que se alcança na prática.** Com n* = N·P(1−P), a fração de σ² capturada por um escore treinado no GWAS é 1/(1 + Me/(n*σ²)), com Me = 60.000 (faixa 30.000 a 100.000).

## Regras de decisão (fixadas agora)

- **D1, escala.** Se 0,26 fosse na escala de suscetibilidade com K = 1/7.000, h² observada seria perto de 0,69. O publicado é declarado "escala observada" se E2 ou E4, sem conversão, estiver a até 2 erros-padrão combinados de 0,26 **e** o IC95% de E1 a E4 excluir 0,69. Caso contrário: "não esclarecido".
- **D2, teto.** Participantes necessários no 1% do topo com o escore **perfeito**:
  - "inviável mesmo com genética perfeita" só se passar de 100.000 **até** no limite superior do IC95% do estimador mais favorável dos quatro;
  - "viável em princípio" se ficar abaixo de 100.000 na estimativa central de E1;
  - qualquer outro caso: "indeterminado".
  - 100.000 é um corte meu, não um padrão. O N exato é relatado para qualquer leitor aplicar o seu.
- **D3, validade.** Se o z de h² em E1 for menor que 2, nada em D2 usa a estimativa central, só o limite superior.

## Como tento derrubar o resultado

1. Meu LDSC contra o pacote oficial, nos mesmos SNPs: diferença até 1% em h² e no erro-padrão.
2. χ² embaralhados entre SNPs: a inclinação tem de ir a zero.
3. Simulação com LD real (1000G) neste N, com arquitetura poligênica e esparsa: viés e cobertura do IC95%.
4. Simulação de casos sorteados com K = 1/7.000 pelo modelo de limiar: as conversões 1 e 2 têm de recuperar o RR verdadeiro do topo.
5. Tamanho efetivo implícito nos erros-padrão do arquivo contra 17.679: se for menor (PCs, coortes desiguais), h² está subestimada e corrijo.
6. Retirar PRNP, STX6 e GAL3ST1 e o MHC; trocar MAF e corte de χ².

## Limites já conhecidos

Só variantes comuns, europeus e efeitos aditivos (mais o códon 129). Variantes raras, interação e ambiente ficam fora: o teto é **de SNPs comuns**, não da genética. Nada aqui é recomendação clínica.
