# Pacote 11 — simulação de métodos: colocalização com verdade conhecida (conferência cega)

Cole cada prompt em ordem, numa conversa nova, com o arquivo de entrada anexado. Não há código nem respostas aqui:
refaça os números pela sua própria rota. Tudo é simulação de métodos, com dados 100% sintéticos; nenhuma pergunta é sobre doença ou gene.

**Entrada (única):** `ld_1000g_eur_stx6.tsv.gz` (sha256 `d4352af2440841dc53f7d25111f2656ef9b4774d3a3d3430083342d370b46bec`).
Linhas que começam com `#` são comentário. Cada linha é uma variante; a coluna `dosagens` tem um dígito (0, 1 ou 2) por pessoa, 503 pessoas; a dosagem conta o alelo `alt`.

**Gerador, comum a todos os prompts.**

- R = correlação de Pearson das dosagens entre as 388 variantes. f = frequência do alelo ALT.
- Traço 1, caso-controle: n = 17.679, com 4.110 casos e 13.569 controles, φ = 4.110/17.679. Erro-padrão da variante: 1/√(2f(1−f)·n·φ(1−φ)).
- Traço 2, quantitativo, desvio-padrão 1, n₂ dado em cada pergunta. Erro-padrão: 1/√(2f(1−f)·n₂).
- Para cada traço, z ~ N(λ·R[·,c], R), com c a variante causal e λ o z esperado nela. Os dois traços são independentes. β = z × erro-padrão.
- H4: a mesma causal nos dois traços. H3: duas causais distintas. H0: λ = 0 nos dois.
- Quando λ é fixo, sorteie as causais só entre variantes com MAF ≥ 0,05. Em H3, sorteie a primeira entre as que têm alguma parceira na faixa de r² pedida e a segunda entre as parceiras dela.
- A análise usa sempre as 388 variantes.

## Prompt 1 — coloc.abf

Implemente (ou use o pacote R `coloc`) a colocalização por fatores de Bayes aproximados, com os padrões: p1 = p2 = 10⁻⁴, p12 = 10⁻⁵, desvio-padrão do efeito 0,2 no traço caso-controle e 0,15 no quantitativo.
Com n₂ = 2.156 e pelo menos 2.000 repetições por célula, dê P(PP.H4 > 0,8) e P(PP.H4 > 0,9), com IC 95%, para (λ₁, λ₂) = (4, 4), (6, 6) e (8, 8):

(a) em H3, com r² entre as causais em cinco faixas: [0; 0,01), [0,15; 0,25), [0,45; 0,55), [0,75; 0,85) e [0,93; 0,97);
(b) em H4;
(c) repita (a) e (b) com p12 = 10⁻⁶.

## Prompt 2 — SuSiE-RSS e coloc.susie

Com os mesmos dados simulados para coloc.abf e coloc.susie, rode SuSiE-RSS (L = 10, cobertura 95%, pureza mínima 0,5, variância residual fixa em 1, o mesmo R que gerou os dados, n de cada traço)
e coloc.susie (p1 = p2 = 10⁻⁴, p12 = 5×10⁻⁶). Vale o maior PP.H4 entre os pares de conjuntos credíveis; se algum traço não tem conjunto, conta como "não colocaliza".
Pelo menos 300 repetições por célula, com (λ₁, λ₂, n₂) = (6, 6, 2.156) e (8, 8, 2.156), em H4 e em H3 com r² nas faixas [0,45; 0,55), [0,75; 0,85) e [0,93; 0,97).

(a) P(PP.H4 > 0,8) e P(PP.H4 > 0,9) dos dois métodos, com o mesmo p12 = 5×10⁻⁶.
(b) Fração das regiões com conjunto credível nos dois traços.
(c) Os dois métodos diferem? Use a comparação pareada.

## Prompt 3 — calibração

Agora sorteie os efeitos do próprio prior: β na causal ~ N(0; 0,04) no traço 1 e N(0; 0,0225) no traço 2, causais uniformes nas 388 variantes, n₂ = 4.000.
Gere H0, H1 (só traço 1), H2 (só traço 2), H3 (duas causais distintas quaisquer) e H4 e pese cada hipótese pela probabilidade a priori que p1, p2 e p12 implicam para 388 variantes.

(a) Com p12 = 10⁻⁵ no cálculo e na mistura, compare o PP.H4 médio com a fração realmente H4 em 10 faixas de PP.H4. Está calibrado? Deveria estar?
(b) E se o p12 verdadeiro da mistura for 10⁻⁶ e o cálculo usar 10⁻⁵?

## Prompt 4 — erros plantados

Implemente cinco versões erradas do cálculo:
(a) termo de H4 multiplicado por p1·p2·p12 em vez de p12;
(b) fator de Bayes com √r no lugar de √(1−r), r = W/(W+V);
(c) variância do prior de efeito W = 0,0016 nos dois traços;
(d) coloc.susie com p12 = 10⁻⁵ em vez de 5×10⁻⁶;
(e) 36,3% das variantes do traço 2 chegam com REF e ALT trocados em relação ao painel e são descartadas, em vez de terem o sinal invertido.

1. Em H4 com λ = (8, 8) e em H3 com r² [0,75; 0,85) e λ = (8, 8), n₂ = 4.000, dê a mudança de PP.H4 que cada erro causa (mediana e fração das repetições com |Δ| > 0,01). Em (a), (b), (c) e (e), use coloc.abf; em (d), pode usar um só efeito por traço, sem SuSiE.
2. Sem comparar com a versão certa, só com a verdade da simulação, que verificações pegariam cada erro? Quantas regiões simuladas cada uma precisa? Qual o menor conjunto de verificações que pega os cinco?

## Prompt 5 — crítica

Aja como revisor cético de genética estatística. Que suposição do gerador, se errada, mais mudaria as respostas dos prompts 1 a 3? O que esta simulação não permite dizer sobre uma colocalização real com PP.H4 = 0,98?
