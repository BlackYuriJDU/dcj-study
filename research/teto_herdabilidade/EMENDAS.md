# Emendas ao plano

O [`PLANO.md`](PLANO.md) foi congelado (sha256 em `CONGELAMENTO.md`) e commitado antes de qualquer
cálculo em escala de responsabilidade. Toda mudança posterior fica aqui, datada, com o que já tinha
sido visto na hora — o plano não é editado.

## 1 — 28/12/2026: a regra de "divergência acima de 10% é erro" foi resolvida por um terceiro teste

**O que a regra dizia.** Refutação 2 do plano: *"o modelo de limiar com o h² de E2 tem de reproduzir
AUC e RR do 1% de `teto_prevencao` [...]. Divergência acima de 10% no RR é erro de um dos dois e vai
para `CORRECOES.md`"*.

**O que aconteceu.** A AUC bateu (0,641 contra 0,632 publicada, dentro do ±0,01 do desfecho E3), mas o
risco relativo do 1% divergiu muito: 3,35 pelo modelo de limiar com R² = 0,0173 contra 2,07 do modelo
publicado — 62%.

**O que eu já tinha visto quando decidi investigar.** Os dois números acima, a AUC, as três rotas de
R² (0,0173 pela conversão, 0,0057 casando o RR, 0,0151 casando a AUC) e a curva E1 inteira.

**O terceiro teste.** A regra supunha que um dos dois estava errado. Antes de registrar erro, rodei
duas conferências que a distinguem de uma diferença estrutural:

1. **Ida e volta da conversão** (`validacoes.ida_e_volta_conversao`): partindo do próprio modelo de
   limiar com R² conhecida, gerando os RR por genótipo e recuperando a R², o erro é de 0,02% a 1,8%.
   A conversão não está errada.
2. **Convergência discreto→contínuo** (`validacoes.convergencia_discreto_para_continuo`): um escore
   aditivo de 3 a 1.000 loci com a mesma R² converge para a curva contínua (em R² = 0,0173:
   3,76 com 3 loci, 3,41 com 300, 3,38 com 1.000, contra 3,35 do contínuo). Discretização, sozinha,
   não derruba o RR para 2,07 — se fosse só isso, o valor ficaria acima, não abaixo.

**Conclusão: nenhum dos dois está errado, e nada vai para `CORRECOES.md`.** A diferença é da **forma
do escore**, não da variância. O escore dos loci conhecidos tem risco relativo **máximo** de 2,34, e
nenhum estrato pode passar do máximo. Isso porque 91,5% da R² vem do códon 129, que tem três
categorias em U (MM 2,62, MV 1, VV 3,10): sozinho ele chega a 1,58 no 1%, e um escore normal de mesma
R² (0,0159) chegaria a 3,20. O modelo de limiar contínuo é portanto um **teto**, como o plano já o
chamava, e não uma previsão do que um escore de poucos loci entrega.

**O que isso muda no relatório.** O Resultado 1 passa a declarar que a lacuna 2,07 → 3,35 é de forma
de escore, e o Resultado 2 passa a dizer explicitamente que a curva é um limite superior que escores
com poucos loci de efeito limitado não alcançam.

## 2 — 28/12/2026: a aproximação fechada de cauda entrou como quarta rota

**O que mudou.** O plano previa três rotas (fórmula, Monte Carlo, reprodução cruzada). Durante a
depuração de um erro meu de conta à mão, derivei a aproximação
RR(q) ≈ [1 − Φ(Φ⁻¹(1−q) − c·√R²)]/q com c = T/(1−R²), e ela ficou no relatório como quarta rota
independente no regime de R² pequeno.

**O que eu já tinha visto.** A curva E1 inteira e o Monte Carlo.

**Por quê.** Ela não usa integração numérica nenhuma, então pega erro de grade. Em R² grande ela
quebra (69,6 contra 40,4 em R² = 0,30), e o relatório diz isso: entra como conferência de regime
pequeno, não como confirmação geral.

## 3 — 28/12/2026: entrou o teste de compatibilidade com a descoberta (Resultado 4)

**O que mudou.** O plano não previa nenhum teste que confrontasse a curva com o número de loci que o
GWAS realmente achou. Depois de ver E1, E2 e E3, acrescentei o Resultado 4: repartir R² em n
variantes causais comuns de efeito igual e calcular quantos loci um GWAS de 4.110 casos e 13.569
controles acharia.

**O que eu já tinha visto quando decidi acrescentar.** A curva inteira, a inversão (R² 0,263), a
regra de decisão já disparada e as sensibilidades.

**Por quê.** É a objeção mais forte contra ler a curva como relevante: se a variação comum
explicasse tanto, o GWAS teria achado mais loci. Deixar essa objeção sem resposta no relatório seria
pior do que respondê-la com rótulo exploratório.

**Como está rotulado.** Exploratório, declarado fora do plano, com as ressalvas no próprio texto
(efeitos iguais, sem LD, piso do alfa). Nenhuma conclusão do relatório depende dele: ele qualifica a
leitura do cenário R² = 0,30 e exclui R² perto de 0,9.
