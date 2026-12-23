# Risco de sCJD e eQTL de STX6 em 8 tipos celulares (Bryois 2022)

**Conclusão.** O sinal de STX6 em oligodendrócitos se reproduz nestes dados (PP.H4 0,978 no coloc.abf e 0,957 no coloc.susie). A exclusividade desse tipo celular não está demonstrada: os outros seis tipos testados ficam indeterminados, e o poder para detectar um efeito do tamanho observado neles é de no máximo cerca de 10%. O que os dados sustentam é um efeito bem maior em oligodendrócitos.

![STX6 por tipo celular](stx6_tipos_celulares.png)

De cima para baixo: z do GWAS e do eQTL de oligodendrócitos; efeito no líder por alelo de risco, em desvios-padrão implícitos da expressão (n = 192 suposto); poder do coloc.susie em 200 réplicas por ponto.

## 1. Harmonização
- GWAS 411 variantes, eQTL 353, painel 388. **Sobram 295** em todos os arquivos, nenhuma com alelos incompatíveis.
- O eQTL foi reorientado ao ALT do 1000 Genomes: 107 das 295 estavam trocadas. Sem essa troca, a incompatibilidade entre z e LD (s do susieR) em oligodendrócitos sobe de 0,016 para 0,865.
- Erro padrão: |z| = Φ⁻¹(1 − p/2) e EP = |beta|/|z|. O resultado coincide com a coluna 7.

## 2 a 4. STX6
O GWAS tem 1 conjunto credível de 22 variantes (pureza 0,98), que inclui o líder com PIP de só 0,057. Em oligodendrócitos há 1 conjunto de 21, com 20 em comum com o do GWAS.

| Tipo | PP.H3 (1e-5) | PP.H4 (1e-5) | PP.H3 (5e-6) | PP.H4 (5e-6) | CS eQTL | PP.H4 susie | Classe |
|---|---|---|---|---|---|---|---|
| Oligodendrócitos | 0,022 | 0,978 | 0,044 | 0,956 | 1 | 0,957 | colocaliza |
| Astrócitos | 0,024 | 0,203 | 0,027 | 0,113 | 0 | sem CS | indeterminado |
| OPCs/COPs | 0,024 | 0,151 | 0,026 | 0,082 | 0 | sem CS | indeterminado |
| Micróglia | 0,028 | 0,041 | 0,028 | 0,021 | 0 | sem CS | indeterminado |
| Neurônios excitatórios | 0,058 | 0,589 | 0,083 | 0,418 | 0 | sem CS | indeterminado |
| Neurônios inibitórios | 0,024 | 0,314 | 0,028 | 0,186 | 0 | sem CS | indeterminado |
| Endoteliais | 0,024 | 0,113 | 0,025 | 0,060 | 0 | sem CS | indeterminado |

Pericitos: STX6 não foi testado. Com n = 100, oligodendrócitos seguem com 1 conjunto e PP.H4 0,957; os demais seguem sem conjunto. Nenhum tipo chega a "não colocaliza".

## 5. z no líder (alelo de risco: G)
| Tipo | z no líder | p | q (BH) |
|---|---|---|---|
| Oligodendrócitos | 10,66 | 1,5×10^-26 | 1,0×10^-25 |
| Astrócitos | 2,14 | 0,033 | 0,057 |
| OPCs/COPs | 1,89 | 0,059 | 0,082 |
| Micróglia | 0,31 | 0,759 | 0,759 |
| Neurônios excitatórios | 2,96 | 0,003 | 0,011 |
| Neurônios inibitórios | 2,44 | 0,015 | 0,034 |
| Endoteliais | -1,61 | 0,108 | 0,126 |

Além de oligodendrócitos, neurônios excitatórios e inibitórios passam em q < 0,05, no mesmo sentido.

## 6. Controle: KIAA1614
| Tipo | PP.H3 (1e-5) | PP.H4 (1e-5) | PP.H3 (5e-6) | PP.H4 (5e-6) | CS eQTL | PP.H4 susie | Classe |
|---|---|---|---|---|---|---|---|
| Oligodendrócitos | 0,028 | 0,820 | 0,047 | 0,695 | 0 | sem CS | discordante |
| Astrócitos | 0,018 | 0,042 | 0,019 | 0,021 | 0 | sem CS | indeterminado |
| OPCs/COPs | 0,026 | 0,045 | 0,026 | 0,023 | 0 | sem CS | indeterminado |
| Neurônios excitatórios | 0,043 | 0,028 | 0,043 | 0,014 | 0 | sem CS | indeterminado |
| Neurônios inibitórios | 0,021 | 0,053 | 0,021 | 0,027 | 0 | sem CS | indeterminado |
| Endoteliais | 0,029 | 0,078 | 0,030 | 0,041 | 0 | sem CS | indeterminado |
| Pericitos | 0,030 | 0,127 | 0,032 | 0,068 | 0 | sem CS | indeterminado |

| Tipo | z no líder | p | q (BH) |
|---|---|---|---|
| Oligodendrócitos | 3,53 | 4,1×10^-4 | 0,003 |
| Astrócitos | -0,23 | 0,820 | 0,820 |
| OPCs/COPs | -0,27 | 0,785 | 0,820 |
| Neurônios excitatórios | 0,45 | 0,654 | 0,820 |
| Neurônios inibitórios | 0,72 | 0,475 | 0,820 |
| Endoteliais | -1,09 | 0,276 | 0,645 |
| Pericitos | -1,69 | 0,091 | 0,318 |

**O controle passa perto da regra em oligodendrócitos.** O PP.H4 é 0,820 com p12 = 1e-5 e 0,695 com 5e-6, sem conjunto credível no SuSiE: discordante. Simulando um eQTL verdadeiro com z = 3,53, o coloc.susie só o detecta em 25% das vezes (101 de 400), então a falha dele não absolve KIAA1614. Micróglia não foi testada para esse gene.

Correlação dos z de STX6 e KIAA1614 na janela: oligodendrócitos 0,82; OPCs/COPs 0,52; neurônios inibitórios 0,40; neurônios excitatórios 0,02; astrócitos −0,02; endoteliais −0,07.

## 7. Falta de sinal ou de poder?
| Cenário | λ | coloc.susie ≥ 0,8 (de 200) | % (IC 95%) | coloc.abf ≥ 0,8 |
|---|---|---|---|---|
| Astrócitos | 2,14 | 1 | 0,5 (0,0–2,8) | 10 |
| OPCs/COPs | 1,89 | 2 | 1,0 (0,1–3,6) | 13 |
| Micróglia | 0,31 | 0 | 0,0 (0,0–1,8) | 0 |
| Neurônios excitatórios | 2,96 | 15 | 7,5 (4,3–12,1) | 69 |
| Neurônios inibitórios | 2,44 | 9 | 4,5 (2,1–8,4) | 22 |
| Endoteliais | 1,61 | 0 | 0,0 (0,0–1,8) | 5 |
| grade | 0,00 | 0 | 0,0 (0,0–1,8) | 0 |
| grade | 3,00 | 33 | 16,5 (11,6–22,4) | 72 |
| grade | 4,00 | 76 | 38,0 (31,2–45,1) | 149 |
| grade | 5,00 | 132 | 66,0 (59,0–72,5) | 186 |
| grade | 6,00 | 189 | 94,5 (90,4–97,2) | 199 |
| grade | 7,00 | 194 | 97,0 (93,6–98,9) | 200 |
| grade | 8,00 | 200 | 100,0 (98,2–100,0) | 200 |
| grade | 10,00 | 200 | 100,0 (98,2–100,0) | 200 |

O ponto dos neurônios excitatórios destoou da grade em λ = 3 (7,5% contra 16,5%). Repetido com semente nova e 800 réplicas, deu 10,2% (IC 95% 8,2–12,6).

**É falta de poder para efeitos modestos, não para um efeito igual ao de oligodendrócitos.** Um beta igual ao de oligodendrócitos daria λ de 8,7 a 13,1 nos outros tipos, faixa em que a detecção é praticamente certa. Esse cenário pode ser descartado. Em desvios-padrão, o efeito nos outros tipos é no máximo 0,31 do de oligodendrócitos (neurônios excitatórios), com limite superior do IC 95% em 0,52, sem contar a incerteza do próprio efeito em oligodendrócitos.

## 8. Interpretação
**Pode-se afirmar**
- O risco de sCJD e a expressão de STX6 em oligodendrócitos são compatíveis com a mesma variante causal; o alelo de risco acompanha mais expressão.
- O efeito no líder é maior em oligodendrócitos que em cada um dos outros seis tipos testados.

**Não se pode afirmar**
- Que o efeito é exclusivo de oligodendrócitos, ou ausente nos demais.
- Que STX6 é o gene causal: KIAA1614 compartilha o haplótipo e não foi excluído.
- Qual é a variante causal: 22 candidatas são quase equivalentes.
- Que isto é replicação independente, se Küçükali et al. usaram o próprio Bryois. Não verifiquei; é preciso conferir no artigo.

## Problemas nos dados e no método
1. **A coluna `effect_allele_frequency` do GWAS é, na prática, a frequência do alelo menor.** O máximo é 0,496, e o alelo de efeito é o mais comum no painel em 101 de 388 variantes. Os betas concordam com o LD, então o coloc não muda, mas usar a coluna para alinhar alelos daria erro.
2. **O sentido global do eQTL não é verificável aqui.** O LD detecta trocas parciais, não uma inversão de todos os sinais. "Risco aumenta STX6" depende de o efeito ser mesmo do ALT, como diz o pacote.
3. **sdY = 1 não bate com n = 192:** o desvio-padrão implícito vai de 0,41 a 1,06. Corrigindo, KIAA1614 em oligodendrócitos cai para 0,746 e deixa de passar; STX6 não muda de classe em nenhum tipo.
4. **n errado quase não importa para a classificação:** com n de 100 ou 400, nada muda. Afetaria os efeitos em desvios-padrão e a interpretação do poder.
5. **A regra não separa ausência de falta de poder.** "Não colocaliza" exige PP.H3 ≥ 0,8, ou seja, um eQTL forte e distinto. Em 2.800 réplicas da tabela acima isso nunca ocorreu.
6. **p de eQTL provavelmente vem de teste t.** Supondo 140 graus de liberdade, KIAA1614 em oligodendrócitos sobe para 0,852; nenhuma classe muda.
7. **O poder é otimista:** simulação e ajuste usam o mesmo LD de 503 pessoas, e o |z| observado é tratado como verdadeiro.
8. O z de tipos raros carrega mais ruído de medida, o que reduz efeitos e exagera a especificidade aparente. Os doadores são compartilhados entre tipos, então os testes não são independentes.
9. A melhor variante do eQTL em oligodendrócitos (180952294) não está no GWAS e ficou de fora; há substitutas quase idênticas.

Pacotes: R 4.5.3, coloc 5.2.3, susieR 0.14.2. Sementes: 20261223 (principal) e 777 (checagem).
