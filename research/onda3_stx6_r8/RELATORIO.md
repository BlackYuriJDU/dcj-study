# STX6 em células mieloides estimuladas: o sentido se repete fora do Fairfax, a colocalização continua sem resposta

**Data:** 23/12/2026 · **Issues:** #75 e #71 · **Plano:** [PLANO.md](PLANO.md), commitado antes dos dados (Adendo 1 antes de
rodar `analise.py`) · **Rótulo:** extensão. Sem revisão humana.

## 1. Resposta curta

1. **O sentido replica (P1).** Em macrófagos de iPSC com LPS por 6 h, o alelo de risco de sCJD baixa STX6: z −3,74, efeito de
   −0,38 SD (IC 95% −0,58 a −0,18), p de Holm 1,8×10⁻⁴. É outro laboratório, outra plataforma (RNA-seq) e outras pessoas.
2. **A variante compartilhada não foi demonstrada de novo.** Em LPS 6 h não há conjunto credível, e o ABF para em PP.H4 0,77, abaixo
   da regra de 0,8. O plano já previa: com metade do efeito do Fairfax, o poder para PP.H4 ≥ 0,8 era 0,04.
3. **Com IFNγ por 24 h o sinal principal é outro.** O sentido no líder do GWAS também se repete, mas a meta dá PP.H3 1,00: o eQTL
   mais forte ali está em outra variante.
4. **O eQTL do repouso não é só do Fairfax, mas varia muito entre estudos (P2).** rs2331902 replica o sentido em monócitos com RNA-seq (z −2,68), e
   nenhum erro de LD o transforma em sombra do sinal do GWAS. Nos seis estudos de RNA-seq juntos a média é incerta (§S4): três mostram o efeito
   e o maior, OneK1K, não mostra nada.
5. **Os resultados cerebrais não mudam de classe com o release 8 de verdade (P3):** STX6 PP.H4 0,98; KIAA1614 PP.H3 1,00.

O que **não** se pode dizer: que o efeito só aparece com o estímulo (§4.1), que é o mesmo mecanismo do monócito, ou que
baixar ou subir STX6 faria bem a alguém.

## 2. Testes confirmatórios

<!-- tabela:confirmatorios -->
| Teste | z | p unicaudal | p Holm | efeito em SD (IC 95%) | coloc.susie PP.H3 / PP.H4 | ABF PP.H3 / PP.H4 | λ LD | Veredito |
|---|---|---|---|---|---|---|---|---|
| T1 | −3,74 | 9,1×10⁻⁵ | 1,8×10⁻⁴ | −0,38 (−0,58 a −0,18) | sem conjunto credível | 0,10 / 0,77 | 0,01 | **sentido replica, colocalização sem resposta** |
| T2 | −4,56 | 2,6×10⁻⁶ | 7,8×10⁻⁶ | −0,36 (−0,51 a −0,20) | 1,00 / 0,00 | 1,00 / 0,00 | 0,00 | **sentido replica por outro sinal** |
| T3 | −2,68 | 0,0037 | 0,0037 | −0,46 (−0,80 a −0,12) | sem conjunto credível | 0,04 / 0,06 | 0,00 | **sentido replica** |
<!-- fim:confirmatorios -->

T1 e T2: efeito por cópia do alelo de risco (rs11586493-G). T3: por cópia do alelo A de rs2331902. T3 não tem parte de
colocalização no plano, então o veredito cobre só o sentido do efeito.

### Doadores em comum entre Fairfax e Nassiri

Pela regra do plano, **não há sinal de sobreposição**: a correlação Fairfax × Nassiri (0,040) não fica acima dos controles negativos (0,031 e 0,044).
Então T2 e T3 contam como fixado. Mas o teste é fraco: entre duas condições do próprio Fairfax, com as mesmas pessoas, a correlação é só 0,063. Ele
excluiria uma sobreposição como a do Nassiri consigo mesmo (0,212), não uma parcial. A independência se apoia também no artigo, que chama a coorte de 2014 de
"different population". T1 não depende disso, e em T2 o MacroMap sozinho dá o mesmo sentido (z −3,54, PP.H4 0,59).

<!-- tabela:doadores -->
| Par | Papel | genes | ρ médio dos erros (IC 95%) | genes com ρ > 0 |
|---|---|---|---|---|
| Fairfax repouso × Nassiri repouso | teste | 100 | +0,040 (+0,008 a +0,073) | 59% |
| Fairfax repouso × Fairfax LPS 24 h | controle positivo (mesmos doadores) | 209 | +0,063 (+0,037 a +0,087) | 66% |
| Nassiri repouso × Nassiri LPS 24 h | controle positivo (mesmos doadores) | 114 | +0,212 (+0,174 a +0,250) | 83% |
| Fairfax repouso × BLUEPRINT repouso | controle negativo | 96 | +0,031 (−0,002 a +0,064) | 57% |
| Nassiri repouso × BLUEPRINT repouso | controle negativo | 111 | +0,044 (+0,013 a +0,075) | 65% |
<!-- fim:doadores -->

## 3. Secundárias do plano

### S1 e S2: todas as condições

<!-- tabela:painel -->
| Estudo | Condição | n | z risco (rs11586493-G) | efeito em SD | q BH | z rs2331902-A | efeito em SD | q BH | coloc.susie PP.H3 / PP.H4 | ABF PP.H3 / PP.H4 | λ LD |
|---|---|---|---|---|---|---|---|---|---|---|---|
| BLUEPRINT | repouso | 191 | −0,82 | −0,09 | — | −4,24 | −0,69 | — | 0,92 / 0,00 | 0,66 / 0,01 | 0,00 |
| CEDAR | repouso | 286 | −2,40 | −0,20 | — | −5,05 | −0,58 | — | 0,90 / 0,01 | 0,96 / 0,01 | 0,01 |
| Fairfax | IFNγ 24 h | 370 | −8,17 | −0,56 | — | −4,81 | −0,52 | — | 1,00 / 0,00; 0,57 / 0,43 | 0,60 / 0,40 | 0,01 |
| Fairfax | LPS 2 h | 256 | −5,54 | −0,46 | — | −4,24 | −0,50 | — | 0,04 / 0,96 | 0,04 / 0,96 | 0,01 |
| Fairfax | LPS 24 h | 325 | −2,92 | −0,22 | — | −1,98 | −0,23 | — | sem conjunto credível | 0,08 / 0,38 | 0,00 |
| Fairfax | repouso | 420 | −3,55 | −0,24 | — | −6,55 | −0,65 | — | 1,00 / 0,00 | 1,00 / 0,00 | 0,01 |
| Kim-Hellmuth | LPS 6 h | 96 | −3,06 | −0,41 | — | −3,58 | −0,74 | — | sem conjunto credível | 0,18 / 0,27 | 0,00 |
| Kim-Hellmuth | LPS 90 min | 96 | −2,54 | −0,34 | — | −1,08 | −0,24 | — | sem conjunto credível | 0,04 / 0,20 | 0,00 |
| Kim-Hellmuth | repouso | 96 | −1,78 | −0,25 | — | −1,15 | −0,25 | — | sem conjunto credível | 0,03 / 0,07 | 0,00 |
| MacroMap | CIL 24 h | 175 | −3,67 | −0,40 | 0,001 | −3,15 | −0,48 | 0,011 | sem conjunto credível | 0,07 / 0,79 | 0,01 |
| MacroMap | CIL 6 h | 177 | −3,25 | −0,35 | 0,004 | −1,81 | −0,28 | 0,15 | sem conjunto credível | 0,04 / 0,57 | 0,01 |
| MacroMap | IFNβ 24 h | 195 | −1,84 | −0,19 | 0,094 | −1,52 | −0,24 | 0,18 | sem conjunto credível | 0,02 / 0,08 | 0,00 |
| MacroMap | IFNβ 6 h | 187 | −4,51 | −0,46 | 0,0×10⁻⁰ | −0,64 | −0,10 | 0,56 | 0,05 / 0,93 | 0,05 / 0,94 | 0,01 |
| MacroMap | IFNγ 24 h | 195 | −3,54 | −0,36 | 0,002 | −2,77 | −0,44 | 0,021 | sem conjunto credível | 0,24 / 0,59 | 0,00 |
| MacroMap | IFNγ 6 h | 192 | −4,78 | −0,49 | 0,0×10⁻⁰ | −1,63 | −0,27 | 0,17 | sem conjunto credível | 0,09 / 0,91 | 0,01 |
| MacroMap | IL4 24 h | 194 | −0,76 | −0,08 | 0,51 | −2,87 | −0,46 | 0,019 | sem conjunto credível | 0,03 / 0,03 | 0,01 |
| MacroMap | IL4 6 h | 199 | −2,63 | −0,27 | 0,019 | −2,65 | −0,40 | 0,025 | sem conjunto credível | 0,04 / 0,24 | 0,01 |
| MacroMap | LPS 24 h | 191 | −2,01 | −0,21 | 0,08 | −3,32 | −0,50 | 0,011 | sem conjunto credível | 0,07 / 0,08 | 0,00 |
| MacroMap | LPS 6 h | 188 | −3,74 | −0,38 | 0,001 | −3,21 | −0,52 | 0,011 | sem conjunto credível | 0,10 / 0,77 | 0,01 |
| MacroMap | LPS+IL10 24 h | 187 | −2,72 | −0,29 | 0,016 | −1,67 | −0,28 | 0,17 | 0,82 / 0,04 | 0,83 / 0,05 | 0,01 |
| MacroMap | LPS+IL10 6 h | 195 | −3,24 | −0,32 | 0,004 | −2,06 | −0,32 | 0,097 | sem conjunto credível | 0,21 / 0,45 | 0,01 |
| MacroMap | MBP 24 h | 174 | −1,95 | −0,21 | 0,081 | −1,25 | −0,21 | 0,26 | sem conjunto credível | 0,02 / 0,08 | 0,00 |
| MacroMap | MBP 6 h | 181 | −1,96 | −0,21 | 0,081 | −0,35 | −0,06 | 0,76 | sem conjunto credível | 0,03 / 0,09 | 0,00 |
| MacroMap | Pam3CSK4 24 h | 199 | −1,93 | −0,20 | 0,081 | −2,52 | −0,38 | 0,032 | sem conjunto credível | 0,05 / 0,08 | 0,00 |
| MacroMap | Pam3CSK4 6 h | 193 | −2,31 | −0,24 | 0,044 | −1,27 | −0,20 | 0,26 | sem conjunto credível | 0,06 / 0,16 | 0,00 |
| MacroMap | R848 24 h | 195 | −0,07 | −0,01 | 0,95 | −2,86 | −0,45 | 0,019 | sem conjunto credível | 0,04 / 0,02 | 0,00 |
| MacroMap | R848 6 h | 192 | −3,32 | −0,34 | 0,003 | −3,90 | −0,60 | 0,003 | sem conjunto credível | 0,08 / 0,60 | 0,00 |
| MacroMap | poli I:C 24 h | 193 | −3,87 | −0,39 | 0,001 | −1,17 | −0,18 | 0,29 | sem conjunto credível | 0,06 / 0,87 | 0,01 |
| MacroMap | poli I:C 6 h | 173 | −2,15 | −0,23 | 0,06 | −1,48 | −0,25 | 0,19 | sem conjunto credível | 0,05 / 0,12 | 0,01 |
| MacroMap | precursor dia 0 | 187 | −0,12 | −0,01 | 0,94 | +0,22 | +0,04 | 0,82 | sem conjunto credível | 0,03 / 0,02 | 0,00 |
| MacroMap | precursor dia 2 | 197 | −1,32 | −0,14 | 0,24 | −1,59 | −0,25 | 0,17 | sem conjunto credível | 0,02 / 0,04 | 0,01 |
| MacroMap | repouso 24 h | 193 | −0,68 | −0,07 | 0,53 | −1,83 | −0,29 | 0,15 | sem conjunto credível | 0,02 / 0,02 | 0,00 |
| MacroMap | repouso 6 h | 187 | −1,17 | −0,12 | 0,3 | −0,66 | −0,11 | 0,56 | sem conjunto credível | 0,02 / 0,03 | 0,01 |
| Nassiri | IFNγ 24 h | 139 | −2,88 | −0,35 | 0,011 | −1,65 | −0,31 | 0,17 | 0,99 / 0,00 | 0,99 / 0,00 | 0,01 |
| Nassiri | LPS 24 h | 176 | −0,97 | −0,10 | 0,39 | −1,63 | −0,28 | 0,17 | sem conjunto credível | 0,04 / 0,02 | 0,01 |
| Nassiri | repouso | 177 | −1,78 | −0,18 | 0,1 | −2,68 | −0,46 | 0,025 | sem conjunto credível | 0,04 / 0,06 | 0,00 |
| OneK1K | repouso (CD14) | 560 | −0,14 | −0,01 | — | +0,21 | +0,02 | — | sem conjunto credível | 0,03 / 0,02 | 0,01 |
| Perez | repouso | 165 | +0,24 | +0,03 | — | −1,31 | −0,24 | — | sem conjunto credível | 0,03 / 0,03 | 0,01 |
| Perez-Alcantara | micróglia IFNγ | 211 | −1,06 | −0,11 | — | +1,36 | +0,20 | — | 0,25 / 0,01 | 0,40 / 0,01 | 0,00 |
| Perez-Alcantara | micróglia LPS | 207 | −2,14 | −0,22 | — | −0,67 | −0,09 | — | sem conjunto credível | 0,03 / 0,09 | 0,01 |
| Perez-Alcantara | micróglia LPS, em proliferação | 131 | −0,42 | −0,05 | — | +1,57 | +0,28 | — | sem conjunto credível | 0,02 / 0,02 | 0,01 |
| Perez-Alcantara | micróglia sem estímulo | 208 | −0,05 | −0,01 | — | +2,15 | +0,29 | — | sem conjunto credível | 0,04 / 0,01 | 0,00 |
| Perez-Alcantara | micróglia sem estímulo, em proliferação | 149 | +1,32 | +0,17 | — | +0,05 | +0,01 | — | sem conjunto credível | 0,03 / 0,04 | 0,01 |
| Quach | repouso | 200 | −2,78 | −0,29 | — | −3,02 | −0,75 | — | 0,36 / 0,03 | 0,28 / 0,23 | 0,19 |
| Schmiedel | repouso | 91 | +1,71 | +0,28 | — | +0,90 | +0,26 | — | sem conjunto credível | 0,04 / 0,07 | 0,01 |
<!-- fim:painel -->

- No líder do GWAS, 13 das 27 condições de MacroMap e Nassiri passam em BH (q < 0,05), **todas** no sentido de baixar STX6. Não são 13
  confirmações: as condições do MacroMap usam as mesmas linhagens.
- **IFNβ 6 h (MacroMap)** é a única com o critério completo de colocalização: conjunto credível com o líder do GWAS e coloc.susie
  PP.H4 0,93. É uma entre 27 e não era teste confirmatório: **hipótese** para um dado novo.
- S1: no Nassiri com LPS por 24 h quase não há efeito (z −0,97), como no Fairfax (z −2,92 no r8, 0,22 SD). O poder era 0,37.

### S3: o eQTL do repouso pode ser sombra do sinal do GWAS?

<!-- tabela:limite -->
| Arquivos | Comparação | z do alvo | pior variante do conjunto (b37) | z dela | z condicional mínimo, para qualquer LD | ≥ 4? |
|---|---|---|---|---|---|---|
| r7 | repouso: rs2331902 contra o CS do GWAS | −7,15 | 180957962 | 3,79 | 6,06 | sim |
| r7 | LPS 2 h: líder do GWAS contra o CS do repouso | +5,58 | 181011922 | 4,14 | 3,75 | não |
| r8 | repouso: rs2331902 contra o CS do GWAS | −6,55 | 180943529 | 3,59 | 5,47 | sim |
| r8 | LPS 2 h: líder do GWAS contra o CS do repouso | +5,54 | 181011922 | 4,35 | 3,43 | não |
<!-- fim:limite -->

Não no repouso: qualquer que seja o LD verdadeiro, sobra z ≥ 5,47 (r8). No LPS 2 h o limite não chega a 4, então esta conta não decide.

### S4: sonda do microarray ou eQTL real?

<!-- tabela:plataforma -->
| Grupo | Estudos | n | efeito de rs2331902-A em SD (IC 95%) | z |
|---|---|---|---|---|
| microarray sem Fairfax (mesma sonda) | CEDAR+Kim-Hellmuth | 382 | −0,51 (−0,71 a −0,31) | −5,00 |
| RNA-seq | Nassiri+BLUEPRINT+Quach+Schmiedel+OneK1K+Perez | 1384 | −0,27 (−0,40 a −0,13) | −3,86 |
| microarray com Fairfax | Fairfax+CEDAR+Kim-Hellmuth | 802 | −0,58 (−0,72 a −0,44) | −8,18 |
| diferença microarray − RNA-seq | — | — | −0,24 (−0,48 a 0,00) | −1,96 |
<!-- fim:plataforma -->

Pela regra do plano, **eQTL real**: o RNA-seq exclui zero no mesmo sentido. Essa regra usou efeito fixo, que supõe o mesmo efeito em todos os
estudos, e os dados não sustentam isso (Q 22,0 com 5 graus de liberdade; I² 77%). Conta feita depois do plano, sem essa suposição
(`pos_plano_efeitos_aleatorios.tsv`): −0,32 SD, com IC 95% de −0,62 a −0,01 (z −2,05) ou, com a correção de Hartung-Knapp para poucos estudos, de −0,72 a +0,08.
**O efeito existe em parte dos estudos** (BLUEPRINT z −4,23; Quach −3,02; Nassiri −2,68) **e a média entre eles não está estabelecida.** OneK1K, o maior
(n 560), dá +0,02 SD; ele e Perez são de célula única, o que pode ou não ser a razão. Outra ressalva: o microarray dá um efeito maior (diferença de −0,24 SD, z −1,96), então parte do tamanho no Fairfax ainda pode vir da sonda.

### S5: codificação do Kim-Hellmuth

<!-- tabela:kh -->
| Condição | Codificação dos arquivos do repositório | variantes | correlação dos z com o catálogo | z do alelo de risco no catálogo |
|---|---|---|---|---|
| repouso | alelo menor | 267 | +0,780 | −1,78 |
| repouso | ALT | 267 | 0,000 | −1,78 |
| LPS 90 min | alelo menor | 267 | +0,804 | −2,54 |
| LPS 90 min | ALT | 267 | −0,328 | −2,54 |
| LPS 6 h | alelo menor | 267 | +0,831 | −3,06 |
| LPS 6 h | ALT | 267 | −0,203 | −3,06 |
<!-- fim:kh -->

A codificação por alelo menor, que a [NOTA](../onda2_stx6/nota/NOTA.md) §5 teve de inferir, **estava certa** nas duas condições com LPS
(0,80 e 0,83, contra −0,33 e −0,20 da alternativa). No repouso a correlação é 0,78, logo abaixo do 0,8 exigido: pela regra, não decidido ali. O sentido
"baixa STX6" vale nas três condições. São os mesmos doadores de antes, não evidência nova.

### S6: release 7 contra release 8

<!-- tabela:meta -->
| Gene | Arquivos | variantes | PP.H3 / PP.H4 (p12 10⁻⁵) | PP.H3 / PP.H4 (p12 10⁻⁶) | z do alelo de risco na meta |
|---|---|---|---|---|---|
| STX6 | r7 (publicado) | 390 | 0,020 / 0,980 | 0,172 / 0,828 | +14,37 |
| STX6 | r8 | 391 | 0,021 / 0,979 | 0,173 / 0,827 | +18,17 |
| STX6 | r7 com GTEx v10 | 391 | 0,021 / 0,979 | 0,174 / 0,826 | +15,35 |
| KIAA1614 | r7 (publicado) | 390 | 1,000 / 0,000 | 1,000 / 0,000 | +4,49 |
| KIAA1614 | r8 | 391 | 1,000 / 0,000 | 1,000 / 0,000 | +4,67 |
| KIAA1614 | r7 com GTEx v10 | 391 | 1,000 / 0,000 | 1,000 / 0,000 | +3,33 |
<!-- fim:meta -->

**Estável** pela regra. No Fairfax, o coloc.susie do r8 dá PP.H4 0,96 com LPS 2 h e PP.H3 1,00 em repouso, como antes. Os arquivos que o projeto
chamava de "r8" são da pasta anterior (`eQTL/sumstats/`), e os valores diferem do r8 verdadeiro em 12 dos 13 conjuntos comparados (o CommonMind é idêntico). Isso está em
[`CORRECOES.md`](../../CORRECOES.md); nenhum número publicado foi trocado aqui.

### S7: micróglia de iPSC (Adendo 1)

<!-- tabela:microglia -->
| Condição | n | z do alelo de risco | p bicaudal | passa (p < 0,0167)? | efeito em SD (IC 95%) | ABF PP.H3 / PP.H4 |
|---|---|---|---|---|---|---|
| micróglia sem estímulo | 208 | −0,05 | 0,96 | não | −0,01 (−0,21 a +0,20) | 0,04 / 0,01 |
| micróglia IFNγ | 211 | −1,06 | 0,29 | não | −0,11 (−0,31 a +0,09) | 0,40 / 0,01 |
| micróglia LPS | 207 | −2,14 | 0,032 | não | −0,22 (−0,41 a −0,02) | 0,03 / 0,09 |
| micróglia sem estímulo, em proliferação | 149 | +1,32 | 0,19 | consistência | +0,17 (−0,08 a +0,43) | 0,03 / 0,04 |
| micróglia LPS, em proliferação | 131 | −0,42 | 0,68 | consistência | −0,05 (−0,30 a +0,20) | 0,02 / 0,02 |
<!-- fim:microglia -->

Nenhuma das três condições passa em Bonferroni. Com LPS o efeito vai no sentido do monócito (z −2,14). O teste só enxergava
efeitos de cerca de 0,32 SD para cima, então **ausência de achado aqui não é ausência de efeito**.

## 4. Pós-plano (decidido depois de ver o painel; descritivo)

Números em `resultados/pos_plano_*.tsv`, de `scripts/pos_plano.py`.

1. **O efeito é do estímulo?** Não demonstrado. LPS 6 h menos repouso dá −0,26 SD, com z entre −1,75 e −2,76 conforme a correlação suposta
   entre as condições (0 a 0,6), que não conhecemos.
2. **O líder tem efeito próprio?** Condicionado em rs2331902 e no sinal do IFNγ ao mesmo tempo, o z de T1 cai de −3,74 para −2,16; com
   IFNγ por 24 h (meta de T2), de −4,56 para −1,30; no Fairfax LPS 2 h fica em −4,34. O LPS precoce resiste melhor que o IFNγ, mas
   em T1 a evidência de um efeito próprio é modesta.
3. **LPS precoce sem o Fairfax.** Kim-Hellmuth (90 min), Quach (6 h) e MacroMap (6 h) apontam todos para baixo; juntos, z −4,80 (468
   pessoas). Sem o MacroMap, z −3,13. Kim-Hellmuth e Quach já eram conhecidos, então o número junto não é um teste limpo.
4. **O ABF depende de supor desvio-padrão 1 para a expressão?** Pouco, e nenhum veredito muda. Com o desvio estimado em cada conjunto, o PP.H4 de T1 vai de 0,77 a
   0,71 e o do IFNβ 6 h, de 0,94 a 0,92. Dois conjuntos cruzam o corte de 0,8: Fairfax IFNγ 24 h sobe de 0,40 a 0,80 e MacroMap poli I:C 24 h desce de 0,87 a 0,78.
   Os dois já não contavam como colocalização, porque o critério é o coloc.susie. Tabela em `pos_plano_sdy.tsv`.

## 5. O que muda no projeto

- A frase "não replicado em um segundo estudo" do `FINDINGS.md` fica mais precisa: o **sentido** foi replicado; a **colocalização** com LPS, não.
- A issue #71 tem resposta: não é artefato de LD nem só de sonda. O repouso tem um eQTL em outra variante, com tamanho muito
  diferente de um estudo para outro.
- A issue #75 fica em parte aberta: **falta monócito primário com LPS precoce (1,5 a 6 h) e n maior**. Para PP.H4 ≥ 0,8 com metade do efeito do
  Fairfax, nenhum conjunto público atual basta.

## 6. Limites

- LD de 503 europeus do 1000G, não das amostras. Os λ são baixos (≤ 0,02), menos no Quach em repouso (0,19), que não entra em nenhum veredito.
- Macrófago de iPSC não é monócito. O MacroMap compartilha linhagens com o Alasoo 2018 e com a micróglia de S7.
- Testes unicaudais, porque o sentido foi fixado antes pelo Fairfax. O p bicaudal de T1 é o dobro.
- O alelo de risco **sobe** STX6 no cérebro em bulk e **baixa** em células mieloides estimuladas. Qual tecido importa para a doença, estes dados
  não dizem.

## 7. Desvios do plano

- O leitor de parquet parava cedo e truncou dois conjuntos (QTD000075 e QTD000756). A conferência de cobertura contra os caches antigos mostrou o
  problema antes de qualquer análise; tudo foi baixado de novo. Só esses dois mudaram.
- `sdY` e λ são os do código do plano; nenhuma regra ou limiar mudou depois dos dados. O §4 é pós-plano.

## 8. Fontes

Nassiri et al. 2025, [doi:10.1038/s41467-025-63624-7](https://doi.org/10.1038/s41467-025-63624-7); MacroMap, Panousis et al. 2025,
[doi:10.1038/s41467-025-61670-9](https://doi.org/10.1038/s41467-025-61670-9); Perez-Alcantara et al. 2026,
[doi:10.1038/s41588-026-02843-0](https://doi.org/10.1038/s41588-026-02843-0) (referências localizadas pelo PubMed). Dados: eQTL Catalogue
release 8, URLs, datas e SHA-256 em `dados/proveniencia.tsv`.

## 9. Reprodução

```bash
python3 -I research/onda3_stx6_r8/scripts/analise.py      # cerca de 3,5 min, dos caches; precisa do GWAS (make dados-gwas)
python3 -I research/onda3_stx6_r8/scripts/pos_plano.py    # segundos
python3 -I research/onda3_stx6_r8/scripts/tabelas.py      # tabelas deste texto
# só com rede e pyarrow: obter_r8.py (minutos) e doadores_em_comum.py
```
