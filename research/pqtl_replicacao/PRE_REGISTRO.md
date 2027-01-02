# Pré-registro: replicar o pQTL de GAL3ST1 em coortes maiores

Camada B do [`../programa/PROGRAMA.md`](../programa/PROGRAMA.md). Rótulo: **extensão**.

**Escrito antes de abrir qualquer arquivo do Fenland ou do deCODE.** Nenhum dado dessas duas coortes
foi lido: nem z, nem beta, nem p, nem a lista de variantes. Este plano só vale depois de estar na
`main`; o braço anterior falhou exatamente nisso, e a falha está em
[`../../CORRECOES.md`](../../CORRECOES.md). Colocalização não é mediação; nada aqui vira causalidade
nem clínica.

## 1. A pergunta

O sinal de risco da sCJD em *GAL3ST1* e o nível medido da proteína GAL3ST1 são compatíveis com uma
variante causal compartilhada, e de que tamanho é o efeito do alelo de risco sobre essa proteína?
Em [`../proteina_gal3st1/`](../proteina_gal3st1/RELATORIO.md) a resposta foi **indeterminada** no
soro de 5.353 pessoas e no líquor de 3.506, sem sinal cis em nenhum dos dois. (O texto de Gudjonsson
2022 fala em 5.368 pessoas com genótipo e proteína; o arquivo traz 5.353, compatível com a remoção de
valores extremos que os métodos descrevem.)

## 2. As coortes

| Coorte | n | País | Plataforma | Estado |
|---|---|---|---|---|
| AGES-Reykjavik (GCST90090264) | 5.353 | Islândia | SomaScan, aptâmero 8696_15 | já analisado e publicado no braço anterior |
| Fenland (Synapse syn53002885, `G3ST1_8696_15.txt.gz`) | 10.708 | Reino Unido | mesmo aptâmero | acesso liberado em 2/1/2027; 444 MB; md5 `8768f0d70fe9dd71b5d32329f5e27aaf`, lido da ficha do Synapse e não do dado |
| deCODE (Ferkingstad 2021) | 35.559 | Islândia | mesmo aptâmero | termos na página do deCODE; servidor em manutenção anunciada até 4/1/2027 |

**Sobreposição de participantes, declarada como não descartada.** AGES e deCODE são as duas
islandesas. O AGES é do Icelandic Heart Association e o deCODE é da deCODE genetics, mas o texto
completo de Gudjonsson 2022 ([doi:10.1038/s41467-021-27850-z](https://doi.org/10.1038/s41467-021-27850-z))
**não diz** se há participantes em comum com o deCODE, e a Islândia é pequena. Por isso **as três não
são somadas**: somar exigiria independência que não se pode afirmar, e o erro-padrão da soma sairia
otimista.

## 3. Os testes, nesta ordem

- **Primário, cego:** Fenland e deCODE, cada um por si, e a meta dos dois (n = 46.267). São de países
  diferentes, então a independência se sustenta.
- **Se o deCODE não sair:** o Fenland sozinho passa a ser o primário, e o deCODE vira **segunda etapa
  declarada**, relatada à parte, nunca somada ao Fenland depois de o Fenland ter sido visto. Isso
  impede que olhar o Fenland primeiro vire uma espiada não declarada.
- **Contexto, não cego:** o AGES, relatado ao lado, fora da meta.

## 4. Duas saídas separadas, com regras separadas

O braço anterior misturou as duas. Aqui não.

**(a) Estado da colocalização.** Compartilhado: PP.H4 ≥ 0,8. Distinto: PP.H3 ≥ 0,8. Qualquer outro
valor: **indeterminado**. Esta saída nunca vira "ausente", em nenhuma circunstância.

**(b) Limite do efeito na proteína.** Margem de equivalência fixada aqui: **±0,05 desvio-padrão**, pouco
menos de um quarto do efeito que o mesmo alelo tem no sulfatídeo do sangue (0,21 DP; o quarto exato
seria 0,0525, e 0,05 é o número redondo mais próximo, para baixo).

- Se o intervalo de 95% do efeito no líder de risco couber **inteiro** dentro de ±0,05 DP, o
  relatório pode dizer que o efeito está limitado abaixo de 0,05 DP **nesta escala e nesta
  plataforma**, com o intervalo na mesma frase.
- Se não couber, o relatório diz **indeterminado** e dá o intervalo. Nunca diz "nulo".
- O limite vem do **intervalo observado**. Poder é a chance de detectar; quem exclui é o intervalo.

## 5. Precisão esperada, calculada antes de abrir os arquivos

Por [`scripts/poder.py`](scripts/poder.py), só com o n publicado e a frequência do alelo de efeito
(0,303 no arquivo do AGES). O erro-padrão de um efeito em desvios-padrão é 1/√(2·f·(1−f)·n), e a
meia-largura do intervalo de 95% é 1,96 vezes isso.

| Coorte | n | erro-padrão | menor efeito com 80% de poder a 5×10⁻⁸ | meia-largura do IC 95% |
|---|---|---|---|---|
| AGES (fora da meta) | 5.353 | 0,02103 | 0,1323 | 0,0412 |
| Fenland | 10.708 | 0,01487 | 0,0936 | 0,0291 |
| deCODE | 35.559 | 0,00816 | 0,0513 | 0,0160 |
| **Fenland + deCODE (primário)** | **46.267** | **0,00715** | **0,0450** | **0,0140** |

A fórmula dá 0,02103 para o AGES contra os 0,0198 que o arquivo traz, ou seja, é 6% conservadora.
Pela meia-largura, tanto o Fenland sozinho quanto a meta cabem dentro da margem de ±0,05 DP se o
ponto estimado ficar perto de zero; é isso que torna a regra (b) decidível.

## 6. Escala, antes de somar qualquer beta

As coortes não estão todas na mesma escala, e só uma delas está conferida na fonte. O que o texto de
cada uma diz, lido por mim:

- **AGES:** "Box-Cox transformation was applied on the protein data", na seção "GWAS and conditional
  analysis" dos métodos de Gudjonsson 2022, seguida da remoção de valores extremos (cerca de 11
  amostras por SOMAmer). O texto **não diz** que os dados foram padronizados para desvios-padrão.
  Que o erro-padrão do arquivo (0,0198) fique perto do que a fórmula dá para um traço de variância 1
  (0,02103) é indício indireto de que a escala está próxima de DP, e não prova disso.
- **Fenland:** o texto principal de Pietzner 2021 fala só em "normalized plasma abundance" e manda a
  transformação para o material suplementar, que ainda não foi lido.
- **deCODE:** ainda não conferida.

Regra:

- Antes de somar, ler a seção de métodos de cada uma e registrar a escala em `EMENDAS.md`.
- Escalas iguais: meta de efeito fixo por inverso da variância, com I² relatado.
- Escalas diferentes: **não se soma beta**. Soma-se z ponderado por √n, relata-se o efeito de cada
  coorte na unidade da própria coorte, e a regra (b) só se aplica às coortes cuja escala seja por DP.
- I² acima de 50% não anula nada: é relatado e a meta passa a aleatória, declarado como emenda.

## 7. O resto do desenho

- Janela de ±250 kb em torno de rs2267158 (b37 22:30.950.360); priors p1 = p2 = 10⁻⁴ e p12 = 10⁻⁵,
  com sensibilidade a 10⁻⁶ relatada em todos os pares.
- Direção lida no líder de risco, orientada pelo sinal do beta da sCJD **naquela variante**
  ([`../proteina_gal3st1/EMENDAS.md`](../proteina_gal3st1/EMENDAS.md), item 1).
- Posição GRCh37 pelos blocos da cadeia oficial do Ensembl, posição exata e alelos compatíveis. **Se
  a conferência de build falhar, a regra é corrigir as coordenadas e rodar a conferência de novo, não
  tirar a janela da análise.** Foi neste ponto que o plano do braço anterior não foi seguido.
- Controle negativo: *PRNP*, na mesma passada. Controle positivo: sintaxina-6 no líquor (PP.H4 0,980),
  já medido, que mostra que esta montagem acha sinal verdadeiro.
- O md5 de cada arquivo é conferido no download e a gravação é recusada se não bater.

## 8. O que muda no que o projeto afirma

Se a meta der colocalização indeterminada **e** o intervalo couber dentro de ±0,05 DP, a §3.7 do
preprint do sulfatídeo passa a dizer que a camada foi testada e que o efeito está limitado abaixo de
0,05 DP na escala do aptâmero. Se o intervalo não couber, a camada continua em aberto, com o
intervalo publicado.

## 9. A ressalva que nenhuma das três resolve

As três medem o mesmo aptâmero. Somar n melhora a precisão, não troca o método. Um limite apertado
não exclui uma mudança que o aptâmero não enxergue, e um positivo pode ser perda de afinidade por
causa da própria troca de aminoácido. Só outra tecnologia resolveria, e não há GAL3ST1 em Olink nem
em espectrometria de massa com sumário público. O arquivo de sintaxina-6 do UK Biobank, por Olink,
compara plataformas **para a STX6**, não para o GAL3ST1.

## 10. O que falta, e não é análise

- Mesclar este plano na `main`. Sem isso o plano não está público e a análise não começa.
- Aceitar os termos do deCODE na página deles, a partir de 4/1/2027, para a coorte de 35.559. Sem
  ela o primário é o Fenland sozinho, e a meia-largura do intervalo fica em 0,0291 em vez de 0,0140.
