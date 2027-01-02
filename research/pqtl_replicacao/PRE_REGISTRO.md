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

O que entra na colocalização da meta, variante por variante, fixado aqui para não ser escolhido
depois de ver o resultado. O `coloc` do repositório ([`../../pipeline/lib/coloc_abf.py`](../../pipeline/lib/coloc_abf.py))
recebe pares (beta, erro-padrão) e tira a largura do prior de efeito do tipo do traço e de sdY:

- **Lado da doença:** tipo `cc`, como no braço anterior, com o beta e o erro-padrão do GCST90001389.
- **Escalas iguais:** o par (beta, erro-padrão) da meta de efeito fixo, tipo `quant`, sdY estimado
  por `estimar_sdY` a partir dos erros-padrão, das frequências e do n da meta. Se a estimativa cair
  entre 0,9 e 1,1, usa-se sdY = 1; fora disso, usa-se a própria estimativa, e o valor vai no
  relatório.
- **Escalas diferentes:** não há beta da meta, então o par é reconstruído na escala de DP a partir do
  z: erro-padrão = 1/√(2·f·(1−f)·n), com n somado das coortes da meta e, **sempre**, f igual à média
  das frequências do alelo de efeito ponderada por n, sem exceção e sem outro caminho. O relatório
  traz f de cada coorte e a média, e marca o caso em que elas diferem por mais de 0,02, que é sinal de
  alelo ou painel trocado e vira emenda. Com isso, beta = z · erro-padrão, sdY = 1 por construção, e
  `estimar_sdY` serve só de conferência.
- **Largura do prior:** a do próprio `coloc` para cada tipo, (0,15 · sdY)² no quantitativo, sem
  mudança depois de ver os dados.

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

Uma regra para cada desfecho, e em cada uma o intervalo que decide. O intervalo primário é o da meta
Fenland + deCODE quando as escalas são iguais; com escalas diferentes, ou sem o deCODE, é o que cada
caso abaixo nomeia.

| Desfecho | O que a §3.7 do preprint passa a dizer |
|---|---|
| Colocalização **indeterminada** e o intervalo primário **cabe** em ±0,05 DP | A camada foi testada e o efeito está limitado abaixo de 0,05 DP nesta escala e nesta plataforma, com o intervalo na mesma frase |
| Colocalização indeterminada e o intervalo **não cabe** | A camada continua em aberto, com o intervalo publicado |
| **PP.H4 ≥ 0,8** (compartilhado) | A camada é sustentada: o sinal de risco e o nível da proteína são compatíveis com uma variante causal comum, com o efeito e o intervalo, e com a ressalva da §9. O limite de efeito não é reportado neste caso, porque não há nada a limitar |
| **PP.H3 ≥ 0,8** (distinto) | A camada cai como mecanismo de variante compartilhada: são sinais vizinhos e distintos, dito assim |

Dois casos mudam qual intervalo decide, e nada mais:

- **Escalas diferentes.** A meta sai em z e não tem intervalo em DP. O limite de efeito então só pode
  vir do intervalo de uma coorte cuja própria escala seja por DP, dito com o nome dessa coorte. Se
  nenhuma delas estiver em DP, o relatório dá só o estado da colocalização e diz que o limite não foi
  estimado. O estado da colocalização não depende da escala, e sai de todo jeito.
- **As duas em DP, por transformações diferentes.** Os dois intervalos são relatados, sempre. Quem
  decide o limite é o da coorte de maior n, que é o deCODE quando ele entra e o Fenland quando não
  entra; a prioridade é esta, fixada aqui, e não se escolhe depois de ver os dois. Se um couber em
  ±0,05 DP e o outro não, a camada fica em aberto, com os dois intervalos publicados: coortes que
  discordam não autorizam a frase do limite.
- **Sem o deCODE.** O Fenland sozinho vira o primário (§3), e o intervalo que decide é o dele, com
  meia-largura esperada de 0,0291 DP, que ainda cabe em ±0,05. O texto nomeia a coorte: "no Fenland,
  n = 10.708", nunca "na meta".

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
