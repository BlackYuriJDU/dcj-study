# Revisão cética do artigo, 24/12/2026

Feita por mim mesmo, lendo `manuscript.md` contra o código e os relatórios do ramo e da `main`.
Não substitui revisão humana: ninguém com formação em genética estatística leu isto.

## 1. O que eu conferi

Cada número do artigo foi conferido contra o arquivo de resultado que o produziu.

- **Colocalização do GAL3ST1 com o sulfatídeo e as espécies**: os 13 valores de PP.H4 e de PP.H4 em
  p12 = 1e-6 do artigo batem exatamente com `research/sulfatideo_gal3st1/resultados/coloc_*.json`.
  O pacote cego 10 da `main` (`verificacao/10-sulfatideo-gal3st1/GABARITO.md`), montado de uma
  reanálise independente em R, traz os mesmos valores.
- **Imagem**: os seis z de cada locus e as faixas de PP.H4 e PP.H1 batem com
  `research/sulfatideo_cerebro/resultados/lider_*.json` e `coloc_*_GCST9000*.json`. PRNP tem |z|
  máximo de 1,00, como o artigo diz.
- **Randomização mendeliana**: 0,240 (ep 0,077), p = 0,0020 com 7 instrumentos; 0,222 (ep 0,075),
  p = 0,0029 com 8; Q 8,82 e 9,53; interceptos de Egger 0,018 (ep 0,048) e 0,010 (ep 0,045); sem o
  chr4 p = 0,056 e 0,070; sem chr4 e chr17 p = 0,34 e 0,37. Tudo bate com
  `research/sulfatideo_gal3st1/resultados/reanalise.json`.
- **Posição da líder**: GAL3ST1 em GRCh38 é chr22:30.554.632–30.576.210 na fita negativa (Open
  Targets), e rs2267158 fica em 30.554.373, ou seja, 259 pb além da ponta 3′ do gene. A frase do
  rascunho que a punha no promotor estava errada e foi corrigida.

## 2. O que eu corrigi no artigo nesta revisão

1. "Ambas no promotor de GAL3ST1" saiu: rs2267158 fica logo depois da ponta 3′ e rs2267161 é a
   variante de troca de aminoácido.
2. A razão de Wald em cis é de rs2267158, não de rs2267161.
3. A poda da randomização mendeliana: o pré-registro fixa r² < 0,001 e a primeira rodada usou
   r² < 0,01. Agora as duas estão no artigo, com a pré-registrada como principal, e o desvio está
   declarado na seção 7.
4. A randomização mendeliana passou a ser apresentada como exploratória, porque depende de dois
   instrumentos, e o artigo agora diz quanto cai sem eles.
5. Entrou o instrumento palindrômico do chr17, cuja orientação não dá para conferir pela frequência.
6. Entrou o `coloc.susie` pré-registrado, que foi rodado na `main` com R e confirma H1; a análise
   condicional virou segunda rota. As janelas de imagem continuam sem `coloc.susie`.
7. Entrou o sinal corrigido do sulfatídeo cerebral (z -0,87, concordante e sem significância).
8. Entrou o teste mais amplo de expressão contra o depósito de Küçükali 2025 (13 conjuntos, 15 genes
   vizinhos, nenhum PP.H4 ≥ 0,8).
9. Entraram as referências 13 e 14 (coloc.susie e SuSiE-RSS), que o texto citava sem listar.

## 3. O que ainda está fraco

Em ordem do que mais me faria hesitar antes de mandar para uma revista.

1. **Nada aqui é mediação.** O artigo diz isso em três lugares, mas a estrutura do texto ainda
   convida o leitor a ler a conjunção como um mecanismo. Um revisor vai cobrar isso.
2. **A randomização mendeliana não se sustenta sozinha.** Dois instrumentos carregam o resultado, e
   um deles é palindrômico sem frequência publicada. Se o referee pedir para tirá-la, o artigo
   continua de pé; se ela ficar, precisa continuar rotulada como exploratória em todo lugar.
3. **O contraste com FADS não isola a via.** FADS é muito pleiotrópico, são quatro loci e uma coorte
   só. O que está mostrado é que o nível medido não prevê a direção, e não que a via é o que importa.
4. **Os seis traços de imagem são um desfecho correlacionado.** O texto diz isso, mas a tabela com
   seis colunas ainda sugere seis confirmações.
5. **O teste cerebral direto continua indeciso.** Substância branca de gente saudável não é
   sulfatídeo no cérebro nem tecido de quem teve a doença.
6. **O braço de UGT8 em imagem é fraco** e a janela tem mais de um sinal; sem o `coloc.susie` ali,
   não dá para dizer mais do que "direção certa".
7. **A camada de proteína não foi testada**, que é justamente a que uma variante de troca de
   aminoácido deveria mexer. Essa é a lacuna mais incômoda do conjunto.
8. **Sobreposição de amostra não verificada** entre os GWAS usados.
9. **Tudo é de ascendência europeia.**
10. **Nenhum humano com formação revisou.** O pacote cego 10 confere a aritmética, não a biologia.

## 4. Onde publicar, comparado

Conferido nas páginas oficiais em 18 a 21/12/2026; os preços e as regras podem ter mudado desde
então, e valem ser reconferidos antes de qualquer envio.

| Lugar | Custo | Exige vínculo institucional | Revisão | Observação |
|---|---|---|---|---|
| Research Square | grátis para postar | não aparece como exigência | nenhuma no preprint | aceita depósito direto; fica indexado e citável |
| Preprints.org | grátis | pede afiliação e que os autores sejam pesquisadores | triagem editorial | aceita versão revista de algo postado em outro lugar |
| PCI Genomics | grátis | não | **revisão por pares de verdade**, e a recomendação é citável | exige código e dados num repositório com DOI |
| bioRxiv / medRxiv | grátis | **sim**, todos os autores precisam de organização | triagem | o medRxiv já recusou duas vezes por escopo e por falta de vínculo |
| F1000Research | US$ 1.758 artigo, US$ 1.003 data note | não | revisão aberta pós-publicação | fora de alcance sem financiamento |
| PLOS ONE | US$ 2.477 | não | revisão por pares | tem programa de isenção para quem não pode pagar |

**Para onde eu pendo.** Research Square primeiro, como preprint, e em seguida pedir avaliação no
PCI Genomics. O preprint dá data e citabilidade sem exigir vínculo institucional, e o PCI dá a única
revisão por pares de verdade que não custa nada. O repositório já tem DOI de versão pelo Zenodo
(a v0.5.3 saiu com 10.5281/zenodo.25589164), então o requisito de código e dados com DOI do PCI já
está quase resolvido: falta uma versão que inclua estas duas frentes.

A decisão é do Arthur, e nada foi enviado, postado ou submetido.

## 5. Depois desta revisão (24/12/2026, artigo v0.2)

A revisão acima fica como foi escrita. O que mudou depois:

1. **O item 3 da seção 3 virou correção.** Com `coloc.susie` nas janelas de imagem, FADS1/2 não tem sinal compartilhado com o
   sulfatídeo. A frase "o nível de sulfatídeo não prevê a direção" saiu do título, do resumo e da discussão.
2. **O item 6 foi feito.** Em UGT8 a imagem não tem conjunto crível em nenhum dos seis traços: continua "direção certa" e nada mais.
3. **A conferência cega 10 voltou** (`verificacao/10-sulfatideo-gal3st1/`). Ela não veio de uma "reanálise independente em R", como a
   seção 1 dizia do gabarito: o gabarito sai do nosso próprio código, e a conferência é que é independente. Ela achou um erro no teste do
   cérebro (PP.H4 0,025, e não 0,0061) e mostrou que a orientação do instrumento do chr17 pode ser conferida pela LD.
4. **Os números do artigo agora têm teste** (`tests/test_sulfatideo_cerebro.py`, `tests/test_sulfatideo.py`).
5. **O artigo ainda não tem DOI próprio.** A v0.5.3 foi arquivada antes destas frentes; é preciso uma versão nova.

### 25/12/2026, artigo versão 1

- Item 5 resolvido: a v0.5.4 arquiva as duas frentes (10.5281/zenodo.25620067), e o artigo tem registro próprio no Zenodo, como preprint: 10.5281/zenodo.25620074.
- Entraram a Figura 1 (`research/sulfatideo_cerebro/scripts/figura_regional.py`), a seção 2.6 sobre tamanho de amostra e as declarações que o
  PCI Genomics pede. As referências estão na ordem em que aparecem, e as 17 foram conferidas no PubMed, no OpenAlex ou no Zenodo.
- A seção 3.5 diz o que o estudo do cérebro consegue ver: um efeito do tamanho do sulfatídeo total no sangue fica de fora do IC; o da mesma espécie, não.
  Essa conta foi feita depois de ver o resultado.

## 6. Versões 2 e 3 (28 e 29/12/2026)

- **Versão 2**, publicada no Zenodo em 28/12 (10.5281/zenodo.25705923): entra o endereço do autor de
  contato, que a seção 3.2.2 do guia do PCI Genomics exige. Nada mais muda.
- **Versão 3**, neste repositório desde 29/12 e ainda não publicada: entra o item 7 da seção 5, sobre
  o que o PP.H4 não separa quando as duas variantes candidatas estão em LD alto, com as frases
  correspondentes no resumo e na seção 3.1, e a referência 17. Nenhum resultado ou número muda.
  O r² de 0,92 entre rs2267158 e rs2267161 foi recalculado dos 503 genomas europeus do próprio painel.
  As taxas de falsa colocalização vêm da Tabela 1 e da tabela de células do relatório da simulação de
  métodos, que está na main desde o PR #97.
- **Correção do item 7, ainda em 29/12, antes do depósito.** A revisão automática do PR #103 apontou
  três erros na primeira redação do item, e os três se confirmaram nas fontes:
  1. O denominador estava errado. A Tabela 1 dá o maior P(PP.H4 > 0,9) *entre* as células, e dentro de
     cada célula a taxa é de regiões (2.000 no `coloc.abf`, 650 no `coloc.susie`). O texto dizia
     "66,0% das células".
  2. Faltava o prior das taxas da célula âncora. Os 39,7% e 37,5% são de p12 = 5×10⁻⁶ nos dois métodos
     (tabela de `RELATORIO.md`), e não do p12 = 10⁻⁵ que o parágrafo havia acabado de citar. Com o
     p12 = 10⁻⁵, que é o do texto principal, a mesma célula dá 52,0% no `coloc.abf` e 47,5% no
     `coloc.susie` (`resumo.json`, célula hip 3, faixa 0,8, λ 5,78 e 14,43, n₂ 4.000, 650 regiões).
     A ressalva certa é mais forte do que a publicada no PR #103.
  3. "Brackets the error rate here without pinning it" afirmava um limite. O próprio artigo da
     simulação diz que suas taxas não devem ser levadas para outros dados, então o item agora diz que
     a simulação mostra a ambiguidade e não estima nem limita a taxa deste locus.
  O teste do item deixou de comparar frases fixas: `test_ressalva_de_ld_alto_do_item_7` recalcula o r²
  do painel, lê as taxas de `resumo.json` e monta as frases, como manda o CLAUDE.md. Conferido que ele
  quebra quando qualquer um dos números do texto muda.
- **Correção da seção 3.7, ainda em 29/12, antes do depósito.** A frase "No *GAL3ST1* protein QTL is
  available, so that layer is untested" está errada na primeira metade, e está assim nas versões 1 e 2,
  que já estão no Zenodo. Existe GWAS público da proteína GAL3ST1 no soro: Gudjonsson 2022
  (doi:10.1038/s41467-021-27850-z, PMID 35078996), GWAS Catalog GCST90090264, 5.353 islandeses,
  GRCh37, medida por aptâmero. Conferido no arquivo de metadados do próprio catálogo
  (`GCST90090264_buildGRCh37.tsv-meta.yaml`, no FTP do EBI) e no texto do artigo em PMC, não só no
  que outra sessão relatou. O que continua certo: a camada da proteína segue sem teste neste
  trabalho, e o depósito de Küçükali 2025 não traz proteína de GAL3ST1 (só STX6 e PRNP têm linha de
  pQTL em `research/comparacao_kucukali_2025/dados/deposito_loci.tsv`). A seção 3.7 passa a dizer
  isso, com a ressalva de que a líder é uma variante que troca aminoácido e, nessa plataforma, um
  sinal cis assim pode ser do aptâmero. Entram a referência 16 e um deslocamento de numeração: a
  antiga 16 vira 17, a simulação vira 18 e o arquivo do projeto vira 19.
