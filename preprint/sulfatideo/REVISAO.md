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

A comparação completa, reconferida nas páginas oficiais em 24/12/2026, está em
`preprint/sulfatideo/ONDE_PUBLICAR.md`. A tabela que estava aqui ficou desatualizada em dois pontos
no mesmo dia, então foi substituída.

**O que mudou em relação ao que eu tinha escrito de manhã.**

1. A minha preferência era Research Square e depois PCI Genomics. Ela caiu. O caminho recomendado
   agora é **depositar no Zenodo, pedir avaliação ao PCI Genomics e, se recomendado, publicar no
   Peer Community Journal**, que é gratuito e indexado no Scopus e no Web of Science. O que decidiu
   foi que das cinco opções de arquivo que o PCI nomeia, o Zenodo é a única aberta para o Arthur.
   O Research Square virou segunda opção, para leitores em vez de revisão.
2. Eu tinha posto o bioRxiv e o medRxiv na mesma linha, por escopo. Errado: a frase sobre "análises
   automáticas/computacionais simples de dados públicos" é do medRxiv, e o artigo é genética, não
   medicina clínica. O que fecha o bioRxiv é o vínculo institucional, e não o escopo.
3. O OSF Preprints está excluído pela letra da política de IA, e o texto deste artigo cai nela.
4. Periódico híbrido sem acesso aberto não cobra taxa, então a barreira de dinheiro não vale para
   todo periódico. Isso eu não tinha visto.

A decisão é do Arthur, e nada foi enviado, postado ou submetido.
