# Emendas ao pré-registro da camada de proteína

Cada item diz a data, o que eu já tinha visto quando decidi e o que mudou. O plano original está em
[`PRE_REGISTRO.md`](PRE_REGISTRO.md), congelado por sha256 em [`CONGELAMENTO.md`](CONGELAMENTO.md).

## 1. Orientação pelo alelo de risco (29/12/2026) — correção de código

**O que eu tinha visto:** a primeira saída completa dos sete arquivos, com posteriores e sinais.

A primeira versão de `retrato()` em `scripts/analise.py` rotulava o efeito da proteína como "por
alelo de risco" mas usava o alelo de efeito do arquivo da sCJD. Nos três líderes, esse alelo é o
**protetor** (o z da sCJD é negativo), então todos os sinais da tabela de direção saíam invertidos.
Achei isso relendo a saída contra o arquivo de pares, antes de escrever o relatório.

Corrigido: a orientação passou a ser por variante, pelo sinal do beta da sCJD naquela variante, e o
JSON agora grava também `alelo_de_efeito_do_arquivo_scjd` para a conferência ser possível de fora.
Com a correção, o efeito da sintaxina-6 no líquor passou de −0,121 para **+0,121 por alelo de
risco**, e o do sulfatídeo no GAL3ST1 de −0,21 para +0,21. Nenhuma posterior muda: o coloc não
depende da orientação, só a leitura de direção (P4) dependia. Nada do que está no relatório foi
calculado com a versão errada.

## 2. O arquivo afro-americano chegou tarde (29/12/2026)

**O que eu tinha visto:** os sete outros arquivos, já analisados, e uma primeira versão deste
relatório escrita sem o oitavo.

O arquivo de GAL3ST1 no plasma de 466 afro-americanos (AASK, GCST90238999) tem 457 MB e a conexão
caiu em cinco tentativas, com `Connection reset by peer` e `EOFError: Compressed file ended before
the end-of-stream marker was reached`. O script não grava recorte de fluxo incompleto, por
construção, então nada chegou a ser gravado errado. Numa tentativa posterior ele baixou inteiro:
14.535.092 linhas lidas, md5 `6e378e74f766a4b1edaf041034e73d63` conferido contra o publicado, 2.462
variantes na janela e 883 pares. A primeira versão deste relatório, escrita antes disso, dizia que
P5 ficaria sem a parte que dependia desse arquivo; ela foi reescrita com o resultado, que é o que o
plano previa: PP.H4 0,098, sem sinal cis, e SNP.PP.H4 0,512 contra 0,488 entre as duas candidatas.
Nada foi omitido nem substituído: o que mudou foi que a análise pré-registrada ficou completa.

## 3. Acréscimos pós-hoc, declarados como tais (29/12/2026)

**O que eu tinha visto:** os resultados dos sete arquivos.

- **Sensibilidade ao tamanho da janela.** PP.H4 recalculado em ±100 kb e ±50 kb, além dos ±250 kb
  pré-registrados. Não estava no plano. Nenhum posterior se move (STX6 no líquor fica em 0,9795 nas
  três janelas).
- **Poder a \|z\| = 4 para efeitos de referência** (0,05, 0,10 e 0,1214 desvio-padrão). O plano
  pedia só o MDE (P6). O valor 0,1214 é o efeito que apareceu na sintaxina-6 do líquor, escolhido
  depois de vê-lo; serve para dar escala aos nulos, não é um limiar.
- **`coloc.susie` no par do líquor de STX6.** O plano já previa isto como pós-hoc, no item 6:
  "para a proteína, se houver sinal, declaro a mesma checagem como pós-hoc se ela não couber aqui".
  Rodado com o painel de LD de 503 europeus do 1000 Genomas já versionado no repositório.

## 4. Leitura da regra de calibração com o arquivo de Shetland (29/12/2026)

**O que eu tinha visto:** que o arquivo VIKING (n = 200) tem uma variante com \|z\| 4,23.

A regra de P3 fala dos **seis** arquivos de líquor e soro das duas coortes principais; VIKING e AASK
entraram no plano como "só direção". Mantive a regra como escrita: o VIKING não conta para a
calibração, mesmo passando o limiar numérico. A razão está no relatório — a variante fica a 70 kb do
líder, tem efeito de 0,70 desvio-padrão com frequência 0,93 em 200 pessoas e nenhum efeito de risco.
Registro aqui porque a decisão foi tomada depois de ver o número, e porque ela não muda o veredito de
nenhuma hipótese: o painel já não era cego pelo líquor de STX6.
