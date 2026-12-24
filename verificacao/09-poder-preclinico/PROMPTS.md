# Pacote 08 — poder pré-clínico da sCJD (conferência cega)

Cole cada prompt no Claude Science, em ordem. Não há código nem respostas aqui:
refaça os números pela sua própria rota.

## Prompt 1 — casos esperados por janela

Usando somente as entradas abaixo, calcule quantos casos de doença de
Creutzfeldt-Jakob esporádica (sCJD) se esperam, em cada coorte, com uma amostra
de sangue colhida na linha de base até W anos antes do início dos sintomas,
para W = 2 e W = 5.

- Mortalidade por sCJD por idade (por milhão de pessoas-ano), França 1992–2016:
  45–49 0,359; 50–54 1,096; 55–59 2,443; 60–64 4,375; 65–69 7,307;
  70–74 7,881; 75–79 8,973; 80–84 6,306; 85–89 2,514. Abaixo de 45, use a
  taxa de 45–49; a partir de 90, a de 85–89.
- Duração do início ao óbito: 4,1 meses (o óbito ocorre 4,1 meses após o
  início). Trate a taxa de mortalidade na idade do óbito como a taxa de casos.
- Sem mortalidade competitiva.
- UK Biobank: 503.317 pessoas; 24% com 40–49, 34% com 50–59, 42% com 60–69,
  idade uniforme dentro de cada década.
- China Kadoorie Biobank: 512.891 pessoas; 30–39 15,2%, 40–49 29,8%,
  50–59 30,7%, 60–69 17,9%, 70–79 6,4%, uniforme dentro da década; mais um
  ressurvey de 19.802 pessoas com a mesma distribuição de idade.

Dê o total por janela e diga se fica abaixo de 20.

## Prompt 2 — conferência contra o observado

O UK Biobank recrutou entre abril de 2006 e julho de 2010 (suponha
recrutamento uniforme) e tem óbitos registrados até 31/08/2024. Com as mesmas
taxas, quantos óbitos por sCJD se esperam no seguimento inteiro? O biobanco
lista 52 óbitos com causa básica CID-10 A81.0 (todas as formas de CJD). O
modelo é compatível?

## Prompt 3 — escala e crítica

(a) Quantas pessoas, todas com 55, 65 ou 75 anos na amostra, seria preciso
amostrar para esperar 20 casos na janela de 2 anos e na de 5 anos?
(b) Aja como revisor cético: que suposição, se errada, mais mudaria a
conclusão "um ou dois biobancos não bastam para um biomarcador pré-clínico"?
Alguma suposição torna o resultado otimista demais em vez de generoso?
