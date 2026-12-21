# Pré-registro: o sinal de risco da sCJD no GAL3ST1 e os níveis medidos de sulfatídeo

Escrito em 21/12/2026, antes de qualquer colocalização, estimativa de MR ou controle negativo. Congelado neste branch antes de rodar.

Rótulo: **hipótese mecanística**. Colocalização não é mediação; nenhum resultado aqui vira "causal" sem replicação e sem evidência funcional.

## Por que

O GAL3ST1 codifica a enzima do último passo da síntese de sulfatídeo e é um locus de risco replicado da sCJD (Jones et al. 2020, GCST90001389). [Küçükali et al. 2025, Brain](https://doi.org/10.1093/brain/awaf032) ligaram o mesmo eixo pelo outro lado: a proteína MANF, que se liga a sulfatídeo, aparece como protetora. Até agora ninguém testou o elo direto: o sinal de risco da sCJD coincide com a variante que muda o **nível medido de sulfatídeo**?

## O que eu já vi antes de congelar (declarado)

- Números publicados da sCJD no locus: rs2267158 (b37 chr22:30.950.360) p = 6,2×10⁻¹⁰ e rs2267161 (30.953.295) p = 8,6×10⁻¹⁰.
- No GWAS de sulfatídeo total no plasma (Cadby et al. 2022, GCST90025214, n = 6.057) olhei os p marginais da região chr22:30,6–31,3 Mb: o topo é 30.950.360 com p = 1,3×10⁻²⁶ e rs2267161 com p = 5,7×10⁻²⁶. Vi também os betas desses SNPs.
- Daí deduzi que a direção é concordante: o alelo que aumenta o sulfatídeo no plasma é o que aumenta o risco de sCJD. Por isso H2 abaixo é direcional.
- **Não vi:** nenhuma colocalização, nenhuma estimativa de MR, nada por espécie de sulfatídeo, nada do sulfatídeo cerebral no locus, nenhum controle negativo.

## Dados (fixados antes de olhar)

| Papel | Traço | Estudo | Acesso | n |
|---|---|---|---|---|
| Desfecho | Risco de sCJD | Jones 2020 | GCST90001389 | 4.110 / 13.569 |
| Exposição principal | Sulfatídeo total no plasma | Cadby 2022 | GCST90025214 | 6.057 |
| Espécies | Sulfatídeo d18:1/16:0, 16:0(OH), 24:0, 24:0(OH), 24:1, 24:1(OH) | Cadby 2022 | GCST90025134 a GCST90025139 | 6.057 |
| Tecido | Sulfatídeo cerebral (3-sulfo-nervonoil-galactosilceramida d18:1/24:1) | Wang 2024 | GCST90318542 | 1.016 |
| Controle: precursor | Monoexosilceramida total | Cadby 2022 | GCST90025203 | 6.057 |
| Controle: outra classe | Diexosilceramida total e triexosilceramida total | Cadby 2022 | GCST90025193, GCST90025217 | 6.057 |
| Camada da expressão | eQTL de GAL3ST1 em cérebro | eQTL Catalogue r8 | já no repositório | — |

## Hipóteses e limiares

- **H1 (principal).** O sinal de risco da sCJD e o de sulfatídeo total no plasma no GAL3ST1 compartilham a variante causal. **coloc ABF, janela ±250 kb em torno de 30.950.360 (b37), priors p1 = p2 = 10⁻⁴ e p12 = 10⁻⁵; sensibilidade com p12 = 10⁻⁶.** Compartilhado: PP.H4 ≥ 0,8. Variantes diferentes: PP.H3 ≥ 0,8. Entre os dois: indeterminado.
- **H2 (direcional, declarada depois de ver os betas).** O alelo de risco da sCJD associa-se a **mais** sulfatídeo no plasma. Teste: sinal da razão de Wald, com IC 95%.
- **H3 (espécies).** Entre as 6 espécies, quais colocalizam (mesmo critério). Pré-declaro a comparação hidroxilada contra não hidroxilada, porque o GAL3ST1 age depois da hidroxilação.
- **H4 (tecido, exploratória).** O mesmo no sulfatídeo cerebral (n = 1.016). Com esse n, só um efeito grande aparece; um nulo aqui não contradiz H1.
- **H5 (especificidade).** Mono, di e triexosilceramida no mesmo locus: se colocalizarem tanto quanto o sulfatídeo, o sinal não é específico da sulfatação. E os outros dois loci da sCJD (PRNP, STX6) contra o sulfatídeo total: espero nenhuma colocalização.
- **H6 (MR).** (a) cis, razão de Wald com o líder do sulfatídeo no GAL3ST1; (b) genome-wide, IVW com instrumentos de sulfatídeo total fora de chr22:30,4–31,5 Mb (p < 5×10⁻⁸, agrupados a r² < 0,001 em 1 Mb), que testa se o nível circulante importa fora do locus. Reporto heterogeneidade e MR-Egger.
- **H7 (camadas).** Comparo PP.H4 da sCJD contra sulfatídeo, contra expressão de GAL3ST1 e, se houver pQTL cerebral, contra proteína, para ver qual camada acompanha melhor o sinal de risco.

## Tentativas de refutação

1. **Mais de um sinal causal:** repetir H1 com coloc.susie e LD do 1000G europeu; se o locus tiver dois sinais, o ABF pode enganar.
2. **Outro gene na região:** listar os genes em ±250 kb e checar se o sinal do sulfatídeo coincide melhor com eQTL de outro gene.
3. **LD, não causa:** conferir se o líder dos dois traços é o mesmo SNP ou só está em LD, e reportar r².
4. **Frequência alélica:** a coluna de frequência do arquivo da sCJD tem 276 SNPs com alelo trocado (registro do repositório); as frequências vêm do 1000G EUR, não desse arquivo.
5. **Controles negativos:** H5 e os outros loci.
6. **Sobreposição de amostras:** Cadby é Busselton (Austrália) e a sCJD é europeia multicêntrica; sobreposição improvável, mas declarada como suposição.

## O que isso não prova

Mesmo com PP.H4 alto: é a mesma variante, não é mediação. Sulfatídeo de plasma não é sulfatídeo de cérebro. E nada aqui mostra que mudar sulfatídeo muda o risco.

## Desvios

Qualquer desvio vai em `EMENDAS.md`, datado, com o que eu já tinha visto quando decidi.
