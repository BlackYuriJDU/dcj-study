# Congelamento do pré-registro

Este commit congela o `PRE_REGISTRO.md` da análise de pleiotropia da sCJD com doenças neurodegenerativas **antes** de qualquer cálculo de FDR condicional ou conjuntivo.

- Escrito em 20/12/2026, antes de baixar os sumários das doenças secundárias.
- Congelado em 21/12/2026. O horário do push deste commit e da tag `prereg-pleiotropia-v1` no GitHub é o registro público de que as regras vieram antes dos resultados.
- Feito antes do congelamento, e permitido pelo próprio pré-registro: download, harmonização e checagem de sobreposição de amostras (scripts abaixo). Nenhum condFDR, conjFDR ou colocalização foi calculado.

| Arquivo | SHA-256 |
|---|---|
| `PRE_REGISTRO.md` | `ae2bd118b3ac3aab839ec4539de3e2f2ba25774307fe9911880fa7614c739a8f` |
| `scripts/harmoniza.py` | `604216bafe67f938c3945c22312f4069f841a8ae62612ebb7fa58843f87b8834` |
| `scripts/sobreposicao.py` | `5bdaa8bff96684ad4181d56b3dc8d3386551dec7f1d2b137ac266d1e1b91cd6a` |

Regras daqui em diante:
- O `PRE_REGISTRO.md` não muda. Qualquer desvio entra como emenda datada em `EMENDAS.md`, com motivo.
- Os resultados vêm em commits posteriores e citam este hash e a tag.
- O mesmo arquivo pode ser registrado no OSF depois, citando o hash.
