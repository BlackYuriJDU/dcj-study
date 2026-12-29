# Dados do site

O site [lithofoundation.org](https://lithofoundation.org) lê daqui os achados, a versão, a contagem de testes, as conferências cegas e o gráfico do STX6. O código do site fica em outro repositório.

A cada push na `main`, depois dos testes verdes, o CI (`dados-do-site` em `.github/workflows/ci.yml`) gera `site.json`, grava na branch `site-dados` e pede à Vercel para remontar o site. Se os testes ou a geração falham, o site continua como estava.

| Arquivo | O que é |
|---|---|
| `achados.json` | O texto de cada linha do `FINDINGS.md`, em inglês e português, e os nomes das conferências cegas |
| `gera_dados.py` | Junta os textos com os números do repositório |
| `publica_dados.sh` | Grava o resultado na branch `site-dados`, sem trocar dados novos por antigos |
| `confere_site.sh` | Uma vez por dia (`confere-site.yml`), compara o site no ar com a `site-dados`; se ficou para trás, pede nova montagem e falha se não resolver |

## Quando uma linha do `FINDINGS.md` muda

`tests/test_site_dados.py` falha até o texto do site ser revisto, no mesmo PR:

1. Em `achados.json`, releia e corrija o texto **nas duas línguas**: `short` (título simples), `title` (título técnico), `plain` (explicação para leigos), `number` e `caveat`. Se o título da linha mudou, copie-o para `resultado`.
2. Rode `python3 -I site/gera_dados.py --revisei SLUG`.

Achado novo: acrescente a entrada com `slug`, `grupo`, `resultado` (a primeira célula da linha, igual), `linha_revisada` vazia, `en` e `pt`, e rode o mesmo comando. O `slug` vira endereço público: não mude depois de publicado. Conferência cega nova: acrescente o nome em `conferencias`.

O texto simples não pode afirmar mais que a linha: colocalização é "muito provavelmente a mesma origem", não causa, e a ressalva principal tem de aparecer.
