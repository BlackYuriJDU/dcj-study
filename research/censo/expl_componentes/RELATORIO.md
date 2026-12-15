# Exploração 1 do Trilho B — de onde vem o sinal dos componentes up e down

Plano: [`PLANO.md`](PLANO.md) (sha256 `5d0fb1c85f21bbabe621baff24b51954d7e3c0774cc66d34a7d721d08c6c6c8c`, commit `4cfeb1a`, antes de qualquer cálculo). Rótulo de tudo: `hipotese`.

## Emendas

### Emenda A (2026-12-15) — MQO sem o MDE

Feita antes de ver qualquer resultado da Q2 ou da Q3. A primeira execução parou dentro de `ols_grupo` (script do PR 2): a função sempre calcula o MDE do coeficiente, e esse cálculo falha (`brentq` recebe NaN em 6 DP). A falha depende só do desenho. Com X = [1, grupo], ela ocorre nos dois conjuntos (5 × 9 e 10 × 10), conferido sem a resposta. O MDE do coeficiente não é saída deste plano.

Mudança: a Q2 e a Q3 usam `mqo_grupo`, uma função local com as mesmas fórmulas de `ols_grupo` (coeficiente, IC 95% por t com gl = n − p, p bilateral), sem o MDE. O teste confere que `mqo_grupo` e `ols_grupo` dão o mesmo coeficiente, IC e p num desenho em que `ols_grupo` funciona. O script do PR 2 não foi alterado.

Até esta emenda já tinham rodado sem erro, mas sem nenhum valor impresso ou gravado: a conferência de reprodução (componentes e escores dos PRs 2 e 3b) e a Q1 do conjunto B.
