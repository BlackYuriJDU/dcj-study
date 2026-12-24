# Guía para invitados — el proyecto en palabras sencillas

[English](../en/guests.md) · [Português](../pt-BR/convidados.md) · **Español** · [← volver al README](../../README.es.md) · otras guías: [científicos](cientificos.md), [desarrolladores](desarrolladores.md)

No hace falta saber ciencia. Cinco minutos.

## ¿De qué enfermedad hablamos?

La enfermedad de Creutzfeldt-Jakob es una enfermedad rara del cerebro. Cada año la padecen una o dos personas de cada millón. La causa una proteína del cerebro, llamada proteína priónica, que se pliega con la forma equivocada y hace que otras copias también se plieguen mal. Avanza rápido y, hoy, no tiene cura. La mayoría de los casos aparecen sin causa conocida; los médicos los llaman "esporádicos".

## ¿Qué habían descubierto ya otros científicos?

En 2020, un gran equipo internacional comparó el ADN de unas 4,000 personas que tuvieron la enfermedad con el de unas 13,500 que no la tuvieron. Encontraron tres lugares de nuestro ADN donde pequeñas diferencias se relacionan con un riesgo mayor o menor. Uno está cerca de un gen llamado **STX6**. Publicaron un resumen de sus resultados de forma abierta, para que cualquiera pudiera comprobarlos.

## ¿Qué hizo este proyecto?

Revisó su trabajo, de forma independiente y desde cero:

- Descargó los datos públicos y confirmó que estaban completos y sin daños.
- Rehízo los cálculos por su cuenta, en lugar de confiar en herramientas ya hechas, y luego comparó sus respuestas con las herramientas estándar para asegurarse de que coinciden.
- Encontró los mismos tres lugares del ADN, con la misma fuerza, sin que nadie le dijera dónde buscar.
- Hizo una pregunta más: ¿la señal de riesgo cerca de STX6 es la misma que cambia cuánto se "enciende" STX6 en el cerebro? Con unas 2,009 muestras de cerebro (algunas personas dieron más de una), la respuesta es: muy probablemente sí (una nota de 0.98 sobre 1).
- También revisó dos estudios públicos más pequeños, uno de tejido cerebral y otro de sangre.

## ¿Es un descubrimiento nuevo?

No, y el proyecto lo dice con claridad. Otros equipos ya habían llegado a la conclusión sobre STX6. El valor aquí es otro: mostrar que alguien de fuera puede comprobar resultados públicos importantes, paso a paso, y obtener las mismas respuestas.

## El error, y por qué queda registrado

Una versión anterior de este proyecto decía lo contrario sobre STX6. Era falso. La causa fue un pequeño error en una fórmula, como multiplicar por el número equivocado en medio de una cuenta larga. Cuando se encontró, se corrigió, se volvió a comprobar con la herramienta estándar y se anotó abiertamente en un archivo de correcciones ([`CORRECOES.md`](../../CORRECOES.md)). Esconder un error haría que todos los demás números fueran menos fiables; mostrarlo los hace más fiables.

## Lo que esto **no** significa

- No significa que STX6 *cause* la enfermedad. Significa que la misma diferencia en el ADN se relaciona con el riesgo de la enfermedad y con la actividad de STX6. Es una pista, no una prueba.
- No es consejo médico y no dice nada sobre el riesgo de ninguna persona en concreto.
- Todavía no lo han revisado otros expertos (revisión por pares).

## ¿Por qué confiar?

Las comprobaciones automáticas protegen las principales afirmaciones numéricas del proyecto. Los scripts de cálculo se vuelven a ejecutar o se comparan con los informes generados, y los valores de correlación GTEx que aparecen en la guía científica se contrastan con el análisis de sensibilidad. Si un resultado comprobado o un registro de evidencia no coincide, CI falla. Esto no significa que cada frase tenga su propia aserción numérica; significa que los resultados centrales cubiertos explícitamente por las pruebas cuentan con salvaguardas automáticas.

## Palabras que pueden aparecer

| Palabra | Significado |
|---|---|
| ADN | El libro de instrucciones dentro de cada célula |
| Gen | Un "capítulo" de ese libro, con las instrucciones de un producto |
| GWAS | Un estudio que compara el ADN de personas con y sin una enfermedad |
| Expresión | Cuánto está encendido un gen |
| Colocalización | Una prueba para saber si dos señales vienen de la misma diferencia en el ADN |
| Revisión por pares | La comprobación por expertos independientes antes de la publicación formal |

¿Quieres más detalle? Lee la [guía científica](cientificos.md). ¿Te interesa el código? Lee la [guía para desarrolladores](desarrolladores.md).
