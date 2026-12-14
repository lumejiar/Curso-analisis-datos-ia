# Guía del proyecto

El proyecto vale el 40 % de la nota. Es un análisis de datos completo y reproducible sobre un
problema real de su área, entregado en un repositorio privado de GitHub creado a partir de la
plantilla `proyecto/plantilla/`.

## Las dos versiones del curso

| | Especialización | Pregrado |
|---|---|---|
| Quién | Individual (o en el grupo de *Proyecto integrador I*, si el profesor lo autoriza) | Grupos de 2 o 3, preferiblemente de carreras distintas |
| Problema y datos | Los de su **Proyecto integrador I**: este proyecto es el análisis de datos de ese problema | Propuestos por el grupo: datos abiertos o de un grupo de investigación |
| Alcance del modelo | Un primer modelo de regresión o clasificación bien evaluado. Si el problema no lo admite, un análisis comparativo bien sustentado | Comparar al menos dos modelos (p. ej. lineal y bosque aleatorio) y, si aplica, un análisis no supervisado |
| Producto final | Informe reproducible y presentación de 10 minutos | Informe reproducible, una visualización interactiva o tablero sencillo y presentación de 10 minutos |

## Entregas

| Entrega | Especialización | Pregrado | Peso | Qué se sube |
|---|---|---|---|---|
| 1. Datos y pregunta | semana 4 | semana 4 | 5 % | README completo: pregunta, fuente y licencia de los datos, datos crudos |
| 2. Limpieza y exploración | semana 10 | semana 8 | E: 15 % · P: 10 % | `01-limpieza.ipynb` y `02-exploracion.ipynb` |
| 3. Modelo | semana 14 | semana 13 | 10 % | `03-modelo.ipynb` |
| 4. Informe y presentación | semana 16 | semana 16 | E: 10 % · P: 15 % | `informe/` y presentación oral |

Cada entrega recibe comentarios en el Pull Request de retroalimentación la semana siguiente.

## Qué hace bueno a un proyecto

- **Una pregunta concreta.** "¿Qué municipios del Valle aumentaron su rendimiento de caña entre
  2007 y 2018 y con qué se relaciona?" es un proyecto; "analizar la agricultura del Valle" no.
- **Datos con origen.** Toda tabla tiene su fuente, fecha de descarga y licencia en el README. Si los
  datos vienen de un grupo de investigación o una empresa, hay permiso escrito de uso. No se suben
  datos personales (Ley 1581 de 2012).
- **Limpieza documentada.** Cada decisión (eliminar filas, imputar, cambiar unidades) está escrita y
  justificada en el cuaderno, con cuántas filas afecta.
- **Gráficos que responden preguntas.** Cada figura tiene título, ejes con unidades y una frase que
  dice qué muestra.
- **Evaluación honesta del modelo.** Datos de prueba que el modelo no vio, una línea base para
  comparar (p. ej. predecir siempre la media) y una lectura de dónde se equivoca.
- **Reproducible.** La verificación automática del repositorio ejecuta todos los cuadernos en orden.
  Si falla, el profesor no puede reproducir el análisis.

## Rúbrica de la entrega final (sobre 5.0)

| Criterio | Peso | 5.0 | 3.0 | 1.0 |
|---|---|---|---|---|
| Pregunta y contexto | 10 % | Pregunta concreta, útil para el sector, con su contexto | Pregunta amplia o poco conectada con los datos | Sin pregunta clara |
| Datos y limpieza | 20 % | Fuentes y licencias completas; cada decisión de limpieza justificada y cuantificada | Limpieza correcta pero sin justificar | Datos sin fuente o limpieza a mano |
| Exploración y visualización | 20 % | Gráficos bien escogidos y rotulados, cada uno con su lectura | Gráficos correctos sin interpretación | Gráficos ilegibles o que no responden nada |
| Modelo y evaluación | 20 % | Modelo adecuado, evaluado en datos de prueba contra una línea base, con lectura de errores | Modelo ajustado sin línea base o evaluado en entrenamiento | Sin evaluación |
| Conclusiones y limitaciones | 10 % | Responde la pregunta y dice qué no se puede concluir | Conclusiones que exceden lo que muestran los datos | Sin conclusiones |
| Reproducibilidad y código | 10 % | Todos los cuadernos corren en la verificación automática; código legible | Corren con ajustes menores | No corren |
| Presentación | 10 % | Clara, en 10 minutos, todos responden preguntas | Se pasa del tiempo o solo uno domina el tema | Lectura de diapositivas |

En la presentación cualquier integrante puede ser preguntado por cualquier parte del trabajo. El
uso de asistentes de IA se declara en el README.
