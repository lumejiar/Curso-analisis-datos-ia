# Datos del curso

Descargados el 2026-12-14. Los tres primeros vienen de datos.gov.co (API Socrata) con licencia
Creative Commons Atribución-CompartirIgual 4.0 (CC BY-SA 4.0): se pueden usar y redistribuir
citando la fuente y compartiendo los derivados con la misma licencia.

| Archivo | Filas | Fuente | Contenido |
|---|---|---|---|
| `eva_valle_2006_2018.csv` | 15 774 | Ministerio de Agricultura, *Evaluaciones Agropecuarias Municipales EVA* (datos.gov.co, id `2pnw-mmge`), filtrado a Valle del Cauca (`c_d_dep = 76`) | Área sembrada y cosechada, producción y rendimiento por municipio, cultivo y periodo, 2006–2018 |
| `calidad_agua_rio_cauca.csv` | 2 368 | CVC, *Calidad del agua del Río Cauca* (datos.gov.co, id `d3ft-wu2b`) | Muestreos por estación desde 1998: pH, temperatura, turbiedad, sólidos, DBO, DQO, oxígeno disuelto, nutrientes, metales. Tiene muchos vacíos y algunos valores dudosos: sirve para practicar limpieza |
| `inventario_bovino_vacunacion.csv` | 15 884 | Fondo Nacional del Ganado, *Inventario Bovino y Bufalino Ciclo de Vacunación* (datos.gov.co, id `cea5-4ctf`) | Predios y animales programados y vacunados por municipio, vigencia y ciclo |
| `winequality-red.csv` | 1 599 | UCI Machine Learning Repository, *Wine Quality* (CC BY 4.0). Cortez, P. et al. (2009), *Decision Support Systems* 47(4), 547–553 | Variables fisicoquímicas de vinos tintos portugueses y su calidad sensorial (0–10). Separador `;` |

Para volver a descargar los de datos.gov.co:

```
curl -o eva_valle_2006_2018.csv "https://www.datos.gov.co/resource/2pnw-mmge.csv?\$where=c_d_dep='76'&\$limit=50000"
curl -o calidad_agua_rio_cauca.csv "https://www.datos.gov.co/resource/d3ft-wu2b.csv?\$limit=5000"
curl -o inventario_bovino_vacunacion.csv "https://www.datos.gov.co/resource/cea5-4ctf.csv?\$limit=20000"
```

## Problemas conocidos de los datos (revisados al escribir los cuadernos 01–08)

Se usan en clase para enseñar limpieza; no se corrigieron en los archivos.

**`calidad_agua_rio_cauca.csv`**
- 11 fechas con años imposibles (1193, 1194, 1290).
- 18 filas del 1998-12-19 con la misma fecha y estación y valores distintos; algunas con temperaturas
  de 2 a 4 °C. También hay temperaturas de 0 °C.
- 31 valores de oxígeno disuelto por encima de 15 mg/L (máximo 216): posiblemente porcentaje de
  saturación digitado como concentración. Sin confirmar con la CVC.
- Coma decimal, límites de detección (`<1,94`, `>1000`), marcas de sin dato (`*`, `---`, `N.D`),
  oxígeno con asterisco delante (`*5,85`, significado desconocido), una turbiedad `55g`.
- Coliformes en notaciones mezcladas (`2.4*10E4`, `>2,40E+08`); el cuaderno 06 lee `2.4*10E4` como
  2,4 × 10⁴ y usa 1 000 NMP/100 mL como umbral para riego: revisar.
- Nombres de estación con espacios dobles y variantes que no se deben fusionar sin consultar
  («ANTES INTERCEPTOR» / «… SUR», «VIJES LA TORRE» / «VIJES»).

**`eva_valle_2006_2018.csv`**
- 2006 solo tiene el periodo 2006B y 2018 no tiene 2018B: los extremos de las series anuales están
  incompletos.
- 803 filas cuyo rendimiento difiere en más de 0,5 t/ha de producción / área cosechada (75 % con
  5 ha o menos: áreas redondeadas). 32 filas con producción y área cosechada cero. Una con área
  cosechada mayor que la sembrada (yuca, Alcalá, 2008).
- Medianas municipales de rendimiento de frijol exactamente 1,00 t/ha de 2010 a 2017 (probablemente
  valores estimados).
- Los nombres de municipio coinciden con el inventario bovino en 31 de 42 si no se normalizan
  tildes y nombres (BUGA / GUADALAJARA DE BUGA).

**`inventario_bovino_vacunacion.csv`**
- Bogotá escrita de tres formas; municipios con «0» en lugar de «O» («PIENDAMÓ 0 TUNÍA»).
- La vigencia viene como decimal; 2026 solo tiene el ciclo I.
- Cobertura de bufalinos = 0 cuando no había bufalinos programados (5 811 filas): en realidad no está
  definida.
