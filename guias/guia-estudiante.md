# Guía del estudiante: cómo se entregan los talleres

Los talleres y el proyecto se entregan en GitHub. Cada uno tiene un repositorio **privado** solo
para usted (o para su grupo): nadie más que usted y el profesor puede verlo.

## Semana 1: prepare su cuenta

1. Cree una cuenta en <https://github.com> con su correo `@unal.edu.co`. Use un nombre de usuario
   que pueda mostrar en una hoja de vida.
2. (Opcional, recomendado) Solicite los beneficios de estudiante en
   <https://education.github.com/students>.
3. Reporte su nombre de usuario en el formulario de Moodle.

## Cuando se abre un taller

1. Le llega un correo de invitación al repositorio `taller-NN-...-su_usuario`. Acéptela.
2. En el repositorio está el cuaderno `taller.ipynb`, los datos y las instrucciones (`README.md`).

## Trabajar en Google Colab (no requiere instalar nada)

1. En Colab: *Archivo → Abrir cuaderno → GitHub*. Marque **Incluir repositorios privados**
   (la primera vez Colab le pide autorizar el acceso a GitHub).
2. Escoja su repositorio del taller y abra `taller.ipynb`.
3. Resuelva las celdas marcadas. No cambie los nombres de las variables que pide el enunciado:
   la calificación automática las busca por su nombre.
4. Para entregar: *Archivo → Guardar una copia en GitHub*, escoja **su** repositorio, rama `main`,
   el mismo nombre de archivo `taller.ipynb`, y escriba un mensaje corto. Puede guardar todas las
   veces que quiera; cuenta lo último que haya subido antes de la fecha límite.

## O en su computador, con la terminal

```bash
git clone https://github.com/ORG/taller-01-pandas-su_usuario.git
cd taller-01-pandas-su_usuario
# ... trabaje en taller.ipynb con Jupyter o VS Code ...
git add taller.ipynb
git commit -m "Ejercicios 1 a 4"
git push
```

## Ver su calificación automática

Cada vez que sube cambios, GitHub ejecuta su cuaderno y revisa los resultados. En la pestaña
**Actions** de su repositorio abra la última ejecución y mire el **Summary**: verá qué pruebas pasó,
qué falló y por qué, y una nota provisional. Si una celda da error, aparece ahí.

La nota definitiva la pone el profesor después de leer su trabajo.

## Retroalimentación del profesor

Cuando haya subido su trabajo aparecerá un *Pull Request* llamado **Retroalimentación**, con los
comentarios del profesor sobre su código. **No lo fusione ni lo cierre.** Puede responder los
comentarios ahí mismo.

## Reglas

- No modifique la carpeta `tests/` ni el archivo `.github/workflows/calificacion.yml`. Las notas
  oficiales se calculan con las pruebas del profesor, no con las de su repositorio.
- Si usa un asistente de IA, dígalo en la celda final del taller y explique qué hizo con él. Debe
  poder explicar cada línea que entrega.
