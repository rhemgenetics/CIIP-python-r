# Guía Rápida de Bolsillo: Subir tu Reporte Quarto a GitHub

Esta guía resume los pasos mínimos para respaldar y publicar tu reporte reproducible (`.qmd` y `.html`) en GitHub desde **Visual Studio Code**.

---

## Paso 0: Identificación única (solo la primera vez en tu computadora)

Si nunca has usado Git en tu equipo, abre la terminal de VS Code (`Terminal` $\rightarrow$ `New Terminal`) y ejecuta estas dos líneas con tus datos de GitHub:

```bash
git config --global user.name "Tu Nombre"
git config --global user.email "tu_correo_de_github@ejemplo.com"
```

---

## Opción A: Flujo Visual en VS Code (Sin comandos)

1. **Crea el repositorio en la web:** Entra a [github.com](https://github.com), haz clic en **`+`** $\rightarrow$ **New repository**, asígnale un nombre (ej. `reporte-cyp2d6-ciip`), déjalo vacío (sin README) y presiona **Create repository**. Copia la URL que aparece (`https://github.com/tu-usuario/reporte-cyp2d6-ciip.git`).
2. **Inicia Git en tu carpeta:** En VS Code, abre la carpeta donde guardaste tu reporte, ve al icono de **Control de código fuente** en la barra izquierda (`Ctrl + Shift + G`) y haz clic en **Initialize Repository**.
3. **Prepara tus archivos (*Stage*):** Pasa el cursor sobre `reporte_farmacogenomica.qmd` y `reporte_farmacogenomica.html` y haz clic en el símbolo **`+`** de cada uno.
4. **Guarda la versión (*Commit*):** Escribe un mensaje breve en el cuadro de texto superior (ej. `Agrega reporte reproducible CYP2D6`) y haz clic en el botón azul **Commit**.
5. **Sube a GitHub (*Publish / Push*):** Haz clic en **Publish Branch**, inicia sesión en GitHub si el navegador te lo pide y selecciona tu repositorio.

---

## Opción B: Flujo desde la Terminal (Alternativa rápida)

Si prefieres usar la terminal dentro de la carpeta donde está tu reporte:

```bash
# 1. Inicializa el repositorio local y selecciona los dos archivos del entregable
git init
git add reporte_farmacogenomica.qmd reporte_farmacogenomica.html

# 2. Registra la primera versión
git commit -m "Agrega reporte reproducible CYP2D6"

# 3. Conecta con tu repositorio de GitHub y sube los archivos
git branch -M main
git remote add origin [https://github.com/TU-USUARIO/TU-REPOSITORIO.git](https://github.com/TU-USUARIO/TU-REPOSITORIO.git)
git push -u origin main
```

> **Para subir cambios futuros:** Si editas tu `.qmd` y vuelves a renderizar el `.html`, solo ejecuta:
> `git add .` $\rightarrow$ `git commit -m "Actualiza analisis"` $\rightarrow$ `git push`

---

## Extra: Cómo ver tu archivo `.html` renderizado en internet

Por seguridad, GitHub muestra el código fuente de los archivos `.html` en lugar de la página web. Para visualizar tu reporte compilado en cualquier navegador:

* Copia el enlace de tu archivo `reporte_farmacogenomica.html` dentro de GitHub y pégalo inmediatamente después de **`https://htmlpreview.github.io/?`**
* *(Opcional)* Si renombras tu archivo compilado como `index.html` y activas **Settings $\rightarrow$ Pages $\rightarrow$ Branch: main**, GitHub te dará una URL pública permanente.