# ECC Variante B — curvas pequeñas y Pollard rho

Repositorio reproducible de la **Variante B**: selección de curvas elípticas pequeñas, resolución experimental del ECDLP con **Pollard rho y detección de ciclos de Floyd**, y comparación de tiempos para 24, 32 y 40 bits.

**Autores:** Sergio Mario Morales Martinez · Christian Bustos Betancur

> **Uso educativo.** Las curvas empleadas son deliberadamente pequeñas y **no** son adecuadas para proteger información real.

## Contenido del repositorio

```text
ECC_Variante_B_repositorio/
├── README.md
├── requirements.txt
├── setup_ubuntu.sh
├── .gitignore
├── src/
│   └── ecc_variante_b.py          # Experimento ejecutable por terminal
├── notebooks/
│   └── ECC_Variante_B_Colab.ipynb # Notebook independiente para Colab
├── docs/
│   └── Colab_exportado_original.pdf # Material fuente facilitado por el equipo
├── informe/
│   ├── Informe_ECC_Variante_B_3pag.pdf
│   └── Informe_ECC_Variante_B.tex
└── resultados_referencia/
    ├── resultados_del_pdf_original.csv
    └── comparacion_del_pdf_original.csv
```

La carpeta `resultados/` aparece **al ejecutar** el script: contiene las curvas seleccionadas, las mediciones y la gráfica. No es necesario obtener otros archivos de datos para realizar el experimento.

## Requisitos

- Python **3.10 o superior**.
- **PARI/GP**, ejecutable `gp`, para calcular órdenes de curvas y seleccionar puntos.
- Las bibliotecas Python indicadas en `requirements.txt`: `pandas` y `matplotlib`.
- Recomendamos **Ubuntu/Debian o Google Colab**. Docker no es necesario: se suministra un script de instalación.

## Opción A — Reproducir en Ubuntu/Debian

Desde la carpeta raíz de este repositorio:

```bash
bash setup_ubuntu.sh
./.venv/bin/python src/ecc_variante_b.py
```

El comando por defecto **genera las tres curvas**, ejecuta la demostración de 24 bits con `k=1337` y efectúa **cinco ataques por tamaño**, es decir, 15 ataques en total.

Prueba rápida, con una sola repetición sobre 24 bits:

```bash
./.venv/bin/python src/ecc_variante_b.py --bits 24 --repeticiones 1
```

Para escoger más tamaños o cambiar ensayos:

```bash
./.venv/bin/python src/ecc_variante_b.py --bits 24 32 40 --repeticiones 5
```

## Opción B — Ejecutar directamente en Google Colab

1. Abre [Google Colab](https://colab.research.google.com/).
2. Sube `notebooks/ECC_Variante_B_Colab.ipynb` con **Archivo → Subir cuaderno**.
3. Ejecuta **Entorno de ejecución → Ejecutar todas**. El propio notebook instala `pari-gp`, incluye el algoritmo y muestra las tablas y la gráfica; no necesita clonar este repositorio.

## Qué hace el código

1. Para cada tamaño de `p` (24, 32 y 40 bits), escoge el primo inicial con `nextprime(2^(bits-1)+2026)` y busca coeficientes `a,b` hasta hallar una curva no singular con `N=2n` y `n` primo.
2. Comprueba la cota de Hasse, calcula `N` mediante `ellcard` y selecciona un punto generador `P` de orden `n`. El **cofactor** es `h=N/n=2`.
3. Para la demostración fija `k=1337`, construye `Q=kP` y ejecuta Pollard rho sin pasarle `k`.
4. Pollard rho crea **ocho saltos pseudoaleatorios**, utiliza `j=x(R) mod 8` para elegir el salto y emplea Floyd (tortuga: un salto; liebre: dos) para encontrar una colisión.
5. Si la colisión es útil, despeja `k` mediante aritmética modular. **Comprueba** `Q=kP` y contrasta los puntos con PARI/GP; no emplea una función de logaritmo discreto para resolverlo.
6. Para cada curva, ataca cinco secretos elegidos mediante semillas fijas, registra tiempos y muestra **medianas** y gráfica logarítmica.

## Resultados originales de referencia

Valores consignados en el **PDF del Colab facilitado por el equipo**. No son tiempos garantizados para otra computadora.

| Tamaño de `p` | Orden primo `n` | Saltos de Floyd (mediana) | Tiempo (mediana) | Recuperados |
|---|---:|---:|---:|---:|
| 24 bits | 4.194.863 | 8.469 | 0,0410 s | 5/5 |
| 32 bits | 1.073.779.981 | 61.146 | 0,3812 s | 5/5 |
| 40 bits | 274.877.373.707 | 1.883.295 | 8,4721 s | 5/5 |

Los datos están en `resultados_referencia/`. El script genera **mediciones nuevas** y las guarda por separado, para no confundir las cifras originales con un experimento posterior.

El costo esperado del ataque es del orden de **O(√n)** bajo la heurística de comportamiento pseudoaleatorio. Como `n` aumenta aproximadamente 256 veces cada ocho bits, el trabajo esperado aumenta cerca de **16 veces**, pero los tiempos medidos varían por la aleatoriedad del recorrido y el entorno de ejecución.

## Archivos que se producen

```text
resultados/
├── curvas.csv             # p, a, b, N, n, h, P para cada curva
├── ensayos.csv            # Todas las mediciones, semillas y verificaciones
├── resumen.csv            # Medianas por tamaño y cantidad de éxitos
└── grafica_tiempos.png    # Gráfica de los tiempos
```

## Reproducibilidad y limitaciones

- La elección de `p,a,b` sigue una búsqueda determinista; la selección de `P` usa la semilla `42000+bits` en PARI/GP.
- La demostración de 24 bits usa la semilla `2026`. Las pruebas usan las semillas `bits*1000+repetición` para el secreto y `bits*2000+repetición` para Pollard rho.
- Una misma semilla permite reproducir las **elecciones pseudoaleatorias**; **no** asegura tiempos de CPU idénticos.
- Pollard rho tiene tiempo variable y un límite de 12 intentos por prueba. Un fallo al superar ese límite no debe confundirse con una clave recuperada incorrectamente.
- Solo se prueban tamaños pequeños y cinco repeticiones; las medianas ilustran la tendencia, no una estimación precisa de rendimiento para curvas de uso real.

## Entregables académicos

- `informe/Informe_ECC_Variante_B_3pag.pdf`: informe académico de **tres páginas**, con metodología, resultados y análisis.
- Este repositorio, incluido su `README.md` y código reproducible.
- `docs/Colab_exportado_original.pdf`: exportación de diez páginas que sirvió de fuente para reconstruir los archivos ejecutables. **No sustituye** el informe de tres páginas.

**Procedencia:** el script y el notebook fueron reconstruidos a partir de la exportación PDF suministrada; si existe el `.ipynb` original, conviene conservarlo también como material fuente al publicar el repositorio.
