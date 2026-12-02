# Pendientes para las autoras (versión final, v3)

Cosas que no se pudieron o no correspondía resolver sin intervención humana.

## Decisiones

1. **Autoría y afiliaciones.** El bloque de autores de `main.tex` es provisorio (los tres autores de AMOP 2024,
   con sus afiliaciones de ese artículo); está marcado con `% TODO: confirmar autores y afiliaciones`.
2. **Caso "principal" para `q(ζ)`.** La teoría está escrita para los dos casos (extremo libre, como en AMOP, y
   valor final prescrito, como en el borrador). Los experimentos principales usan el valor prescrito y la
   Sección 7.8 trata el extremo libre. Cambiar cuál se presenta como principal es solo una cuestión de redacción.
3. **Corrección de AMOP 2024.** En el artículo va como Remark 3.5, sin fe de erratas formal. Decidir si además se
   envía una corrección a la revista. Las fórmulas de AMOP afectadas son (38a), (38c), (39a), (40)–(42), (43a), (43c), (44d), (44f) y (44g), más el
   enunciado de `T*` en la Prop. 4 (dice `−2⟨y,θ⟩`; la demostración da `−⟨y,θ⟩`); el origen es la `i` de más en (39a).
4. **Título.** Es una propuesta: "Optimal Control of Optical Solitons in Nematic Liquid Crystals: Regularity of
   the Optimal Control and a Projected Sobolev Gradient Method".
5. **Longitud.** En la versión final el cuerpo termina en la página 35 (unas 34.7 páginas con las Declaraciones) y
   el total, con los apéndices A–E y las referencias, es de 44 páginas (clase `article`, 11 pt). Ya están en
   apéndices el flujo penalizado del borrador, la demostración del lema de la función de corte, la deducción de
   la inversión de `z` para el adjunto y las tablas secundarias. El límite de JOTA no se pudo verificar. Si
   hiciera falta recortar, los candidatos son el experimento del haz gaussiano (§7.7) y las tablas del estudio
   de convergencia (§7.9 y Apéndice D), o pasar los apéndices a material suplementario.

## Datos que faltan

6. **Financiamiento y agradecimientos**: marcador `[To be completed by the authors.]` en "Declarations".
7. **Dirección del repositorio** en "Data and code availability": marcador en el mismo lugar.
8. **Bibliografía** (ver `BIBLIOGRAFIA_VERIFICADA.md`):
   - Borgna–Panayotaros–Rial–Sánchez de la Vega, *Physica D* (2020), "arbitrary deviation angle model": por
     búsqueda web encontramos volumen 408 (repositorio UChile, portal MaRDI), pero la referencia [3] de AMOP 2024
     dice "Physica D 379(30), 1705–1714 (2020)". No lo resolvimos: la entrada lleva solo revista, volumen 408 y
     año. **Confirmar volumen, número de artículo o páginas y DOI.**
   - Mismos autores, *Nonlinearity* 31(4), 1535–1559 (2018): el rango de páginas es el de la referencia [4] de
     AMOP 2024; falta el DOI.
   - Hintermüller–Ito–Kunisch (2002): volumen y páginas son los de la cita habitual pero no se reprodujeron en un
     registro primario.
   - El PDF editorial de AMOP y los cuadernos originales están en la raíz de un repositorio público: revisar los
     derechos de redistribución del PDF (observación O22 del Grupo 2).

## Formato

9. **Plantilla y normas de JOTA.** No hubo acceso a los sitios de Springer ni a CTAN: el artículo está en clase
   `article` con una disposición equivalente (resumen, palabras clave, MSC 2020, declaraciones, referencias
   numéricas). Antes de enviar: pasar el preámbulo a la plantilla oficial `sn-jnl` y confirmar en las
   "Submission guidelines" el límite de páginas, la longitud del resumen (hoy unas 250 palabras), la cantidad de
   palabras clave (hoy 6), el estilo de citas y las declaraciones obligatorias. Detalle en `NORMAS_JOTA.md`.
10. **Códigos MSC 2020** (49K20, 49M05, 35Q55, 35J86, 65K10, 78A60): propuestos, sin verificar contra el catálogo.

## Limitaciones de los resultados numéricos (están dichas en el artículo)

11. La caja periódica `R = 20` (la de los cuadernos originales) no está convergida respecto del tamaño del
    dominio: el valor óptimo cambia 4.3 % al pasar a `R = 40`. Para resultados cuantitativos del problema en
    todo el plano habría que repetir los experimentos con `R ≥ 30` (cuesta entre 2 y 4 veces más).
12. Para `κ ≤ 10⁻⁴` varios problemas no alcanzan la tolerancia con los métodos usados (marcados con asteriscos),
    y la recuperación de un control conocido es solo parcial aun con continuación en κ (error relativo 0.07 con
    κ = 10⁻⁷, sin convergencia por criterio). Un método de segundo orden (Newton semisuave) queda como trabajo
    futuro.
14. La evidencia numérica del teorema de regularidad (§7.6 y §7.8) es de consistencia en tres mallas, no un
    estudio de convergencia; su sensibilidad y sus límites están dichos en el texto.
13. El experimento del haz gaussiano logra solo 18–36 % del cambio de ancho pedido; un funcional adaptado al
    ancho, o celdas más largas, serían variantes naturales.
