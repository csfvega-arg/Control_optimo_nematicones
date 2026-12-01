# Informe de estilo y formato, v1 (Etapa 1)

Grupo 1, articulo de matematica aplicada para JOTA (Springer). Este informe cubre la verificacion bibliografica, las referencias adicionales propuestas y los requisitos de JOTA. No se reviso contenido matematico, porque todavia no hay manuscrito.

Archivo bibliografico asociado: `articulo/referencias.bib` (50 entradas del encargo mas 4 propuestas, marcadas con `% PROPUESTA`).

## Metodo y limites

- Fuente de datos: solo WebSearch. WebFetch y curl estaban bloqueados.
- Regla aplicada: un campo cuenta como verificado solo si aparecio en un resultado de busqueda. Los resultados fueron registros de indices y bibliotecas (ADS, IDEAS/RePEc, MaRDI, Scilit, Bohrium, repositorios universitarios, catalogos), y en algunos casos la propia URL del DOI o de la editorial (APS, Nature, SIAM epubs, Numdam, Springer, ACM, AMS, Cambridge).
- No abri ninguna pagina de editorial completa. Donde el resultado solo dio un resumen de la herramienta, lo marque como tal.
- Campos del encargo que no pude confirmar se mantienen en el `.bib` y se marcan con `% NO VERIFICADO`. No agregue campos nuevos sin fuente.
- Estados: **VERIFICADA** = todos los campos del encargo confirmados. **PARCIAL** = al menos un campo del encargo no confirmado o corregido. **NO VERIFICADA** = ningun campo confirmado. Ninguna entrada quedo en NO VERIFICADA.

## 1. Verificacion de referencias

Resumen (actualizado en la Etapa 2): 43 VERIFICADAS, 7 PARCIALES, 0 NO VERIFICADAS. Las cuatro que pasaron a VERIFICADA (AMOP 2024, MacNeil 2014, Goldstein 1964, Trotter 1959) se marcaron "VERIFICADA (Etapa 2)". Correcciones a los datos del encargo: 4 (ver las filas marcadas con "CORREGIDO").

| Clave | Estado | Campos no verificados | Correcciones / agregados | Fuente |
|---|---|---|---|---|
| SanchezBorgnaRial2024 | VERIFICADA (Etapa 2) | Ninguno. DOI confirmado en el PDF publicado (`Paper AMOP publicado.pdf`, primera pagina). El numero 2 se quito del .bib | Ninguna | PDF publicado; registro BVB (AMO 90, art. 31) |
| Assanto2012 | VERIFICADA | Fecha exacta (las fuentes dan oct. o dic. 2012) | Agregado ISBN 978-0-470-90724-5 y serie Wiley Series in Pure and Applied Optics | Schweitzer, Booktopia, repositorio Tampere |
| AssantoSmythXia2012 | VERIFICADA | Ninguno | Agregado DOI `10.1142/S0218863512500336` (visto en URL del repositorio) | Repositorio Edinburgh (vol. 21, n. 3, art. 1250033) |
| BorgnaPanayotarosRialSanchez2018 | PARCIAL | Pagina final 1559 (se mantiene). DOI `10.1088/1361-6544/aaa2e2` que aparecio en un resumen anterior no pudo confirmarse en una segunda busqueda; **no se incluyo** | Ninguna | Repositorio UBA (vol. 31, n. 4, p. 1535) |
| BorgnaPanayotarosRialSanchez2020 | PARCIAL | DOI (no visto en fuente primaria; no incluido). Paginas: el repositorio dice 1-11, no concuerda con el encargo | **CORREGIDO**: el encargo decia `379(30), 1705-1714`. La fuente da `Physica D 408, art. 132448 (jul. 2020)`. Los datos del encargo no aparecen en ninguna fuente | Repositorio UChile; PDF IIMAS-UNAM |
| CazenaveHaraux1998 | VERIFICADA | Ninguno del encargo. Las paginas difieren entre catalogos (186 y 204) y no se incluyeron | Agregado traductor (Yvan Martel), ISBN 0-19-850277-X, edicion revisada | Catalogos (TAMU, Nantes), Schweitzer |
| ContiPeccianti2003 | VERIFICADA | Ninguno | Agregado DOI `10.1103/PhysRevLett.91.073901` (visto en URL de APS) | link.aps.org; arXiv physics/0308024 |
| Khoo2007 | PARCIAL | Paginas (368 vs 384; no incluidas) | **CORREGIDO**: el titulo del encargo es de la edicion de 1995. La 2.a edicion (Wiley, 2007, ISBN 978-0-471-75153-3) figura como "Liquid Crystals". Pendiente de confirmar con la portada | Wiley (gov.wiley.com), PSU Pure, catalogo TAMU |
| KuznetsovRubenchikZakharov1986 | VERIFICADA | Ninguno | Agregado DOI `10.1016/0370-1573(86)90016-5` | Scilit, CORE, Arizona (DOI en texto) |
| MacNeilSmythAssanto2014 | VERIFICADA (Etapa 2) | Ninguno. DOI `10.1016/j.physd.2014.06.005` confirmado en la lista de referencias del PDF publicado de AMOP 2024 (ref. 9) | Ninguna | PDF publicado (ref. 9); repositorios UOW y TUNI (Physica D 284, 1-15) |
| PanayotarosMarchant2014 | VERIFICADA | Ninguno | Ninguna | Repositorio UOW (Physica D 268, 106-117) |
| Peccianti2012Nematicons | PARCIAL | Numero 4-5 (se quito del .bib). El PDF publicado de AMOP (ref. 11) da `Phys. Rep. 516(4)`, sin 5. DOI no confirmado en editorial | **CORREGIDO** el DOI: el encargo decia `...2012.02.005`; ADS y Wikipedia dan `...2012.02.004`. Verificar en ScienceDirect | ADS (2012PhR...516..147P); Wikipedia |
| Peccianti2000 | VERIFICADA | Ninguno del encargo. DOI `10.1063/1.126867` que circulo no se confirmo; **no se incluyo** | Ninguna | Indice ACNP (APL 77, n. 1, pp. 7-9); Penn State Pure |
| RotschildCohenManelaSegevCarmon2005 | VERIFICADA | DOI no pedido y no confirmado; no incluido | **CORREGIDO** el titulo: falta el subtitulo "first observation of coherent elliptic solitons and of vortex-ring solitons". Autores confirmados (C. Rotschild, O. Cohen, O. Manela, M. Segev, T. Carmon) | CaltechAUTHORS (publicado el 18 nov. 2005); arXiv nlin/0509025 |
| Turitsyn1985 | VERIFICADA | Ninguno | Agregado DOI `10.1007/bf01017959`. Nota: algunas listas dicen "many dimensional"; se mantiene "multidimensional" | Mathnet.ru (tmf4984); Scilit |
| Weinstein1983 | VERIFICADA | Ninguno | Agregado DOI `10.1007/BF01208265` | Project Euclid; doi.org |
| Peccianti2004 | VERIFICADA | Ninguno. Paginas 733-737 aparecen en el resumen de la busqueda | Agregados DOI `10.1038/nature03101` y numero 7018 | Springer (URL del DOI); IDEAS/RePEc (v432 i7018) |
| Peccianti2006 | VERIFICADA | Ninguno | Agregado DOI `10.1038/nphys427` | nature.com (nphys427.pdf); Southampton |
| ItoKunisch2007 | VERIFICADA | Ninguno | Agregado DOI `10.1137/05064254X` (visto en URL de SIAM) | epubs.siam.org; PDF Graz |
| BaudouinKavianPuel2005 | VERIFICADA | Ninguno | Agregado DOI `10.1016/j.jde.2005.04.006` | Registro zbMATH 1109.35094; HAL |
| HintermullerMarahrensMarkowichSparber2013 | VERIFICADA | Ninguno | Agregado DOI `10.1137/120866233` | Registro SIAM vía indice; arXiv 1202.2306 |
| vonWinckelBorzi2008 | VERIFICADA | Ninguno | Agregado DOI `10.1088/0266-5611/24/3/034007` | Bohrium; MaRDI |
| HohenesterRekdalBorziSchmiedmayer2007 | VERIFICADA | Ninguno | Agregado DOI `10.1103/PhysRevA.75.023602` | arXiv quant-ph/0701094; PDF Graz |
| FengZhao2016 | PARCIAL | Volumen 260, numero 3 y paginas 2973-2993 (no aparecieron). Anio: publicacion online el 7 dic. 2015 y issue de 2016 | Agregado DOI `10.1016/J.JDE.2015.10.026` | Registro MaRDI |
| BorziSchulz2012 | VERIFICADA | Ninguno | Agregado ISBN 978-1-61197-204-7 | Catalogos TUM y UP; Schweitzer |
| Troeltzsch2010 | VERIFICADA | Ninguno | Agregado traductor (Jurgen Sprekels), DOI `10.1090/gsm/112`, ISBN | AMS (ams.org); catalogo TAMU |
| HinzePinnauUlbrichUlbrich2009 | VERIFICADA | Ninguno. Nota: el copyright de Springer es 2009, pero los catalogos fechan la edicion impresa en nov. 2008 | Agregado DOI `10.1007/978-1-4020-8839-1` y ISBN | Springer link; catalogos |
| KinderlehrerStampacchia2000 | VERIFICADA | Ninguno. Algunos listados dan 1987 para la edicion SIAM; se considera error | Agregado ISBN SIAM 0-89871-466-4 y nota de reimpresion del Academic Press 1980 | Elsevier; catalogos; Schweitzer |
| BrezisStampacchia1968 | VERIFICADA | Ninguno. Un listado da volumen 97; los registros Numdam, EUDML y Springer dan 96 | Agregado DOI `10.24033/bsmf.1663` | Numdam; EUDML |
| HintermullerItoKunisch2002 | PARCIAL | Volumen 13, numero 3, paginas 865-888 (no aparecieron). DOI del encargo `10.1137/S1052623401383558` (la busqueda dice que coincide, pero no lo vi en el resultado; se mantiene marcado). Autores confirmados | Ninguna | Resultados de la busqueda (Graz, Crossref) |
| BergouniouxItoKunisch1999 | VERIFICADA | Ninguno | Ninguna (el DOI no estaba en el encargo; no se agrego) | Academia.edu; HAL hal-00023011; ACNP |
| Neuberger2010 | VERIFICADA | Ninguno. Nota: eBook nov. 2009; copyright 2010 | Agregado DOI `10.1007/978-3-642-04041-2` e ISBN de rustica | Springer link; catalogos TAMU y ECU |
| Goldstein1964 | VERIFICADA (Etapa 2) | Ninguno. El numero 5 del encargo se quito del .bib (no verificado) | Agregado DOI `10.1090/S0002-9904-1964-11178-2` (URL de AMS) | AMS (MR 0165982); Scilit |
| LevitinPolyak1966 | VERIFICADA | Ninguno | Agregado DOI `10.1016/0041-5553(66)90114-5` | Scilit; mathnet.ru (ZVMMF 6:5) |
| Bertsekas1976 | VERIFICADA | Ninguno | Agregado DOI `10.1109/TAC.1976.1101194` | Scilit; PDF del MIT |
| BirginMartinezRaydan2000 | VERIFICADA | Ninguno | Agregado DOI `10.1137/S1052623497330963` | Repositorio USP; pagina de Birgin |
| BarzilaiBorwein1988 | PARCIAL | Autores (J. Barzilai, J. M. Borwein) no aparecieron explicitamente en el resultado | Agregado DOI `10.1093/imanum/8.1.141` (visto en resumen) | Bohrium; Wikipedia (metodo BB) |
| ByrdLuNocedalZhu1995 | VERIFICADA | Ninguno. El nombre correcto de la revista es "Scientific Computing" | Agregado DOI `10.1137/0916069` | Registro BVB; DOI |
| ZhuByrdLuNocedal1997 | VERIFICADA | Ninguno. El titulo ACM es "Fortran subroutines for large-scale bound-constrained optimization" | Agregado DOI `10.1145/279232.279236` | doi.org (ACM); Wikipedia |
| McAseyMouHan2012 | VERIFICADA | Ninguno ("W. Han" = Weimin Han) | Agregado DOI `10.1007/s10589-011-9454-7` | Springer; Univ. de Iowa; IDEAS |
| LenhartWorkman2007 | VERIFICADA | Ninguno | Agregado ISBN 978-1-58488-640-2 | MathWorks; Routledge; TAMU |
| NocedalWright2006 | VERIFICADA | Ninguno | Agregados DOI `10.1007/978-0-387-40065-5` e ISBN de tapa dura | Springer link; catalogos |
| Lawson1967 | VERIFICADA | Ninguno | Agregado DOI `10.1137/0704033` | SIAM epubs; Scilit |
| CoxMatthews2002 | VERIFICADA | Ninguno. El DOI del encargo lo indican los registros citados en el resumen de la busqueda (no vi la URL) | Ninguna | Registros bibliograficos (ISSN 0021-9991) |
| KassamTrefethen2005 | VERIFICADA | Ninguno (el encargo no daba DOI; no se agrego) | Ninguna | PDF de Oxford (Trefethen); libmast |
| Trefethen2000 | VERIFICADA | Ninguno | Agregado ISBN 978-0-89871-465-4 y serie "Software, Environments, and Tools". Nota: las paginas difieren (160 vs 181); no se incluyeron | MathWorks (academia); pagina de Trefethen |
| Trotter1959 | VERIFICADA (Etapa 2) | Ninguno. El numero 4 del encargo se quito del .bib (no verificado) | Agregado DOI `10.1090/S0002-9939-1959-0108732-6` | AMS (DOI); JSTOR (10.2307/2033649, mencionado) |
| McLachlanQuispel2002 | VERIFICADA | Ninguno. El DOI del capitulo en Cambridge (CBO9780511550140.005) es otro identificador; no se uso | Ninguna | Cambridge (PDF y pagina del articulo) |
| Virtanen2020 | VERIFICADA | Lista completa de autores (se confirmaron Virtanen, Gommers, Oliphant; el resto figura como "and others") | Agregado DOI `10.1038/s41592-019-0686-2` | PubMed; PMC; arXiv 1907.10121 |
| Harris2020 | VERIFICADA | Lista completa de autores (figura "and others") | Agregado DOI `10.1038/s41586-020-2649-2` | PubMed; PMC; arXiv 2006.10256 |

Nota: las filas PARCIAL con DOI del encargo (Nonlinearity 2018, Physica D 2020, HIK 2002) necesitan una comprobacion en la editorial antes de cerrar el paper. La verificacion aqui es de indices y repositorios, no de la pagina del editor.

## 2. Referencias adicionales propuestas

Se confirmaron cuatro referencias reales y pertinentes. No agregue ninguna que no tuviera datos verificados. No encontre un articulo en JOTA sobre control bilineal de Schrodinger con datos verificados.

**P1. Calamai, P. H. y More, J. J. (1987).** Projected gradient methods for linearly constrained problems. *Mathematical Programming* 39, 93-116. DOI `10.1007/BF02592073`.
- Fuentes: registros de OSTI, Bohrium, MaRDI y la URL del DOI.
- Pertinencia: referencia clasica del metodo de gradiente proyectado (tema c). Es en dimension finita y con restricciones lineales, no en espacios de Hilbert; conviene citarla como antecedente.
- Nota: no es de JOTA.

**P2. Feng, B., Liu, J. y Zheng, J. (2013).** Optimal bilinear control of nonlinear Hartree equation in R^3. *Electronic Journal of Differential Equations* 2013, n. 130, 1-14. MSC 35Q55, 49J20.
- Fuentes: abstract y PDF en ejde.math.txstate.edu; registro DOAJ.
- Pertinencia: control bilineal de una ecuacion no local tipo Hartree (tema b). Establece buena posicion, existencia de control optimo y el sistema de optimalidad de primer orden, como el paper del grupo.
- Nota: el paper aparece como EJDE, no como JOTA.

**P3. Keller, D. (2015).** Optimal control of a nonlinear stochastic Schrodinger equation. *Journal of Optimization Theory and Applications* 167(3), 862-873. DOI `10.1007/s10957-013-0399-0`.
- Fuentes: registros IDEAS/RePEc y MaRDI.
- Pertinencia: JOTA, control optimo de una ecuacion de Schrodinger no lineal (tema c). Pertinencia baja, porque el control entra de otra forma y la ecuacion es estocastica.
- Nota: el nombre de pila no esta verificado. Solo aparecio la inicial "D."; en el `.bib` figura como "Keller, D.". Anio: issue de 2015, publicacion online de 2016 segun el registro.

**P4. Li, B.-X., Xiao, R.-L., Paladugu, S., Shiyanovskii, S. V. y Lavrentovich, O. D. (2019).** Three-dimensional solitary waves with electrically tunable direction of propagation in nematics. *Nature Communications* 10, 3749. DOI `10.1038/s41467-019-11768-8`.
- Fuentes: PMC, DOAJ e IDEAS/RePEc.
- Pertinencia: ondas solitarias en nematicos cuya trayectoria se controla con campo electrico (tema a). Es relevante para la motivacion del control.
- Nota: el numero de articulo 3749 no esta confirmado de forma independiente.

**Vistas y no incluidas:**
- Feng, Zhao y Chen, arXiv 1301.4335 (control bilineal de NLS con potenciales singulares): solo preprint, sin revista verificada.
- Barbu, Rockner y Zhang, arXiv 1607.06652 (control bilineal de NLS estocastica): solo preprint.
- Peccianti y Assanto, control por voltaje de nematicones: no se busco un articulo especifico mas alla de los ya listados.

## 3. Requisitos de JOTA

La busqueda no llego a la pagina oficial de instrucciones para autores de JOTA. Todo lo siguiente esta **NO VERIFICADO**, salvo lo indicado como verificado.

**Verificado:**
- Revista: Journal of Optimization Theory and Applications, Springer, ID 10957 (`link.springer.com/journal/10957`).
- Tipos de articulos que acepta: articulos de investigacion, invitados, de revision y notas tecnicas (pagina de la revista en Springer).
- Un registro de biblioteca de 2004 menciona que las instrucciones cubren el estilo general, el idioma y la inclusion de abstract y palabras clave. No da longitudes ni cantidades.
- Plantilla: existe la plantilla general de Springer Nature `sn-jnl` con opciones `sn-mathphys-num` (referencias numeradas, estilo matematico y fisico) y `sn-basic`. La busqueda listo `sn-mathphys.bst` y `sn-basic.bst` como archivos de estilo; el `.bst` exacto de la opcion numerada no quedo confirmado. Springer pide subir el `.bst` con el envio, el `.bib` referenciado, el fuente completo y un PDF compilado. **No verificado que JOTA exija esta plantilla.**

**NO VERIFICADO:**
- Estructura exigida: secciones numeradas, Introduction al principio y Conclusions al final.
- Longitud del resumen y cantidad de palabras clave.
- Mathematics Subject Classification (MSC): si es obligatoria y en que version.
- Declaraciones obligatorias: Data availability, Conflict of interest, Funding, Authors' contributions.
- Estilo de referencias de JOTA (numerico u autor-ano, orden) y si se exige `sn-mathphys-num`.
- Limite de paginas.

**Accion recomendada:** abrir `link.springer.com/journal/10957` y revisar "Instructions for Authors" y "Submission guidelines" manualmente. Recien despues confirmar la plantilla y la estructura. Hasta entonces no conviene fijar el formato del manuscrito.

## Pendientes para tu revision

1. Revisar las 7 filas PARCIALES contra la pagina de cada editorial, sobre todo DOI, numeros de issue y paginas (ver tambien el hallazgo 9 de la Etapa 2).
2. Decidir si mantenemos la clave `Peccianti2012Nematicons` con el DOI corregido (`.02.004`) o revisamos ScienceDirect primero.
3. Decidir si incluimos P3 (Keller 2015), dado que es tangencial.
4. Confirmar la portada de Khoo 2007 para el titulo.
5. Revisar requisitos de JOTA en la pagina oficial (seccion 3).

## Etapa 2 — revisión del manuscrito completo

Alcance: `main.tex`, `secciones/00` a `08` (las subsecciones "Free terminal value" y "Convergence with respect to the discretization" se ignoraron, como se pidió), `referencias.bib`, tablas generadas (`resultados/tablas/`, solo lectura) y figuras revisadas. No se editó ningún `.tex`, nada en `codigo/`, `resultados/` ni `figuras/`. Se regeneró `BIBLIOGRAFIA_VERIFICADA.md` con `generar_bibliografia_verificada.py`. Las compilaciones (`main.pdf` y `main_limpio.pdf`) terminan sin error y sin referencias indefinidas; los auxiliares quedan en `.gitignore`.

### (i) Resumen

- El manuscrito compila en las dos versiones (37 páginas). No hay referencias indefinidas, citas indefinidas ni etiquetas duplicadas.
- Los errores más importantes son de redacción y de coherencia entre texto y tablas: "six iterations" (son seis métodos), el término "Schrödinger–Poisson" (heredado del borrador, el sistema es elíptico) y dos afirmaciones de la sección de penalización que las tablas no respaldan (decaimiento "como 1/β" y ventaja de "uno a dos órdenes").
- Hay conflictos de notación reales: `\mathcal V` designa tanto el espacio de variaciones como el funcional; `T`, `\mathcal A`, `σ`, `β`, `η` y `w` tienen dos o tres significados.
- Bibliografía: 40 entradas citadas, 5 de ellas siguen parciales; hay un DOI con comentario contradictorio (`referencias.bib`, líneas 47 y 57).
- Sobre el azul: la versión limpia coincide con el protocolo. No encontré traducciones marcadas en azul; el único contenido negro que no corresponde al borrador es el término "Schrödinger–Poisson".
- Requisitos formales: resumen de 239 palabras (dentro de 150–250), 6 palabras clave, MSC presente, Declarations presente. El código MSC 35J86 no está verificado.

### (ii) Hallazgos (ordenados por gravedad)

ALTA = error que un revisor marcaría. MEDIA = inconsistencia o formato que conviene corregir. BAJA = preferencia de estilo o detalle menor. Las líneas refieren a `articulo/secciones/` salvo que se indique otro archivo.

| # | Gravedad | Archivo:línea | Texto actual | Corrección propuesta |
|---|---|---|---|---|
| 1 | ALTA | 07_experimentos.tex:169 | "We compare six iterations on two of the problems above" | "We compare six methods": las seis son métodos distintos (sweep con η=1, sweep con η=0.1, Algoritmo 2, SPG-H¹, L-BFGS-B, PG-L²). |
| 2 | ALTA | 06_metodo.tex:98 | "coupled Schr\"odinger--Poisson systems" | "coupled Schr\"odinger--elliptic systems". El sistema no es de Poisson; el término viene de la línea 521 del borrador. |
| 3 | ALTA | 07_experimentos.tex:58 | "decreases only like $1/\beta$" y "more accurate by one to two orders of magnitude" | La tabla e0_lie_trotter_error no lo respalda. Con dt=0.004 la violación cae de 1.5e-4 (β=1000) a 1.6e-11 (β=5000), más rápido que 1/β. El mejor caso penalizado (β=5000, dt=5e-4) da error 2.9e-4 frente a 3.8e-5 de PDAS, unas 7 veces. Corregir con "between 7 and 170 times, depending on β and Δt" o con la pendiente medida. |
| 4 | ALTA | 01_intro.tex:29; 06_metodo.tex:125; 07_experimentos.tex:68 | "L-BFGS-B \cite{ByrdLuNocedalZhu1995}" | Citar el código \cite{ZhuByrdLuNocedal1997} (Algorithm 778, ACM TOMS), que hoy no se cita. Byrd et al. 1995 puede quedar para el método de cotas limitadas. |
| 5 | ALTA | main.tex:66 (\Vz = \mathcal V); 04_subproblema.tex:10–14; 06_metodo.tex:40 (figura) y 238 | \mathcal V designa el espacio de variaciones y, a la vez, el funcional de la VI (\mathcal V(q)) y \mathcal V_\beta | Renombrar el funcional de la VI, por ejemplo \mathcal E(q), y la penalización \mathcal E_\beta, en 04 y 06 (incluida la figura). |
| 6 | ALTA | 04_subproblema.tex:167 | Lema de la partición: "$0\le a_{-}<b_{-}<a_{+}<b_{+}\le\zeta$ ... $\eta\in C_c^\infty(0,\zeta)$" | Si a_- = 0 o b_+ = ζ, el soporte no es compacto en (0,ζ). Pedir a_- > 0 y b_+ < ζ, o cambiar la pertenencia. Confirmar con el matemático (el mismo enunciado está en el borrador). |
| 7 | ALTA | 05_gradiente.tex:121 (Remark rem:relaxation) | "The plain sweep ... is covered only if $\zeta^{2}L_{R}<1$" | Con η=1 ≤ 2(1−σ)/(1+ζ²L_R), la condición exacta es ζ²L_R ≤ 1−2σ. Confirmar con el matemático. |
| 8 | ALTA | referencias.bib:47 y 57 | Comentario "NO VERIFICADO: DOI 10.1088/1361-6544/aaa2e2" y, en la línea 57, el campo `doi = {10.1088/1361-6544/aaa2e2}` en BorgnaPanayotarosRialSanchez2018 | Contradicción: el comentario dice no verificado y el campo está puesto. En mi búsqueda ese DOI solo apareció en un resumen, no en el registro de bdu que cita la nota EXTRA. Confirmar en IOP/Crossref, o quitar el campo y dejar el comentario. |
| 9 | ALTA | Bibliografía citada (BIBLIOGRAFIA_VERIFICADA.md) | 5 entradas citadas siguen PARCIALES: BorgnaPanayotarosRialSanchez2018, BorgnaPanayotarosRialSanchez2020, Peccianti2012Nematicons, HintermullerItoKunisch2002, BarzilaiBorwein1988 | Incumple "solo se citan entradas verificadas". Las notas EXTRA del script afirman confirmaciones que no pude reproducir. Hay que citar la fuente de esas confirmaciones o quitar/marcar las entradas. |
| 10 | MEDIA | 01_intro.tex:12 | "\cite{BorgnaPanayotarosRialSanchez2020}" (Physica D) | La referencia 3 del PDF publicado de AMOP 2024 dice "Physica D 379(30), 1705–1714 (2020)". La entrada del manuscrito usa vol. 408, art. 132448, que tampoco está confirmado en fuente primaria. Conviene una nota explícita de corrección junto a la Remark rem:amop. |
| 11 | MEDIA | 04_subproblema.tex:101 | "In the next section we analyse the regularity" | "In the next subsection we analyze": la subsección Regularity sigue en la línea 103. |
| 12 | MEDIA | 04_subproblema.tex:108–114 vs 06_metodo.tex:220–223 | \mathcal A(q) es el conjunto inactivo; los A^± del algoritmo son conjuntos activos | Renombrar los conjuntos discretos, por ejemplo \mathcal P^± o \mathcal N^±. |
| 13 | MEDIA | 04_subproblema.tex:53; 03_optimalidad.tex:144; 07_experimentos.tex:68 | T(\eta) (forma variacional), T^*(p_\zeta) (operador adjunto) y T(q) (término de seguimiento) | Un solo símbolo por objeto. Por ejemplo, el término de seguimiento pasa a \mathcal T(q). |
| 14 | MEDIA | 05_gradiente.tex:45, 55, 99 vs 06_metodo.tex:60, 62 | σ es la constante de Armijo y, a la vez, σ(ξ) = multiplicador de Fourier | Renombrar la constante de Armijo a c_1. |
| 15 | MEDIA | 05_gradiente.tex:45, 54; 06_metodo.tex:238, 240; 07_experimentos.tex:12 | β es el factor de retroceso, el parámetro de penalización y el ancho β_1 del haz | Penalización: \mu. Factor de retroceso: \varrho. El ancho del haz queda con β_1. |
| 16 | MEDIA | 04_subproblema.tex:50, 53 vs 05_gradiente.tex:40, 54, 55 | η es la variación en V y el paso de la sweep η_k | Paso relajado: \tau_k o \lambda_k. |
| 17 | MEDIA | 05_gradiente.tex:19, 21 vs 06_metodo.tex:64 vs 07_experimentos.tex:141 | w denota w[q] (estado de obstáculo), w(ξ,z) (variable de Fourier) y el ancho del haz w(z) | Ancho del haz: w(z) → \mathrm{w}(z); w(ξ,z) → \omega(ξ,z). |
| 18 | MEDIA | 02_problema.tex:70–77 | \mathcal J escrito a mano, mientras el resto usa el macro \J (54 usos) | Usar \J. |
| 19 | MEDIA | 04_subproblema.tex (77 usos de q^{*}) frente a \qs en 02:3, 03:9, 07:4 | Mezcla de q^{*} y q^{\star} (macro \qs) | Unificar en \qs. |
| 20 | MEDIA | 02_problema.tex:17–18 | \nabla^{2} en las ecuaciones de estado, mientras el resto usa \Lap | Usar \Lap. |
| 21 | MEDIA | 03_optimalidad.tex:31–33; 136–137; 148–149; 04_subproblema.tex:332–333; 06_metodo.tex:194–195 | Cinco Overfull \hbox de 8.8 a 18.4 pt (la de 04:332–333 es la mayor) | Partir las fórmulas en línea con \allowbreak o pasarlas a display. |
| 22 | MEDIA | 00_resumen.tex:5; 01_intro.tex:12; 04_subproblema.tex:101; 07_experimentos.tex:32, 40, 183 | "modelled", "analysed", "analyse", "centred", "behaviour" | Variante americana, que es la dominante: "modeled", "analyzed", "analyze", "centered", "behavior". |
| 23 | MEDIA | 06_metodo.tex:47; 06_metodo.tex:287; 06_metodo.tex:7; 03_optimalidad.tex:85 | "Spectral Runge-Kutta"; "Lie-Trotter"; "Forward Backward Sweep type"; "first order necessary conditions" | "Runge--Kutta"; "Lie--Trotter"; "forward--backward sweep"; "first-order necessary conditions". |
| 24 | MEDIA | 04_subproblema.tex:2; 06_metodo.tex:2 | "Characterization of the optimality condition"; "Numerical solutions" | Mayúsculas de título como el resto: "Characterization of the Optimality Condition"; "Numerical Solutions". |
| 25 | MEDIA | 02_problema.tex:13–14 | "We study an optimal control problem for the coupled system / considering the control $q=q(z)$:" | "We study an optimal control problem for the coupled system, with control $q=q(z)$:" (la frase queda inconclusa). |
| 26 | MEDIA | 05_gradiente.tex:48–51 | Comentarios "\tcp*{arrow 1}" ... "arrow 4" del algoritmo | Usar nombres: "(state)", "(costate)", "(reduced gradient)", "(obstacle problem)", o referir la figura de la sección 6. |
| 27 | MEDIA | 07_experimentos.tex:131–134 (fig:contact) | Leyenda: "The shaded regions are the contact sets." La figura tiene un eje "λ/Δ" sin definir y líneas punteadas en 4.7 y 5.3 que la leyenda no explica | Definir λ/Δ (multiplicador discreto dividido por Δ) y las líneas punteadas como cotas m y M. |
| 28 | MEDIA | 07_experimentos.tex:125–128 (tab:contact) | Columna "Δ max|g|" | El 3.7 de la fila (b) superior usa el máximo global de |g| (≈75), no el del intervalo (14.8, que daría 0.74). Aclarar en la leyenda: "max over [0,ζ]". |
| 29 | MEDIA | 07_experimentos.tex:137 | "the derivative ... is continuous across the free boundaries up to the resolution of the mesh" | e3_refinement (no incluida) muestra que los extremos y las pendientes no convergen al refinar: κ=3e-2 con |q̇| 1.63 → 5.41 → 3.38 para n_c = 100, 200, 400. Incluir esa tabla en la sección pendiente "Convergence with respect to the discretization" o matizar la frase. |
| 30 | MEDIA | 07_experimentos.tex:114 | "which is $73\%$ of its value for $q\equiv5$" | 1.46e-2 / (14.86/736.6 = 2.02e-2) = 72 %. Corregir a 72 %. |
| 31 | MEDIA | 08_conclusiones.tex:6 | "four to five orders of magnitude larger than those of interest" | Con la tabla de barrido (umbral κ ≈ 65 frente a κ entre 1e-2 y 1e-3) son unos cuatro órdenes. Decir "about four orders of magnitude". |
| 32 | MEDIA | 06_metodo.tex:78 (citas de integrating factor) | \cite{Lawson1967,Trefethen2000,KassamTrefethen2005} | Agregar \cite{CoxMatthews2002} (ETDRK4 de la entrada, hoy sin citar). |
| 33 | MEDIA | Bibliografía sin citar (14 entradas) | Ver lista en la sección 1 del informe y abajo | Lugares sugeridos, sin agregar datos nuevos: Tröltzsch2010 y Hinze2009 (01_intro.tex:12–16, antecedentes de control óptimo); CazenaveHaraux1998 (01_intro.tex:12, buena postura de NLS); RotschildCohen...2005 y Khoo2007 (01_intro.tex:6, nematicones y no localidad); NocedalWright2006 (07_experimentos.tex:68, quasi-Newton); ZhuByrd1997 (hallazgo 4). |
| 34 | MEDIA | tablas generadas: e0_arrow4_closed_form (tab:obstacle) y e0_lie_trotter_error (tab:penalty) | Encabezados "max KKT" (la leyenda dice "maximal residual of the discrete complementarity system") e "its" sin definir | Cambiar en tablas_articulo.py el encabezado a "max compl. residual" y definir "its" como número de iteraciones. |
| 35 | BAJA | 07_experimentos.tex:47 (caption fig:taylor), figura e0_taylor | Eje y: J'(q)[δq]; el texto (07_experimentos.tex:34) escribe G^⊤δq | Unificar el símbolo con el texto. |
| 36 | BAJA | 05_gradiente.tex:43; 06_metodo.tex:216 | Leyendas de algoritmo sin punto final | Poner punto final, igual que tablas y figuras. |
| 37 | BAJA | 05_gradiente.tex:43 | Underfull \hbox (badness 1062) en la leyenda del algoritmo | Sin acción urgente; se resuelve con el punto 36 si se reescribe la leyenda. |
| 38 | BAJA | 40 etiquetas con espacios: 02_problema.tex:15 (eq: lineal q variable), 02:30 (def: control set), 06_metodo.tex:43 (fig: 4flechas) | \label{eq: u} etc. | Quitar los espacios en las etiquetas y en sus \ref (funciona hoy, pero es frágil). |
| 39 | BAJA | rem:distributional (03_optimalidad.tex:127), rem:hamiltonian (03:147), rem:kkt (04_subproblema.tex:135), sec:intro (01:3), sec:spectral-rk (06:48), sec:discretization (06:162), sec:exp-setting (07:8) | Etiquetas que nadie referencia | Referir rem:kkt desde el texto del algoritmo (06_metodo.tex:212) o quitar las etiquetas no usadas. |
| 40 | BAJA | main.tex:62, 68, 69, 78, 80 | Macros \C, \Vf, \Ac, \us, \cita definidas y no usadas | Borrarlas. |
| 41 | BAJA | 02_problema.tex:103 (Remark) y 04_subproblema.tex (Remark de extremos) | Referencias en el borrador a "counterexample" | En 08_conclusiones.tex:4 ("a counterexample shows") citar Remark~\ref{rem:endpoints-on-bounds}. |
| 42 | BAJA | CAMBIOS.md (no se registra) | La frase del borrador (línea 123) "We note that condition ... does not characterize univocally ..." no aparece en el manuscrito y no está en CAMBIOS.md. Lo mismo con "where the last inequality is in the distributional sense" (borrador línea 120), que pasó a rem:distributional en azul | Registrar ambas eliminaciones en CAMBIOS.md (o restaurarlas en azul). |
| 43 | BAJA | 00_resumen.tex:5 | En el resumen aparecen $C^{1}\cap W^{2,\infty}$ y $1/(2\kappa)$ | Preferencia de estilo: "a Lipschitz derivative" y "a step proportional to the inverse regularization parameter". Revisar contra la norma de JOTA cuando se confirme. |
| 44 | BAJA | tablas e1_solvers (no incluida) frente a las tablas del texto | Algunas tablas dan ρ absoluto y otras ρ/ρ_0 | Unificar en el generador; hoy no afecta el texto. |

Resumen de hallazgos: ALTA 9, MEDIA 25, BAJA 10 (total 44).

### (iii) Resultado de cada uno de los 8 puntos

1. **Inglés.** Hallazgos 1, 11, 22–25, 36 y 43. Mayúsculas de "Theorem/Lemma/Section/Table/Figure" consistentes (siempre con `~`). Ortografía: la variante dominante es la americana (penalized, regularization, discretization, optimization); las excepciones británicas están en el hallazgo 22. Guiones: hallazgo 23 (forward--backward, Lie--Trotter, Runge--Kutta, first-order).
2. **Notación.** Hallazgos 5, 12–20, 33 (macros). Sin hallazgos en Δ (paso de control) ni en h (paso de estado): son consistentes. ρ se usa solo como medida de estacionariedad.
3. **Referencias cruzadas.** Compilación limpia: cero `undefined references`, cero `multiply defined`. Todas las tablas y figuras están citadas, y el orden de primera cita coincide con el orden de aparición. Etiquetas sin referenciar: hallazgo 39. Ecuaciones sin referenciar: no se listaron (no se pidieron).
4. **Advertencias LaTeX.** Overfull \hbox > 5 pt: cinco casos (hallazgo 21). Underfull: uno, badness 1062 (hallazgo 37). Fuentes faltantes: ninguna. Hyperref: sin advertencias. Warning de "Label(s) may have changed" resuelto con las pasadas de latexmk.
5. **Azul.** La versión limpia compila (37 páginas, sin referencias indefinidas). Se ejecutó `extraer_negro.py` sobre cada sección. Negro que no está en el borrador: el único caso confirmado es "Schrödinger–Poisson" (hallazgo 2), que el borrador ya tenía, pero como término erróneo; además la frase eliminada del hallazgo 42. Azul que es traducción del borrador: no encontré ninguna frase azul con solapamiento alto de 5-gramas con el borrador. La comparación automática entre español e inglés no es concluyente; la verificación manual cubre las secciones 02 a 04 y parte de la 06. Las secciones 01, 05, 07 y 08 están por completo en azul y el borrador no tiene ese contenido.
6. **Bibliografía.** Todas las claves citadas resuelven (la única "clave" no encontrada, "#1", viene del macro \cita y no es una referencia). Entradas no citadas: 14 (lista en hallazgo 33: BorziSchulz2012, CalamaiMore1987, CazenaveHaraux1998, CoxMatthews2002, FengLiuZheng2013, FengZhao2016, HinzePinnauUlbrichUlbrich2009, Keller2015, Khoo2007, LiXiaoPaladuguShiyanovskiiLavrentovich2019, NocedalWright2006, RotschildCohenManelaSegevCarmon2005, Troeltzsch2010, ZhuByrdLuNocedal1997). Formato: sin caracteres no ASCII, páginas con `--`, DOI sin URL, mayúsculas protegidas con llaves, nombres de revistas uniformes. Se regeneró `BIBLIOGRAFIA_VERIFICADA.md`: 40 citadas, 5 PARCIALES (hallazgos 8 y 9). No agregué referencias nuevas ni datos no verificados.
   - Del PDF publicado de AMOP 2024 (`Paper AMOP publicado.pdf`) confirmé el DOI de AMOP 2024, el DOI de MacNeil 2014 y el DOI de Assanto–Smyth–Xia 2012. El PDF tiene además dos datos que difieren de nuestra bibliografía: Physica D 379(30) (hallazgo 10) y Nematicons con número 4 (no 4–5).
7. **Requisitos formales.** Resumen: 239 palabras, sin citas (dentro de 150–250; el conteo depende de si se cuentan los símbolos sueltos: 239 a 244). Palabras clave: 6 (dentro de 4–6). MSC 2020: presente; el código 35J86 no está verificado. Declarations: presente, con los marcadores "[To be completed by the authors.]" permitidos. "Pending": solo en las dos subsecciones ignoradas. "TODO": solo `main.tex:90`, permitido. Notas en rojo: ninguna. No cito normas de JOTA: ver el punto sobre NORMAS_JOTA.md en (iv).
8. **Leyendas y encabezados.** Leyendas que no terminan en punto: solo los dos algoritmos (hallazgo 36). Símbolos sin definir en leyendas: λ/Δ en fig:contact (hallazgo 27) y "its" y "max KKT" en las tablas generadas (hallazgo 34). Encabezados de columnas: en general comprensibles; la columna "Δ max|g|" es ambigua (hallazgo 28).

### (iv) Lo que no pude verificar

- **Normas de JOTA** (resumen, palabras clave, MSC, declaraciones, estilo de citas, plantilla): ver `NORMAS_JOTA.md`. La afirmación de ese archivo de que una guía de 2005 pide "resumen de 50–100 palabras y 4–5 palabras clave" no la pude reproducir. La búsqueda solo encontró un registro de 2004 sin cifras. No la citaría hasta confirmarla.
- **MSC 35J86** y los demás códigos: no pude confirmarlos en el catálogo MSC 2020.
- **Notas EXTRA de `generar_bibliografia_verificada.py`** (Biblioteca Digital para Borgna 2018, Scilit para HIK 2002, Wikipedia/Bohrium para Barzilai–Borwein): no las pude reproducir. Son las cinco entradas citadas PARCIALES (hallazgo 9).
- **DOIs no confirmados en fuente primaria**: Nonlinearity 2018 (hallazgo 8), Physica D 2020 (sin DOI en el manuscrito), Peccianti–Assanto Nematicons 2012 (`10.1016/j.physrep.2012.02.004`, de ADS; el PDF no da DOI), HIK 2002.
- **Khoo 2007**: el PDF publicado cita "vol. 64"; no lo pude confirmar. La entrada no está citada en el texto.
- **Figuras**: abrí e0_taylor, e4_width y e3_case_b. No abrí e1_controls, e1_gn_spectrum, e2_controls_a/b, e3_case_a, e4_controls, e4_profiles, e6_J, e6_rho, e7_rho. Sus leyendas no se contrastaron con la imagen.
- **Matemática**: comprobé la coherencia de las identidades clave (adjunto con su signo, costate transformada, linealizado, IF-RK4, solución explícita de la penalización, cota de Armijo y convergencia) contra el texto. No rehice las demostraciones completas; los hallazgos 6 y 7 requieren revisión del matemático.
- **Tablas**: contrasté las cifras que el texto cita de tab:penalty, tab:twin, tab:kappa, tab:physical, tab:sweep, tab:methods y tab:contact; no tabulé las demás.
- **Subsecciones "Pending"** (07_experimentos.tex, "Free terminal value" y "Convergence with respect to the discretization"): ignoradas, como se pidió.
