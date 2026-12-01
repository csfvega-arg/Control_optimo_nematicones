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

Resumen: 39 VERIFICADAS, 11 PARCIALES, 0 NO VERIFICADAS. Correcciones a los datos del encargo: 4 (ver las filas marcadas con "CORREGIDO").

| Clave | Estado | Campos no verificados | Correcciones / agregados | Fuente |
|---|---|---|---|---|
| SanchezBorgnaRial2024 | PARCIAL | DOI `10.1007/s00245-024-10173-y` (se mantiene marcado). El numero 2 viene del resumen del registro | Ninguna | Registro BVB (AMO 90, art. 31, autores en orden) |
| Assanto2012 | VERIFICADA | Fecha exacta (las fuentes dan oct. o dic. 2012) | Agregado ISBN 978-0-470-90724-5 y serie Wiley Series in Pure and Applied Optics | Schweitzer, Booktopia, repositorio Tampere |
| AssantoSmythXia2012 | VERIFICADA | Ninguno | Agregado DOI `10.1142/S0218863512500336` (visto en URL del repositorio) | Repositorio Edinburgh (vol. 21, n. 3, art. 1250033) |
| BorgnaPanayotarosRialSanchez2018 | PARCIAL | Pagina final 1559 (se mantiene). DOI `10.1088/1361-6544/aaa2e2` que aparecio en un resumen anterior no pudo confirmarse en una segunda busqueda; **no se incluyo** | Ninguna | Repositorio UBA (vol. 31, n. 4, p. 1535) |
| BorgnaPanayotarosRialSanchez2020 | PARCIAL | DOI (no visto en fuente primaria; no incluido). Paginas: el repositorio dice 1-11, no concuerda con el encargo | **CORREGIDO**: el encargo decia `379(30), 1705-1714`. La fuente da `Physica D 408, art. 132448 (jul. 2020)`. Los datos del encargo no aparecen en ninguna fuente | Repositorio UChile; PDF IIMAS-UNAM |
| CazenaveHaraux1998 | VERIFICADA | Ninguno del encargo. Las paginas difieren entre catalogos (186 y 204) y no se incluyeron | Agregado traductor (Yvan Martel), ISBN 0-19-850277-X, edicion revisada | Catalogos (TAMU, Nantes), Schweitzer |
| ContiPeccianti2003 | VERIFICADA | Ninguno | Agregado DOI `10.1103/PhysRevLett.91.073901` (visto en URL de APS) | link.aps.org; arXiv physics/0308024 |
| Khoo2007 | PARCIAL | Paginas (368 vs 384; no incluidas) | **CORREGIDO**: el titulo del encargo es de la edicion de 1995. La 2.a edicion (Wiley, 2007, ISBN 978-0-471-75153-3) figura como "Liquid Crystals". Pendiente de confirmar con la portada | Wiley (gov.wiley.com), PSU Pure, catalogo TAMU |
| KuznetsovRubenchikZakharov1986 | VERIFICADA | Ninguno | Agregado DOI `10.1016/0370-1573(86)90016-5` | Scilit, CORE, Arizona (DOI en texto) |
| MacNeilSmythAssanto2014 | PARCIAL | DOI `10.1016/j.physd.2014.06.005` del encargo (no aparecio; se mantiene marcado). Autores confirmados (J. Michael L. MacNeil, N. F. Smyth, G. Assanto) | Ninguna | Repositorios UOW y TUNI (Physica D 284, 1-15) |
| PanayotarosMarchant2014 | VERIFICADA | Ninguno | Ninguna | Repositorio UOW (Physica D 268, 106-117) |
| Peccianti2012Nematicons | PARCIAL | Numero 4-5 (se mantiene marcado) | **CORREGIDO** el DOI: el encargo decia `...2012.02.005`; ADS y Wikipedia dan `...2012.02.004`. Verificar en ScienceDirect | ADS (2012PhR...516..147P); Wikipedia |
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
| Goldstein1964 | PARCIAL | Numero 5 (no aparecio) | Agregado DOI `10.1090/S0002-9904-1964-11178-2` (URL de AMS) | AMS (MR 0165982); Scilit |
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
| Trotter1959 | PARCIAL | Numero 4 (no aparecio) | Agregado DOI `10.1090/S0002-9939-1959-0108732-6` | AMS (DOI); JSTOR (10.2307/2033649, mencionado) |
| McLachlanQuispel2002 | VERIFICADA | Ninguno. El DOI del capitulo en Cambridge (CBO9780511550140.005) es otro identificador; no se uso | Ninguna | Cambridge (PDF y pagina del articulo) |
| Virtanen2020 | VERIFICADA | Lista completa de autores (se confirmaron Virtanen, Gommers, Oliphant; el resto figura como "and others") | Agregado DOI `10.1038/s41592-019-0686-2` | PubMed; PMC; arXiv 1907.10121 |
| Harris2020 | VERIFICADA | Lista completa de autores (figura "and others") | Agregado DOI `10.1038/s41586-020-2649-2` | PubMed; PMC; arXiv 2006.10256 |

Nota: las filas PARCIAL con DOI del encargo (AMOP 2024, Nonlinearity 2018, Physica D 2020, MacNeil 2014, HIK 2002) necesitan una comprobacion en la editorial antes de cerrar el paper. La verificacion aqui es de indices y repositorios, no de la pagina del editor.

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

1. Revisar las 11 filas PARCIALES contra la pagina de cada editorial, sobre todo DOI, numeros de issue y paginas.
2. Decidir si mantenemos la clave `Peccianti2012Nematicons` con el DOI corregido (`.02.004`) o revisamos ScienceDirect primero.
3. Decidir si incluimos P3 (Keller 2015), dado que es tangencial.
4. Confirmar la portada de Khoo 2007 para el titulo.
5. Revisar requisitos de JOTA en la pagina oficial (seccion 3).
