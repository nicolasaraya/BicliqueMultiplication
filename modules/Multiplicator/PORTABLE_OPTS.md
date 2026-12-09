# Optimizaciones portables de `powBicl`

Este documento describe las optimizaciones portables de `powBicl`, aplicadas sobre `main`. La
rama `portable-opts` tiene los mismos cambios sobre la rama `anchored`.
Toman técnicas de implementación de `anchored_boolean.cpp` (producto anclado por filas, en la rama
`anchored`) y las aplican al producto original `powBicl`, **sin cambiar su algoritmo**: el resultado
es el mismo producto, con las mismas bicliques, solo que se calcula más rápido y con menos memoria.

Lo que estos cambios **no** hacen es deduplicar aristas entre el residual y las bicliques. Eso es
propio del enfoque de anclas (`multAnchored`), y es lo que explica la diferencia de compresión que
sigue existiendo (sección 5).

## 1. Resumen

| Fase de `powBicl` | Antes | Después |
|---|---|---|
| AxA (residual × residual) | `mult(csc, csr)`: productos exteriores mezclados con dos colas de prioridad (esquema de Schoor) | `mult_gustavson(csr, csr)`: fila por fila con un arreglo de sellos |
| Axb (residual × bicliques) | `compute_intersections(A_csc, b)`: necesita la CSC de A | `compute_intersections_csr(A_csr, b)`: desde la CSR, sin CSC |
| bxA (bicliques × residual) | junta todas las columnas, `sort` + quitar repetidos | `compute_intersections_stamp(b, A_csr)`: sello por columna, solo ordena columnas distintas |
| bxb (bicliques × bicliques) | búsqueda binaria en marks por cada id, `sort` + quitar repetidos | `compute_intersections_stamp(a, b)`: marks densos, sello por biclique y por columna |
| join | copia de los vectores de las tres listas | se mueven (`std::make_move_iterator`) y se liberan apenas se usan |
| `Biclique(intersections)` | copia cada `Inters_Bicl`; marks con `std::map` | toma los vectores sin copiar; marks por conteo |

En cnr-2000, A⁴ pasa de **22,7 s y 1,10 GB a 2,5 s y 0,63 GB**, con el mismo producto byte a byte
(sección 4).

## 2. Cambios en detalle

Todas las funciones nuevas están al final de `multiplicator_boolean.cpp`, en el bloque
"Portable optimizations", y declaradas en `multiplicator_boolean.hpp`. **Las funciones originales
no se modificaron ni se borraron**, porque otros programas (`ng`, `merged`) las siguen usando. Solo
`powBicl(Matrix*, Biclique*, Matrix*&, Biclique*&)`, la versión que usa `pow4`, se cambió para
llamar a las nuevas.

### 2.1 Arreglo de sellos (*stamp*)

Es la técnica base de casi todos los cambios. Para hacer la unión de varias listas sin repetidos:

```cpp
std::vector<uint32_t> stamp(nc, NO_ID);       // una vez, tamaño = número de columnas
for (cada salida i) {
  for (cada columna c que aporta i)
    if (stamp[c] != i) { stamp[c] = i; out.push_back(c); }   // primera vez para i
  std::sort(out.begin() + inicio, out.end());              // solo columnas distintas
}
```

El sello guarda el número de la salida que se está procesando, en vez de un booleano. Al pasar a
la salida siguiente, los sellos anteriores dejan de valer solos, así que el arreglo **nunca se
limpia**. Comprobar si una columna ya apareció cuesta O(1).

### 2.2 `DenseMarks`: marks como CSR densa

```cpp
struct DenseMarks { std::vector<uint64_t> pos; std::vector<uint32_t> idx; uint32_t n; };
```

Convierte `marks` (pares `(id, bicliques)`) en dos arreglos planos: las bicliques que contienen a
`t` en S son `idx[pos[t] .. pos[t+1])`. Se arma en O(|marks|) con conteo y sumas de prefijos.

- **Antes:** `Biclique::get_indexes(id)` hacía una búsqueda binaria en `marks` en cada consulta, y
  `bxb` la llamaba una vez por cada columna de cada biclique.
- **Después:** cada consulta es O(1).

### 2.3 `mult_gustavson` (AxA)

```cpp
csr_matrix* mult_gustavson(csr_matrix* A, csr_matrix* B);
```

- **Antes:** `mult(csc_matrix*, csr_matrix*)` cruzaba las columnas de A con las filas de B y
  mezclaba los productos exteriores con dos colas (`Hr` por fila, `Hc` por columna). Cada
  coincidencia creaba un `Intersection` con `new`, cada pop creaba una copia
  (`Hc.push(new Intersection(*elem))`), y cada celda del resultado, incluidas las repetidas, pagaba
  O(log) en las colas.
- **Después:** para cada fila i de A se recorren las filas de B que señala, se agregan las columnas
  con el sello y se ordenan solo las distintas. La búsqueda de la fila t de B usa un índice denso
  `ridx[t]`.
- **Salida:** la misma `csr_matrix`, con `row_id` ascendente, solo filas no vacías y columnas
  ordenadas. Además fija `max_row`, que la versión original dejaba en 0.

### 2.4 `compute_intersections_csr` (Axb, sin CSC de A)

```cpp
std::vector<Inters_Bicl>* compute_intersections_csr(csr_matrix* A_csr, Biclique* b);
```

A·b genera, por cada biclique l = (S_l, C_l) de b, la biclique (S', C_l), donde
S' = { i : la fila i de A tiene alguna arista hacia S_l }.

- **Antes:** se calculaba con la CSC de A (filas que apuntan a cada columna).
- **Después:** se recorren las filas i de A en orden. Para cada columna t de la fila i, y cada
  biclique l de `marks[t]`, se agrega i a S'_l **una sola vez**, usando el sello `last[l] == i`.
  Como las filas se recorren en orden, cada S'_l sale ordenada y sin repetidos, sin ordenar después.

**Efecto:** `powBicl` ya no llama a `matrix->make_csc()`, así que la copia CSC del residual
desaparece de la memoria.

### 2.5 `compute_intersections_stamp(b, A_csr)` (bxA)

- **Antes:** juntaba en `C_temp` las filas de A de todas las columnas de la biclique, con
  repetidos, y luego hacía `sort` + quitar repetidos.
- **Después:** usa el sello por columna (el número de biclique hace de sello) y ordena solo las
  columnas distintas. `C_temp` deja de guardar repetidos.

### 2.6 `compute_intersections_stamp(a, b)` (bxb)

- **Antes:** por cada columna t de cada biclique de a, buscaba con `get_indexes` (búsqueda
  binaria) las bicliques de b con t en S, juntaba sus columnas con repetidos y ordenaba.
- **Después:** usa `DenseMarks` y dos sellos: uno por biclique de b (`bstamp`), para no leer dos
  veces la misma biclique dentro de una salida, y otro por columna.
- Era la fase más lenta: en (A²)² de cnr pasa de **13,47 s a 0,63 s**.

**Corrige además un bug que ya existía** (sección 3).

### 2.7 Unión de resultados en `powBicl`

```cpp
Axb->reserve(Axb->size() + bxAinter->size() + bxbinter->size());
Axb->insert(Axb->end(), std::make_move_iterator(bxAinter->begin()), std::make_move_iterator(bxAinter->end()));
delete bxAinter;
...
```

- **Antes:** `insert` copiaba todos los vectores S y C de bxA y bxb, y las tres listas existían dos
  veces hasta el final de la función.
- **Después:** se mueven y se liberan apenas se usan.

### 2.8 `Biclique(std::vector<Inters_Bicl>*)` (`biclique_boolean.cpp`)

- **Antes:**
  - `for (auto bic : *intersections)` copiaba S y C de cada intersección.
  - Luego se copiaba elemento por elemento con `push_back`.
  - Los marks se armaban en un `std::map<uint32_t, std::vector<uint32_t>>` y se copiaban otra vez
    a `marks` (`for (auto i : tempMark)`).
- **Después:**
  - Las bicliques toman los vectores con `std::move`.
  - Los marks se arman contando: primero cuántas bicliques tiene cada id, después se reserva y se
    llena.
  - El resultado es el mismo: ids ascendentes y, en cada id, bicliques en orden creciente.

### 2.9 Bandera `POW_NO_SAVE`

Si se compila con `-DPOW_NO_SAVE`, `powBicl` no escribe archivos ni expande el resultado a CSR
(`toMatrix` + `csr_add`) para calcular el bpe. Sirve para medir solo el producto. Sin la bandera,
el comportamiento es el de siempre.

### 2.10 Archivos de prueba nuevos

- `ng_pow2.cpp` (`make pow2`): llama a `powBicl` una sola vez (A²), para medir un producto aislado.
- `test_portable_equiv.cpp` (`make test_portable_equiv`): prueba de equivalencia con datos
  aleatorios (sección 4.1).

## 3. Bug que ya existía en `compute_intersections(Biclique* a, Biclique* b)`

```cpp
for (cada columna t de la biclique i de a) {
  auto* index_to_inter = b->get_indexes(t);
  ...  // agrega a C_temp las columnas de TODAS las bicliques de b que contienen a t
  ++count;                       // cuenta ids t, no bicliques
}
if (count > 1) { sort + quitar repetidos } else { p.C = C_temp; }   // sin ordenar
```

Si solo un id t encuentra bicliques en b, pero t está en **varias** bicliques de b, `count == 1`.
Entonces C queda como la concatenación de varias listas: **sin ordenar y posiblemente con columnas
repetidas**.

- **Prueba aleatoria:** 242 de las bicliques de salida quedaron desordenadas y 149 con repetidos.
- **cnr:** en A² hay 327 bicliques desordenadas. En A⁴ hay 951 desordenadas, 527 de ellas con
  columnas repetidas, 26.607 en total. Eso explica exactamente los 106.428 bytes extra del
  archivo `_cb` original (26.607 × 4).
- **Efecto:** la matriz expandida es la misma, pero el archivo de bicliques pesa más y su conteo de
  aristas incluye repetidos (1.582.548.204 contra 1.581.730.949 en A⁴). Si algún código asume
  columnas ordenadas (búsquedas binarias, merges), puede fallar.

La función nueva ordena y quita repetidos siempre. La original no se tocó.

Otros dos casos límite que ya existían, no corregidos:

- `Biclique::get_indexes` con `marks` vacío: `marks->size() - 1` da un número enorme
  (`out_of_range`).
- `Matrix::make_csc` con una matriz vacía: `col_id.back()` sobre un vector vacío.

## 4. Verificación

### 4.1 Equivalencia función por función (`test_portable_equiv`)

Son 400 casos aleatorios: residual de 20 a 220 nodos con densidad entre 1 % y 7 %, y de 1 a 30
bicliques que se solapan entre sí y con el residual.

```
runs 400 | AxA bad 0 | Axb bad 0 | bxA bad 0 | bxb bad(normalized) 0 raw C diffs 242 | Biclique(inters) bad 0 | orig bxb C unsorted 242 with dups 149
```

- `mult_gustavson`, `compute_intersections_csr` y `compute_intersections_stamp(b, A)` son
  **idénticas** a las originales: mismo `row_id`, `row_ptr` y `col_ind`, mismas S y C.
- `compute_intersections_stamp(a, b)` es idéntica a la original **después de ordenar y quitar
  repetidos** en la original. Las 242 diferencias exactas son las del bug de la sección 3.
- `Biclique(intersections)` produce las mismas bicliques y los mismos marks que una construcción
  con `std::map`.

### 4.2 Equivalencia end-to-end en cnr-2000

Se corrió `pow4` con guardado (sin `POW_NO_SAVE`), original y nueva versión, sobre la misma
entrada, y se compararon los archivos:

| Archivo | Resultado |
|---|---|
| `_powBic_cm.bin` (residual A²) | idéntico byte a byte |
| `_powBic_cm_powBic_cm.bin` (residual A⁴) | idéntico byte a byte |
| `_powBicFull.bin` (A² expandida) | idéntico byte a byte |
| `_powBic_cm_powBicFull.bin` (A⁴ expandida, 2,7 GB) | idéntico byte a byte |
| `_powBic_cb.bin` (bicliques A²) | mismo tamaño; 36.984 de 37.311 idénticas, 327 solo cambian el orden de C |
| `_powBic_cb_powBic_cb.bin` (bicliques A⁴) | 108.148 de 109.099 idénticas; 951 difieren solo por orden y repetidos (sección 3) |

En ambos casos, S coincide en todas las bicliques, y C coincide en todas después de ordenar y quitar
repetidos.

El número de aristas distintas es igual en las tres versiones: 34.174.066 en A² y 683.240.962 en
A⁴. `ng_anchored --check 2000` (rama `anchored`) dio `ok 0, repeated 0` en A² y A⁴.

## 5. Resultados de rendimiento (cnr-2000)

`ng_anchored` no está en `main`: los números de esa columna se midieron con la rama
`portable-opts`, que contiene `anchored` y estos cambios.

**Entrada:** `datasets/cnr-2000-hc.txt` (247.501 nodos, 3.216.152 aristas), con bicliques extraídas
por `biclique_extractor` con los parámetros por defecto.

**Entorno:**
- Job LSF 66573255, AMD EPYC 9355P, un solo hilo, g++ 13.3.0.
- Flags `-O3 -march=native -flto -funroll-loops -fomit-frame-pointer`.
- Tiempo total y memoria máxima (RSS) medidos con `/usr/bin/time -v`. Incluyen la carga de los
  archivos.
- `powBicl` compilado con `-DPOW_NO_SAVE`. Dos repeticiones; se muestra la primera. Entre
  repeticiones, A⁴ varía como mucho 6 % y A² (menos de medio segundo) hasta 12 %.

| | `powBicl` original | `powBicl` portable-opts | `ng_anchored` |
|---|---|---|---|
| A²: tiempo / memoria máx. | 0,47 s / 114 MB | 0,17 s / 78 MB | 0,43 s / 178 MB |
| A⁴: tiempo / memoria máx. | 22,68 s / 1,10 GB | **2,48 s / 0,63 GB** | 2,82 s / 0,64 GB |
| bpe A² (archivos cm+cb / aristas distintas) | 8,30 | 8,30 | **6,51** |
| bpe A⁴ | 5,600 | 5,599 | **1,269** |

Tiempo de cada fase de `powBicl`, según los `TIMERSTART/TIMERSTOP` existentes:

| Fase | A² original | A² nuevo | (A²)² original | (A²)² nuevo |
|---|---|---|---|---|
| AxA | 0,152 s | 0,052 s | 6,319 s | 1,121 s |
| Axb | 0,016 s | 0,010 s | 0,468 s | 0,052 s |
| bxA | 0,024 s | 0,015 s | 1,182 s | 0,437 s |
| bxb | 0,073 s | 0,017 s | **13,473 s** | **0,631 s** |
| join | 0,093 s | 0,008 s | 0,647 s | 0,044 s |
| TOTAL | 0,358 s | 0,103 s | 22,089 s | 2,286 s |

### Lectura de los resultados

- **Tiempo y memoria:** en cnr, `powBicl` con estas mejoras queda al nivel de `ng_anchored` en A⁴.
  La mayor parte de la diferencia original venía de bxb (búsqueda binaria en marks y ordenamiento
  de repetidos) y de AxA (colas de prioridad).
- **Compresión:** no cambia, porque estas mejoras no alteran la salida. En A⁴, `powBicl` guarda
  unas 1.645 millones de celdas (63,7 M en el residual y 1.581,7 M en bicliques) para 683,2 M
  aristas distintas, unas 2,4 veces cada una. `ng_anchored` guarda cada arista una vez. Esa
  diferencia (5,60 contra 1,27 bpe) solo se cierra con la deduplicación del enfoque de anclas.
- **Memoria en A²:** `ng_anchored` usa más memoria que `powBicl` nuevo (178 MB contra 78 MB). Es
  consistente con que guarda todos los candidatos D sin comprimir antes de restar, pero no se midió
  por partes.
- **Alcance:** son resultados de un solo dataset. En web-Stanford o web-Google, donde la redundancia
  de la salida de `powBicl` es mayor, la comparación de tiempo con `ng_anchored` podría ser distinta.

## 6. Cómo reproducir

```bash
cd modules/Multiplicator
make pow4 pow2 test_portable_equiv                      # con g++ que soporte C++17
./test_portable_equiv | grep ^runs                      # equivalencia, 400 casos

# medir solo el producto (sin escribir archivos)
g++ -std=c++17 -O3 -march=native -flto -funroll-loops -fomit-frame-pointer -DPOW_NO_SAVE -I. \
    -o pow4_nosave ng_pow4.cpp biclique_boolean.cpp matrix_boolean.cpp multiplicator_boolean.cpp Utils.cpp
/usr/bin/time -v ./pow4_nosave <cnr>_compressed.bin <cnr>_bicliques.bin
```

Para comparar con anchors, desde la rama `portable-opts` (o `anchored`):

```bash
make ng_anchored
/usr/bin/time -v ./ng_anchored <cnr>_compressed.bin <cnr>_bicliques.bin 4
```

Las bicliques de cnr se generan con `make build_cnr` y luego
`./biclique_extractor --file datasets/cnr-2000-hc.txt` (requiere C++20; se usó g++ 13.3).

## 7. Siguientes pasos posibles

- Llamar las funciones nuevas también desde `powBicl(Matrix*, Biclique*)`, `pow` y `multiply`, que
  siguen usando las originales.
- Corregir el bug de la sección 3 en la función original, o reemplazarla por la nueva.
- Paralelizar `mult_gustavson` por filas: cada fila es independiente.
- Repetir la comparación en web-Stanford y web-Google.
