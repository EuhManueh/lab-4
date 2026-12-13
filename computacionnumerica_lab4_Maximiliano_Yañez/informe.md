# Informe — Laboratorio 4

**Estudiante:** [Maximiliano Yañez] · **Sección:** [S2] · Resultados con 4 decimales; todo sale de `src/` (salidas en `results/`).


## Pregunta 1 — Recuperar P(48) (Newton)

### 1.1 Tabla de diferencias divididas (nodos no equiespaciados)
Fórmula: f[xᵢ,…,xᵢ₊ₖ] = (f[xᵢ₊₁,…,xᵢ₊ₖ] − f[xᵢ,…,xᵢ₊ₖ₋₁]) / (xᵢ₊ₖ − xᵢ). Ejemplo: f[x₀,x₁] = (77,1 − 74,4)/(42 − 39) = 0,9000 mm/h.

| i | xᵢ [h] | f[xᵢ] [mm] | orden 1 | orden 2 | orden 3 | orden 4 |
|---|---|---|---|---|---|---|
| 0 | 39 | 74,4000 | 0,9000 | −0,0778 | 0,0213 | −0,0024 |
| 1 | 42 | 77,1000 | 0,4333 | 0,1778 | −0,0145 | |
| 2 | 45 | 78,4000 | 2,0333 | 0,0037 | | |
| 3 | 51 | 90,6000 | 2,0667 | | | |
| 4 | 54 | 96,8000 | | | | |

Cada celda en la fila *i* es f[xᵢ,…,xᵢ₊ₖ]. La fórmula progresiva usa la primera fila (x₀); la regresiva usa la última entrada de cada columna: 96,8000; 2,0667; 0,0037; −0,0145; −0,0024.

*Interpretación:* las diferencias de orden 3 y 4 son pequeñas (≈10⁻²–10⁻³), así que el polinomio de grado 4 casi no “curva” más que uno de grado 2.

### 1.2 Elección de la fórmula y P(48)
|48 − x₀| = 9 h y |48 − x₄| = 6 h: t = 48 está **más cerca de x₄ = 54**, por lo que corresponde la fórmula **regresiva**:

N(t) = f[x₄] + f[x₃,x₄](t−x₄) + f[x₂,x₃,x₄](t−x₄)(t−x₃) + f[x₁..x₄](t−x₄)(t−x₃)(t−x₂) + f[x₀..x₄](t−x₄)(t−x₃)(t−x₂)(t−x₁)

N(48) = 96,8 + 2,0667(−6) + 0,0037(−6)(−3) − 0,0145(−6)(−3)(3) − 0,0024(−6)(−3)(3)(6)
= 96,8 − 12,4002 + 0,0666 − 0,7830 − 0,7776 ≈ **82,9100 mm** (con las diferencias sin redondear el script entrega exactamente 82,9100 mm).

La progresiva da el mismo valor (82,9100 mm; con los coeficientes redondeados a mano sale 82,9158 por redondeo). **No cambia el resultado**: por 5 nodos pasa un único polinomio de grado ≤ 4, y ambas fórmulas son solo dos maneras de escribirlo. Lo que cambia es la estabilidad numérica: con la regresiva los factores (t − xᵢ) son menores en los primeros términos y el truncamiento al sumar es menos sensible.

### 1.3 Error estimado con el nodo t = 57 (P(57) = 102,2 mm)
f[x₀,…,x₅] = 1,7147 × 10⁻⁴ (sexto nodo agregado a la tabla).
Producto: (48−39)(48−42)(48−45)(48−51)(48−54) = 9·6·3·(−3)·(−6) = 2.916 h⁵.

E ≈ f[x₀,…,x₅](t−x₀)⋯(t−x₄) = 1,7147×10⁻⁴ · 2.916 = **+0,5000 mm**

Es decir, el valor “corregido” sería P(48) ≈ 82,9100 + 0,5000 = 83,4100 mm.

### 1.4 Error real
- Error real (P real − estimado) = 82,4 − 82,9100 = **−0,5100 mm**
- Error absoluto = **0,5100 mm**; error relativo = 0,5100/82,4 = **0,6189 %**

*Comparación:* la **magnitud** coincide muy bien (0,5000 vs 0,5100 mm, mismo orden), pero el **signo es opuesto**: la estimación decía que el real sería mayor que N(48) y fue menor. La fórmula del error E = f⁽ⁿ⁺¹⁾(ξ)/(n+1)! · ∏(t−xᵢ) supone que f es suave (derivada de orden n+1 continua y que no cambia mucho en el intervalo). La lluvia acumulada no cumple bien eso: es monótona creciente pero con saltos irregulares (0,0 → 1,4 → 9,9 mm al inicio, o 122,7 → 148,2 mm al final), así que f⁽⁵⁾ cambia de signo y la diferencia dividida con el nodo 57 (que usa un ξ distinto y un solo nodo extra a la derecha) no representa bien f⁽⁵⁾(ξ). Además los datos son estimaciones de reanálisis (ERA5), no una función analítica.



## Pregunta 2 — Peak de la crecida (Vandermonde y Lagrange)
Nodos: t = 0, 1, 2, 3 días; Q = 1.072,99; 3.442,50; 5.481,77; 5.210,95 m³/s.

### 2.1 Sistema AX = B (X = [a₃, a₂, a₁, a₀]ᵀ)
```
[  0  0  0  1 ] [a3]   [1072.99]
[  1  1  1  1 ] [a2] = [3442.50]
[  8  4  2  1 ] [a1]   [5481.77]
[ 27  9  3  1 ] [a0]   [5210.95]
```
Resuelto por eliminación gaussiana con pivoteo (código propio):
P₃(t) = −329,9750 t³ + 824,8050 t² + 1.874,6800 t + 1.072,9900 [m³/s] (t en días).

### 2.2 Forma de Lagrange y verificación en t = 2,5
P₃(t) = Σ Qᵢ Lᵢ(t), con Lᵢ(t) = ∏ⱼ≠ᵢ (t − tⱼ)/(tᵢ − tⱼ). Denominadores: −6, 2, −2, 6.
Coeficientes Qᵢ/den: −178,8317; 1.721,2500; −2.740,8850; 868,4917.

- Vandermonde: P₃(2,5) = 5.758,8619 m³/s
- Lagrange: P₃(2,5) = 5.758,8619 m³/s → **idénticos** (es el mismo polinomio).

### 2.3 Peak con P₃
P₃′(t) = −989,9250 t² + 1.649,6100 t + 1.874,6800 = 0 → t = [−1.649,6100 ± √(1.649,6100² + 4·989,9250·1.874,6800)] / (2·(−989,9250))
Raíces: t = −0,7755 y t = **2,4419**.
- t = −0,7755 días es anterior al inicio de los datos (extrapola hacia atrás, P₃″ > 0 → es un mínimo local, Q = 269,1093 m³/s): sin sentido físico para el peak.
- t = 2,4419: P₃″ < 0 → **máximo**, dentro de [0, 3].

t* = 2,4419 días = 2 d + 10,61 h → **24 de junio, ≈ 10:36 (GMT)**; **Q_max = P₃(t*) = 5.764,2986 m³/s**.
*Interpretación:* el máximo continuo supera al máximo diario medio (5.481,77 m³/s el 24 jun): es lógico, un promedio diario siempre queda bajo el valor instantáneo máximo.

### 2.4 Polinomio de grado 2 con S = {1, 2, 3}
P₂(t) = −1.155,0450 t² + 5.504,4050 t − 906,8600 → t* = −b/(2a) = **2,3828 días** (24 jun ≈ 09:11) y **Q_max = 5.650,9958 m³/s**.

| | t* [días] | fecha y hora (GMT) | Q_max [m³/s] |
|---|---|---|---|
| Grado 3 (S = {0,1,2,3}) | 2,4419 | 24 jun, ≈ 10:36 | 5.764,2986 |
| Grado 2 (S = {1,2,3}) | 2,3828 | 24 jun, ≈ 09:11 | 5.650,9958 |
| Diferencia | 0,0592 días ≈ 1,4 h | | 113,3027 |

Ambos peaks están dentro del rango de nodos ([0,3] y [1,3]): son **interpolación**, no extrapolación. Los dos coinciden en el día y en la mañana del 24 de junio; el de grado 3 usa más información (incluye el salto del 22 de junio) y el de grado 2 se ajusta solo a la parte alta. La diferencia (≈ 2 % en caudal) da una idea de la incertidumbre del peak.

*Nota:* se supone que t = k corresponde a las 00:00 del día k; los datos son medias diarias y las fechas están en GMT.



## Pregunta 3 — Diferenciación numérica
Fórmula central de 3 puntos (error O(h²)): f′(x) ≈ [f(x+h) − f(x−h)]/(2h).

### 3.1 P′(t) con h = 3 h
| t [h] | 6 | 18 | 30 | 54 | 78 |
|---|---|---|---|---|---|
| P′(t) [mm/h] | 3,7000 | 2,7167 | 2,4833 | 1,9333 | 4,5000 |

Ejemplo: P′(6) = [P(9) − P(3)]/6 = (23,6 − 1,4)/6 = 3,7000 mm/h.
En la tabla la lluvia fue más intensa en **t = 78 h (25 jun, 06:00): 4,5000 mm/h**. (Dato extra: barriendo todos los nodos, el máximo con h = 3 h está en t = 75 h con 5,5667 mm/h; la tabla pedida solo incluye los cinco instantes indicados.)

### 3.2 P′(78) con h = 1 h
P′(78) = [P(79) − P(77)]/2 = (148,7 − 141,5)/2 = **3,6000 mm/h** (vs 4,5000 mm/h con h = 3 h; diferencia 0,9000 mm/h).
**Representa mejor la intensidad a las 06:00 la de h = 1 h**: es más local y tiene menor error de truncamiento (O(h²)). Con h = 3 h el intervalo [75, 81] incluye el aguacero de 75 a 77 h (122,7 → 141,5 mm, 9,4 mm/h), que ya había disminuido a las 06:00 (P sube solo 0,5 mm entre 78 y 79 h); por eso h = 3 h sobreestima. El costo de h pequeño es que el redondeo de los datos (0,1 mm) pesa más (error ≈ 0,05/h).

### 3.3 Volumen horario sobre Talca
4,5000 mm/h = 0,0045 m/h; A = 232 km² = 232 × 10⁶ m²
V̇ = 0,0045 m/h · 232×10⁶ m² = **1.044.000,0000 m³/h** (≈ 290,0000 m³/s). Con la intensidad más realista de h = 1 h (3,6 mm/h) serían 835.200 m³/h.

### 3.4 Q′(t) del Maule (h = 1 día)
| t [días] | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| Q′(t) [(m³/s)/día] | 2.204,3900 | 884,2250 | −975,4700 | −1.398,2450 | −775,1500 | −377,9350 | −261,3600 |

Ejemplo: Q′(1) = (5.481,77 − 1.072,99)/2 = 2.204,3900.
- **Subió más rápido:** t = 1 (23 jun), +2.204,3900 (m³/s)/día.
- **Bajó más rápido:** t = 4 (26 jun), −1.398,2450 (m³/s)/día.
- **Cambio de signo:** entre t = 2 y t = 3 (24 → 25 jun).
*Relación con P2:* Q′ = 0 en el máximo; el signo cambia justo donde P2 situó el peak (t* ≈ 2,44 días, 24 jun mañana), coherente con ambos cálculos. El río subió bruscamente y luego bajó más lento que lo que subió.



## Pregunta 4 — Volumen evacuado (Newton-Cotes compuestas, h = 86.400 s)
Nodos t = 0…12 (13 valores). V = (suma en m³/s·día) × 86.400 s/día; 1 Mm³ = 10⁶ m³.

| Inciso | Regla (bloque) | Fórmula por bloque | V [m³] | V [Mm³] |
|---|---|---|---|---|
| 4.1 | Trapecio (12 tramos) | h/2 (f₀ + f₁) | 2.652.254.928 | **2.652,2549** |
| 4.2 | Simpson 1/3 (6 bloques de 2) | h/3 (f₀ + 4f₁ + f₂) | 2.666.129.184 | **2.666,1292** |
| 4.3 | Simpson 3/8 (4 bloques de 3) | 3h/8 (f₀ + 3f₁ + 3f₂ + f₃) | 2.666.214.792 | **2.666,2148** |
| 4.4 | Newton-Cotes n = 4 (3 bloques de 4) | 2h/45 (7f₀ + 32f₁ + 12f₂ + 32f₃ + 7f₄) | 2.659.963.277 | **2.659,9633** |

Bloques de Simpson 1/3 [Mm³]: 585,3531; 859,8643; 436,8730; 290,0938; 234,7724; 259,1726.
Bloques de Simpson 3/8: 1.071,0387; 810,8861; 410,1574; 374,1325. Bloques n = 4: 1.439,6866; 725,8538; 494,4228.
Las cuatro reglas están dentro de ±0,52 % entre sí.

### 4.5 Exceso por el temporal
Volumen base sin temporal: 268,15 m³/s · 12 d · 86.400 s/d = 278.017.920 m³ = **278,0179 Mm³**.
Exceso = 2.666,1292 − 278,0179 = **2.388,1113 Mm³** (Simpson 1/3).
Respecto a Colbún (1.544 Mm³): 2.388,1113/1.544 = **154,6704 %**, es decir, el agua extra superó 1,5 veces la capacidad del embalse.



## Pregunta 5 — Volúmenes llovidos y análisis crítico

### 5.1 Volumen total sobre Talca
V = P(96) · A = 0,1558 m · 232×10⁶ m² = **36.145.600 m³** (36,1456 Mm³) = 36.145.600/2.500 = **14.458,2400 piscinas olímpicas**.

### 5.2 Lluvia del 23 y del 24 de junio
23 jun = P(48) − P(24); 24 jun = P(72) − P(48).
| P(48) | 23 jun [mm] | 24 jun [mm] |
|---|---|---|
| Estimado 82,9100 mm | 82,9100 − 54,6 = 28,3100 | 114,8 − 82,9100 = 31,8900 |
| Real 82,4 mm | 82,4 − 54,6 = 27,8000 | 114,8 − 82,4 = 32,4000 |
| Cambio (estimado − real) | +0,5100 mm (se sobreestimó el 23) | −0,5100 mm (se subestimó el 24) |

El error en P(48) se traspasa con signo contrario a los dos días; el total del 23 + 24 (60,2000 mm) no cambia.

### 5.3 Teorema Fundamental del Cálculo
Como i(t) = P′(t), por el TFC ∫₀⁹⁶ i(t) dt = P(96) − P(0) = 155,8 − 0 = **155,8 mm** (la lluvia acumulada es la integral de la intensidad). Numéricamente, sumando i·Δt de cada intervalo se recupera 155,8000 mm (`p5_volumenes.py`).
Relación con las otras preguntas: P3 es la **derivada** (de P a i, y de Q a Q′), P4 la **integral** (de Q a V) y P5 une ambas: derivar e integrar son operaciones inversas. Además, multiplicar por el área da el mismo tipo de cálculo que P4: volumen = ∫(tasa) dt, ya sea A·∫i dt (m³ de lluvia) o ∫Q dt (m³ en el río).

### 5.4 Confiabilidad de los volúmenes de P4
Me parece más confiable **Simpson 1/3 (o 3/8)**: ambas coinciden hasta 0,003 %, y su error O(h⁴) es mucho menor que el del trapecio O(h²), que subestima 0,52 % alrededor del peak cóncavo. La fórmula n = 4 tiene error teórico O(h⁶), pero exige que Q sea muy suave en cada bloque de 4 días; el primer bloque contiene el salto 268 → 1.073 → 3.442 m³/s, así que su mejor orden no se traduce en mejor resultado (difiere −0,23 %). Además la Tabla 2 son **promedios diarios modelados** (GloFAS), no mediciones instantáneas: la incertidumbre del dato (del orden de %) domina sobre las diferencias entre reglas (<0,6 %).



## Fuentes de los datos
- **Tabla 1 (lluvia en Talca):** ERA5 vía API histórica de Open-Meteo, punto (−35,40; −71,68), hora de Santiago. Es estimación de modelo, no medición de estación. P(t) = suma de los valores horarios desde las 01:00 del 22-jun (cada valor es la lluvia de la hora anterior).
- **Tabla 2 (caudal del Maule):** GloFAS vía API de crecidas de Open-Meteo, punto (−35,375; −72,325), promedios diarios en GMT. Las dos series tienen zonas horarias distintas (desfase de 3 h), pero se analizan por separado.
- Superficie de Talca 232 km² (BCN) y capacidad de Colbún 1.544 Mm³ (DGA).
- **Verificación:** los JSON originales están en `data/raw/`; `src/generar_csv_desde_api.py` reproduce los CSV sin diferencias y entrega P(48) = 82,4 mm, el mismo dato de respaldo usado en P1.4 y P5.2.
