# Modelo, métodos numéricos y análisis

Documento técnico del proyecto *Rampa óptima de carga de H₂ por crioadsorción en carbón activado AX-21*. La motivación, la brecha y el resultado principal están en el [`README.md`](README.md).

**Contenido**

1. [Modelo físico](#1-modelo-físico)
2. [Esquema físico](#2-esquema-físico)
3. [Modelo matemático](#3-modelo-matemático)
4. [Métodos numéricos](#4-métodos-numéricos)
5. [Código](#5-código)
6. [Análisis: caso base vs caso nuevo](#6-análisis-caso-base-vs-caso-nuevo)
7. [Conclusiones](#7-conclusiones)
8. [Referencias](#8-referencias)

---

## 1. Modelo físico

El sistema es un tanque cilíndrico de 2,5 L hecho de acero inoxidable, cerrado y relleno con carbón activado AX-21. Está sumergido en un baño criogénico a 80 K, que en la práctica sería nitrógeno líquido. Durante 15 minutos se alimenta H₂ previamente enfriado a 80 K. El H₂ que entra se reparte entre dos fases:

- **fase adsorbida:** H₂ retenido en los microporos del carbón;
- **fase gas:** H₂ comprimido en los espacios vacíos del lecho.

La adsorción libera calor (calor isostérico) y eso calienta el lecho. A mayor temperatura, el carbón retiene menos H₂ a la misma presión. El calor se evacúa por conducción radial a través del lecho hacia la pared y desde la pared al baño. Como el carbón activado es mal conductor, el centro del lecho es el punto más caliente.

La carga está limitada por dos condiciones de operación:

- la temperatura máxima del lecho, $T(r,t) \le T_{max}$, con $T_{max}$ = 90, 100, 110 o 120 K;
- la presión máxima del tanque, $P(t) \le 6$ MPa.

**Supuestos del modelo** (los mismos del paquete HydrogenAdsorption.jl):

- **Transferencia de calor solo radial (1-D).** Se desprecian los efectos axiales y los de las tapas.
- **Presión uniforme en todo el tanque.** El gas se redistribuye mucho más rápido que el calor.
- **Equilibrio de adsorción local e instantáneo.** No se considera resistencia a la transferencia de masa.
- **H₂ como gas ideal.**
- **Pared concentrada.** Tiene una sola temperatura $T_w$, sin gradiente a través de su espesor.
- **Baño a temperatura constante y alimentación a temperatura constante**, ambos a 80 K.
- **Propiedades del H₂ ($c_p$, $c_v$, $k_g$) evaluadas a 80 K en función de la presión.** Este supuesto es de este trabajo, no del paquete.

**Parámetros del caso estudiado**

| Parámetro | Símbolo | Valor | Fuente |
|---|---|---|---|
| Volumen interno del tanque | $V$ | 2,49 L | HydrogenAdsorption.jl |
| Radio interno | $R_T$ | 46,9 mm | HydrogenAdsorption.jl |
| Largo | $L = V/(\pi R_T^2)$ | 0,361 m | calculado |
| Espesor de pared | $e$ | 3,9 mm | HydrogenAdsorption.jl |
| Masa de la pared | $m_w$ | 3,714 kg | HydrogenAdsorption.jl |
| Densidad del sólido | $\rho_s$ | 517,6 kg/m³ | HydrogenAdsorption.jl |
| Porosidad del lecho | $\varepsilon_b$ | 0,49 | HydrogenAdsorption.jl |
| Masa de adsorbente | $m_s = \rho_s(1-\varepsilon_b)V$ | 0,659 kg | calculado |
| Isoterma MDA (AX-21) | $n_0,\ p_0,\ \alpha,\ \beta,\ m$ | 71,6 mol/kg; 1470 MPa; 3080 J/mol; 18,9 J/mol/K; 2 | HydrogenAdsorption.jl |
| Conductividad del sólido | $k_s$ | 0,646 W/m/K | Barbieri et al. (2026) |
| Calor específico del sólido | $c_s$ | 825 J/kg/K | Barbieri et al. (2026) |
| Conductividad de la pared (acero 304, 80 K) | $k_w$ | 8 W/m/K | NIST (s. f.) |
| Calor específico de la pared (acero 304, 80 K) | $c_w$ | 200 J/kg/K | NIST (s. f.) |
| Propiedades del H₂ | $c_p(P),\ c_v(P),\ k_g(P)$ | tabla a 80 K, 0,1–10 MPa | MINIREFPROP ([`inputs/h2_propiedades_80K.csv`](inputs/h2_propiedades_80K.csv)) |
| Temperatura del baño, de la alimentación e inicial | $T_{baño},\ T_{H_2},\ T_0$ | 80 K | — |
| Presión inicial | $P_0$ | 0,1 MPa (14,1 g de H₂ iniciales) | — |
| Coeficiente externo pared–baño | $U$ | 36 – 2500 W/m²/K | parámetro de diseño estudiado |
| Tiempo de carga | $t_f$ | 900 s (15 min) | — |
| Presión máxima | $P_{max}$ | 6 MPa | — |

## 2. Esquema físico

![Esquema físico del proceso de carga por crioadsorción](esquema_HydrogenAdsorption.png)

*Figura 1. Esquema del proceso:*

- *El H₂ de alimentación (flecha roja) se enfría a 80 K en un intercambiador de calor.*
- *El H₂ frío (flecha azul) entra al tanque relleno con partículas de carbón activado AX-21 (círculos negros). Allí una parte queda como gas en los espacios entre partículas (puntos azules) y otra parte difunde al interior de los poros de cada partícula, donde se adsorbe (detalle de la partícula, a la izquierda).*
- *El calor liberado por la adsorción se evacúa radialmente hacia la pared, que está en contacto con el baño criogénico.*

## 3. Modelo matemático

El modelo es el de [HydrogenAdsorption.jl v1.1.0](https://github.com/Kieraan/HydrogenAdsorption.jl): un modelo de orden reducido, unidimensional en la dirección radial, que acopla la transferencia de calor con el balance de masa y la isoterma de adsorción. Las únicas diferencias de este trabajo son el flujo $\dot m_{in}(t)$ variable en el tiempo y las propiedades del H₂ dependientes de la presión (sección 5.1).

**Isoterma de Dubinin–Astakhov modificada (MDA).** Da la cantidad adsorbida en equilibrio en cada punto del lecho:
```math
$$n_a(P,T) = n_0 \exp\left[-\left(\frac{RT}{\alpha + \beta T}\right)^{m} \ln^{m}\!\left(\frac{p_0}{P}\right)\right]$$
```

**Calor isostérico de adsorción.** Depende de la carga local:
```math
$$\Delta H = \alpha\,\left[\ln\left(\frac{n_0}{n_a}\right)\right]^{1/m}$$
```

**Balance de energía del lecho** (coordenadas cilíndricas, por unidad de volumen de lecho). Los cuatro términos de la derecha son, en orden:

1. la conducción radial;
2. el calor de adsorción;
3. la entalpía del H₂ que entra;
4. el trabajo de compresión del gas.

```math
$$\left[\rho_s(1-\varepsilon_b)c_s + \rho_g\varepsilon_b c_{p,g} + n_a\rho_s(1-\varepsilon_b)M_{H_2}c_{v,g}\right]\frac{\partial T}{\partial t} = \frac{k_{\text{eff}}}{r}\frac{\partial}{\partial r}\left(r\frac{\partial T}{\partial r}\right) + \rho_s(1-\varepsilon_b)\,\Delta H\,\frac{\partial n_a}{\partial t} + \frac{\dot m_{in}(t)}{V}c_{p,g}\,(T_{H_2} - T) + \varepsilon_b\frac{dP}{dt}$$
```
La conductividad efectiva del lecho es $k_{\text{eff}} = k_s(1-\varepsilon_b) + k_g(P)\,\varepsilon_b$.

**Balance de masa promediado en el volumen.** La densidad media del gas $\bar\rho$ aumenta con el H₂ que entra y disminuye con el que se adsorbe:

```math
$$\frac{d\bar\rho}{dt} = \frac{\dot m_{in}(t)}{V\varepsilon_b} - \frac{\rho_s(1-\varepsilon_b)M_{H_2}}{\varepsilon_b}\,\frac{d\bar n_a}{dt}, \qquad \bar f = \frac{2}{R_T^2}\int_0^{R_T} f\,r\,dr$$
```

**Gas ideal con presión uniforme.**
```math
$$P = \bar\rho\,\frac{R}{M_{H_2}}\,T_H, \qquad T_H = \frac{1}{\overline{(1/T)}}, \qquad \rho_g(r) = \frac{P\,M_{H_2}}{R\,T(r)}$$
```

**Condiciones de borde.**

- En el eje se impone simetría: $\left.\partial T/\partial r\right|_{r=0} = 0$.
- En la interfaz lecho–pared el flujo de calor es continuo: $-k_{\text{eff}}\left.\partial T/\partial r\right|_{R_T} = k_w\,\dfrac{T(R_T) - T_w}{e/2}$.

**Balance de energía de la pared.** La pared recibe calor del lecho y lo entrega al baño a través del coeficiente externo $U$:
```math
$$m_w c_w \frac{dT_w}{dt} = \underbrace{k_w A_i \frac{T(R_T) - T_w}{e/2}}_{Q_{\text{lecho}}} - \underbrace{\left(\frac{e}{2k_w} + \frac{1}{U}\right)^{-1} A_o\,(T_w - T_{\text{baño}})}_{Q_{\text{baño}}}$$
```

**Condiciones iniciales.** Al inicio todo el tanque está en equilibrio: $T(r,0) = T_w(0) = 80$ K, $P(0) = 0{,}1$ MPa y $n_a(r,0) = n_a(0{,}1\ \text{MPa}, 80\ \text{K})$.

**Masas.** La masa de H₂ almacenada se divide en adsorbida y gas:
```math
$$m_{ads} = \bar n_a\, m_s\, M_{H_2}, \qquad m_{gas} = \bar\rho\, V\,\varepsilon_b, \qquad m_{total} = m_{ads} + m_{gas}$$
```

## 4. Métodos numéricos

### 4.1 Discretización y solución del sistema (HydrogenAdsorption.jl)

**Discretización espacial.** El código usa el método de líneas. Las derivadas radiales se aproximan con diferencias finitas centradas de segundo orden sobre una malla uniforme. En el eje y en la interfaz con la pared se usan diferencias descentradas de segundo orden. En este trabajo se usó una malla de 76 nodos ($\Delta r \approx 0{,}63$ mm), que permite simular cada carga en 0,5–3 s.

**Sistema resultante.** Es un sistema de ecuaciones algebraico-diferenciales (DAE) de índice 1, con $3n_r + 3 = 231$ incógnitas:

- **diferenciales:** temperaturas de los nodos interiores, $\bar\rho$ y $T_w$;
- **algebraicas:** $n_a$ en cada nodo (isoterma), $P$ (gas ideal), densidades locales y temperatura de la interfaz lecho–pared (continuidad del flujo de calor).

**Integración en el tiempo.** El sistema se integra con **IDA** (Sundials), un método BDF de orden y paso variables:

- solver lineal denso (LAPACK);
- tolerancia relativa $10^{-4}$ y absoluta $10^{-6}$;
- IDA calcula las condiciones iniciales consistentes de las variables algebraicas.

Los promedios cilíndricos ($\bar n_a$, $T_H$) se integran con la regla del trapecio.

### 4.2 Optimización del flujo de alimentación (este trabajo)

**Parametrización del flujo.** $\dot m_{in}(t)$ es una rampa lineal por tramos definida por 5 nodos $\mathbf z = (z_1,\dots,z_5)$, ubicados en $t$ = 0, 225, 450, 675 y 900 s. El caso base (flujo constante) corresponde a un único nodo.

**Problema de optimización.**
```math
$$\max_{\mathbf z \ge 0}\; m_{ads}(t_f) \quad \text{s.a.}\quad \max_{r,t} T(r,t) \le T_{max}, \qquad \max_t P(t) \le P_{max} = 6\ \text{MPa}$$
```

**Restricciones como penalizaciones.** Se incorporan como penalizaciones lineales, con masas en g, temperaturas en K y presiones en bar:
```math
$$f(\mathbf z) = -m_{ads}(t_f) + 100\,\max(0,\ T_{pico} - T_{max}) + 100\,\max(0,\ P_{pico} - P_{max})$$
```

La restricción de presión se evalúa sobre toda la carga ($P_{pico}$) y no solo al final. Con una restricción solo sobre la presión final, el optimizador encontraba rampas que superaban los 7 MPa a mitad de la carga.

**Método de optimización.** $f$ se minimiza con el método simplex de **Nelder–Mead** (Optim.jl). Es un método sin derivadas, adecuado porque cada evaluación de $f$ es una simulación completa del DAE y las penalizaciones hacen que $f$ no sea suave. Detalles de la implementación:

- **Escalamiento:** las variables se expresan en unidades de $10^{-5}$ kg/s.
- **Iteraciones:** 150 por arranque.
- **Simulaciones fallidas:** se penalizan con $f = 10^6$.
- **Puntos de partida:** dos, el flujo constante óptimo y un pulso inicial alto. Se conserva el mejor.
- **Caso base:** barrido logarítmico de 25 flujos constantes entre $0{,}05$ y $15\times10^{-5}$ kg/s. Se elige el mejor factible y se refina con Nelder–Mead.
- **Verificación final:** se vuelve a simular cada solución y se comprueba su factibilidad, con tolerancias de 0,5 K y 0,1 % en presión.

**Barrido.** Se resolvieron 4 valores de $T_{max}$ (90, 100, 110 y 120 K) × 6 valores de $U$ (36, 100, 200, 500, 1000 y 2500 W/m²/K) = 24 casos, cada uno con caso base y caso nuevo. El barrido completo tarda unos 40 min.

## 5. Código

### 5.1 Modificaciones respecto del paquete original

**No se modificó ningún archivo original de HydrogenAdsorption.jl**: ni `src/`, ni los scripts de validación, ni `Project.toml`/`Manifest.toml`. Las modificaciones se implementaron en archivos nuevos que usan las funciones públicas del paquete (`MDA_adsorption!`, `dae_setup`, `coefficient_matrix`, `cyl_avg` y las estructuras de parámetros).

1. **Flujo de alimentación dependiente del tiempo.** El residuo del paquete (`MDA_adsorption!`) se envuelve en una función propia. Esa función reconstruye `OperationalParameters` en cada instante $t$ con $\dot m_{in}(t)$.
2. **Propiedades del H₂ dependientes de la presión.** En cada evaluación del residuo:
   - se interpolan $c_p$, $c_v$ y $k_g$ a la presión actual desde la tabla MINIREFPROP;
   - se reconstruye `MaterialProperties`;
   - se recalcula $k_{\text{eff}}(P)$ y se reescala la matriz de conducción, que es proporcional a $k_{\text{eff}}$. Esto se hace en una copia propia de cada simulación.
3. **Parametrización criogénica.** Propiedades térmicas a 80 K con fuentes (tabla de la sección 1).
4. **Optimización.** Método de la sección 4.2, con objetivo seleccionable: masa adsorbida (`meta = :ads`) o masa total (`meta = :total`).
5. **Postproceso.** Reparto de la masa en alimentado ($\int\dot m_{in}\,dt$), adsorbido y gas; fracción adsorbida; presión y temperatura pico; tablas CSV y figuras.

### 5.2 Archivos nuevos

| Archivo | Contenido |
|---|---|
| [`cryo_ramp.jl`](cryo_ramp.jl) | Base del modelo nuevo. Incluye: tabla e interpolación de propiedades del H₂ (`props_h2`); parámetros criogénicos (`build_cryo`); rampa $\dot m_{in}(t)$ (`make_ramp`); simulación con flujo y propiedades variables (`run_charge`); métricas (`metrics`, `masa_inicial`, `masa_alimentada`); función objetivo penalizada (`objective`). |
| [`sens_keff.jl`](sens_keff.jl) | Optimización y barridos. Incluye: flujo constante óptimo (`cte_por_barrido`); rampa óptima (`optim_nodes`, `caso`); barrido $T_{max}\times U$ (`tabla_final`); re-simulación de una tabla existente para agregar columnas (`completar_tabla`). |
| [`perfiles.jl`](perfiles.jl) | Figuras. Incluye: perfiles temporales y radiales (`perfiles`); masa frente a $T_{max}$ y frente a $U$ (`grafico_masa_neta`, `grafico_masa_vs_U`); conjunto de figuras de adsorción (`graficos_adsorcion`). |
| [`inputs/h2_propiedades_80K.csv`](inputs/h2_propiedades_80K.csv) | Tabla MINIREFPROP de $c_p$, $c_v$ y $k_g$ del H₂ a 80 K, de 0,1 a 10 MPa. |
| [`cryo_ramp_historial.jl`](cryo_ramp_historial.jl) | Corridas exploratorias iniciales con parámetros antiguos, que ya no se usan. Se conserva por trazabilidad. |
| [`prueba.jl`](prueba.jl) | Verificación de la instalación: corre la validación original del paquete (`finite_model_xiao.jl`). |

Todos los CSV se escriben con `;` como separador y `,` decimal, para abrirlos directamente en Excel en español.

### 5.3 Contenido del repositorio

El repositorio es la carpeta completa `HydrogenAdsorption.jl-1.1.0`: el paquete original más los archivos nuevos. Los scripts cargan el paquete como proyecto local (`using HydrogenAdsorption` con `--project=.`), así que el paquete debe ir completo en la misma carpeta. Los archivos marcados con ★ son nuevos.

```
HydrogenAdsorption.jl-1.1.0/
├── README.md                     ★ tecnología, brecha, modificación y resultado principal
├── modelo.md                     ★ este archivo
├── esquema_HydrogenAdsorption.png ★ esquema físico
│
├── cryo_ramp.jl                  ★ modelo con m_in(t) y propiedades del H₂ según P
├── sens_keff.jl                  ★ optimización, barrido T_max × U, tablas
├── perfiles.jl                   ★ figuras
├── cryo_ramp_historial.jl        ★ corridas exploratorias antiguas (obsoletas)
├── prueba.jl                     ★ verificación de la instalación
│
├── inputs/
│   ├── h2_propiedades_80K.csv    ★ tabla MINIREFPROP del H₂ a 80 K
│   └── xiao*.csv, hermosilla*    datos de validación del paquete original
├── outputs/cryo/                 ★ resultados
│   ├── tabla_final_max_ads.csv       barrido optimizando masa adsorbida (principal)
│   ├── tabla_final.csv               barrido optimizando masa total
│   ├── tabla_final_adsorcion.csv     tabla anterior re-simulada con columnas de adsorción
│   ├── masa_ads_vs_Tmax.png, masa_ads_vs_U.png, pct_ads_vs_U.png
│   ├── masa_neta_vs_Tmax.png, masa_neta_vs_U.png
│   └── perfiles_temporales_*.png/.svg, perfiles_radiales_*.png/.svg
│
├── src/                          código fuente del paquete (sin modificar)
│   ├── HydrogenAdsorption.jl
│   ├── adsorption_systems.jl
│   ├── coefficient_matrix.jl
│   └── equations_of_state.jl
├── test/coefficient_matrix_test.jl
├── Project.toml                  dependencias del paquete (sin modificar)
├── Manifest.toml                 versiones exactas de las dependencias
├── LICENSE, CHANGES_R2.md, README_paquete.md (README original del paquete)
└── main.jl, finite_model_xiao*.jl, … scripts originales del paquete (validación)
```



### 5.4 Cómo reproducir

Requiere Julia 1.10 (probado con 1.10.13). Desde la carpeta del repositorio:

```julia
# julia --project=.
using Pkg
Pkg.instantiate()          # instala las versiones exactas de Manifest.toml (solo la primera vez)

include("cryo_ramp.jl")    # solo define funciones
include("sens_keff.jl")
tabla_final(meta = :ads)   # 24 casos T_max × U, ~40 min -> outputs/cryo/tabla_final_max_ads.csv
                           

include("perfiles.jl")
graficos_adsorcion()       # masa_ads_vs_Tmax, masa_ads_vs_U, pct_ads_vs_U y perfiles 110 K
perfiles(T_max = 120.0, U = 200.0, tabla = TABLA_MAX_ADS, sufijo = "_max_ads_120K")
perfiles(T_max = 90.0,  U = 200.0, tabla = TABLA_MAX_ADS, sufijo = "_max_ads_90K")
```

Para rehacer solo las figuras no hace falta repetir la optimización: `perfiles.jl` lee los flujos óptimos desde la tabla guardada en `outputs/cryo/`. Con `tabla_final()` (sin `meta`) se obtiene el barrido que maximiza la masa total.

## 6. Análisis: caso base vs caso nuevo

- **Caso base:** flujo constante óptimo. Es la operación que el paquete permite directamente.
- **Caso nuevo:** rampa de flujo óptima.

Ambos se optimizan para maximizar la masa adsorbida con los mismos límites de temperatura y presión. Los resultados completos están en [`outputs/cryo/tabla_final_max_ads.csv`](outputs/cryo/tabla_final_max_ads.csv). Todos los casos de la tabla son factibles.

### 6.1 H₂ adsorbido durante la carga

En la siguiente tabla, "adsorbido durante la carga" es el H₂ adsorbido al final menos el adsorbido inicial (13,8 g).

| T_max (K) | U (W/m²/K) | Constante (g) | Rampa (g) | Ganancia | P máx. constante / rampa (MPa) |
|---|---|---|---|---|---|
| 90 | 36 | 6,82 | 7,69 | +12,8 % | 0,44 / 0,49 |
| 90 | 100 | 7,81 | 8,66 | +10,9 % | 0,48 / 0,53 |
| 90 | 200 | 8,26 | 9,80 | +18,6 % | 0,50 / 0,61 |
| 90 | 500 | 8,59 | 9,76 | +13,6 % | 0,51 / 0,59 |
| 90 | 1000 | 8,71 | 9,54 | +9,5 % | 0,52 / 0,56 |
| 90 | 2500 | 8,78 | 10,08 | +14,8 % | 0,52 / 0,60 |
| 100 | 36 | 15,63 | 17,77 | +13,7 % | 1,67 / 2,09 |
| 100 | 100 | 18,21 | 21,06 | +15,7 % | 1,98 / 2,61 |
| 100 | 200 | 19,33 | 22,35 | +15,6 % | 2,13 / 2,84 |
| 100 | 500 | 20,09 | 23,32 | +16,1 % | 2,24 / 3,02 |
| 100 | 1000 | 20,35 | 23,61 | +16,0 % | 2,27 / 3,09 |
| 100 | 2500 | 20,52 | 23,78 | +15,9 % | 2,30 / 3,12 |
| 110 | 36 | 27,55 | 28,54 | +3,6 % | 6,00 / 6,00 |
| 110 | 100 | 29,21 | 30,39 | +4,0 % | 6,00 / 6,00 |
| 110 | 200 | 29,82 | 30,82 | +3,4 % | 6,00 / 6,00 |
| 110 | 500 | 30,22 | 31,23 | +3,3 % | 6,00 / 6,00 |
| 110 | 1000 | 30,35 | 31,51 | +3,8 % | 6,00 / 6,00 |
| 110 | 2500 | 30,43 | 31,60 | +3,8 % | 6,00 / 6,00 |
| 120 | 36 | 27,55 | 29,17 | +5,9 % | 6,00 / 6,00 |
| 120 | 100 | 29,21 | 31,31 | +7,2 % | 6,00 / 6,00 |
| 120 | 200 | 29,82 | 31,75 | +6,5 % | 6,00 / 6,00 |
| 120 | 500 | 30,22 | 32,05 | +6,1 % | 6,00 / 6,00 |
| 120 | 1000 | 30,35 | 32,36 | +6,6 % | 6,00 / 6,00 |
| 120 | 2500 | 30,43 | 32,46 | +6,7 % | 6,00 / 6,00 |

**Dos regímenes según qué límite manda:**

- **T_max = 90–100 K, limita la temperatura.** La presión no supera 3,1 MPa y el lecho llega justo a $T_{max}$. La rampa gana entre **+10 y +19 %**.
- **T_max = 110–120 K, limita la presión.** Todos los casos llegan a 6 MPa.
  - Con flujo constante el lecho no pasa de ~108 K, por lo que el resultado a 110 K y a 120 K es idéntico.
  - La rampa sí aprovecha el margen de temperatura: llega a 110 K, o a 114–118 K cuando T_max = 120 K. Gana **+3 a +4 %** a 110 K y **+6 a +7 %** a 120 K.

### 6.2 Por qué funciona la rampa

![Perfiles temporales a T_max = 90 K](outputs/cryo/perfiles_temporales_max_ads_90K.png)

*Figura 2. Perfiles temporales para T_max = 90 K, U = 200 W/m²/K (régimen limitado por temperatura).*

**Régimen limitado por temperatura (T_max = 90 K, Figura 2).**

- **Flujo constante:** el lecho se calienta lentamente y toca 90 K recién al final de la carga. Esto significa que durante casi toda la carga hubo margen de temperatura sin usar.
- **Rampa:** parte con un pulso cuatro veces mayor. El lecho llega a 90 K en ~3,5 min y se mantiene en el límite. Después reduce el flujo para no sobrepasarlo y lo vuelve a subir al final, cuando ya no queda tiempo para que el calor generado eleve la temperatura del centro. Esta estrategia aprovecha al máximo la condición criogénica inicial del lecho, cargando la mayor cantidad de gas mientras este se adsorba mejor.

El resultado es que la rampa mantiene el lecho en el límite térmico durante más tiempo y aprovecha todo el margen disponible.

![Perfiles radiales a T_max = 120 K](outputs/cryo/perfiles_radiales_max_ads_120K.png)

*Figura 3. Perfiles radiales de temperatura a 1, 3,8, 7,5 y 15 min para T_max = 120 K, U = 200 W/m²/K (régimen limitado por presión).*

**Perfiles radiales (Figura 3).**

- **Dónde está el límite térmico:** el máximo de temperatura está siempre en el centro del lecho, mientras la pared se mantiene en 81–84 K. La diferencia centro–pared llega a ~30 K, de modo que lo que limita la capacidad es la conducción dentro del lecho.
- **Flujo constante:** alcanza su máximo (~107 K) a mitad de la carga.
- **Rampa:** carga más al inicio y alcanza ~114 K a los 3,8 min. Al final de la carga el centro queda en ~100 K, 6 K más frío que con flujo constante. Como el lecho está más frío al llegar a 6 MPa, el sólido retiene más H₂ a la misma presión.

### 6.3 Efecto del coeficiente externo U

![H₂ adsorbido vs U](outputs/cryo/masa_ads_vs_U.png)

*Figura 4. H₂ adsorbido durante la carga en función de U, para cada T_max. La curva de flujo constante a 110 K queda bajo la de 120 K porque son idénticas.*

**Rendimientos decrecientes.** Aumentar U siempre mejora la carga, pero la mejora se satura. Por ejemplo, a T_max = 100 K con rampa:

| U (W/m²/K) | 36 | 500 | 2500 |
|---|---|---|---|
| H₂ adsorbido durante la carga (g) | 17,8 | 23,3 | 23,8 |

Casi todo el beneficio se obtiene hasta U ≈ 200–500 W/m²/K. Sobre ese valor, la resistencia que domina es la conducción del lecho y no el intercambio pared–baño. Desde el punto de vista del diseño, no se justifica un sistema de enfriamiento externo más intenso que ~500 W/m²/K, sino que habría que buscar mejorar la transferencia de calor dentro del tanque.

### 6.4 Reparto entre fase adsorbida y gas

![Fracción adsorbida](outputs/cryo/pct_ads_vs_U.png)

*Figura 5. Fracción del H₂ alimentado que queda adsorbida en el sólido.*

**Efecto de T_max.** La fracción de lo alimentado que queda adsorbida casi no depende de U, pero sí de T_max:

| T_max | Fracción adsorbida |
|---|---|
| 90 K | ~85 % |
| 100 K | 71–76 % |
| 110–120 K | ~61 % |

A mayor temperatura y presión, una parte creciente del H₂ queda como gas comprimido en los poros. Al final de la carga, a 120 K, hay ~46 g adsorbidos y ~20 g en fase gas.

**Efecto de la rampa.** A 100 K la rampa tiene una fracción adsorbida 2–3 puntos menor que el flujo constante, porque trabaja a mayor presión. Aun así adsorbe más masa en términos absolutos, ya que alimenta bastante más H₂.

### 6.5 Verificación de Resultados

- **Objetivo de la optimización.** Optimizar la masa total en vez de la adsorbida ([`tabla_final.csv`](outputs/cryo/tabla_final.csv)) da el mismo flujo constante óptimo y rampas con diferencias menores a ±0,6 g de H₂ adsorbido. Con P y T acotados, cargar más gas y adsorber más van de la mano.
- **Unicidad de la rampa.** La forma de la rampa óptima no es única: distintas combinaciones de nodos alcanzan masas similares (±0,5 g), lo que explica las pequeñas irregularidades de las curvas frente a U.
- **Balance de masa.** Cierra exactamente: la masa neta cargada coincide con $\int \dot m_{in}\,dt$.
- **Limitación de las propiedades del H₂.** Se tomaron a 80 K, aunque el lecho alcanza 108–118 K. Esto afecta principalmente a $c_p$ y $k_g$ en las zonas más calientes.

## 7. Conclusiones

- **La rampa de flujo optimizada adsorbe más H₂ que el flujo constante en los 24 escenarios estudiados.** La ganancia es de **+10 a +19 %** cuando limita la temperatura (T_max = 90–100 K) y de **+3 a +7 %** cuando limita la presión de 6 MPa (T_max = 110–120 K). La rampa concentra el flujo al inicio, cuando el lecho está frío, y lo reduce cuando la temperatura se acerca al límite.
- **La temperatura máxima permitida es la variable que más influye en la carga.** Pasar de 90 a 110 K triplica el H₂ adsorbido durante la carga (de ~9 a ~31 g). Sobre 110 K pasa a limitar la presión y la carga se estanca.
- **La fracción de lo alimentado que queda adsorbida baja con la temperatura:** ~85 % a 90 K, 71–76 % a 100 K y ~61 % a 110–120 K.
- **El coeficiente externo U tiene rendimientos decrecientes sobre ~200–500 W/m²/K**, porque la resistencia dominante es la conducción del lecho. El pico de temperatura está siempre en el centro, con la pared cerca de 82 K.
- **Trabajo futuro:**
  - mejorar la conductividad del lecho, por ejemplo con aditivos conductores o aletas internas, ya que es la resistencia dominante;
  - usar propiedades del H₂ dependientes de la temperatura;
  - aumentar el número de nodos de la rampa o usar un control por retroalimentación de la temperatura del centro.
  - probar con distintos materiales (MOFs, Zeolitas, Aerogeles) y ver como responde su capacidad de adsorción y conducción a distintas condiciones térmicas y de presión. Esto implicaría cambiar los parámetros térmicos y de adsorción para cada sólido.
  - repetir el estudio con un tanque abierto, con flujo de hidrógeno criogénico en exceso para retirar el calor de adsorción, de esta forma se reduce la dependencia de la transferencia de calor radial hacia las paredes del tanque. Esto implicaría modificar los balances de masa y energía.

## 8. Referencias

Barbieri, C., Stefanizzi, M., Camporeale, S. M., & Torresi, M. (2026). Numerical study of the cooling effect in solid-state hydrogen storage via adsorption. En Journal of Physics Conference Series (Vol. 3351, Número 1, p. 012100). https://doi.org/10.1088/1742-6596/3351/1/012100

Conradie, K. HydrogenAdsorption.jl (v1.1.0) [Software]. https://github.com/Kieraan/HydrogenAdsorption.jl

NIST. (s. f.). https://trc.nist.gov/cryogenics/materials/304Stainless/304Stainless_rev.htm

## 9. Declaración de IA

Se utilizó Claude Sonnet 5.5 (Anthropic), entre el 10 de noviembre y el 9 de diciembre de 2026, para redactar eficientemente el código adicional al paquete original HydrogenAdsorption.jl (caso rampa, optimización, sensibilidad, gráficas, etc), así como para dar formato al documento README.md y modelo.md utilizando notación LaTex. La búsqueda bibliográfica, el objetivo de la optimización y la interpretación de los resultados son responsabilidad del estudiante Sebastián Rojas Chamudes.
