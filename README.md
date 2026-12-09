**Proyecto individual · IIQ3843 Procesamiento de Hidrógeno · Pontificia Universidad Católica de Chile**
Autor: Sebastián Rojas Chamudes · Herramienta base: [HydrogenAdsorption.jl v1.1.0](https://github.com/Kieraan/HydrogenAdsorption.jl) (Julia)

> El modelo físico, el esquema, el modelo matemático, los métodos numéricos, el código, el análisis y las conclusiones están en [`modelo.md`](modelo.md).

## Resultado principal

Al cargar con H₂ un tanque cilíndrico criogénico relleno con adsorbente AX-21, la temperatura máxima permitida es la variable que más influye en la carga total. Los resultados muestran que utilizar una **rampa de flujo optimizada** permite cargar más hidrógeno que un flujo constante en 15 minutos bajo distintos casos de temperatura y presión máxima.

![Perfiles de carga: flujo constante vs rampa óptima (T_max = 120 K, U = 200 W/m²/K)](outputs/cryo/perfiles_temporales_max_ads_120K.png)

*Figura 1. Flujo de alimentación, presión, temperatura del lecho (máxima y en la pared) y masa de H₂ almacenada (total y adsorbida) durante 15 min de carga, para el caso base (flujo constante óptimo) y el caso nuevo (rampa óptima). T_max = 120 K, U = 200 W/m²/K, optimizado para maximizar la masa adsorbida. Es el escenario con mayor adsorción del estudio. Los parámetros se detallan en [`modelo.md`](modelo.md).*

En este caso la rampa termina con **45,5 g de H₂ adsorbido contra 43,6 g** con flujo constante. Durante la carga la rampa adsorbe 31,8 g frente a 29,8 g (**+6,5 %**), con un pico de 116,5 K y sin superar los 6 MPa. En los 24 escenarios estudiados (T_max de 90 a 120 K y U de 36 a 2500 W/m²/K), la rampa adsorbe más que el flujo constante en todos los casos: entre **+10 y +19 %** cuando limita la temperatura (T_max = 90–100 K) y entre **+3 y +7 %** cuando limita la presión (T_max = 110–120 K).

![H₂ adsorbido durante la carga vs T_max](outputs/cryo/masa_ads_vs_Tmax.png)

*Figura 2. H₂ adsorbido en el sólido durante 15 min de carga en función de la temperatura máxima permitida, para flujo constante (línea segmentada) y rampa óptima (línea continua), con U = 36, 200 y 2500 W/m²/K. Sobre 110 K la carga se estanca porque pasa a limitar la presión máxima de 6 MPa.*

---

## 1. Tecnología e impacto en la transición energética
En el contexto del impacto ambiental proveniente del uso de combustibles fósiles, el hidrógeno se presenta como una alternativa limpia para la descarbonización de la matriz energética, gracias a su alta densidad energética por unidad de masa (33,33 kWh/kg H₂) (Dematteis et al., 2026). Sin embargo, la principal barrera para su adopción competitiva es el elevado costo de almacenamiento y transporte: para la compresión a altas presiones (20-70 MPa) y la liquefacción (20 K), los dos métodos más maduros, los costos de almacenamiento pueden variar entre 6-7,5 kWh/kg H₂ y 5-10 kWh/kg LH₂ respectivamente (Dematteis et al., 2026), es decir, desde 15% hasta 30% del contenido energético del hidrógeno, además de involucrar procesos con condiciones de operación extremas. Por otro lado, el almacenamiento de H₂ en compuestos hidrogenados (como al amoníaco, por ejemplo), logra altas densidades, pero a costa de requerir catalizadores y temperaturas altas para su deshidrogenación (Yu & Wang, 2026).

Como alternativa, la **crioadsorción** es un método basado en el almacenamiento en estado sólido, en temperaturas criogénicas (80 K) y bajo presiones moderadas (1-10 MPa), lo que permite condiciones que propician la adsorción del hidrógeno dentro de un material poroso. Esta tecnología presenta la ventaja de ahorrar los costos y riesgos de los procesos de compresión y enfriamiento tradicionales, además de ser de fácil regeneración aumentando levemente la temperatura o disminuyendo la presión para volver a gasificar el hidrógeno (Ng et al., 2025).


## 2. Brecha

Actualmente, ninguna tecnología particular ha logrado alcanzar todas las metas impuestas por el U.S. Department of Energy (6,5 wt%, 50 g/L, 266 USD/kg, etc. (DOE, 2019)) (Ng et al., 2025), y el almacenamiento en materiales mediante fisisorción específicamente aún logra capacidades muy por debajo de los objetivos del DOE. Esta barrera se debe principalmente al calor de adsorción, el cual aumenta la temperatura del lecho, lo que disminuye su capacidad de adsorción a medida que se carga el gas. Para contrarrestar esto, la crioadsorción emplea condiciones criogénicas mediante enfriamiento por el exterior del tanque, aunque aún no se ha formalizado un protocolo estandarizado respecto a estrategias de carga (efecto del tipo de flujo frente a temperaturas y presiones permitidas), como sí existe el protocolo SAE J2601 para carga de H₂ presurizado en vehículos bajo diversas condiciones ambientales (SAE International, 2020).

En base a esto, se investigó el efecto de una rampa en el flujo de alimentación sobre la adsorción total dentro de un tanque cilíndrico cerrado de 2,5 L relleno con carbón activado AX-21, con el objetivo de maximizar el H₂ almacenado en 15 minutos, respetando temperaturas y presiones impuestas.

Se utilizó el código [HydrogenAdsorption.jl v1.1.0](https://github.com/Kieraan/HydrogenAdsorption.jl), un modelo radial 1-D de un tanque con adsorbente que acopla la transferencia de calor, el balance de masa y la isoterma de adsorción, y se resuelve como un sistema DAE (detalle en [`modelo.md`](modelo.md)). Sin embargo, en este paquete el flujo de alimentación `m_in` es un valor único por simulación y las propiedades del H₂ son constantes. El paquete simula una carga dada, pero no busca qué perfil de flujo en el tiempo maximiza el H₂ almacenado en un tiempo fijo respetando límites de temperatura y presión: no incluye ninguna rutina de optimización.

## 3. Modificación al código

No se modificó ningún archivo original del paquete. Las modificaciones se implementaron en archivos nuevos (`cryo_ramp.jl`, `sens_keff.jl`, `perfiles.jl`) que usan las funciones públicas del paquete:

1. **Flujo de alimentación dependiente del tiempo.** El residuo del modelo se envuelve para que el flujo sea una **rampa lineal por tramos de 5 nodos** (0, 225, 450, 675 y 900 s) en lugar de un valor constante.
2. **Propiedades del H₂ dependientes de la presión.** $c_p$, $c_v$ y $k_g$ se interpolan en cada instante, a la presión del tanque, desde una tabla MINIREFPROP a 80 K (0,1–10 MPa). La conductividad efectiva del lecho se actualiza en consecuencia.
3. **Parametrización criogénica con fuentes.** Se usaron propiedades a 80 K: acero 304 con $k_w$ = 8 W/m/K y $c_w$ = 200 J/kg/K (NIST, s. f.), y adsorbente con $k_s$ = 0,646 W/m/K y $c_s$ = 825 J/kg/K (Barbieri et al., 2026).
4. **Optimización.** Los 5 nodos de la rampa se optimizan con Nelder–Mead (Optim.jl) para maximizar el H₂ adsorbido a los 15 min. Los límites de temperatura máxima del lecho y de presión (6 MPa) se imponen durante toda la carga mediante penalizaciones.

El caso base es el flujo constante óptimo, que es lo que el paquete permite directamente. El caso nuevo es la rampa óptima. Se compararon en 24 escenarios: T_max = 90, 100, 110 y 120 K por U = 36, 100, 200, 500, 1000 y 2500 W/m²/K, siendo el coeficiente externo pared–baño U el parámetro de diseño estudiado.

## 4. Referencias

Barbieri, C., Stefanizzi, M., Camporeale, S. M., & Torresi, M. (2026). Numerical study of the cooling effect in solid-state hydrogen storage via adsorption. En Journal of Physics Conference Series (Vol. 3351, Número 1, p. 012100). https://doi.org/10.1088/1742-6596/3351/1/012100

Dematteis, E., Arruebarrena, G., Bochentyn, B., Dornheim, M., Gajec, M., Luczak, J., Ivanova, M., Mielewczyk-Gryń, A., Pedicini, R., Rizzi, P., Villajos, J., Woodliffe, L., & Saldivar, J. P. (2026). Solid-State Hydrogen Storage at Low Pressure: Materials, Limitations and Realistic Deployment Pathways. International Journal Of Hydrogen Energy, 296, 158682. https://doi.org/10.1016/j.ijhydene.2026.158682 

DOE Technical Targets for Onboard Hydrogen Storage for Light-Duty Vehicles. (2019, 26 diciembre). Energy.gov. https://www.energy.gov/cmei/fuels/doe-technical-targets-onboard-hydrogen-storage-light-duty-vehicles

Ng, M. S., Wang, G., Chakraborty, A., & Saha, B. B. (2025). Highly efficient hydrogen storage on porous materials under cryo-adsorption conditions. Next Energy, 9, 100382. https://doi.org/10.1016/j.nxener.2025.100382

NIST. (s. f.). https://trc.nist.gov/cryogenics/materials/304Stainless/304Stainless_rev.htm

SAE International. (2020). Fueling Protocols for Light Duty Gaseous Hydrogen Surface Vehicles. SAE Standards. https://doi.org/10.4271/j2601_202005

Yu, Q., & Wang, F. (2026). Liquid organic hydrogen carriers for reversible hydrogen storage: Fundamental catalytic insights and energy system design. Renewable And Sustainable Energy Reviews, 246, 117736. https://doi.org/10.1016/j.rser.2026.117736

## 5. Declaración de IA

Se utilizó Claude Sonnet 5.5 (Anthropic), entre el 10 de noviembre y el 9 de diciembre de 2026, para redactar eficientemente el código adicional al paquete original HydrogenAdsorption.jl (caso rampa, optimización, sensibilidad, gráficas, etc), así como para dar formato al documento README.md y modelo.md utilizando notación LaTex. La búsqueda bibliográfica, el objetivo de la optimización y la interpretación de los resultados son responsabilidad del estudiante Sebastián Rojas Chamudes.
