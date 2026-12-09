# ============================================================
# sens_keff.jl  —  Barrido de U y tabla final de la carga criogénica
#
# Carga cryo_ramp.jl si hace falta (build_cryo, run_charge, metrics,
# objective, masa_inicial, completa). Al hacer include solo define funciones;
# los ejemplos de uso están comentados al final.
#
# Función de usuario:
#   tabla_final()  -> rampa vs constante para cada T_max y cada U del barrido
#                     (U de 36 a 2500 W/m²/K: único parámetro de diseño analizado)
#
# Los CSV nunca se sobrescriben: si el archivo ya existe se guarda como
# nombre_2.csv, nombre_3.csv, ... (pasa sobrescribir = true para forzarlo).
# ============================================================
isdefined(Main, :build_cryo) || include("cryo_ramp.jl")
using Optim, Printf

# ---------------- Constantes ----------------
const ESC   = 1e-5     # los nodos se optimizan en unidades de 1e-5 kg/s
const P_MAX = 6.0e6    # Pa, presión máxima admisible

# ---------------- Núcleo de optimización ----------------
# objective trabaja en kg/s; aquí z = kg/s / ESC
# meta = :total (masa total) o :ads (masa adsorbida en el sólido)
obj_s(z, prm, T_max; meta = :total) =
    objective(z .* ESC; prm = prm, T_max = T_max, P_max = P_MAX, meta = meta)

function optim_nodes(z0, prm, T_max; iters = 150, meta = :total)
    res = optimize(z -> obj_s(z, prm, T_max; meta = meta), z0, NelderMead(),
                   Optim.Options(iterations = iters, g_tol = 1e-8))
    return max.(Optim.minimizer(res), 0.0)
end

function resumen(z, prm, T_max)
    sol, _, _ = run_charge(z .* ESC; prm = prm)
    r = metrics(sol, prm)
    ok = completa(sol)
    return (m_end    = r.m_end * 1000,                 # g
            m_ini    = masa_inicial(prm) * 1000,       # g
            m_ads    = r.m_ads[end] * 1000,            # g, adsorbida al final
            m_ads0   = r.m_ads[1] * 1000,              # g, adsorbida al inicio
            m_gas    = r.m_gas[end] * 1000,            # g, gas en los poros al final
            m_alim   = masa_alimentada(z .* ESC) * 1000,   # g, ∫ m_in dt
            T_peak   = r.T_peak,                       # K
            P_end    = r.P_end / 1e6,                  # MPa
            P_peak   = r.P_peak / 1e6,                 # MPa, máxima durante la carga
            completa = ok,
            factible = ok && (r.T_peak <= T_max + 0.5) && (r.P_peak <= P_MAX * 1.001))
end

# Flujo constante: barrido logarítmico de flujos y se elige el mejor factible
function cte_por_barrido(prm, T_max; zs = exp.(range(log(0.05), log(15.0), length = 25)),
                         meta = :total)
    zbest = 0.0; mbest = -Inf
    for z in zs
        try
            r = resumen([z], prm, T_max)
            m = meta === :ads ? r.m_ads : r.m_end
            if r.factible && m > mbest
                zbest = z; mbest = m
            end
        catch e
            @warn "Simulación falló en el barrido" z exception = e
        end
    end
    isfinite(mbest) || @warn "Ningún flujo constante del barrido es factible; se usa z = 0. Baja el límite inferior de zs." T_max zs[1]
    return [zbest]
end

"""
Un caso completo. `kwargs` van a build_cryo (kₛ, cₛ, ...).
  - mejor flujo constante (barrido + refinamiento local)
  - mejor rampa de 5 nodos (2 arranques: desde el constante y desde un pulso inicial)
"""
function caso(; T_max = 100.0, U = 200.0, meta = :total, kwargs...)
    prm = build_cryo(; U = U, kwargs...)

    # 1) flujo constante
    z0 = cte_por_barrido(prm, T_max; meta = meta)
    zc = optim_nodes(z0, prm, T_max; iters = 60, meta = meta)
    obj_s(zc, prm, T_max; meta = meta) > obj_s(z0, prm, T_max; meta = meta) && (zc = z0)

    # 2) rampa de 5 nodos
    starts = [fill(zc[1], 5), [7.0, 2.5, 3.0, 3.5, 3.8]]
    zr = starts[1]; fr = Inf
    for s in starts
        z = optim_nodes(s, prm, T_max; meta = meta)
        f = obj_s(z, prm, T_max; meta = meta)
        f < fr && (fr = f; zr = z)
    end

    return (const_nodo = zc[1], cte = resumen(zc, prm, T_max),
            rampa_nodos = zr,   rampa = resumen(zr, prm, T_max))
end

# ---------------- Utilidades de salida ----------------
ganancia_neta(res) =
    100 * ((res.rampa.m_end - res.rampa.m_ini) / (res.cte.m_end - res.cte.m_ini) - 1)

# m_alimentada = ∫ m_in dt; m_ads_carga = adsorbido durante la carga (final - inicial);
# pct_ads = m_ads_carga / m_alimentada · 100 (fracción de lo que entra que queda adsorbida)
const CSV_COLA = join(["modo", "m_total_g", "m_neta_g", "m_alimentada_g", "m_ads_g", "m_ads_carga_g",
                       "m_gas_g", "pct_ads", "T_pico_K", "P_final_MPa",
                       "P_max_MPa", "factible", "nodos_1e-5kgs"], CSV_DELIM)

# prefijo: vector con las primeras columnas (ya formateadas como texto)
function filas_de(prefijo, res)
    out = String[]
    for (modo, r, nodos) in (("constante", res.cte,   [res.const_nodo]),
                             ("rampa",     res.rampa, res.rampa_nodos))
        m_ads_carga = r.m_ads - r.m_ads0
        pct = r.m_alim > 0 ? 100 * m_ads_carga / r.m_alim : 0.0
        campos = vcat(prefijo, modo, num(r.m_end), num(r.m_end - r.m_ini), num(r.m_alim),
                      num(r.m_ads), num(m_ads_carga), num(r.m_gas), num(pct; d = 1), num(r.T_peak),
                      num(r.P_end; d = 3), num(r.P_peak; d = 3), string(r.factible), "\"" * num_lista(nodos; d = 4) * "\"")
        push!(out, join(campos, CSV_DELIM))
    end
    return out
end

function linea(etiqueta, res)
    @printf("%-22s | constante: %.1f g, ads %.1f g (T=%.1f K, Pmax=%.2f MPa) | rampa: %.1f g, ads %.1f g (T=%.1f K, Pmax=%.2f MPa) | ganancia neta: %+.1f %%\n",
        etiqueta, res.cte.m_end, res.cte.m_ads, res.cte.T_peak, res.cte.P_peak,
        res.rampa.m_end, res.rampa.m_ads, res.rampa.T_peak, res.rampa.P_peak, ganancia_neta(res))
    (res.cte.factible && res.rampa.factible) || @warn "Caso con resultado NO factible" etiqueta
end

# Devuelve una ruta libre: ruta, o ruta_2, ruta_3, ... si ya existe
function ruta_libre(ruta)
    isfile(ruta) || return ruta
    base, ext = splitext(ruta)
    i = 2
    while isfile("$(base)_$i$ext"); i += 1; end
    return "$(base)_$i$ext"
end

function guardar(ruta, encabezado, filas; sobrescribir = false)
    mkpath(dirname(ruta))
    destino = sobrescribir ? ruta : ruta_libre(ruta)
    destino == ruta || @warn "$ruta ya existe; se guarda como $destino"
    open(destino, "w") do io
        println(io, encabezado)
        foreach(l -> println(io, l), filas)
    end
    println("\nGuardado en $destino")
    return destino
end

# ---------------- Tabla final: barrido de U, rampa vs constante ----------------
# U (coeficiente externo pared-baño) es el único parámetro de diseño que se analiza.
const U_BARRIDO = [36.0, 100.0, 200.0, 500.0, 1000.0, 2500.0]   # W/m²/K
const TMAX_BARRIDO = [90.0, 100.0, 110.0, 120.0]                 # K, límite de operación

"""
Rampa óptima vs flujo constante para cada combinación (T_max, U).
`kwargs` van a build_cryo (propiedades por defecto: ver build_cryo en cryo_ramp.jl).
Cada caso tarda ~2-3 min con malla gruesa.
"""
function tabla_final(; T_maxs = TMAX_BARRIDO, Us = U_BARRIDO, meta = :total,
                       archivo = meta === :ads ? "tabla_final_max_ads.csv" : "tabla_final.csv",
                       sobrescribir = false, kwargs...)
    filas = String[]
    for T_max in T_maxs, U in Us
        println("\n--- T_max = $T_max K, U = $U, meta = $meta ---")
        res = caso(; T_max = T_max, U = U, meta = meta, kwargs...)
        linea("T_max=$(Int(T_max)) U=$(Int(U))", res)
        append!(filas, filas_de([num(T_max), num(U)], res))
    end
    guardar("outputs/cryo/$archivo", join(["T_max_K", "U_W_m2K", CSV_COLA], CSV_DELIM), filas;
            sobrescribir = sobrescribir)
end

"""
Rehace una tabla ya optimizada con las columnas actuales (masa alimentada, adsorbida,
gas), re-simulando los nodos guardados en ella: no vuelve a optimizar (~1 min en total).
Ojo: los nodos del CSV están redondeados a 0,01, así que los valores pueden diferir
levemente de la tabla original; todas las columnas se recalculan con esos nodos.
"""
function completar_tabla(; entrada = "outputs/cryo/tabla_final.csv",
                           archivo = "tabla_final_adsorcion.csv", sobrescribir = false, kwargs...)
    df = leer_csv(entrada; types = Dict("nodos_1e-5kgs" => String))
    filas = String[]
    for T_max in unique(df.T_max_K), U in unique(df.U_W_m2K)
        sel = df[(df.T_max_K .== T_max) .& (df.U_W_m2K .== U), :]
        nrow(sel) == 0 && continue
        prm = build_cryo(; U = U, kwargs...)
        zc = leer_lista(sel[sel.modo .== "constante", "nodos_1e-5kgs"][1])
        zr = leer_lista(sel[sel.modo .== "rampa", "nodos_1e-5kgs"][1])
        res = (const_nodo = zc[1], cte = resumen(zc, prm, T_max),
               rampa_nodos = zr,   rampa = resumen(zr, prm, T_max))
        linea("T_max=$(Int(T_max)) U=$(Int(U))", res)
        append!(filas, filas_de([num(T_max), num(U)], res))
    end
    guardar("outputs/cryo/$archivo", join(["T_max_K", "U_W_m2K", CSV_COLA], CSV_DELIM), filas;
            sobrescribir = sobrescribir)
end

# ---------------- USO (descomenta una línea a la vez) ----------------
# completar_tabla()                                             # agrega columnas de adsorción sin re-optimizar
# tabla_final()                                                 # 4 T_max × 6 U = 24 casos, ~1 h
# tabla_final(meta = :ads)                                      # maximiza masa adsorbida -> tabla_final_max_ads.csv
# tabla_final(T_maxs = [110.0], archivo = "tabla_110K.csv")     # un subconjunto, a otro archivo
