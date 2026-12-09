# ============================================================
# perfiles.jl — Perfiles temporales (flujo, presión, temperatura, masa)
# y perfiles radiales de temperatura: flujo constante vs rampa óptima
#
# Carga cryo_ramp.jl si hace falta (build_cryo, run_charge, metrics, T_END).
# Al hacer include solo define funciones; los ejemplos de uso están al final.
#
# Los nodos óptimos (en unidades de 1e-5 kg/s) se leen de
# outputs/cryo/tabla_final.csv para el (T_max, U) pedido, o se pasan a mano.
#
#   perfiles(T_max = 110.0, U = 200.0)   -> perfiles_temporales / perfiles_radiales
#   grafico_masa_neta()                   -> masa_neta_vs_Tmax.png desde la tabla
#   grafico_masa_vs_U()                   -> masa_neta_vs_U.png desde la tabla
# ============================================================
isdefined(Main, :build_cryo) || include("cryo_ramp.jl")
using Plots, Printf, CSV, DataFrames

const P_LIM = 6.0e6   # Pa
const TABLA_FINAL = "outputs/cryo/tabla_final.csv"
const TABLA_MAX_ADS = "outputs/cryo/tabla_final_max_ads.csv"   # optimizada por masa adsorbida

leer_tabla(archivo = TABLA_FINAL) = leer_csv(archivo; types = Dict("nodos_1e-5kgs" => String))

# Nodos (×1e-5 kg/s) de la tabla para un caso y modo ("constante" o "rampa")
function nodos_de_tabla(T_max, U, modo; archivo = TABLA_FINAL)
    df = leer_tabla(archivo)
    fila = df[(df.T_max_K .== T_max) .& (df.U_W_m2K .== U) .& (df.modo .== modo), :]
    nrow(fila) == 1 || error("No hay una fila única para T_max = $T_max, U = $U, modo = $modo en $archivo")
    return leer_lista(fila[1, "nodos_1e-5kgs"])
end

# Tamaños de letra y márgenes comunes, para que ningún texto quede cortado
const ESTILO = (guidefontsize = 11, tickfontsize = 9, legendfontsize = 8, titlefontsize = 12,
                left_margin = 6Plots.mm, bottom_margin = 4Plots.mm, right_margin = 3Plots.mm,
                top_margin = 3Plots.mm, framestyle = :box)

# Paleta categórica Okabe–Ito: colores bien distinguibles entre sí (y aptos para daltonismo)
const COLORES = [colorant"#0072B2", colorant"#D55E00", colorant"#009E73", colorant"#CC79A7",
                 colorant"#E69F00", colorant"#56B4E9", colorant"#000000"]
color_i(i) = COLORES[mod1(i, length(COLORES))]

# Malla radial en mm
rgrid_mm(prm) = collect(prm.r_span) .* 1000

function simular(nodos, prm)
    sol, _, mf = run_charge(nodos .* 1e-5; prm = prm)
    completa(sol) || @warn "La simulación no llegó a t = $T_END s" nodos sol.t[end]
    r = metrics(sol, prm)
    n_r = prm.n_r
    T_max_t = [maximum(u[1:n_r]) for u in sol.u]    # pico en el lecho vs tiempo
    T_ext   = [u[n_r] for u in sol.u]               # nodo exterior del lecho (interfaz con la pared)
    return (; sol, mf, r, T_max_t, T_ext)
end

# tabla: de dónde se leen los nodos (p. ej. TABLA_MAX_ADS); sufijo: se agrega al nombre
# de los archivos de salida para no pisar los de otra tabla.
function perfiles(; T_max = 110.0, U = 200.0, tabla = TABLA_FINAL,
                    nodos_cte   = nodos_de_tabla(T_max, U, "constante"; archivo = tabla),
                    nodos_rampa = nodos_de_tabla(T_max, U, "rampa"; archivo = tabla),
                    salida = "outputs/cryo", sufijo = "")
    mkpath(salida)
    prm = build_cryo(; U = U)
    casos = [("Flujo constante", nodos_cte,   color_i(1)),
             ("Rampa óptima",    nodos_rampa, color_i(2))]
    sims = [simular(n, prm) for (_, n, _) in casos]

    # ---------- Figura 1: perfiles temporales ----------
    tt = range(0.0, T_END, length = 451)
    pF = plot(; title = "Flujo de alimentación", ylabel = "m_in / g/s", xlabel = "t / min",
              legend = :top, ESTILO...)
    pP = plot(; title = "Presión", ylabel = "P / MPa", xlabel = "t / min",
              legend = :topleft, ESTILO...)
    pT = plot(; title = "Temperatura del lecho", ylabel = "T / K", xlabel = "t / min",
              legend = :right, ESTILO...)
    pM = plot(; title = "H₂ almacenado", ylabel = "m_H₂ / g", xlabel = "t / min",
              legend = :topleft, ESTILO...)

    for ((nombre, _, col), s) in zip(casos, sims)
        plot!(pF, tt ./ 60, s.mf.(tt) .* 1000, lw = 2, color = col, label = nombre)
        plot!(pP, s.r.t ./ 60, s.r.P ./ 1e6, lw = 2, color = col, label = nombre)
        plot!(pT, s.r.t ./ 60, s.T_max_t, lw = 2, color = col, label = "$nombre: máx.")
        plot!(pT, s.r.t ./ 60, s.T_ext, lw = 1.5, ls = :dot, color = col, label = "$nombre: borde r = R")
        plot!(pM, s.r.t ./ 60, s.r.m_tot .* 1000, lw = 2, color = col, label = "$nombre: total")
        plot!(pM, s.r.t ./ 60, s.r.m_ads .* 1000, lw = 2, ls = :dash, color = col, label = "$nombre: adsorbido")
    end
    hline!(pP, [P_LIM / 1e6], ls = :dash, color = :gray, label = "P máx")
    hline!(pT, [T_max], ls = :dash, color = :gray, label = "T máx")

    fig1 = plot(pF, pP, pT, pM, layout = (2, 2), size = (1200, 850),
                plot_title = "Carga criogénica de H₂ — T_max = $(Int(T_max)) K, U = $(Int(U)) W/m²/K",
                plot_titlefontsize = 13)
    savefig(fig1, joinpath(salida, "perfiles_temporales$sufijo.svg"))
    savefig(fig1, joinpath(salida, "perfiles_temporales$sufijo.png"))

    # ---------- Figura 2: perfiles radiales de temperatura ----------
    rmm = rgrid_mm(prm)
    tiempos = [60.0, 225.0, 450.0, 900.0]
    subs = []
    for ((nombre, _, _), s) in zip(casos, sims)
        p = plot(; title = nombre, xlabel = "r / mm", ylabel = "T / K", legend = :outerright,
                 ylims = (prm.T₀ - 2, T_max + 5), ESTILO...)
        for (k, tq) in enumerate(tiempos)
            u = s.sol(tq)
            plot!(p, rmm, u[1:prm.n_r], lw = 2.5, color = color_i(k + 2),
                  label = @sprintf("t = %.2g min", tq / 60))
        end
        hline!(p, [T_max], ls = :dash, color = :gray, label = "T máx")
        push!(subs, p)
    end
    fig2 = plot(subs..., layout = (1, 2), size = (1300, 480))
    savefig(fig2, joinpath(salida, "perfiles_radiales$sufijo.svg"))
    savefig(fig2, joinpath(salida, "perfiles_radiales$sufijo.png"))

    # ---------- Resumen numérico ----------
    println("\nResumen (T_max = $T_max K, U = $U):")
    for ((nombre, _, _), s) in zip(casos, sims)
        i = argmax(s.T_max_t)
        @printf("%-16s | m total = %.1f g | m ads = %.1f g | P final = %.2f MPa | T pico = %.1f K a t = %.1f min | T centro final = %.1f K\n",
                nombre, s.r.m_end * 1000, s.r.m_ads[end] * 1000, s.r.P_end / 1e6, s.T_max_t[i],
                s.r.t[i] / 60, s.r.T_center[end])
    end

    display(fig1); display(fig2)
    return fig1, fig2
end

# ---------- Masa neta vs T_max, leída de la tabla final ----------
# columna: qué masa graficar (p. ej. "m_neta_g", "m_ads_carga_g", "m_ads_g");
# Us: subconjunto de U a mostrar (por defecto todas las de la tabla)
function grafico_masa_neta(; archivo = TABLA_FINAL, salida = "outputs/cryo/masa_neta_vs_Tmax.png",
                             columna = "m_neta_g", ylabel = "Masa neta / g",
                             titulo = "Masa neta de H₂ cargada en 15 min", Us = nothing)
    df = leer_tabla(archivo)
    Us = Us === nothing ? sort(unique(df.U_W_m2K)) : Us
    cols = [color_i(i) for i in eachindex(Us)]
    p = plot(; title = titulo, xlabel = "T_max / K",
             ylabel = ylabel, legend = :outerright, size = (900, 500), ESTILO...)
    for (i, U) in enumerate(Us)
        for (modo, ls, mk) in (("constante", :dash, :circle), ("rampa", :solid, :square))
            d = sort(df[(df.U_W_m2K .== U) .& (df.modo .== modo), :], :T_max_K)
            nrow(d) == 0 && continue
            plot!(p, d.T_max_K, d[!, columna], ls = ls, marker = mk, lw = 2, color = cols[i],
                  label = "$modo, U = $(Int(U))")
        end
    end
    mkpath(dirname(salida)); savefig(p, salida); display(p)
    return p
end

# ---------- Masa neta vs U (análisis de diseño), una curva por T_max ----------
function grafico_masa_vs_U(; archivo = TABLA_FINAL, salida = "outputs/cryo/masa_neta_vs_U.png",
                             columna = "m_neta_g", ylabel = "Masa neta / g",
                             titulo = "Masa neta de H₂ cargada en 15 min vs U")
    df = leer_tabla(archivo)
    Tms = sort(unique(df.T_max_K))
    cols = [color_i(i) for i in eachindex(Tms)]
    p = plot(; title = titulo, xlabel = "U / W m⁻² K⁻¹",
             ylabel = ylabel, xscale = :log10, legend = :outerright,
             size = (900, 500), ESTILO...)
    for (i, Tm) in enumerate(Tms)
        for (modo, ls, mk) in (("constante", :dash, :circle), ("rampa", :solid, :square))
            d = sort(df[(df.T_max_K .== Tm) .& (df.modo .== modo), :], :U_W_m2K)
            nrow(d) == 0 && continue
            plot!(p, d.U_W_m2K, d[!, columna], ls = ls, marker = mk, lw = 2, color = cols[i],
                  label = "$modo, T_max = $(Int(Tm)) K")
        end
    end
    Us = sort(unique(df.U_W_m2K))
    xticks!(p, Us, string.(Int.(Us)))
    mkpath(dirname(salida)); savefig(p, salida); display(p)
    return p
end

# ---------- Conjunto de gráficos de la optimización por masa adsorbida ----------
function graficos_adsorcion(; archivo = TABLA_MAX_ADS, T_max = 110.0, U = 200.0)
    yl = "H₂ adsorbido en la carga / g"
    grafico_masa_neta(; archivo = archivo, columna = "m_ads_carga_g", ylabel = yl,
                      titulo = "H₂ adsorbido en el sólido durante la carga (15 min)",
                      Us = [36.0, 200.0, 2500.0], salida = "outputs/cryo/masa_ads_vs_Tmax.png")
    grafico_masa_vs_U(; archivo = archivo, columna = "m_ads_carga_g", ylabel = yl,
                      titulo = "H₂ adsorbido en el sólido durante la carga vs U",
                      salida = "outputs/cryo/masa_ads_vs_U.png")
    grafico_masa_vs_U(; archivo = archivo, columna = "pct_ads", ylabel = "Adsorbido / alimentado, %",
                      titulo = "Fracción del H₂ alimentado que queda adsorbida",
                      salida = "outputs/cryo/pct_ads_vs_U.png")
    perfiles(; T_max = T_max, U = U, tabla = archivo, sufijo = "_max_ads")
end

# ---- USO ----
# perfiles()                                   # caso de referencia: T_max = 110 K, U = 200
# perfiles(T_max = 120.0, U = 200.0)           # otro caso de la tabla
# perfiles(nodos_cte = [2.11], nodos_rampa = [6.77, 2.55, 0.99, 0.61, 4.5])   # nodos a mano
# grafico_masa_neta()                          # masa neta vs T_max, todas las U
# grafico_masa_vs_U()                          # masa neta vs U, una curva por T_max
# graficos_adsorcion()                         # todo lo de la optimización por masa adsorbida
