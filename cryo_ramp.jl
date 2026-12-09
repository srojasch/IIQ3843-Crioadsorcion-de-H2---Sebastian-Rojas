# ============================================================
# cryo_ramp.jl — Modelo de carga criogénica con flujo de alimentación m_in(t)
#
# Solo define funciones (no ejecuta nada al hacer include):
#   props_h2     -> cₚ, cᵥ, k_g del H2 a la presión P (tabla MINIREFPROP a 80 K)
#   build_cryo   -> parámetros del caso criogénico
#   make_ramp    -> rampa lineal por tramos de m_in(t)
#   run_charge   -> simulación de la carga (DAE con IDA; propiedades del H2 según P)
#   metrics      -> masas, presión y temperaturas a lo largo del tiempo
#   masa_inicial -> masa de H2 en el estanque en t = 0 (gas + adsorbida), kg
#   objective    -> función objetivo para optimizar los nodos de la rampa
#   plot_case    -> gráfico rápido de un caso
#
# Las corridas exploratorias que antes estaban al final de este archivo
# (con los parámetros térmicos antiguos) están en cryo_ramp_historial.jl.
# Uso típico: include("cryo_ramp.jl"); include("sens_keff.jl"); include("perfiles.jl")
# ============================================================
using HydrogenAdsorption, Sundials, Statistics, DataFrames, CSV, Plots, Optim

const T_END = 900.0   # s

# ============ 0. CSV en formato Excel en español ============
# Excel con configuración regional en español separa columnas con ';' y usa ',' decimal.
# Todos los CSV de outputs/cryo se escriben y leen así.
const CSV_DELIM = ';'
const CSV_DEC   = ','

num(x; d = 2) = replace(string(round(x, digits = d)), "." => CSV_DEC)      # 3.14159 -> "3,14"
num_lista(v; d = 2) = join(num.(v; d = d), " ")                             # [1.5, 2.0] -> "1,5 2,0"
leer_lista(s) = parse.(Float64, split(replace(string(s), CSV_DEC => ".")))  # "1,5 2,0" -> [1.5, 2.0]

leer_csv(archivo; kw...) = CSV.read(archivo, DataFrame; delim = CSV_DELIM, decimal = CSV_DEC, kw...)

# ============ 1. Propiedades del H2 en función de la presión ============
# Tabla MINIREFPROP a 80 K, 0,1 a 10 MPa (inputs/h2_propiedades_80K.csv).
# Interpolación lineal en P; fuera del rango se usa el valor del extremo.
struct TablaH2
    P::Vector{Float64}    # Pa
    cp::Vector{Float64}   # J/kg/K
    cv::Vector{Float64}   # J/kg/K
    k::Vector{Float64}    # W/m/K
end

function cargar_tabla_h2(archivo = joinpath(@__DIR__, "inputs", "h2_propiedades_80K.csv"))
    df = leer_csv(archivo)
    return TablaH2(df.P_MPa .* 1e6, df.cp_J_kgK, df.cv_J_kgK, df.k_W_mK)
end

const TABLA_H2 = cargar_tabla_h2()

function interp_lin(x, xs, ys)
    x <= xs[1]   && return ys[1]
    x >= xs[end] && return ys[end]
    i = searchsortedlast(xs, x)
    w = (x - xs[i]) / (xs[i+1] - xs[i])
    return ys[i] + w * (ys[i+1] - ys[i])
end

# (cₚ, cᵥ, k_g) del H2 a la presión P (Pa)
props_h2(P, tab::TablaH2 = TABLA_H2) =
    (interp_lin(P, tab.P, tab.cp), interp_lin(P, tab.P, tab.cv), interp_lin(P, tab.P, tab.k))

# ============ 2. Parámetros del caso criogénico ============
# Propiedades térmicas a 80 K:
#   pared (acero):  k_wall = 8 W/m/K, c_wall = 200 J/kg/K
#   adsorbente:     kₛ = 0,646 W/m/K, cₛ = 825 J/kg/K
#   H2:             cₚ(P), cᵥ(P), k_g(P) desde la tabla MINIREFPROP (h2_tabla = true).
#                   Con h2_tabla = false se usan las constantes cₚ, cᵥ, k_g de los argumentos.
# k_eff = kₛ(1-ε_b) + k_g(P) ε_b también cambia con la presión.
function build_cryo(; dr_factor = 8.0, U = 36.0, T_bath = 80.0, T_H2 = 80.0,
                      T₀ = 80.0, Pᵢ = 0.1e6,
                      cₛ = 825.0,
                      c_wall = 200.0,
                      kₛ = 0.646,
                      k_wall = 8.0,
                      h2_tabla = true,
                      cₚ = 12000.0, cᵥ = 7200.0, k_g = 0.076)   # solo si h2_tabla = false
    if h2_tabla
        cₚ, cᵥ, k_g = props_h2(Pᵢ)      # valores iniciales; en la simulación se actualizan con P
    end
    V = 2.4946e-3
    R_T = 0.0469
    L = V / (pi * R_T^2)
    e = 0.0508 - 0.0469
    m_wall = 3.714
    Ai = 2 * pi * R_T * L
    Ao = 2 * pi * (R_T + e) * L
    MDA_params = MDAParameters(71.6, 1470e6, 3080.0, 18.9, 2.0)
    ρₛ = 517.6; ε_b = 0.49
    mₛ = ρₛ * (1 - ε_b) * V
    M_H2 = 2.0159e-3; R = 8.314
    k_eff = kₛ * (1 - ε_b) + k_g * ε_b
    dr_nominal = (1 / 2)^5 * 0.0025 * dr_factor     # dr_factor = 1 es la malla fina original
    n_r, r_span, A, b = coefficient_matrix(R_T, dr_nominal, k_eff, U, T_bath)
    r_span = collect(r_span)
    dr = r_span[2] - r_span[1]
    material = MaterialProperties(ρₛ, cₛ, mₛ, kₛ, ε_b, cₚ, cᵥ, M_H2, R, k_g, k_eff)
    geometric = GeometricParameters(n_r, dr, V, L, A, b, r_span, R_T, e, Ao, Ai, c_wall, m_wall, k_wall)
    return (; MDA_params, material, geometric, U, T_bath, T_H2, T₀, Pᵢ,
              n_r, r_span, R_T, V, ε_b, M_H2, mₛ, h2_tabla)
end

# Propiedades del material a la presión P: cₚ, cᵥ, k_g y k_eff actualizados
function material_a_presion(mp::MaterialProperties, P)
    cₚ, cᵥ, k_g = props_h2(P)
    k_eff = mp.kₛ * (1 - mp.ε_b) + k_g * mp.ε_b
    return MaterialProperties(mp.ρₛ, mp.cₛ, mp.mₛ, mp.kₛ, mp.ε_b, cₚ, cᵥ, mp.M_H2, mp.R, k_g, k_eff)
end

# ============ 3. Rampa de flujo lineal por tramos ============
function make_ramp(m_nodes; t_end = T_END)
    length(m_nodes) == 1 && return t -> m_nodes[1]      # flujo constante
    tn = collect(range(0.0, t_end, length = length(m_nodes)))
    return function (t)
        t <= tn[1] && return m_nodes[1]
        t >= tn[end] && return m_nodes[end]
        i = searchsortedlast(tn, t)
        w = (t - tn[i]) / (tn[i+1] - tn[i])
        return m_nodes[i] + w * (m_nodes[i+1] - m_nodes[i])
    end
end

# ============ 4. Simulación de la carga con m_in(t) ============
function run_charge(m_nodes; prm = build_cryo(), t_end = T_END, reltol = 1e-4, abstol = 1e-6)
    (; MDA_params, material, geometric, U, T_bath, T_H2, T₀, Pᵢ, n_r, h2_tabla) = prm
    m_in_fun = make_ramp(m_nodes; t_end = t_end)

    # La matriz de conducción es proporcional a k_eff: A(P) = A_ref · k_eff(P) / k_eff_ref.
    # Se usa un buffer propio de esta simulación, que se reescala en cada evaluación.
    g = geometric
    A_ref = copy(g.A)
    k_ref = material.k_eff
    A_buf = copy(g.A)
    geo = GeometricParameters(g.n_r, g.dr, g.V, g.L, A_buf, g.b, g.r_span, g.R_T, g.e,
                              g.Ao, g.Ai, g.c_wall, g.m_wall, g.k_wall)

    op0 = OperationalParameters(U, T_bath, m_in_fun(0.0), T_H2)
    par = AdsorptionParameters(MDA_params, material, geo, op0)
    u₀, du₀, dv = dae_setup(MDA_params, material, geo, op0, Pᵢ, T₀)

    # Residuo del paquete con el flujo evaluado en t y, si h2_tabla, las propiedades
    # del H2 evaluadas a la presión actual P = u[2n_r+2]
    function residual!(out, du, u, p, t)
        op = p.operational
        op_t = OperationalParameters(op.U, op.T_air, m_in_fun(t), op.T_gas)
        mat = p.material
        if h2_tabla
            mat = material_a_presion(p.material, u[2*n_r+2])
            A_buf .= A_ref .* (mat.k_eff / k_ref)
        end
        MDA_adsorption!(out, du, u, AdsorptionParameters(p.isotherm, mat, p.geometric, op_t), t)
    end

    prob = DAEProblem(residual!, du₀, u₀, (0.0, t_end), par, differential_vars = dv)
    sol = solve(prob, IDA(linear_solver = :LapackDense), reltol = reltol, abstol = abstol)
    return sol, prm, m_in_fun
end

# true si el integrador llegó hasta el final del intervalo
completa(sol; t_end = T_END) = sol.t[end] >= t_end - 1e-6

# ============ 5. Resultados ============
function metrics(sol, prm)
    (; n_r, r_span, R_T, V, ε_b, M_H2, mₛ) = prm
    t = sol.t
    T_center = [u[1] for u in sol.u]
    T_peak = maximum(maximum(u[1:n_r]) for u in sol.u)       # pico en cualquier nodo
    P = [u[2*n_r+2] for u in sol.u]
    ρ_avg = [u[2*n_r+1] for u in sol.u]
    n_avg = [cyl_avg(u[n_r+1:2*n_r], r_span, R_T) for u in sol.u]
    m_gas = ρ_avg .* V .* ε_b
    m_ads = n_avg .* mₛ .* M_H2
    m_tot = m_gas .+ m_ads
    return (; t, T_center, T_peak, P, m_gas, m_ads, m_tot, P_end = P[end], P_peak = maximum(P),
              m_end = m_tot[end])
end

# Masa inicial (kg) calculada desde el estado inicial del DAE, sin integrar
function masa_inicial(prm)
    (; MDA_params, material, geometric, U, T_bath, T_H2, T₀, Pᵢ, n_r, r_span, R_T, V, ε_b, M_H2, mₛ) = prm
    op0 = OperationalParameters(U, T_bath, 0.0, T_H2)
    u₀, _, _ = dae_setup(MDA_params, material, geometric, op0, Pᵢ, T₀)
    return u₀[2*n_r+1] * V * ε_b + cyl_avg(u₀[n_r+1:2*n_r], r_span, R_T) * mₛ * M_H2
end

# Masa alimentada (kg) = ∫ m_in dt. Exacta para la rampa lineal por tramos de make_ramp.
function masa_alimentada(m_nodes; t_end = T_END)
    length(m_nodes) == 1 && return m_nodes[1] * t_end
    dt = t_end / (length(m_nodes) - 1)
    return dt * (sum(m_nodes) - (m_nodes[1] + m_nodes[end]) / 2)
end

function plot_case(sol, prm, m_in_fun)
    r = metrics(sol, prm)
    p1 = plot(r.t, m_in_fun.(r.t) .* 1000, ylabel = "m_in / g/s", legend = false)
    p2 = plot(r.t, r.P ./ 1e6, ylabel = "P / MPa", legend = false)
    p3 = plot(r.t, r.T_center, ylabel = "T centro / K", legend = false)
    p4 = plot(r.t, r.m_tot .* 1000, ylabel = "H2 total / g", xlabel = "t / s", legend = false)
    return plot(p1, p2, p3, p4, layout = (4, 1), size = (900, 1100))
end

# ============ 6. Objetivo para la optimización ============
# m_nodes en kg/s. Penaliza T_peak > T_max y P_peak > P_max (presión máxima durante TODA la
# carga, no solo al final: si no, el optimizador sobrepresuriza a mitad de carga y deja que
# la presión baje al enfriarse); 1e6 si la simulación falla.
# meta = :total  -> maximiza la masa total de H2 en el tanque (gas + adsorbido)
# meta = :ads    -> maximiza la masa adsorbida en el sólido al final de la carga
function objective(x; prm = build_cryo(), T_max = 110.0, P_max = 6.0e6, meta = :total)
    m_nodes = max.(x, 0.0)                          # sin flujos negativos
    try
        sol, _, _ = run_charge(m_nodes; prm = prm)
        completa(sol) || return 1e6
        r = metrics(sol, prm)
        m_obj = meta === :ads ? r.m_ads[end] : r.m_end
        return -m_obj * 1000 +
               100 * max(0.0, r.T_peak - T_max) +
               100 * max(0.0, (r.P_peak - P_max) / 1e5)
    catch
        return 1e6
    end
end
