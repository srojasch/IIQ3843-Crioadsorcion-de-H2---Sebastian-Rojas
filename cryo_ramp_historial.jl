# ============================================================
# cryo_ramp_historial.jl — Registro de las corridas exploratorias
#
# ⚠ OBSOLETO. Este es el bloque de uso que antes estaba al final de cryo_ramp.jl.
# Sus resultados (sensibilidad.csv, sensibilidad_constante.csv, rampa_vs_constante.csv,
# comparacion_100K_U200.svg, masa_vs_Tmax.svg) se obtuvieron con los parámetros
# térmicos ANTERIORES de build_cryo, así que no son comparables con tabla_final.csv.
# Los valores fijados a mano (x_ramp, x_const, masas de fig2) también corresponden
# a esos parámetros.
#
# Se guarda solo como referencia. No lo ejecutes completo: tarda horas.
# Si lo corres, ahora escribe en outputs/cryo/obsoletos/ para no pisar nada.
# ============================================================
isdefined(Main, :build_cryo) || include("cryo_ramp.jl")

const DIR_OBS = "outputs/cryo/obsoletos"

x0 = [7.0, 6.0, 5.0, 3.0, 2.0]          # ×1e-5 kg/s en t = 0, 225, 450, 675, 900 s
@time sol, prm, mf = run_charge(x0 .* 1e-5)
r = metrics(sol, prm)
println("m_H2 a 900 s: ", round(r.m_end * 1000, digits = 1), " g")
println("P final: ", round(r.P_end / 1e6, digits = 2), " MPa")
println("Pico térmico: ", round(r.T_peak, digits = 1), " K")
display(plot_case(sol, prm, mf))

f(x) = objective(x .* 1e-5)
res = optimize(f, x0, NelderMead(), Optim.Options(iterations = 80, show_trace = true))
x_opt = Optim.minimizer(res) .* 1e-5
println("Nodos (×1e-5 kg/s): ", round.(x_opt .* 1e5, digits = 2))
sol, prm, mf = run_charge(x_opt)
r = metrics(sol, prm)
println("m_H2: ", round(r.m_end * 1000, digits = 1), " g | P final: ",
        round(r.P_end / 1e6, digits = 2), " MPa | T pico: ", round(r.T_peak, digits = 1), " K")
display(plot_case(sol, prm, mf))

mkpath(DIR_OBS)
tabla = DataFrame(T_max = Float64[], U = Float64[], m_g = Float64[], T_pico = Float64[],
                  P_MPa = Float64[], factible = Bool[], nodos = String[])
for Tmax in (90.0, 100.0, 120.0), U in (36.0, 200.0, 1000.0)
    prm = build_cryo(U = U, T_H2 = 80.0)
    res = optimize(x -> objective(x .* 1e-5; prm = prm, T_max = Tmax), x0,
                   NelderMead(), Optim.Options(iterations = 100))
    xo = max.(Optim.minimizer(res) .* 1e-5, 0.0)
    sol, _, _ = run_charge(xo; prm = prm)
    r = metrics(sol, prm)
    push!(tabla, (Tmax, U, r.m_end * 1000, r.T_peak, r.P_end / 1e6,
                  r.T_peak <= Tmax + 0.5 && r.P_end <= 6.0e6 + 1e4,
                  string(round.(xo .* 1e5, digits = 2))))
end
CSV.write(joinpath(DIR_OBS, "sensibilidad.csv"), tabla; delim = CSV_DELIM, decimal = CSV_DEC)
show(tabla, allrows = true, allcols = true)

tabla_c = DataFrame(T_max = Float64[], U = Float64[], m_g = Float64[],
                    T_pico = Float64[], P_MPa = Float64[], m_in_1e5 = Float64[])
for Tmax in (90.0, 100.0, 120.0), U in (36.0, 200.0, 1000.0)
    prm = build_cryo(U = U, T_H2 = 80.0)
    res = optimize(x -> objective([x * 1e-5]; prm = prm, T_max = Tmax), 0.1, 15.0)
    xc = Optim.minimizer(res) * 1e-5
    sol, _, _ = run_charge([xc]; prm = prm)
    r = metrics(sol, prm)
    push!(tabla_c, (Tmax, U, r.m_end * 1000, r.T_peak, r.P_end / 1e6, xc * 1e5))
end
CSV.write(joinpath(DIR_OBS, "sensibilidad_constante.csv"), tabla_c; delim = CSV_DELIM, decimal = CSV_DEC)
show(tabla_c, allrows = true, allcols = true)

tabla2 = DataFrame(T_max = Float64[], U = Float64[], m_const = Float64[], m_rampa = Float64[],
                   ganancia_g = Float64[], ganancia_pct = Float64[], T_pico = Float64[],
                   P_MPa = Float64[], m_ini = Float64[], nodos = String[])
for row in eachrow(tabla_c)
    prm = build_cryo(U = row.U, T_H2 = 80.0)
    x_start = fill(row.m_in_1e5, 5)                      # parte del flujo constante óptimo
    res = optimize(x -> objective(x .* 1e-5; prm = prm, T_max = row.T_max), x_start,
                   NelderMead(), Optim.Options(iterations = 200))
    xo = max.(Optim.minimizer(res) .* 1e-5, 0.0)
    sol, _, _ = run_charge(xo; prm = prm)
    r = metrics(sol, prm)
    mr = r.m_end * 1000
    push!(tabla2, (row.T_max, row.U, row.m_g, mr, mr - row.m_g,
                   100 * (mr - row.m_g) / row.m_g, r.T_peak, r.P_end / 1e6,
                   r.m_tot[1] * 1000, string(round.(xo .* 1e5, digits = 2))))
end
CSV.write(joinpath(DIR_OBS, "rampa_vs_constante.csv"), tabla2; delim = CSV_DELIM, decimal = CSV_DEC)
show(tabla2, allrows = true, allcols = true)

function best_ramp(prm, Tmax; n = 5, iters = 150)
    rc = optimize(x -> objective([x * 1e-5]; prm = prm, T_max = Tmax), 0.1, 15.0)
    mc = Optim.minimizer(rc)                         # en unidades de 1e-5 kg/s
    starts = [fill(mc, n),
              mc .* collect(range(2.0, 0.5, length = n)),
              mc .* collect(range(0.5, 1.5, length = n))]
    best_x, best_f = nothing, Inf
    for s in starts
        x = s
        for _ in 1:3                                  # 3 reinicios por punto de partida
            res = optimize(y -> objective(y .* 1e-5; prm = prm, T_max = Tmax), x,
                           NelderMead(), Optim.Options(iterations = iters))
            x = Optim.minimizer(res)
            if Optim.minimum(res) < best_f
                best_f = Optim.minimum(res); best_x = copy(x)
            end
        end
    end
    return max.(best_x .* 1e-5, 0.0)
end

casos = Dict()
for (Tmax, U) in ((100.0, 200.0), (120.0, 200.0))
    prm = build_cryo(U = U, T_H2 = 80.0)
    xo = best_ramp(prm, Tmax)
    sol, _, _ = run_charge(xo; prm = prm)
    r = metrics(sol, prm)
    casos[(Tmax, U)] = xo
    println("T_max=$Tmax U=$U → ", round(r.m_end * 1000, digits = 2), " g, T_pico ",
            round(r.T_peak, digits = 1), " K, nodos ", round.(xo .* 1e5, digits = 2))
end

for ((Tmax, U), xo) in casos
    prm_f = build_cryo(U = U, T_H2 = 80.0, dr_factor = 1.0)
    sol_f, _, _ = run_charge(xo; prm = prm_f)
    r_f = metrics(sol_f, prm_f)
    println("Malla fina, T_max=$Tmax U=$U → ", round(r_f.m_end * 1000, digits = 2), " g, T_pico ",
            round(r_f.T_peak, digits = 1), " K")
end

prm = build_cryo(U = 200.0, T_H2 = 80.0)
x_ramp = [5.32, 1.9, 2.32, 2.64, 3.06] .* 1e-5       # parámetros antiguos
x_const = [2.37817e-5]                               # parámetros antiguos
sol_r, _, mf_r = run_charge(x_ramp; prm = prm); r_r = metrics(sol_r, prm)
sol_c, _, mf_c = run_charge(x_const; prm = prm); r_c = metrics(sol_c, prm)
Tmax_t(sol) = [maximum(u[1:prm.n_r]) for u in sol.u]

p1 = plot(r_r.t, mf_r.(r_r.t) .* 1000, label = "rampa óptima", lw = 2, ylabel = "m_in / g/s")
plot!(p1, r_c.t, mf_c.(r_c.t) .* 1000, label = "flujo constante", lw = 2, ls = :dash)
p2 = plot(r_r.t, r_r.P ./ 1e6, label = "rampa", lw = 2, ylabel = "P / MPa")
plot!(p2, r_c.t, r_c.P ./ 1e6, label = "constante", lw = 2, ls = :dash)
p3 = plot(r_r.t, Tmax_t(sol_r), label = "rampa", lw = 2, ylabel = "T máx del lecho / K")
plot!(p3, r_c.t, Tmax_t(sol_c), label = "constante", lw = 2, ls = :dash)
hline!(p3, [100.0], label = "T_max", color = :black, ls = :dot)
p4 = plot(r_r.t, r_r.m_tot .* 1000, label = "rampa", lw = 2, ylabel = "H2 total / g", xlabel = "t / s")
plot!(p4, r_c.t, r_c.m_tot .* 1000, label = "constante", lw = 2, ls = :dash)
fig1 = plot(p1, p2, p3, p4, layout = (4, 1), size = (900, 1100))
savefig(fig1, joinpath(DIR_OBS, "comparacion_100K_U200.svg"))

Tm = [90, 100, 120]                                  # masas con parámetros antiguos
fig2 = plot(Tm, [22.77, 35.55, 62.25], marker = :o, lw = 2, label = "flujo constante",
            xlabel = "T_max / K", ylabel = "H2 a 900 s / g", legend = :topleft)
plot!(fig2, Tm, [24.03, 39.02, 65.95], marker = :o, lw = 2, label = "rampa óptima")
hline!(fig2, [14.14], ls = :dot, color = :black, label = "masa inicial")
savefig(fig2, joinpath(DIR_OBS, "masa_vs_Tmax.svg"))
