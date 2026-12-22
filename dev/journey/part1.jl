using ReproductionNumber, Distributions, CensoredDistributions, LoweredDistributions
using GenerationTime, ComposedDistributions, ModifiedDistributions
using ComposableRecurrences: Recurrence
using ReproductionNumber: Incidence, Instantaneous, Case, GrowthRate

seir_F = [0.0 0.5; 0.0 0.0]; seir_V = [0.25 0.0; -0.25 0.4]
gts = [
    "Gamma(2.5, 2)" => () -> Gamma(2.5, 2.0),
    "masses" => () -> [0.1, 0.3, 0.3, 0.2, 0.1],
    "GenerationTime.generation_time(F, V)" => () -> generation_time(seir_F, seir_V),
    "Composed sequential(latent, infectious)" => () -> sequential(:inf_inf => Gamma(2.0, 1.0), :inf_tr => Exponential(2.5)),
    "Modified affine(Gamma; shift=0.5)" => () -> affine(Gamma(2.5, 2.0); shift = 0.5),
    "Modified tilt(LogNormal, -0.1)" => () -> tilt(LogNormal(1.2, 0.5), -0.1),
    "built Recurrence" => () -> Recurrence([0.1, 0.3, 0.3, 0.2, 0.1]),
]
Rt = [fill(1.5, 15); fill(0.8, 15)]
short(e) = first(replace(sprint(showerror, e), '\n' => ' '), 220)
for (name, mk) in gts
    println("\n### ", name)
    gt = try mk() catch e; println("  build: ERROR ", short(e)); continue end
    println("  type: ", first(string(typeof(gt)), 90))
    inc = nothing
    try
        m = Incidence(gt)
        L = length(m.recurrence.kernel)
        h = fill(10.0, L)
        inc = reproduction_number(m, Rt; history = h)
        println("  Incidence: ok, L=$L, I[end]=", round(inc[end]; digits = 2))
        global H = h
    catch e; println("  Incidence: ERROR ", short(e)) end
    inc === nothing && continue
    for (mn, f) in ("Instantaneous" => () -> mean.(reproduction_number(Instantaneous(gt; window = 7), inc; history = H))[[10, 25]],
                    "Case" => () -> reproduction_number(Case(gt), inc; history = H)[[10, 25]])
        try println("  $mn: ok ", round.(f(); digits = 2)) catch e; println("  $mn: ERROR ", short(e)) end
    end
    try
        g = GrowthRate(gt)
        println("  GrowthRate: ok R(0.1)=", round(reproduction_number(g, 0.1); digits = 3), " engine=", first(string(typeof(g.gt)), 40))
    catch e; println("  GrowthRate: ERROR ", short(e)) end
end
