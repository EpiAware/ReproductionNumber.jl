using ReproductionNumber, Distributions, CensoredDistributions, BenchmarkTools
using ComposableRecurrences
const CR = ComposableRecurrences
using ReproductionNumber: Incidence, GrowthRate
short(e) = first(replace(sprint(showerror, e), '\n' => ' '), 300)
gt = Gamma(2.5, 2.0)
N = [1.0e5, 5.0e4]
C = [0.9 0.1; 0.2 0.8]
T = 120
Rt = fill(1.6, 2, T)
I0 = [20.0, 5.0]

println("## A. RN: depletion + mixing + seeding, through kwargs")
m = Incidence(gt; coupling = C, modifiers = (CR.Depletion(PerStratum(N), CR.Hazard()),))
L = size(m.recurrence.kernel, 1)
g = CR.growth(m.recurrence, PerStratum(Rt[:, 1]))
@show L g.rate g.profile
h = try CR.exponential_history(I0, g.rate, L) catch e; println("exp_history(I0, rate) ERROR ", short(e)); nothing end
h === nothing && (h = reduce(hcat, [CR.exponential_history(I0[i], g.rate[i], L) for i in 1:2])')
@show size(h)
incRN = reproduction_number(m, Rt; history = h)
@show size(incRN) round.(sum(incRN; dims = 2); digits = 0) round.(N .- sum(incRN; dims = 2); digits = 0)

println("## B. raw CR")
r = Recurrence(gt; lags = L + 1, coupling = C, modifiers = (CR.Depletion(PerStratum(N), CR.Hazard()),))
incCR = r(Rt; history = h)
@show incCR ≈ incRN
println("RN: ", median(@benchmark reproduction_number($m, $Rt; history = $h)))
println("CR: ", median(@benchmark $r($Rt; history = $h)))
println("RN construct: ", median(@benchmark Incidence($gt; coupling = $C, modifiers = (CR.Depletion(PerStratum($N), CR.Hazard()),))))
println("CR construct: ", median(@benchmark Recurrence($gt; lags = $(L + 1), coupling = $C, modifiers = (CR.Depletion(PerStratum($N), CR.Hazard()),))))

println("## C. time-varying GT")
k1 = CR.delay_masses(gt, L + 1)[2:end]
k2 = CR.delay_masses(Gamma(2.0, 1.5), L + 1)[2:end]
@show length(k1) sum(k1) sum(k2)
try
    rtv = Recurrence(CR.TimeVarying([1 => k1, 60 => k2]); coupling = C, modifiers = (CR.Depletion(PerStratum(N), CR.Hazard()),))
    a = rtv(Rt; history = h)
    b = reproduction_number(Incidence(rtv), Rt; history = h)
    @show a ≈ b
    try Incidence([1 => k1, 60 => k2]) catch e; println("Incidence(pairs) ERROR: ", short(e)) end
    try Incidence(CR.TimeVarying([1 => k1, 60 => k2])) catch e; println("Incidence(TimeVarying) ERROR: ", short(e)) end
    try println("GrowthRate(tv) ", reproduction_number(GrowthRate(rtv), 0.1)) catch e; println("GrowthRate(tv) ERROR: ", short(e)) end
catch e
    println("C ERROR ", short(e))
end

println("## D. seeding at the growth rate the first Rt implies, single series")
m1 = Incidence(gt)
L1 = length(m1.recurrence.kernel)
ρ = ReproductionNumber.growth_rate(GrowthRate(gt), 1.6)
ρd = ReproductionNumber.growth_rate(GrowthRate(m1.recurrence), 1.6)
ρcr = CR.growth(m1.recurrence, 1.6).rate
@show ρ ρd ρcr
