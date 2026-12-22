using ReproductionNumber, Distributions, CensoredDistributions, Random, Statistics
using ComposedDistributions
using ReproductionNumber: Generations, Instantaneous, Case
R, k = 2.0, 0.5
pt = (1 / 3) / (1 / 3 + 1 / 7)
contacts = NegativeBinomial(k, k / (k + R / pt))
b = branching(contacts, compete(:transmit => Exponential(3.0), :isolate => Exponential(7.0)); seeds = zeros(20))
gt = Exponential(1 / (1 / 3 + 1 / 7))
cols(rows) = (; (f => getfield.(rows, f) for f in fieldnames(eltype(rows)))...)
T = 18
tree = rand(MersenneTwister(3), b; max_time = T)
cases = cols(tree.cases)
cases = merge(cases, (; parent = coalesce.(cases.parent, 0)))
println("cases: ", length(cases.id), "  open: ", count(cases.open))
gR = reproduction_number(Generations(), (; cases, contacts = tree.contacts))
println("individual R by generation (closed cases): ", round.(gR; digits = 2))
closed = .!cases.open
cnt = Dict{Int,Int}(); for pa in cases.parent; ismissing(pa) || (cnt[pa] = get(cnt, pa, 0) + 1); end
noff = [get(cnt, i, 0) for i in cases.id]
println("individual mean offspring, closed cases infected before day 15: ",
    round(mean(noff[closed .& (cases.infection_time .< 10)]); digits = 2))
day = floor.(Int, cases.infection_time) .+ 1
inc = [count(==(d), day) for d in 1:T]
println("daily infections: ", inc)
post = reproduction_number(Instantaneous(gt; window = 5), float.(inc[6:end]); history = float.(inc[1:5]))
println("renewal Rt (Instantaneous, window 5), days 8-14: ", round.(mean.(post)[3:9]; digits = 2))
rc = reproduction_number(Case(gt), float.(inc[6:end]); history = float.(inc[1:5]))
println("renewal case R, days 6-12: ", round.(rc[1:7]; digits = 2))
using ComposableRecurrences
const CR = ComposableRecurrences
k = Instantaneous(gt).recurrence.kernel
full = CR.delay_masses(gt, length(k) + 1)
println("kernel lags 1..L sum: ", round(sum(k); digits = 3), "   lag 0 mass: ", round(full[1]; digits = 3), "   total: ", round(sum(full); digits = 3))
kn = k ./ sum(k)
postn = reproduction_number(Instantaneous(kn; window = 5), float.(inc[6:end]); history = float.(inc[1:5]))
println("renewal Rt with the kernel renormalised, days 8-14: ", round.(mean.(postn)[3:9]; digits = 2))
r = log(inc[end] / inc[end - 5]) / 5
println("observed growth rate r = ", round(r; digits = 3), "  ->  R from the continuous GT (1 + r*2.1) = ", round(1 + r * 2.1; digits = 2),
    "  ->  R from GrowthRate(gt) = ", round(reproduction_number(ReproductionNumber.GrowthRate(gt), r); digits = 2),
    "  ->  R from the discretised GT = ", round(reproduction_number(ReproductionNumber.GrowthRate(gt; max_delay = 30), r); digits = 2))
w = full
R_lag0 = 1 / sum(w[l + 1] * exp(-r * l) for l in 0:(length(w) - 1))
R_nolag0 = 1 / sum(w[l + 1] * exp(-r * l) for l in 1:(length(w) - 1))
println("discrete Euler-Lotka at observed r: with lag 0 = ", round(R_lag0; digits = 2), "   without lag 0 = ", round(R_nolag0; digits = 2))
# Instantaneous-style estimate with lag 0 in the pressure: R_t = I_t / (w0 I_t + sum_{l>=1} w_l I_{t-l})
I = float.(inc)
est = [I[t] / (w[1] * I[t] + sum(w[l + 1] * I[t - l] for l in 1:min(t - 1, length(w) - 1))) for t in 8:14]
println("renewal R with the lag-0 term, days 8-14: ", round.(est; digits = 2))
