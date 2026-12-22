using ReproductionNumber, Distributions, CensoredDistributions, Printf
using ComposableRecurrences
const CR = ComposableRecurrences
using ReproductionNumber: GrowthRate
println("| GT | mean (days) | lag-0 share | true R | today (drop lag 0) | rescaled | same-day term |")
println("|---|---:|---:|---:|---:|---:|---:|")
for (name, gt) in [("Exponential(2)", Exponential(2.0)), ("Gamma(2, 1)", Gamma(2.0, 1.0)),
                   ("Gamma(2, 1.5)", Gamma(2.0, 1.5)), ("Gamma(2, 2.5)", Gamma(2.0, 2.5)),
                   ("Gamma(2, 3.5)", Gamma(2.0, 3.5)), ("Gamma(4, 1.25)", Gamma(4.0, 1.25))]
    r = ReproductionNumber.growth_rate(GrowthRate(gt), 2.0)   # growth rate of the continuous model with R = 2
    w = CR.delay_masses(gt, 80)                                # daily masses, lag 0 first
    w = w ./ sum(w)
    e = [exp(-r * l) for l in 0:(length(w) - 1)]
    today = 1 / sum(w[2:end] .* e[2:end])
    resc = sum(w[2:end]) / sum(w[2:end] .* e[2:end])
    same = 1 / sum(w .* e)
    @printf("| %s | %.1f | %.3f | 2 | %.2f | %.2f | %.2f |\n", name, mean(gt), w[1], today, resc, same)
end
