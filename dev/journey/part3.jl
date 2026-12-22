using ReproductionNumber, Distributions, CensoredDistributions, Random, Statistics
using ComposedDistributions, ConvolvedDistributions
using ReproductionNumber: Offspring, Generations, Instantaneous, Incidence, controlled
short(e) = first(replace(sprint(showerror, e), '\n' => ' '), 260)
R, k = 2.0, 0.5
contacts = NegativeBinomial(k, k / (k + R / 0.7))   # potential contacts, mean R/0.7
contact = compete(:transmit => Exponential(3.0), :isolate => Exponential(7.0))
b = branching(contacts, contact)
println("## 3a. the process itself in RN")
for (nm, f) in ("Offspring" => () -> reproduction_number(Offspring(), b),
                "extinction" => () -> extinction_probability(b; generations = 50),
                "controlled" => () -> controlled(b, 0.5),
                "transmission_share" => () -> transmission_share(b; top = 0.2))
    try println("  $nm(branching): ", f()) catch e; println("  $nm(branching): ERROR ", short(e)) end
end
println("## 3b. is there an offspring law accessor in Composed?")
for nm in (:offspring, :offspring_law, :effective_offspring, :reproduction, :transmission_probability, :occurrence_probability)
    isdefined(ComposedDistributions, nm) && println("  ComposedDistributions.$nm exists")
end
p = try occurrence_probability(contact) catch e; println("  occurrence_probability(contact) ERROR ", short(e)); nothing end
@show p
pt = try ComposedDistributions.outcome_time(contact, :transmit) catch e; println("  outcome_time ERROR ", short(e)); nothing end
@show typeof(pt)
ptrans = 7.0 / (3.0 + 7.0)   # P(transmit first) for exponentials: rate_t/(rate_t+rate_i) = (1/3)/(1/3+1/7)
ptrans = (1 / 3) / (1 / 3 + 1 / 7)
law = compound(contacts, Bernoulli(ptrans))
println("  hand-built offspring law: R=", round(reproduction_number(Offspring(), law); digits = 3),
    " q=", round(extinction_probability(law; generations = 200); digits = 3))
println("## 3c. trees from rand into RN summaries")
rng = MersenneTwister(1)
tree = rand(rng, b; max_generations = 6)
@show keys(tree) propertynames(tree.cases)
for (nm, f) in ("Generations" => () -> reproduction_number(Generations(), tree),
                "chain_summary" => () -> chain_summary(tree),
                "transmission_share(tree)" => () -> transmission_share(tree; top = 0.2))
    try println("  $nm: ", f()) catch e; println("  $nm: ERROR ", short(e)) end
end
