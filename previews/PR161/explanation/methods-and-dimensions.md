# Methods and dimensions

[`reproduction_number`](/lib/public#ReproductionNumber.reproduction_number) computes every reproduction number in this package. Its first argument is a method, and its second is the data the method uses. The method is a small type that holds only what the method needs, such as a generation time. Dispatch on that type selects the method.

## The entry point

A method is a subtype of [`ReproductionMethod`](/lib/public#ReproductionNumber.ReproductionMethod). The example below defines a toy method that doubles its input. Real methods follow the same pattern.

```julia
using ReproductionNumber
using ReproductionNumber: ReproductionMethod

struct Double <: ReproductionMethod end
ReproductionNumber.reproduction_number(::Double, x::Real) = 2x

reproduction_number(Double(), 1.5)
```

```ansi
3.0
```

A new method type is added only for a new estimand or estimator. A new data format is a new method of `reproduction_number` for an existing type.

## The dimension rule

The dimension rule matches ComposableRecurrences.
- A scalar maps to a scalar.

- A vector is over time.

- A matrix is strata (rows) by time (columns).

A method keeps the shape of its input unless its docstring says otherwise.

An elementwise method writes only its scalar method. The package lifts it to vectors and matrices.

```julia
reproduction_number(Double(), [0.5, 1.0, 1.5])
```

```ansi
3-element Vector{Float64}:
 1.0
 2.0
 3.0
```

The scalar method applies to each element, and the vector keeps its shape.

```julia
reproduction_number(Double(), [0.5 1.0 1.5; 2.0 2.5 3.0])
```

```ansi
2×3 Matrix{Float64}:
 1.0  2.0  3.0
 4.0  5.0  6.0
```

A method that needs the whole series, such as a renewal model over time, writes its own vector and matrix methods. These take precedence over the lift.

## Arrays of numbers

`RenewalSeries`, `Instantaneous` and `Case` convert an array whose element type allows a missing value, such as a column read from a table, to one number type where it enters, if it holds no missing value. A missing value is refused, with the name of the argument that holds it. These methods, `NextGeneration`, `end_of_outbreak` and daily masses also convert an array of mixed number types, such as `Union{Int, Float64}` or `Real`, to one number type. An array without a single number type, such as a `Vector{Real}`, needs Enzyme's runtime activity, `set_runtime_activity(Reverse)` or `set_runtime_activity(Forward)`. Under Enzyme a `Union{Int, Float64}` array is refused in every mode, so convert it to `Float64` first.

## Laws

A law argument, such as an offspring law or a generation time (GT), does not have to be a Distributions type. The package calls the methods below on it, so any law that extends them works. These are the Distributions functions, ConvolvedDistributions' `pgf` and ComposableRecurrences' `delay_masses`. An offspring law counts secondary cases, so it also needs `minimum`, an integer `eltype` and a minimum of at least zero.

|                                                        Function |                                                                            Methods the law needs |
| ---------------------------------------------------------------:| ------------------------------------------------------------------------------------------------:|
|                         `reproduction_number(Offspring(), law)` |                                                                                `mean`, `minimum` |
|                                            `controlled(law, p)` |  what ConvolvedDistributions' `compound` needs: `pdf`, `mean`, `minimum` and an integer `eltype` |
|                         `controlled(law, p)` with a law for `p` | what ConvolvedDistributions' `mixed` needs: `pdf`, `cdf`, `minimum`, `maximum`, `mean` and `var` |
|                                   `GrowthRate(gt)`, closed form |                                                    `mgf`, which must accept a ForwardDiff `Dual` |
| `GrowthRate`, `Incidence`, `Instantaneous`, `Case`, discretised |                                                   `cdf`, `minimum`, `maximum` and `delay_masses` |

A number or an array where a law is expected raises an `ArgumentError`, as does a law without the methods it needs.

A serial interval from GenerationTime can be negative, so `Incidence`, `Instantaneous` and `Case` refuse one. `GrowthRate` takes one where its moment generating function exists, such as with a gamma incubation period, but not with a log-normal one.

Under automatic differentiation, a discretised GT is first read on plain numbers to choose its length. A Distributions law is rebuilt from its `params`. Any other law needs an `EpiAwareADTools.primal_distribution` method that rebuilds it on plain numbers.
