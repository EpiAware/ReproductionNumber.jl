# Methods and dimensions

Every reproduction number in this package comes from one function, [`reproduction_number`](/lib/public#ReproductionNumber.reproduction_number). Its first argument is a method, and its second is the data the method uses. The method is a small type that holds only what the method needs, such as a generation time. Dispatch on that type selects the method.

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

```julia
reproduction_number(Double(), [0.5 1.0 1.5; 2.0 2.5 3.0])
```

```ansi
2×3 Matrix{Float64}:
 1.0  2.0  3.0
 4.0  5.0  6.0
```

A method that needs the whole series, such as a renewal model over time, writes its own vector and matrix methods. These take precedence over the lift.
