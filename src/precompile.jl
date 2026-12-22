# The README's path, compiled when the package is: simulate incidence,
# estimate Rt, and read quantiles and means off the posterior. This makes
# the first calls in a new session fast.
@setup_workload begin
    gt = [0.1, 0.3, 0.3, 0.2, 0.1]
    Rt = [fill(1.5, 20); fill(0.8, 20)]
    history = fill(10.0, 5)
    @compile_workload begin
        cases = reproduction_number(Incidence(gt), Rt; history = history)
        post = reproduction_number(
            Instantaneous(gt; window = 7), cases; history = history
        )
        Distributions.quantile.(post, 0.025)
        Distributions.quantile.(post, 0.975)
        mean.(post)
    end
end
