#=
Compare power of nominal parameters, PTO, 07_limit_cycle_optimization.jl
Compare all quantities in Optimization.pto_optim against their actual values from a run with an arm length
 - of 0 meter (or 1e-3 if division by arm length)
 - of default length (2 m) using a fixed point algorithm: compute limit cycle -> get period -> compute b -> start again (do it 5 times)
to see where the no-dynamics pto diverges from simulation.
=#