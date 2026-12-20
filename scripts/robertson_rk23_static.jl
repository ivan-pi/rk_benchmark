using DifferentialEquations
using StaticArrays
using Printf
using BenchmarkTools


# Using the out-of-place syntax: return the result instead of modifying `du`
function robertson(u, p, t)
    k1, k2, k3 = 0.04, 1.0e4, 3.0e7

    # Returning a StaticArray (SVector)
    return SVector(
        -k1 * u[1] + k2 * u[2] * u[3],
         k1 * u[1] - k2 * u[2] * u[3] - k3 * u[2]^2,
         k3 * u[2]^2
    )
end

# Use SVector for initial conditions
u0 = SVector(1.0, 0.0, 0.0)
tspan = (0.0, 100.0)
atol = 1.0e-8
rtol = 1.0e-8

prob = ODEProblem(robertson, u0, tspan)

# Warmup run to compile
solve(prob, BS3(), abstol=100*atol);

# Benchmark/Solve
# Note: BS3 handles StaticArrays efficiently.
start_time = time()
sol = solve(prob, BS3(), abstol=atol, reltol=rtol)
elapsed = time() - start_time

@printf("Julia (BS3 + StaticArrays) — Robertson problem [0, 100]\n")
@printf("Elapsed solve time: %.6f s\n", elapsed)
@printf("Final solution at t = %.1f:\n", sol.t[end])
for i in 1:3
    @printf("  y[%d] = %.6e\n", i, sol.u[end][i])
end
@printf("Accepted steps : %d\n", length(sol.t) - 1)
@printf("Function evals : %d\n", sol.destats.nf)
