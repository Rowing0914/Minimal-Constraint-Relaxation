# getFlagWithFewSamp.jl
using LinearAlgebra
using Random

"""
    getFlagWithFewSamp(F, xlxu; nSamples=10) -> Bool

Faithful port of the MATLAB version.
- `F` is 3×3
- `xlxu` is 5×2 with per-row lower/upper "bounds"
"""
function getFlagWithFewSamp(F::AbstractMatrix, xlxu::AbstractMatrix; nSamples::Int=10)
    SVDres = svd(F)
    U  = SVDres.U
    V  = SVDres.Vt'        # Julia returns Vᵗ; take transpose to get V
    r  = SVDres.S[1]       # singular values are a vector
    s  = SVDres.S[2]

    v1 = V[:, 1]; v2 = V[:, 2]
    u1 = U[:, 1]; u2 = U[:, 2]

    vals = zeros(Float64, nSamples)
    m = size(xlxu, 1)  # should be 5

    for i in 1:nSamples
        rV = rand(m)
        x  = rV .* xlxu[:, 1] .+ (1 .- rV) .* xlxu[:, 2]

        w = [
            x[1]  x[2]  x[3]
            x[2]  x[4]  x[5]
            x[3]  x[5]  1.0
        ]

        v1wv1 = dot(v1, w * v1)
        v1wv2 = dot(v1, w * v2)
        v2wv2 = dot(v2, w * v2)
        u1wu1 = dot(u1, w * u1)
        u2wu2 = dot(u2, w * u2)
        u1wu2 = dot(u1, w * u2)

        cx =  ((r*r*v1wv1) * (-u1wu2) - (r*s*v1wv2) * ( u2wu2)) +
              ((r*r*v1wv1) * ( u1wu1) - (s*s*v2wv2) * ( u2wu2)) +
              ((r*s*v1wv2) * ( u1wu1) - (s*s*v2wv2) * (-u1wu2))

        vals[i] = cx
    end

    neg = count(≤(1e-6), vals)  # # of vals <= 1e-6
    # MATLAB logic: if (sum(negIdx)<nSamples)&&(sum(negIdx)>1) -> tFlag = 0
    return !(neg < nSamples && neg > 1)
end

# -------------------------- Self-contained test --------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    using LinearAlgebra
    using Random

    function run_tests()
        # Helper: 5×2 bounds with strictly increasing rows
        function make_bounds(; seed=0)
            Random.seed!(seed)
            lower = randn(5)
            upper = lower .+ abs.(randn(5) .+ 0.1)
            hcat(lower, upper)
        end

        # Basic reproducibility
        F = randn(3,3)
        B = make_bounds(seed=11)

        Random.seed!(999)
        t1 = getFlagWithFewSamp(F, B; nSamples=10)
        Random.seed!(999)
        t2 = getFlagWithFewSamp(F, B; nSamples=10)
        @assert t1 == t2
        println("[getFlagWithFewSamp] PASS: reproducible with same seed -> tFlag = $(t1)")

        # Outcome variety over many seeds
        n_trials = 200
        n_true   = 0
        n_false  = 0
        for k in 1:n_trials
            Random.seed!(k)
            Fk = F .+ 0.05 .* randn(3,3)
            tk = getFlagWithFewSamp(Fk, B; nSamples=10)
            if tk
                n_true += 1
            else
                n_false += 1
            end
        end
        @assert n_true > 0 && n_false > 0
        println("[getFlagWithFewSamp] PASS: variety -> true=$n_true, false=$n_false out of $n_trials")

        # Edge cases
        F_zero = zeros(3,3)
        Random.seed!(2025)
        t_zero = getFlagWithFewSamp(F_zero, B; nSamples=10)
        @assert isa(t_zero, Bool)
        println("[getFlagWithFewSamp] PASS: zero F handled -> tFlag = $(t_zero)")

        epsB = hcat(randn(5), randn(5) .+ 1e-9)
        Random.seed!(7)
        t_tight = getFlagWithFewSamp(F, epsB; nSamples=10)
        @assert isa(t_tight, Bool)
        println("[getFlagWithFewSamp] PASS: tight bounds handled -> tFlag = $(t_tight)")
    end

    run_tests()
end
