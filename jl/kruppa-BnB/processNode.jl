# processNode.jl
# Faithful port of MATLAB processNode.m using:
#  - getFlagWithFewSamp(F, B) gate
#  - getU0fromZs(Zs) whitening
#  - Native "solver": Q = I residual check (your original Julia approach)

using LinearAlgebra
using Statistics

include("getU0fromZs.jl")
include("getFlagWithFewSamp.jl")

struct Sample
    allSamples::Matrix{Float64}  # 5×N
    Fn::Matrix{Float64}          # 3×3
end

"""
    processNode(B, allData, maxNumInlier, errDist, mV; startGap=0.3, minInMaxOut=(4,10))

Faithful analogue of MATLAB `processNode` but with the Julia-native "solver":
  - Gate with `getFlagWithFewSamp(Fn, B)`
  - Build U0 with `getU0fromZs`
  - Enforce constraints approximately with Q = I via residuals

Returns: `(flag::Bool, filtered::Vector{Sample}, nInlier::Int)`
"""
function processNode(B::AbstractMatrix, allData::Vector{Sample},
                      maxNumInlier::Integer, errDist::Real, mV::Real;
                      startGap::Real=0.3, minInMaxOut::Tuple{Int,Int}=(4,10))

    N = length(allData)
    flag = true

    # MATLAB early-exit
    if mV > startGap
        nInlier = N
        return flag, allData, nInlier
    end

    inlier_mask = falses(N)

    for i in 1:N
        samData = allData[i]
        Zs100 = samData.allSamples
        Fn = samData.Fn

        # MATLAB gate
        tFlag = getFlagWithFewSamp(Fn, B)

        if tFlag
            # Use first 30 columns of Zs
            ncols = min(30, size(Zs100, 2))
            Zs = Zs100[:, 1:ncols]
            U0 = getU0fromZs(Zs)

            nDim, nSamp = size(U0)
            # Native “solver”: take Q = I and check residuals for uᵀQ u = pz
            # pz = -sum((z - B[:,1])' * (B[:,2] - z))
            diffs = Vector{Float64}(undef, nSamp)
            for j in 1:nSamp
                z  = Zs[:, j]
                pz = -dot(z .- B[:, 1], B[:, 2] .- z)
                u  = U0[:, j]
                diffs[j] = abs(dot(u, u) - pz)
            end

            # Same simple inlier decision as your Julia attempt
            if mean(diffs) < 0.5
                inlier_mask[i] = true
            end
        else
            # MATLAB: if gate fails, mark as inlier
            inlier_mask[i] = true
        end
    end

    nInlier = count(inlier_mask)
    filtered = [allData[i] for i in 1:N if inlier_mask[i]]

    # MATLAB final flag condition
    if (nInlier < maxNumInlier) || (minInMaxOut[1] > nInlier)
        flag = false
    end

    return flag, filtered, nInlier
end

# ------------------------------ Test Harness ------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    using Random

    function run_tests()
        Random.seed!(0)

        # Synthetic 5×2 bounds (lower, upper)
        B = [1.0 2.0;
             0.0 1.0;
             3.0 4.0;
            -1.0 0.0;
             5.0 6.0]

        # Build fake data
        numSamples = 6
        allData = Sample[]
        for _ in 1:numSamples
            allSamples = randn(5, 60)  # 5D, 60 samples
            Fn = randn(3, 3)
            push!(allData, Sample(allSamples, Fn))
        end

        maxNumInlier = 3
        errDist      = 0.01
        mV           = 0.05
        startGap     = 0.3
        minInMaxOut  = (4, 10)  # matches MATLAB default [4 10]

        flag, kept, nInlier = processNode(
            B, allData, maxNumInlier, errDist, mV;
            startGap=startGap, minInMaxOut=minInMaxOut
        )

        println("Result:")
        println("  flag         = $(flag ? 1 : 0)")
        println("  nInlier      = $nInlier / $(length(allData))")
        println("  kept samples = $(length(kept))")

        @assert nInlier == length(kept)
        @assert (flag == ((nInlier >= maxNumInlier) && (nInlier >= minInMaxOut[1])))
        println("[processNode] PASS basic invariants")
    end

    run_tests()
end
