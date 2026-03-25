using Statistics
using Random
using LinearAlgebra
using Distributions


# -------------------------
# 1. Weighted average by random ranking
# -------------------------
function weighted_average_by_rank(preds::Vector{Matrix{Float64}}, ranks::Vector{Int})
    @assert length(preds) == length(ranks) "preds and ranks must be of equal length"
    weights = 1.0 ./ ranks
    weights ./= sum(weights)  # Normalize

    avg = zeros(3, 3)
    for (i, w) in enumerate(weights)
        avg .+= w .* preds[i]
    end
    return avg
end

# -------------------------
# 2. Median of predictions
# -------------------------
function vote_meanOrMedian(preds::Vector{Matrix{Float64}}, method::Symbol)
    @assert method in (:mean, :median) "method must be :mean or :median"
    @assert all(p -> size(p) == (3, 3), preds) "all preds must be 3×3 matrices"

    stacked = reduce(hcat, [reshape(p, 9) for p in preds])  # 9 × N matrix

    if method == :mean
        vec = mapslices(mean, stacked; dims=2)[:, 1]
    else  # method == :median
        vec = mapslices(median, stacked; dims=2)[:, 1]
    end

    return reshape(vec, 3, 3)
end

# -------------------------
# 3. Cross Entropy Method (CEM)
#    Sample from Gaussian(mean, std) over 3x3 flattened predictions
# -------------------------

function cem_vote(preds::Vector{Matrix{Float64}})
    @assert all(p -> size(p) == (3, 3), preds) "All predictions must be 3×3 matrices"

    X = reduce(hcat, [vec(p) for p in preds])  # 9 × N
    μ = mean(X, dims=2)[:, 1]
    σ = std(X, dims=2)[:, 1]

    sample = rand(MvNormal(μ, Diagonal(σ .^ 2)))
    return reshape(sample, 3, 3)
end


if abspath(PROGRAM_FILE) == @__FILE__
    # -------------------------
    # Input: Predictions (3x3 matrices)
    # -------------------------
    predictions = Any[
        [329.9999999999755 9.99999999999173 300.0000000000532;
        0.0 309.9999999999954 250.00000000007148;
        0.0 0.0 1.0],
        [329.9999999999778 9.999999999995932 300.0000000000533;
        0.0 309.99999999999426 250.0000000000645;
        0.0 0.0 1.0],
        [329.999999999956 10.000000000019138 300.0000000000493;
        0.0 309.99999999999176 250.00000000006858;
        0.0 0.0 0.9999999999999998],
        [330.00000000012756 9.99999999983484 300.00000000007924;
        0.0 310.0000000000124 250.00000000004036;
        0.0 0.0 1.0],
        [330.0000000002597 9.999999999698161 300.0000000001021;
        0.0 310.00000000002706 250.0000000000133;
        0.0 0.0 1.0],
        [330.0000000002784 9.999999999675413 300.0000000001057;
        0.0 310.00000000003007 250.00000000001342;
        0.0 0.0 1.0],
        [329.999999999947 10.000000000054186 300.0000000002181;
        0.0 310.0000000000473 250.0000000002198;
        0.0 0.0 1.0],
        [329.9999999999554 10.00000000003525 300.00000000022004;
        0.0 310.00000000005053 250.00000000022843;
        0.0 0.0 1.0]
    ]

    println(typeof(predictions))
    predictions = Matrix{Float64}.(predictions)
    println(typeof(predictions))

    # Assuming `preds` is your list of 3×3 matrices
    ranks = shuffle(1:length(predictions))  # or your custom rank list
    w_avg = weighted_average_by_rank(predictions, ranks)

    println("=== Weighted Average by Given Rank ===")
    println(w_avg)


    mean_pred = vote_meanOrMedian(predictions, :mean)
    println("=== Mean Voting ===")
    println(mean_pred)

    median_pred = vote_meanOrMedian(predictions, :median)
    println("\n=== Median Voting ===")
    println(median_pred)

    cem_pred = cem_vote(predictions)
    println("=== CEM Prediction ===")
    println(cem_pred)
end