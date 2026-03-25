# Define the function ------------------------------------------
function breakBounds(allBounds::Array{Float64,3}, brkIdx::Int)
    curBound = allBounds[:,:,brkIdx]
    diffs = curBound[:,2] .- curBound[:,1]
    mV, id = findmax(diffs)
    idB = id
    if id == 4
        idB = 1
        mV = maximum(curBound[1,2] - curBound[1,1])
    end

    B1 = copy(curBound)
    B2 = copy(curBound)
    val = mean(curBound[idB, :])
    B1[idB, 2] = val
    B2[idB, 1] = val

    if id == 4
        B1[4,1] = B1[1,1]
        B1[4,2] = 1.25 * B1[1,2]
        B2[4,1] = 0.75 * B2[1,1]
        B2[4,2] = B2[1,2]
    end

    return B1, B2, mV
end

# ------------------------------ Test Harness ------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    # Synthetic 5×2×1 array of bounds
    allBounds = zeros(5,2,1)
    allBounds[:,1,1] = [0, 1, 2, 3, 4]      # lower
    allBounds[:,2,1] = [10, 2, 4, 5, 8]     # upper
    brkIdx = 1

    # Run test
    B1, B2, mV = breakBounds(allBounds, brkIdx)

    # Print results
    println("Original bounds:")
    println(allBounds[:,:,1])
    println()
    println("Max span (mV) = ", mV)
    println("B1 = ")
    println(B1)
    println("B2 = ")
    println(B2)
end