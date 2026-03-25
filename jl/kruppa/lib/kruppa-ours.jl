using Combinatorics
using HomotopyContinuation

# ------------------------------------------------------------------------------------------
# 0. Constants
@polyvar c[1:5] e[1:3, 1:3] F[1:3, 1:3, 1:3]

# ------------------------------------------------------------------------------------------
# 1. Build equations

# C: DIAC Omega* or K Eq(14); 3x3 symmetric matrix
C = [[c[1], c[2], c[3]] [c[2], c[4], c[5]] [c[3], c[5], 1]]

println(C)

F1 = reshape([(F[1, 1:3, 1:3]...)], (3, 3))
F2 = reshape([(F[2, 1:3, 1:3]...)], (3, 3))
F3 = reshape([(F[3, 1:3, 1:3]...)], (3, 3))
e1_cross = Matrix(transpose([[0, -e[1, 3], e[1, 2]] [e[1, 3], 0, -e[1, 1]] [-e[1, 2], e[1, 1], 0]]))
e2_cross = Matrix(transpose([[0, -e[2, 3], e[2, 2]] [e[2, 3], 0, -e[2, 1]] [-e[2, 2], e[2, 1], 0]]))
e3_cross = Matrix(transpose([[0, -e[3, 3], e[3, 2]] [e[3, 3], 0, -e[3, 1]] [-e[3, 2], e[3, 1], 0]]))

# ut3 = A -> vec(A)[[1,4,5,7,8,9]]
ut3 = A -> vec(A)[[1,2,3,5,6,9]]
mat1 = hcat(ut3(e1_cross * C * e1_cross), ut3(F1 * C * F1'))
mat2 = hcat(ut3(e2_cross * C * e2_cross), ut3(F2 * C * F2'))
mat3 = hcat(ut3(e3_cross * C * e3_cross), ut3(F3 * C * F3'))

rows = 1:size(mat1, 1)
mat1 = [det(mat1[[i, j], :]) for (i, j) in combinations(rows, 2)]
mat2 = [det(mat2[[i, j], :]) for (i, j) in combinations(rows, 2)]
mat3 = [det(mat3[[i, j], :]) for (i, j) in combinations(rows, 2)]
eqs = vcat(mat1, mat2, mat3)

# ------------------------------------------------------------------------------------------
# 3. PHC
parameterMatrix = [ 
    # Epipole for each view
    (e[1, 1:3]...); (e[2, 1:3]...); (e[3, 1:3]...);
    # Fundamental matrix for each view
    (F[1, 1:3, 1:3]...); (F[2, 1:3, 1:3]...); (F[3, 1:3, 1:3]...);
]
unknownMatrix = [ (c[1:5]...) ]
println(">> parameterMatrix")
println(parameterMatrix)
println(">> unknownMatrix")
println(unknownMatrix)
