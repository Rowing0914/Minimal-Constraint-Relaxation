function WorldPoints2Rt(x, y, z)
    xPointsWorld = x .- x[:,1:1]
    yPointsWorld = y .- x[:,1:1]
    zPointsWorld = z .- x[:,1:1]

    Txy = yPointsWorld[:,1:1]
    Txz = zPointsWorld[:,1:1]

    yPointsWorld = yPointsWorld .- Txy
    zPointsWorld = zPointsWorld .- Txz

    Rxy = yPointsWorld[:,2:4] * inv(xPointsWorld[:,2:4])
    Rxz = zPointsWorld[:,2:4] * inv(xPointsWorld[:,2:4])

    Txy = (y - Rxy * x)[:,2:2]
    Txz = (z - Rxz * x)[:,2:2]
    
    return Rxy, Txy, Rxz, Txz
end

function _WorldPoints2Rt(xPointsWorld, yPointsWorld, zPointsWorld)
    xPointsWorldRef = xPointsWorld .- xPointsWorld[:,1:1]
    yPointsWorldRef = yPointsWorld .- xPointsWorld[:,1:1]
    zPointsWorldRef = zPointsWorld .- xPointsWorld[:,1:1]

    yPointsWorldRef = yPointsWorldRef .- (xPointsWorldRef[:,2:2] - yPointsWorldRef[:,2:2])
    zPointsWorldRef = zPointsWorldRef .- (xPointsWorldRef[:,2:2] - zPointsWorldRef[:,2:2])

    Rxy = yPointsWorldRef[:,2:4] * inv(xPointsWorldRef[:,2:4])
    # U, _, V = svd(Rxy)
    # Rxy = U * V'
    Rxz = yPointsWorldRef[:,2:4] * inv(xPointsWorldRef[:,2:4])
    # U, _, V = svd(Rxz)
    # Rxz = U * V'

    Txy = yPointsWorld - Rxy * xPointsWorld
    Txz = zPointsWorld - Rxz * xPointsWorld

    return Rxy, Txy, Rxz, Txz
end