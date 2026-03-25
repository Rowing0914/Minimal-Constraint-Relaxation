# ------------------ Helpers ------------------
next_index(opti::AbstractVector{<:Real}) = isempty(opti) ? nothing : argmax(opti)

# ---- slice helpers ----
function _remove_slice(a::Array{T,3}, k::Int) where {T}
    n = size(a,3)
    if n == 1; return Array{T,3}(undef, size(a,1), size(a,2), 0); end
    idx = [1:k-1; k+1:n]
    b = similar(a, size(a,1), size(a,2), n-1)
    for (j, kk) in enumerate(idx)
        @views b[:,:,j] .= a[:,:,kk]
    end
    return b
end

function _append_slice(a::Array{T,3}, B::AbstractMatrix{T}) where {T}
    n = size(a,3)
    b = similar(a, size(a,1), size(a,2), n+1)
    if n > 0; @views b[:,:,1:n] .= a; end
    @views b[:,:,n+1] .= B
    return b
end
# ------------------ Helpers ------------------