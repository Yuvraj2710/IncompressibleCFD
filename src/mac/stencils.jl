# Finite-difference weights on arbitrary nodes and 1D operators with wall closures, the building
# blocks of the fourth-order staggered discretization (mac4.jl).

# Fornberg's algorithm (Math. Comp. 51, 1988): c[j, k+1] is the weight of node x[j] in the
# approximation f⁽ᵏ⁾(z) ≈ Σⱼ c[j, k+1] f(x[j]), for k = 0..m. Exact for polynomials of degree
# length(x) - 1.
function fd_weights(z::Real, x::AbstractVector{<:Real}, m::Int)
    n = length(x)
    c = zeros(n, m + 1)
    c[1, 1] = 1.0
    c1 = 1.0
    c4 = x[1] - z
    for i in 2:n
        mn = min(i - 1, m)
        c2 = 1.0
        c5 = c4
        c4 = x[i] - z
        for j in 1:i-1
            c3 = x[i] - x[j]
            c2 *= c3
            if j == i - 1
                for k in mn:-1:1
                    c[i, k+1] = c1 * (k * c[i-1, k] - c5 * c[i-1, k+1]) / c2
                end
                c[i, 1] = -c1 * c5 * c[i-1, 1] / c2
            end
            for k in mn:-1:1
                c[j, k+1] = (c4 * c[j, k+1] - k * c[j, k]) / c3
            end
            c[j, 1] = c4 * c[j, 1] / c3
        end
        c1 = c2
    end
    return c
end

# A 1D operator from nin input values to nout output values, in units of the grid spacing (the
# caller divides by h^der). Interior output k uses the W inputs k+o .. k+o+W-1; the first nb
# outputs use the closure rows BL on the first columns of the input, and the last nb outputs the
# mirror image (BR = BL times the parity (-1)^der), so the grids must be symmetric about the middle.
struct Op1D{W}
    w::NTuple{W, Float64}
    o::Int
    BL::Matrix{Float64}
    BR::Matrix{Float64}
end

# Build the operator for derivative order der from the input and output node positions, given as
# functions of the index (valid from the left wall up to the interior).
function Op1D(der::Int, xin, xout, o::Int, W::Int, nb::Int, wb::Int)
    k = nb + W + 1                                   # an interior row
    w = fd_weights(xout(k), [xin(k + o + i) for i in 0:W-1], der)[:, der+1]
    BL = zeros(nb, wb)
    for r in 1:nb
        BL[r, :] = fd_weights(xout(r), [xin(m) for m in 1:wb], der)[:, der+1]
    end
    return Op1D{W}(Tuple(w), o, BL, (isodd(der) ? -1.0 : 1.0) .* BL)
end

# Output k of the operator, reading input m as f(m).
@inline function apply_at(op::Op1D{W}, f::F, k::Int, nout::Int, nin::Int) where {W, F}
    nb = size(op.BL, 1)
    s = 0.0
    if k <= nb
        @inbounds for m in 1:size(op.BL, 2)
            s += op.BL[k, m] * f(m)
        end
    elseif k > nout - nb
        r = nout + 1 - k
        @inbounds for m in 1:size(op.BR, 2)
            s += op.BR[r, m] * f(nin + 1 - m)
        end
    else
        @inbounds for m in 1:W
            s += op.w[m] * f(k + op.o + m - 1)
        end
    end
    return s
end
