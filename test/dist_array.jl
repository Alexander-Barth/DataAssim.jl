using Test
using MPI

# computes the shape of the array of size `sz` after applying the indexes
# size(a[indexes...]) == _shape_after_slice(size(a),indexes...)

# the difficulty here is to make the size inferrable by the compiler
@inline _shape_after_slice(sz,indexes...) = __sh(sz,(),1,indexes...)
@inline __sh(sz,sh,n,i::Integer,indexes...) = __sh(sz,sh,               n+1,indexes...)
@inline __sh(sz,sh,n,i::Colon,  indexes...) = __sh(sz,(sh...,sz[n]),    n+1,indexes...)
@inline __sh(sz,sh,n,i,         indexes...) = __sh(sz,(sh...,length(i)),n+1,indexes...)
@inline __sh(sz,sh,n) = sh


struct DistribArray{T,N,TA <: AbstractArray{T,N}} <: AbstractArray{T,N}
    array::TA
    comm::MPI.Comm
    shapes::Vector{NTuple{N,Int}}
    dim::Int
end

import Base: Array, ndims, size

function DistribArray(comm::MPI.Comm,array::AbstractArray{T,N},dim::Integer) where {T,N}
    world_sz = MPI.Comm_size(comm)

    shapes = Vector{NTuple{N,Int}}(undef,world_sz)
    for i = 1:world_sz
        shapes[i] = MPI.bcast(size(array),comm; root=i-1)
    end

    return DistribArray(array,comm,shapes,dim)
end

# gather all individual array to a big array on all processes
Base.Array(DA::DistribArray) = DA[map(_ -> :, size(DA))...]

function Base.size(DA::DistribArray{T,N}) where {T,N}
    ntuple(N) do i
        if i == DA.dim
            sum(shape -> shape[i],DA.shapes)
        else
            DA.shapes[1][i]
        end
    end
end


function Base.getindex(DA::DistribArray{T,N},ind::Vararg{Int,N}) where {T,N}
    @boundscheck checkbounds(DA, ind...)

    dim = DA.dim
    base = 0
    rank1 = MPI.Comm_rank(DA.comm) + 1

    for (i,shape) in enumerate(DA.shapes)
        if base < ind[dim] .<= (base + shape[dim])

            v = Ref{T}()
            if i == rank1
                local_ind = let base=base
                    ntuple(j -> (j == DA.dim ? ind[j] - base : ind[j]),N)
                end
                v[] = DA.array[local_ind...]
            end
            MPI.Bcast!(v,DA.comm; root=i-1)
            return v[]
        end

        base += shape[dim]
    end
end


_to_vec(i::Integer) = i:i
_to_vec(r) = r

# collective: all ranks must pass the same indices
function Base.getindex(DA::DistribArray{T,N}, I::Vararg{Union{Integer,Colon,AbstractVector},N}) where {T,N}
    @boundscheck checkbounds(DA, I...)

    # normalizes Colon, Int8, boolean mask...
    inds = to_indices(DA, I)
    if inds isa NTuple{N,Int}
        return DA[inds...]
    end

    dim = DA.dim
    # treat integers as 1-element ranges, and drop those dimensions at the end
    indices_vec = _to_vec.(inds)
    # global indices along the split dimension
    wanted = collect(indices_vec[dim])

    # for each rank, the positions in the result that it owns
    ends = cumsum(s[dim] for s in DA.shapes)
    positions = [findall(k -> e - s[dim] < k <= e, wanted) for (s, e) in zip(DA.shapes, ends)]

    # extract the local part
    rank1 = MPI.Comm_rank(DA.comm) + 1
    base = ends[rank1] - DA.shapes[rank1][dim]
    local_inds = ntuple(j -> j == dim ? wanted[positions[rank1]] .- base : indices_vec[j], N)
    sendbuf = DA.array[local_inds...]

    # gather all parts in buf
    otherlen = prod(length(indices_vec[j]) for j in 1:N if j != dim, init=1)
    counts = length.(positions) .* otherlen
    buf = Vector{T}(undef, sum(counts))
    MPI.Allgatherv!(sendbuf, MPI.VBuffer(buf, counts), DA.comm)

    # put each block in its place
    out = Array{T,N}(undef, length.(indices_vec))
    offset = 0
    for (p, n) in zip(positions, counts)
        shape = ntuple(j -> j == dim ? length(p) : size(out, j), N)
        selectdim(out, dim, p) .= reshape(view(buf, offset .+ (1:n)), shape)
        offset += n
    end

    return reshape(out, _shape_after_slice(size(DA), inds...))
end


function Base.getindex(DA::DistribArray{T,N},ind::CartesianIndex{N}) where {T,N}
    return DA[Tuple(ind)...]
end


# Not collective: any rank can call this on its own
localpart(DA::DistribArray) = DA.array

function localpartindex(DA::DistribArray{T,N}) where {T,N}
    rank1 = MPI.Comm_rank(DA.comm) + 1
    dim = DA.dim

    # number of global indices owned by the lower ranks
    base = sum(s -> s[dim], view(DA.shapes, 1:rank1-1), init=0)

    ranges = ntuple(N) do j
        n = DA.shapes[rank1][j]
        if j == dim
            base .+ (1:n)
        else
            (1:n)
        end
    end

    return CartesianIndices(ranges)
end

MPI.Init()
comm = MPI.COMM_WORLD
world_sz = MPI.Comm_size(comm)

rank = MPI.Comm_rank(comm)
T = Int8
dim = 1

arrays = [ones(T,3 + i,4) .+ T(10*i) for i = 0:world_sz-1]
CA = cat(arrays...,dims=dim)

array = arrays[rank+1]

DA = DistribArray(comm,array,dim)

@show DA.shapes
@test size(DA) == size(CA)

@show DA[2,1]

tmp = collect(DA)
if rank == 0
    display(tmp)
end

@show Array(DA)

@test Array(DA) == CA
@test_throws BoundsError DA[0,1]

@test DA[1:2,1:2] == CA[1:2,1:2]

if world_sz > 1
    @test DA[1:5,1:2] == CA[1:5,1:2]

    m = trues(size(CA))

    for inds in ((1:2:4, 1:3), (:, 2), (2, :), (4:-1:1, [3, 1, 3]), (1:0, :),
                 (m,), (1:15,))
        @test DA[inds...] == CA[inds...]
    end

end


#@code_warntype DA[2,1]

A = localpart(DA)
I = localpartindex(DA)

@test A === DA.array
@test size(I) == size(A)
@test A == CA[I]
