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

# gather all individual array to a big array on all process
Base.Array(DA::DistribArray) = collect(DA)

function DistribArray(comm::MPI.Comm,array::AbstractArray{T,N},dim::Integer) where {T,N}
    world_sz = MPI.Comm_size(comm)

    shapes = Vector{NTuple{N,Int}}(undef,world_sz)
    for i = 1:world_sz
        shapes[i] = MPI.bcast(size(array),comm; root=i-1)
    end

    return DistribArray(array,comm,shapes,dim)
end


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

    for (i,shape) in enumerate(DA.shapes)
        if base < ind[dim] .<= (base + shape[dim])

            v = Ref{T}()
            if i == MPI.Comm_rank(DA.comm)+1
                local_ind = let base=base
                    ntuple(N) do j
                        if j == DA.dim
                            ind[j] - base
                        else
                            ind[j]
                        end
                    end
                end
                v[] = DA.array[local_ind...]
            end
            MPI.Bcast!(v,DA.comm; root=i-1)
            return v[]
        end

        base += shape[dim]
    end
end

function Base.getindex(DA::DistribArray{T,N},ind::CartesianIndex{N}) where {T,N}
    return DA[Tuple(ind)...]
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

#DA[1:2,1:2]

#@code_warntype DA[2,1]
