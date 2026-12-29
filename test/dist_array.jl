using Test
using MPI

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
    for i = 0:(MPI.Comm_size(comm)-1)
        shapes[i+1] = MPI.bcast(size(array),comm; root=i)
    end

    return DistribArray(array,comm,shapes,dim)
end


function Base.size(DA::DistribArray{T,N}) where {T,N}
    ntuple(N) do i
        if i == dim
            sum(getindex.(DA.shapes,Ref(i)))
        else
            DA.shapes[1][i]
        end
    end
end


function Base.getindex(DA::DistribArray{T,N},ind...) where {T,N}
    dim = DA.dim
    base = 0
    v = Ref(zero(T))

    for i = 0:(MPI.Comm_size(DA.comm)-1)
        if base < ind[dim] .<= (base + DA.shapes[i+1][dim])

            if i == MPI.Comm_rank(DA.comm)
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
            MPI.Bcast!(v,DA.comm; root=i)
            return v[]
        end

        base += DA.shapes[i+1][dim]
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

arrays = [ones(T,3 + i,4) .+ T(10*i) for i = 0:world_sz-1]

array = arrays[rank+1]
dim = 1

DA = DistribArray(comm,array,dim)

@show DA.shapes
@show size(DA)

@show DA[2,1]

tmp = collect(DA)
if rank == 0
    display(tmp)
end

@show Array(DA)
CA = cat(arrays...,dims=dim)

@test Array(DA) == CA



#@code_warntype DA[2,1]
