using MPI
using Test

import Base: Array, ndims, size, getindex, setindex!

struct DistribArray{T,N,TA <: AbstractArray{T,N}} <: AbstractArray{T,N}
    array::TA
    comm::MPI.Comm
    shapes::Vector{NTuple{N,Int}}
    dim::Int
end


function DistribArray(comm::MPI.Comm,array::AbstractArray{T,N},dim::Integer) where {T,N}
    nranks = MPI.Comm_size(comm)

    shapes = Vector{NTuple{N,Int}}(undef,nranks)
    for i = 1:nranks
        shapes[i] = MPI.bcast(size(array),comm; root=i-1)
    end

    return DistribArray(array,comm,shapes,dim)
end


function locate(da::DistribArray{T,N},inds...) where {T,N}
    dim = da.dim
    ends = zeros(Int,length(da.shapes) + 1)
    for i = 1:length(da.shapes)
        ends[i+1] = ends[i] + da.shapes[i][dim]
    end

    for i = 1:length(da.shapes)
        if ends[i] < inds[dim] <= ends[i+1]
            target_rank1 = i
            target_ind = ntuple(N) do j
                (j == dim ? inds[dim] .- ends[i] : inds[j])
            end
            return target_rank1, target_ind
        end
    end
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

struct RMADistribArray{T,N,TA <: DistribArray{T,N}} <: AbstractArray{T,N}
    da::TA
    win::MPI.Win
end

Base.size(A::RMADistribArray)  = size(A.da)

function RMADistribArray(da::DistribArray)
    win = MPI.Win_create(da.array, da.comm)
    return RMADistribArray(da,win)
end

fence(A::RMADistribArray,assert = 0) = MPI.Win_fence(assert, A.win)
free(A::RMADistribArray) = MPI.free(A.win)

function RMADistribArray(f::Function,da::DistribArray)
    A = RMADistribArray(da);
    try
        f(A)
    finally
        free(A)
    end
end

function setindex!(A::RMADistribArray{T}, X, inds...) where T
    target_rank1, target_ind = locate(A.da,inds...)
    target_displacement = LinearIndices(A.da.shapes[target_rank1])[target_ind...]
    buffer = T[X]

    rank = target_rank1-1
    disp = target_displacement-1

    MPI.Win_lock(A.win; rank, type=:exclusive)
    MPI.Put!(buffer, A.win; rank, disp)
    MPI.Win_unlock(A.win; rank)
end

function getindex(A::RMADistribArray{T}, inds...) where T
    target_rank1, target_ind = locate(A.da,inds...)
    target_displacement = LinearIndices(A.da.shapes[target_rank1])[target_ind...]
    buffer = Vector{T}(undef,1)

    rank = target_rank1-1
    disp = target_displacement-1

    MPI.Win_lock(A.win; rank, type=:shared)
    MPI.Get!(buffer, A.win; rank, disp)
    MPI.Win_unlock(A.win; rank)
    return buffer[1]
end


MPI.Init()
comm = MPI.COMM_WORLD
nranks = MPI.Comm_size(MPI.COMM_WORLD)
rank1 = MPI.Comm_rank(MPI.COMM_WORLD)+1

T = Int64
dim  = 1
arrays = [-ones(T,5,2) for i = 1:nranks]
CA = cat(arrays...,dims=dim)

array = arrays[rank1]

da_ = DistribArray(comm,array,dim);
da = RMADistribArray(da_)

@test size(da_) == size(CA)
@test size(da) == size(CA)


da[rank1,1] = rank1+100

MPI.Barrier(comm)

# print window content on all ranks
for j in 1:nranks
    if rank1 == j
        println("After Put, Rank1 $rank1:")
        display(array)
    end
    MPI.Barrier(comm)
end


rank1 == 1 && println()

# each rank reads from exposed windows of rank 0
for j in 1:nranks
    if rank1 == j
        println("getindex $rank1: ",da[1,1])
    end
    MPI.Barrier(comm)
end

# print window content on all ranks
for j in 1:nranks
    if rank1 == j
        println("After Get, Rank $rank1:")
        display(array)
    end
    MPI.Barrier(comm)
end

free(da)
