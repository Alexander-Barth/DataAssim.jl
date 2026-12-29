using MPI
mpiexec() do exe
    run(`$exe -n 4 julia dist_array.jl `)
end
