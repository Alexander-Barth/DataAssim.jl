using MPI

mpiexec() do exe
    run(`$exe -n 2 julia mpi_rma.jl`)
end
