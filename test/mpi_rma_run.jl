using MPI

mpiexec() do exe
    run(`$exe -n 2 julia -O0 mpi_rma.jl`)
end
