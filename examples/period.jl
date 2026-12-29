# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ClamondGrue, FFTW, LinearAlgebra
FFTW.set_num_threads(1)
BLAS.set_num_threads(1)
include(joinpath(@__DIR__,"../test/cases.jl"))

function period()
    a = stokes("finite",64)
    g = Grid(64;depth=a.depth)
    y = state(g,a.eta,a.psi)
    P = 2π/a.c
    settings = (;kernel=:cached,tol=1e-12)
    r = advance(g,y,P;dt=P/32,method=:lawson_ck,rtol=1e-7,dtmax=P/8,settings...)
    b = fields(g,r.state)
    energy(z) = invariants(g,z;settings...).energy
    result = (; elevation=relative(b.eta,a.eta),potential=relative(centered(b.psi),centered(a.psi)),
             energy_change=energy(r.state)/energy(y)-1,r.evaluations)
    println(result)
    @assert max(result.elevation,result.potential)<1e-6
end
period()
