# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Signed propagation with diagnostics after each complete period.
using ClamondGrue, FFTW, LinearAlgebra
FFTW.set_num_threads(1)
BLAS.set_num_threads(1)
include(joinpath(@__DIR__,"../test/cases.jl"))

function steep(cycles, n, steps, projection)
    a = stokes("fructus",n)
    g = Grid(n)
    y = state(g,a.eta,a.psi)
    P = 2π/a.c
    kw = (;kernel=:cached,tol=1e-12)
    energy(v) = invariants(g,v;kw...).energy
    E = energy(y)
    z = y
    println("interval,period,eta,psi,phase_in_wavelengths,relative_energy_change,high_mode")
    for t in 1:2cycles
        z = advance(g,z,t<=cycles ? P : -P;dt=P/steps,method=:lawson_ck,projection,kw...).state
        f = fields(g,z)
        e = relative(f.eta,a.eta)
        u = relative(centered(f.psi),centered(a.psi))
        high = maximum(abs,z.eta[1+3n÷8:n÷2])*(2/length(z.eta))
        println(join((t,min(t,2cycles-t),e,u,angle(z.eta[2]/y.eta[2])/(2π),energy(z)/E-1,high),','))
        max(e,u)>0.01 && error("profile error above one percent at interval $t")
    end
end

cycles = parse(Int,get(ARGS,1,"20"))
n = parse(Int,get(ARGS,2,"64"))
steps = parse(Int,get(ARGS,3,"128"))
projection = Symbol(get(ARGS,4,"good"))
cycles>0 && steps>0 && n in (32,64,128,256) || error("check cycle count, grid and time steps")
steep(cycles,n,steps,projection)
