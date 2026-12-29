# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Four gravity-wave components travelling in different directions.
using ClamondGrue, LinearAlgebra, FFTW

function crossing(nx,ny,h)
    x = 2π .* (0:nx-1) ./ nx
    y = 2π .* (0:ny-1)' ./ ny
    eta,psi = zeros(nx,ny),zeros(nx,ny)
    for (j,l,a,phase) in ((1,0,0.025,0.2),(0,2,0.018,-0.7),
                          (1,-1,0.012,1.1),(-2,1,0.006,0.5))
        K = hypot(j,2l/3)
        omega = sqrt(K*tanh(K*h))
        theta = j .* x .+ l .* y .+ phase
        eta .+= a .* cos.(theta)
        psi .+= (a/omega) .* sin.(theta)
    end
    (;eta,psi,P=2π/sqrt(tanh(h)))
end

function crossing_run(n=16,h=0.8,steps=64)
    g = Grid((n,n);lengths=(2π,3π),depth=h)
    a = crossing(n,n,h)
    y = state(g,a.eta,a.psi)
    kw = (;quadrature=:expanded,terms=2,radius=g.lengths ./ 4,tol=1e-12)
    first = invariants(g,y;kw...)
    z = advance(g,y,a.P;dt=a.P/steps,method=:lawson_ck,kw...)
    last = invariants(g,z.state;kw...)
    f = fields(g,z.state)
    println((;n,h,steps,z.evaluations,crest=maximum(f.eta),trough=minimum(f.eta),
             energy_change=last.energy/first.energy-1,impulse_change=last.momentum .- first.momentum))
    f
end

if abspath(PROGRAM_FILE)==@__FILE__
    FFTW.set_num_threads(1)
    BLAS.set_num_threads(1)
    crossing_run(parse(Int,get(ARGS,1,"16")),parse(Float64,get(ARGS,2,"0.8")),
                 parse(Int,get(ARGS,3,"64")))
end
