# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
@testset "Trace extension, gauge and time reversal symmetry" begin
    for h in (Inf,1.,0.05)
        g = Grid(64;depth=h)
        a = harmonic(g,min(0.08,h/10))
        y = state(g,a.eta,a.psi)
        settings = (;projection=:good,tol=1e-12,kernel=:cached)
        v = rhs(g,y;settings...)
        @test maxerr(fields(g,v).eta,a.flux)<1e-9
        b = state(g,a.eta,a.psi .+ 0.2)
        @test distance(g,rhs(g,b;settings...),v)<1e-10
        rev = rhs(g,state(g,a.eta,-a.psi);settings...)
        @test maxerr(rev.eta,-v.eta)<1e-12
        @test maxerr(rev.psi,v.psi)<1e-12
        @test invariants(g,y;settings...) == invariants(g,y;tol=1e-12,kernel=:cached)
        @test normal(g,y;projection=:good,iterations=3).iterations == 6
    end
end

@testset "Adaptive retry without a flux tolerance" begin
    a = stokes("fructus",32)
    g = Grid(32)
    y = state(g,a.eta,a.psi)
    T = 2π/a.c
    kw = (;method=:lawson_ck,kernel=:cached)
    @test_throws ClamondGrue.StageFailure timestep(g,y,T;kw...)
    z = advance(g,y,T;dt=2T,rtol=1e-6,kw...)
    @test z.rejected >= z.retries > 0
    @test distance(g,z.state,y)<1e-4
end

@testset "Steep-wave propagation beyond the sharp cutoff failure" begin
    a = stokes("fructus",64)
    g = Grid(64)
    y = state(g,a.eta,a.psi)
    T = 2π/a.c
    kw = (;projection=:good,kernel=:cached,tol=1e-12,method=:lawson_ck)
    z = advance(g,y,20T;dt=T/128,kw...)
    @test z.accepted==20*128 && z.rejected==0
    f = fields(g,z.state)
    @test relative(f.eta,a.eta)<1e-6
    @test relative(centered(f.psi),centered(a.psi))<1e-6
    @test abs(invariants(g,z.state;tol=1e-12).energy/invariants(g,y;tol=1e-12).energy-1)<1e-7
    @test maximum(abs,z.state.eta[25:32])/length(z.state.eta)<1e-8
end

@testset "Weak singularity subtraction" begin
    for h in (Inf,0.8)
        g = Grid((16,16);lengths=(2π,3π),depth=h)
        a = oblique(g)
        y = state(g,a.eta,a.psi)
        settings = (;tol=1e-12,quadrature=:subtracted)
        f = normal(g,y;settings...).flux
        @test maxerr(f,a.flux)<1e-7
        @test maxerr(f,a.flux)<maxerr(normal(g,y;tol=1e-12).flux,a.flux)/10
        @test maxerr(normal(g,y;cache_bytes=0,settings...).flux,f)<1e-12
        @test maxerr(normal(g,state(g,a.eta,a.psi .+ 1);settings...).flux,f)<1e-12
        @test_throws ArgumentError normal(g,y;quadrature=:unknown)
    end
end
