# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Shared geometry and the two constraints on a line" begin
    for h in (Inf,1.0,0.01), it in ((;iterations=3),(;tol=1e-12))
        g = Grid(32;depth=h)
        a = harmonic(g,min(0.12,0.1h))
        y = state(g,a.eta,a.psi)
        for p in (:good,:balanced)
            r = rhs(g,y;projection=p,kernel=:cached,it...)
            @test distance(g,r,rhs(g,y;projection=p,kernel=:direct,it...))<2e-12
            @test normal(g,y;projection=p,kernel=:cached,it...).iterations>1
        end
    end
    n = 32
    g = Grid(n)
    x = 2π .* (0:n-1) ./ n
    eta = 0.16cos.(x) .+ 0.06cos.(2x .+ 0.4) .+ 0.02sin.(10x)
    psi = 0.18sin.(x) .- 0.05sin.(2x .- 0.2) .+ 0.015cos.(10x)
    y = state(g,eta,psi)
    kw = (;projection=:balanced,kernel=:cached,tol=1e-12)
    f = rhs(g,y;kw...)
    z = rhs(g,state(g,eta,-psi);kw...)
    @test maxerr(z.eta,-f.eta)<1e-12
    @test maxerr(z.psi,f.psi)<1e-12
    @test distance(g,rhs(g,state(g,eta,psi .+ 0.25);kw...),f)<1e-12
    @test fields(g,rhs(g,state(g,zero(x),zero(x));kw...)).eta==zero(x)
    @test normal(g,y;kw...).flux==normal(g,y;projection=:good,kernel=:cached,tol=1e-12).flux
    ik = im .* only(g.k)
    @test abs(real(dot(ik .* y.psi,f.eta)-dot(ik .* y.eta,f.psi)))/length(ik)^2<1e-13
    a = invariants(g,y;kw...)
    r = advance(g,y,2.;dt=1/256,method=:lawson_ck,kw...)
    b = invariants(g,r.state;kw...)
    @test abs(b.momentum[1]/a.momentum[1]-1)<1e-10
    @test abs(b.energy/a.energy-1)<1e-5
    @test distance(g,advance(g,r.state,-2.;dt=1/256,method=:lawson_ck,kw...).state,y)<1e-9
end

@testset "Plane remainder coefficients" begin
    for v in (1e-8,1e-4,0.1,1.,4.)
        z = BigFloat(v)
        f = 1-inv(sqrt(1+z)^3)
        h = 1-z/2-inv(sqrt(1+z))
        for l in 0:2
            a,b = ClamondGrue.angular(v,sqrt(1+v),l)
            @test isapprox(a,Float64(f);rtol=2e-14)
            @test isapprox(b,Float64(h);rtol=2e-14)
            f -= (3z/2,-15z^2/8,0)[l+1]
            h -= (-3z^2/8,5z^3/16,0)[l+1]
        end
    end
end

@testset "Two independent directions and rectangular local sums" begin
    for h in (Inf,0.8)
        g = Grid((24,16);lengths=(2π,3π),depth=h)
        a = oblique(g;crossing_fraction=0.4)
        y = state(g,a.eta,a.psi)
        kw = (;quadrature=:expanded,terms=2,radius=g.lengths ./ 4,tol=1e-12)
        v = normal(g,y;kw...).flux
        u = velocity(g,y;kw...)
        @test maxerr(v,a.flux)<2e-10
        @test maxerr(u.horizontal[1],a.u)<2e-10
        @test maxerr(u.horizontal[2],a.v)<2e-10
        @test maxerr(u.vertical,a.w)<2e-10
        @test maxerr(normal(g,y;kw...,cache_bytes=0).flux,v)<2e-12
        @test maxerr(normal(g,y;kw...,kernel=:direct,bed=:fourier).flux,v)<2e-12
        @test maxerr(normal(g,state(g,a.eta,a.psi .+ 1.0);kw...).flux,v)<2e-12
        @test maxerr(normal(g,y;kw...,terms=1).flux,a.flux)<1e-7
        @test_throws ArgumentError normal(g,y;kw...,terms=3)
        @test_throws ArgumentError normal(g,y;kw...,bed=:invalid)
        @test_throws ArgumentError normal(g,y;kw...,projection=:balanced)
        if isinf(h)
            @test maxerr(normal(g,state(g,a.eta .+ 0.25,a.psi);kw...).flux,v)<2e-12
        end
        @test abs(sum(v))<1e-11
    end
    g = Grid((16,16);lengths=(2π,3π),depth=0.01)
    a = oblique(g,0.001;crossing_fraction=0.4)
    kw = (;quadrature=:expanded,terms=2,radius=g.lengths ./ 4,tol=1e-12)
    y = state(g,a.eta,a.psi)
    v = normal(g,y;kw...,bed=:series).flux
    @test maxerr(v,a.flux)<2e-11
    @test maxerr(v,normal(g,y;kw...,bed=:fourier).flux)<1e-13
    flat = state(g,zero(a.eta),a.psi)
    @test normal(g,flat;kw...,bed=:series).flux==normal(g,flat;kw...,bed=:auto).flux
    @test isnothing(ClamondGrue.plane_image_order(0.8,1.0,30.))
end

@testset "Thin plane layers with and without a stored bed matrix" begin
    # Here the reflected and flat terms are individually much larger
    # than the flux. Subtracting them after summation stalls iteration.
    for (n,h) in ((32,1e-4),(16,1e-7))
        g = Grid((n,n);lengths=(2π,3π),depth=h)
        a = oblique(g,0.4h;crossing_fraction=0.4)
        y = state(g,a.eta,a.psi)
        kw = (;quadrature=:expanded,terms=2,radius=g.lengths ./ 4,tol=1e-12)
        v = normal(g,y;kw...,bed=:series).flux
        for bytes in (n==16 ? (0,256*1024^2) : (256*1024^2,))
            r = normal(g,y;kw...,bed=:fourier,cache_bytes=bytes)
            @test r.residual<=kw.tol
            @test relative(r.flux,v)<1e-11
            @test maxerr(r.flux,a.flux)<1e-14
        end
    end
end

include(joinpath(dirname(@__DIR__), "examples", "crossing.jl"))
@testset "Propagation against independent directional traces" begin
    data = readlines(joinpath(@__DIR__,"data/crossing.csv"))[2:end]
    @test length(data)==2048
    for h in (Inf,0.8)
        n = 16
        g = Grid((n,n);lengths=(2π,3π),depth=h)
        a = crossing(n,n,h)
        y = state(g,a.eta,a.psi)
        opts = (;quadrature=:expanded,terms=2,radius=g.lengths ./ 4,tol=1e-12)
        ref = fill(NaN,n,n,2,4)
        for r in data
            d,t,i,j,e,p = split(r,',')
            parse(Float64,d)==h || continue
            ref[parse(Int,i)+1,parse(Int,j)+1,:,parse(Int,t)] = [parse(Float64,e),parse(Float64,p)]
        end
        @test all(isfinite,ref)
        s = y
        for t in 1:4
            s = advance(g,s,a.P/4;dt=a.P/64,method=:lawson_ck,opts...).state
            f = fields(g,s)
            @test relative(f.eta,ref[:,:,1,t]) < 1.1e-4
            @test relative(centered(f.psi),centered(ref[:,:,2,t])) < 7e-5
        end
        @test abs(invariants(g,s;opts...).energy/invariants(g,y;opts...).energy-1)<2e-9
        @test distance(g,advance(g,s,-a.P;dt=a.P/64,method=:lawson_ck,opts...).state,y)<5e-10
    end
end
