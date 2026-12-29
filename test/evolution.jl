# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
@testset "Runge–Kutta order and embedded differences" begin
    g = Grid(32;depth=1.)
    y = mixed(g)
    for method in (:rk4,:lawson4,:dp6,:lawson_dp6,:ck,:lawson_ck)
        p = method in (:rk4,:lawson4) ? 4 : 5
        z = [advance(g,y,1.;dt=1/n,method).state for n in (8,16,32)]
        e = distance(g,z[1],z[2])/distance(g,z[2],z[3])
        @test abs(log2(e)-p)<0.25
        if p==5
            d = [distance(g,timestep(g,y,t;method,embedded=true)...) for t in (1/8,1/16)]
            @test abs(log2(d[1]/d[2])-5)<0.3
        end
    end
    for method in (:lawson_dp6,:lawson_ck)
        ref = advance(g,y,1.;dt=1/128,method).state
        z = advance(g,y,1.;dt=1.,method,rtol=1e-9)
        @test z.rejected>0 && z.evaluations==6(z.accepted+z.rejected)
        @test distance(g,ref,z.state)<1e-9
        back = advance(g,z.state,-1.;dt=0.13,method,rtol=1e-9)
        @test distance(g,y,back.state)<2e-9
        calm = state(g,zeros(32),zeros(32))
        run = advance(g,calm,1.;dt=0.5,dtmax=0.3,method,rtol=1e-9)
        @test run.accepted==4 && run.rejected==0 && run.largest==0.3
        @test distance(g,calm,run.state)==0
        T = 2π/stokes("shallow",32).c
        @test advance(g,calm,2.25T;dt=T/64,method,maxsteps=144).accepted==144
    end
end

@testset "Stokes translation, conservation and time reversal" begin
    for name in ("deep","finite","shallow")
        a = stokes(name,32)
        g = Grid(32;depth=a.depth)
        y = state(g,a.eta,a.psi)
        T = 2π/a.c
        z = advance(g,y,T;dt=T/64,method=:lawson_ck,tol=1e-12).state
        @test distance(g,z,y)<1e-8
        A,B = (invariants(g,v;tol=1e-12) for v in (y,z))
        @test A.volume==B.volume
        @test abs(B.energy/A.energy-1)<1e-7
        @test abs(only(B.momentum)/only(A.momentum)-1)<1e-7
        rev(v) = ClamondGrue.State(v.eta,-v.psi)
        errors = map((16,32)) do n
            f(w,t) = advance(g,w,t;dt=1/n,method=:lawson4).state
            w = f(y,1.)
            back = rev(f(rev(w),1.))
            @test distance(g,back,f(w,-1.))<1e-12
            distance(g,back,y)
        end
        @test errors[2]<errors[1]/16
    end
    g = Grid((8,8))
    a = oblique(g,0.01)
    y = state(g,a.eta,a.psi)
    z = advance(g,y,0.02;dt=0.01,method=:lawson4).state
    @test distance(g,y,z)>1e-5
    @test distance(g,y,advance(g,z,-0.02;dt=0.01,method=:lawson4).state)<1e-9
end

@testset "Invalid or unresolved input" begin
    @test_throws ArgumentError Grid(5)
    @test_throws ArgumentError Grid(8;pad=1)
    @test_throws ArgumentError Grid((8,10);depth=0)
    g = Grid(32;depth=1.)
    y = mixed(g)
    @test_throws ArgumentError state(g,fill(NaN,32),zeros(32))
    @test_throws DimensionMismatch state(g,zeros(31),zeros(32))
    @test_throws DomainError normal(g,state(g,fill(-1.,32),zeros(32)))
    @test_throws ArgumentError normal(g,y;approximation=:cubic)
    @test_throws ArgumentError normal(g,y;radius=0.01)
    @test_throws ClamondGrue.FluxFailure normal(g,y;tol=1e-15,maxiter=1)
    @test_throws ArgumentError advance(g,y,1.;dt=-1.)
    @test_throws ArgumentError advance(g,y,1.;dt=1.,method=:rk4,rtol=1e-6)
    @test_throws ArgumentError advance(g,y,1.;dt=1.,method=:unknown)
    @test_throws ErrorException advance(g,y,1.;dt=0.5,maxsteps=1)
    @test_throws ArgumentError rhs(g,y;projection=:other)
end

@testset "Recovery from a failed intermediate stage" begin
    a = stokes("deep",32)
    g = Grid(32)
    y = state(g,a.eta,a.psi)
    T = 2π/a.c
    kw = (;method=:lawson_ck,kernel=:cached,tol=1e-12)
    z = advance(g,y,2T;dt=2T,rtol=1e-6,kw...)
    @test z.rejected >= z.retries > 0
    @test 6z.accepted < z.evaluations < 6(z.accepted+z.rejected)
    @test distance(g,y,z.state)<3e-6
    @test_throws ClamondGrue.FluxFailure advance(g,y,T;dt=T/32,rtol=1e-6,maxiter=1,kw...)
end
