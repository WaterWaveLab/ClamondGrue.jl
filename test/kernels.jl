# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
@testset "Cached and direct periodic sums and compact local stencil" begin
    for h in (Inf,0.8,0.25,1000.), n in (10,32,64)
        g = Grid(n;depth=h)
        y = mixed(g)
        for kw in ((;iterations=1),(;tol=1e-12))
            @test distance(g,rhs(g,y;kw...),rhs(g,y;kernel=:cached,kw...))<1e-12
        end
    end
    for name in ("shallow","table35","deep","finite")
        a = stokes(name,128)
        g = Grid(128;depth=a.depth)
        y = state(g,a.eta,a.psi)
        @test relative(normal(g,y;kernel=:cached,tol=1e-13).flux,a.flux)<1e-10
    end
    g = Grid(64)
    a = harmonic(g)
    y = state(g,a.eta,a.psi)
    # Use cubic terms to compare a short stencil with a literal trapezoidal sum.
    x = ClamondGrue.physical(g,y.eta)
    s = only(ClamondGrue.gradient(g,y.eta))
    v = ClamondGrue.physical(g,g.K .* y.psi)
    A,_ = ClamondGrue.line_kernels(g,x,s,ClamondGrue.physical(g,-g.K.^2 .* y.eta),
                                   zero(x),π/4,true)
    @test size(A)==(33,128)
    ref = zeros(128)
    for i in 1:128, j in -16:16
        src = mod1(i+j,128)
        r = j*π/64
        D = j==0 ? s[i] : (x[src]-x[i])/r
        value = j==0 ? A[17,i] : D*(D-s[i])/r/(abs(j)==16 ? 128 : 64)
        ref[i] += value*v[src]
    end
    @test maxerr(ref,ClamondGrue.apply_kernel(A,v))<1e-14
end

@testset "Surface reciprocity and projected Bernoulli products" begin
    for h in (Inf,0.8,0.25)
        g = Grid(64;depth=h)
        q = harmonic(g)
        psi = circshift(q.psi,9)
        a = state(g,q.eta,q.psi)
        b = state(g,q.eta,psi)
        p = normal(g,a;tol=1e-13).flux
        v = normal(g,b;tol=1e-13).flux
        @test abs(dot(p,psi)-dot(v,q.psi))<2e-11
        @test dot(q.psi,p)>0
        @test distance(g,rhs(g,a;tol=1e-13),rhs(g,a;projection=:split,tol=1e-13))<2e-10
        @test invariants(g,a;projection=:split,radius=nothing)==invariants(g,a)
    end
end

@testset "Plane with and without pair storage" begin
    for h in (Inf,0.65)
        g = Grid((12,10);lengths=(2π,3π),depth=h)
        a = oblique(g)
        y = state(g,a.eta,a.psi)
        for r in ((π,1.5π),(2π,3π)), kw in ((;iterations=2),(;tol=1e-12))
            f(b) = rhs(g,y;cache_bytes=b,radius=r,kw...)
            @test distance(g,f(0),f(10^7))<2e-12
        end
        @test_throws ArgumentError rhs(g,y;cache_bytes=-1)
        @test_throws ArgumentError rhs(g,y;projection=:split)
        @test_throws ArgumentError rhs(g,y;radius=Inf)
        @test distance(g,rhs(g,y;kernel=:cached),rhs(g,y;kernel=:direct))<1e-12
    end
end

@testset "Narrow bed images in shallow water and long domains" begin
    for (L,h) in ((2π,0.25),(2π,0.05),(2π,0.01),(2π,0.001),(1000.,1.))
        g = Grid(64;length=L,depth=h)
        x = 2π .* (0:63)/64
        k = 2π/L
        eta = (h/10) .* cos.(x)
        f = cosh.(k .* (h .+ eta)) ./ cosh(k*h)
        w = k .* sin.(x) .* sinh.(k .* (h .+ eta)) ./ cosh(k*h)
        exact = w .+ (k^2*h/10) .* sin.(x) .* cos.(x) .* f
        y = state(g,eta,f .* sin.(x))
        for kernel in (:direct,:cached), bed in (:auto,:fourier)
            @test relative(normal(g,y;kernel,bed,tol=1e-12).flux,exact)<1e-9
        end
        @test_throws ArgumentError normal(g,y;bed=:unknown)
    end
end
