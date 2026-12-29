# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Direct finite sums for the Fourier multipliers, followed by actual
# height differences at pairs. Neither FFTs nor binomial products enter
# the independent reference for the extracted terms.
function difference_sums(eta,grad,V,p,lengths)
    m,n = size(eta)
    kx,ky = (2*big(π)) ./ lengths
    modes = [(i,j) for i in -m÷2:m÷2-1, j in -n÷2:n÷2-1]
    kernels = [zeros(BigFloat,m,n) for _ in 1:3]
    for b in 0:n-1, a in 0:m-1
        for (i,j) in modes
            theta = 2*(BigFloat(a*i)/m + BigFloat(b*j)/n)
            s,c = sincospi(theta)
            K = sqrt((kx*i)^2+(ky*j)^2)
            kernels[1][a+1,b+1] -= s*kx*i*K^(p-2)
            kernels[2][a+1,b+1] -= s*ky*j*K^(p-2)
            kernels[3][a+1,b+1] += c*K^p
        end
    end
    A,B = zeros(BigFloat,m,n),zeros(BigFloat,m,n)
    for t in CartesianIndices(A), u in CartesianIndices(A)
        d = BigFloat(eta[u])-BigFloat(eta[t])
        v = CartesianIndex(mod(t[1]-u[1],m)+1,mod(t[2]-u[2],n)+1)
        A[t] -= d^p*(kernels[1][v]*grad[1][u]+kernels[2][v]*grad[2][u])
        B[t] -= d^(p+1)*kernels[3][v]*V[u]
    end
    A ./ (m*n*factorial(p)), B ./ (m*n*factorial(p+1))
end

@testset "Fourier differences against direct, high-precision periodic sums" begin
    g = Grid((6,4);lengths=(2π,10.0))
    cg = ClamondGrue
    x = 2π .* (0:11) ./ 12
    y = 2π .* (0:7)' ./ 8
    eta = 0.32cos.(x .+ y) .+ 0.1sin.(2x .- y)
    grad = (cos.(x .- y),sin.(2x .+ y))
    V = cos.(2x .+ y) .+ sin.(x .- y)
    wide = cg.WidePlane(g)
    W = eltype(wide.K)
    for p in (3,5)
        A,B = setprecision(192) do
            difference_sums(eta,grad,V,p,g.lengths)
        end
        a = cg.expanded_third(wide,W.(eta),map(v->W.(v),grad),p)
        b = cg.expanded_fourth(wide,W.(eta),W.(V),p+1)
        @test relative(BigFloat.(cg.physical(wide,a)),A)<1e-22
        @test relative(BigFloat.(cg.physical(wide,b)),B)<1e-22
        @test maxerr(cg.physical(g,cg.expanded_third(g,eta,grad,p)),A)<1e-13
        @test maxerr(cg.physical(g,cg.expanded_fourth(g,eta,V,p+1)),B)<1e-13
    end
end

@testset "Steep plane solves retain their band, window and tolerance" begin
    for (name,n,t,limit) in (("fructus",128,2,1.1e-5),("table35",64,2,5.6e-5),
                              ("table35",128,1,3e-4),("table35",128,2,6e-5))
        a = stokes(name,n)
        g = Grid((n,8))
        lift(v) = repeat(v,1,8)
        y = state(g,lift(a.eta),lift(a.psi))
        z = ClamondGrue.physical(g,y.eta)
        @test ClamondGrue.wide_convolution(g,centered(z),t,1e-12,:auto)
        kw = (;quadrature=:expanded,terms=t,tol=1e-12,radius=π)
        r = normal(g,y;kw...)
        @test r.residual <= kw.tol
        @test r.iterations <= 12
        line = Grid(n)
        ref = normal(line,state(line,a.eta,a.psi);tol=1e-13,kernel=:cached).flux
        @test relative(r.flux,lift(ref))<limit
    end
    g = Grid((16,16))
    a = oblique(g;crossing_fraction=0.4)
    y = state(g,a.eta,a.psi)
    opts = (;quadrature=:expanded,tol=1e-12,terms=2,radius=π)
    @test normal(g,y;opts...).flux==normal(g,y;opts...,convolution=:float64).flux
    @test_throws ArgumentError normal(g,y;opts...,convolution=:unknown)
    @test_throws ArgumentError normal(g,y;opts...,terms=0)
    @test_throws ClamondGrue.FluxFailure normal(g,y;opts...,convolution=:extended,maxiter=1)
    @test normal(g,y;terms=0).flux==normal(g,y).flux
end

@testset "Double-double transforms on rectangular grids" begin
    cg = ClamondGrue
    for (n,pad) in (((6,10),2), ((32,8),3), ((62,8),2), ((74,6),2), ((16,8),2))
        w = cg.WidePlane(Grid(n;pad))
        T = eltype(w.K)
        a = [sin(T(i + 3j)) for i in axes(w.K,1), j in axes(w.K,2)]
        f = cg.fourier(w,a)
        @test relative(f,fft(complex.(a))) < 1e-25
        @test maxerr(cg.physical(w,f),a) < 1e-25
        b = complex.(a, reverse(a;dims=1))
        @test maxerr(cg.physical(w,b),real.(ifft(b))) < 1e-25
    end
end

@testset "Directional flux with cancellation and a finite bed" begin
    g = Grid((64,16);lengths=(2π,3π),depth=0.8)
    a = oblique(g,0.3;crossing_fraction=0.4)
    y = state(g,a.eta,a.psi)
    kw = (;quadrature=:expanded,terms=2,radius=g.lengths ./ 4,tol=1e-12)
    r = normal(g,y;kw...)
    @test r.residual <= kw.tol
    @test relative(r.flux,a.flux) < 1.3e-4
    @test relative(r.flux,normal(g,y;kw...,convolution=:extended).flux) < 1e-12
end

@testset "Vertical origin of a steep deep-water surface" begin
    g = Grid((64,4))
    a = stokes("table35",64)
    lift(v) = repeat(v,1,4)
    kw = (;radius=π,tol=1e-12,quadrature=:expanded,terms=2)
    solve(b) = normal(g,state(g,lift(a.eta .+ b),lift(a.psi));kw...)
    v = solve(0.0)
    for b in (-5.,5.)
        shifted = solve(b)
        @test shifted.residual <= kw.tol
        @test relative(shifted.flux,v.flux) < 5e-12
    end
end
