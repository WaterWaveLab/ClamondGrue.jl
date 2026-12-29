# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
@testset "Dispersion, mean, signed wavenumbers and native Nyquist lines" begin
    for h in (0.01,1.,1000.,Inf), plane in (false,true)
        n = 12
        g = plane ? Grid((n,10);lengths=(2π,4π),depth=h,g=9.81) : Grid(n;length=π,depth=h,g=9.81)
        phase = plane ? 2π .* (2 .* (0:n-1)/n .- 3 .* (0:9)'/10) : 2π .* (0:n-1)/n
        k = plane ? 2.5 : 2.
        G = k*tanh(k*h)
        omega = sqrt(g.g*G)
        f = cos.(phase)
        y = state(g,zero(f),f)
        @test maxerr(normal(g,y).flux,G .* f)<2e-12
        @test maxerr(fields(g,linear(g,y,π/(2omega))).eta,(G/omega) .* f)<2e-12
        z = state(g,f,omega/G .* sin.(phase))
        @test maxerr(fields(g,linear(g,z,0.2)).eta,cos.(phase .- 0.2omega))<2e-12
        @test distance(g,linear(g,z,40π/omega),z)<2e-12
        meanstate = state(g,fill(0.03,size(f)),zero(f))
        @test maximum(abs,fields(g,linear(g,meanstate,0.8)).psi .+ 0.8*0.03*g.g)<2e-14
        @test maximum(abs,normal(g,meanstate).flux)<1e-15
        edge = (-1.).^(0:n-1) .* one.(f)
        @test maximum(abs,fields(g,state(g,edge,edge)).eta)<1e-14
    end
end

@testset "Harmonic graph, change of depth and symmetry" begin
    for h in (0.25,0.8,Inf)
        g = Grid(64;depth=h)
        a = harmonic(g)
        y = state(g,a.eta,a.psi)
        z = normal(g,y;tol=1e-13)
        @test z.residual <= 1e-13
        @test maxerr(z.flux,a.flux)<1e-9
        @test abs(sum(z.flux))<1e-12
        vel = velocity(g,y;tol=1e-13)
        @test maxerr(vel.vertical,a.w)<1e-9
        @test maxerr(only(vel.horizontal),a.u)<1e-9
        @test maxerr(normal(g,state(g,a.eta,a.psi .+ 1);tol=1e-13).flux,z.flux)<1e-12
        for f in (reverse,x->circshift(x,9))
            r = normal(g,state(g,f(a.eta),f(a.psi));tol=1e-13)
            @test maxerr(r.flux,f(z.flux))<1e-12
        end
        wider = Grid(64;depth=h,pad=3)
        @test maxerr(normal(wider,state(wider,a.eta,a.psi);tol=1e-13).flux,z.flux)<1e-11
        for b in (-0.05,0.08)
            p = cospi.(4 .* (0:63)/64)
            flat = state(g,fill(b,64),p)
            @test maxerr(normal(g,flat;tol=1e-13).flux,2tanh(2(h+b)) .* p)<1e-11
        end
    end
end

@testset "Quadratic, cubic, almost quartic and iterated Cauchy solves" begin
    g = Grid(64)
    for (form,order) in ((:quadratic,2),(:cubic,3),(:quartic,4))
        errors = map((0.02,0.01,0.005)) do e
            a = harmonic(g,e)
            z = normal(g,state(g,a.eta,a.psi);approximation=form)
            maxerr(z.flux,a.flux)
        end
        @test abs(log2(errors[2]/errors[3])-order)<0.15
    end
    a = stokes("table35",128)
    g = Grid(128)
    y = state(g,a.eta,a.psi)
    @test normal(g,y;iterations=1).flux == normal(g,y;approximation=:quartic).flux
    errors = [relative(normal(g,y;iterations=i).flux,a.flux) for i in (1,3,5)]
    @test errors[3]<1e-8 && errors[3]<errors[2]/100<errors[1]/10000
    windows = [relative(normal(g,y;radius=r,tol=1e-13).flux,a.flux) for r in (π,2π,4π,Inf)]
    @test issorted(windows;rev=true) && windows[end]<1e-11 && windows[1]>1e-3
    # A far image sum checks the closed periodic kernels away from coincidence.
    for r in (-2.1,0.4,2.7), cubic in (false,true)
        p,q = ClamondGrue.periodic_pair(r,0.12,-0.2,2π,cubic)
        direct = [ClamondGrue.local_pair(r+2π*j,0.12,-0.2,cubic) for j in -20000:20000]
        @test abs(p-sum(first,direct))<1e-7
        @test abs(q-sum(last,direct))<1e-11
    end
end

@testset "Steady waves in physical coordinates" begin
    for (name,n) in (("deep",64),("finite",64),("shallow",64),("table21",64),("table35",128),("fructus",128))
        a = stokes(name,n)
        g = Grid(n;depth=a.depth)
        y = state(g,a.eta,a.psi)
        @test abs(maximum(a.eta)-minimum(a.eta)-2a.steepness)<1e-15
        @test maxerr(a.flux,-a.c .* a.slope)<1e-14
        z = fields(g,rhs(g,y;tol=1e-13))
        @test relative(z.eta,a.flux)<1e-10
        @test maxerr(centered(z.psi),centered(-a.c .* (a.u .+ a.slope .* a.w)))<1e-10
        @test abs(invariants(g,y).volume)<1e-13
    end
end

@testset "Staggered Green integrals on non-square domains" begin
    for h in (Inf,0.8)
        errors = Float64[]
        for n in (8,16,24)
            g = Grid((n,n);lengths=(2π,3π),depth=h)
            a = oblique(g)
            y = state(g,a.eta,a.psi)
            z = normal(g,y;tol=1e-11)
            @test z.residual<=1e-11
            @test abs(sum(z.flux))<1e-11
            push!(errors,maxerr(z.flux,a.flux))
            if n==16
                v = velocity(g,y;tol=1e-11)
                @test maxerr(v.horizontal[1],a.u)<2e-6
                @test maxerr(v.horizontal[2],a.v)<2e-6
                @test maxerr(v.vertical,a.w)<2e-6
                @test maxerr(normal(g,state(g,a.eta,a.psi .+ 2);tol=1e-11).flux,z.flux)<2e-12
                @test maxerr(normal(g,state(g,permutedims(a.eta),permutedims(a.psi))).flux,
                             permutedims(z.flux))>1e-2 # unequal lengths are physical
                g2 = Grid((n,n);lengths=reverse(g.lengths),depth=h)
                swap = state(g2,permutedims(a.eta),permutedims(a.psi))
                @test maxerr(normal(g2,swap;tol=1e-11).flux,permutedims(z.flux))<2e-12
            end
        end
        @test errors[3]<errors[2]<errors[1]/50
        @test errors[3]<1e-6
    end
end
