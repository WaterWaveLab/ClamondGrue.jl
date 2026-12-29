# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Independent traces on the graph. The input specifies the potential throughout the fluid.
function harmonic(grid::Grid{1},a=0.08)
    x = 2π .* (0:grid.n[1]-1) ./ grid.n[1]
    eta = a .* (cos.(2x .+ 0.2) .+ 0.25 .* sin.(x))
    s = a .* (-2sin.(2x .+ 0.2) .+ 0.25 .* cos.(x))
    phi,u,w = zero(x),zero(x),zero(x)
    for (k,c,d) in ((1,1/3,1/7),(3,-1/5,2/9))
        f = c .* cos.(k*x) .+ d .* sin.(k*x)
        fx = k .* (d .* cos.(k*x) .- c .* sin.(k*x))
        e = exp(-2k*grid.depth)
        up,down = exp.(k .* eta), e .* exp.(-k .* eta)
        phi .+= (up .+ down) .* f ./ (1+e)
        u .+= (up .+ down) .* fx ./ (1+e)
        w .+= k .* (up .- down) .* f ./ (1+e)
    end
    (; eta,psi=phi,u,w,flux=w .- s .* u)
end

function oblique(grid::Grid{2},a=0.04;crossing_fraction=0.)
    n,m = grid.n
    x = 2π .* (0:n-1) ./ n
    y = 2π .* (0:m-1)' ./ m
    k,l = 2π ./ grid.lengths
    t = x .- y .+ 0.3
    eta = a .* cos.(t)
    sx,sy = -k*a .* sin.(t), l*a .* sin.(t)
    if !iszero(crossing_fraction)
        v = 2 .* x .+ y .- 0.2
        eta .+= a*crossing_fraction .* sin.(v)
        sx .+= 2k*a*crossing_fraction .* cos.(v)
        sy .+= l*a*crossing_fraction .* cos.(v)
    end
    phi,u,v,w = (zero(eta) for i in 1:4)
    for (j,r,c) in ((1,1,0.4),(2,-1,0.1))
        phase = j*x .+ r*y .+ 0.6
        K = hypot(j*k,r*l)
        e = exp(-2K*grid.depth)
        up,down = exp.(K .* eta), e .* exp.(-K .* eta)
        f = c .* cos.(phase)
        df = -c .* sin.(phase) .* (up .+ down) ./ (1+e)
        phi .+= (up .+ down) .* f ./ (1+e)
        u .+= j*k .* df
        v .+= r*l .* df
        w .+= K .* (up .- down) .* f ./ (1+e)
    end
    (; eta,psi=phi,u,v,w,flux=w .- sx .* u .- sy .* v)
end

function stokes(name,n=64)
    lines = readlines(joinpath(@__DIR__,"data",name*".csv"))[2:end]
    length(lines)%n==0 || throw(ArgumentError("native size must divide 256"))
    data = reduce(hcat,[parse.(Float64,split(s,',')) for s in lines[1:length(lines)÷n:end]])
    (; depth=data[1,1], steepness=data[2,1], c=data[3,1], eta=data[4,:], psi=data[5,:],
       flux=data[6,:], u=data[7,:],w=data[8,:],slope=data[9,:])
end

function mixed(grid)
    x = 2π .* (0:grid.n[1]-1) ./ grid.n[1]
    state(grid,0.04cos.(x) .+ 0.02sin.(2x),0.03sin.(x) .- 0.025cos.(3x))
end

maxerr(x,y) = maximum(abs,x .- y)
relative(x,y) = maxerr(x,y)/maximum(abs,y)
centered(x) = x .- sum(x)/length(x)
function distance(grid,a,b)
    x,y = fields(grid,a),fields(grid,b)
    max(maxerr(x.eta,y.eta),maxerr(centered(x.psi),centered(y.psi)))
end
