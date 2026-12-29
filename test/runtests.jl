# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using Test, ClamondGrue, LinearAlgebra, FFTW

FFTW.set_num_threads(1)
BLAS.set_num_threads(1)

include("cases.jl")

const TEST_GROUPS = [
    "spatial" => "spatial.jl",
    "evolution" => "evolution.jl",
    "kernels" => "kernels.jl",
    "refinements" => "refinements.jl",
    "directional" => "directional.jl",
    "precision" => "precision.jl",
    "interface" => "interface.jl",
    "bugs" => "bugs_and_precision.jl",
    "waterwavebase" => "waterwavebase.jl",
    "subsurface" => "subsurface.jl",
]

requested = isempty(ARGS) ? first.(TEST_GROUPS) : ARGS
unknown = setdiff(requested, first.(TEST_GROUPS))
isempty(unknown) || error("Unknown test group(s): $(join(unknown, ", ")). Available: $(join(first.(TEST_GROUPS), ", "))")

for (name, file) in TEST_GROUPS
    name in requested || continue
    include(file)
end
