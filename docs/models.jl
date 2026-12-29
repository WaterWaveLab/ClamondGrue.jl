# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Enumerate every model case covered by docs/models.json from the live public API.
using ClamondGrue

for name in (:ClamondGrueProblem, :normal, :rhs, :advance, :linear)
    isdefined(ClamondGrue, name) || error("Expected exported symbol $name in ClamondGrue.")
    println(name)
end
for approx in (:quadratic, :cubic, :quartic)
    println(approx)
end
