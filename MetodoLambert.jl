using Plots
using LinearAlgebra


const e = 0.7769147206753418
const a = 1.669916762118008 
const i_deg = 4.966784995245416
const Ω_deg = 46.43546137152961
const ω_deg = 218.928491214213


const i = deg2rad(i_deg)
const Ω = deg2rad(Ω_deg)
const ω = deg2rad(ω_deg)


function calcular_orbita(a, e, i, Ω, ω; pontos=1000)
    ν = range(0, 2π, length=pontos)
    p = a * (1 - e^2)
    r = p ./ (1 .+ e .* cos.(ν))
    
   
    x_p = r .* cos.(ν)
    y_p = r .* sin.(ν)
    
    
    X = (cos(Ω) * cos.(ω .+ ν) .- sin(Ω) * sin.(ω .+ ν) * cos(i)) .* r
    Y = (sin(Ω) * cos.(ω .+ ν) .+ cos(Ω) * sin.(ω .+ ν) * cos(i)) .* r
    Z = (sin(i) * sin.(ω .+ ν)) .* r
    
    return X, Y, Z
end




x_ast, y_ast, z_ast = calcular_orbita(a, e, i, Ω, ω)


x_terra, y_terra, z_terra = calcular_orbita(1.0, 0.0167, deg2rad(0.00005), 0.0, 0.0)
x_marte, y_marte, z_marte = calcular_orbita(1.524, 0.0934, deg2rad(1.85), 0.0, 0.0)


p = plot(x_ast, y_ast, z_ast, label="Asteroide 2011 CA21", lw=2, color=:red)
plot!(x_terra, y_terra, z_terra, label="Terra", lw=1, color=:blue, linestyle=:dash)
plot!(x_marte, y_marte, z_marte, label="Marte", lw=1, color=:orange, linestyle=:dash)


scatter!([0], [0], [0], label="Sol", markersize=6, color=:yellow, markerstrokewidth=0)


plot!(title="Órbita Heliocêntrica - Solução #11",
      xlabel="X (UA)", ylabel="Y (UA)", zlabel="Z (UA)",
      camera=(45, 30), aspect_ratio=:equal, grid=:true)

display(p)