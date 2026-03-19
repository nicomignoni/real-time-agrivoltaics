using Random, LinearAlgebra, Monviso, Makie, CairoMakie, MakieIEEE

include("model.jl")
Random.seed!(2025)

# Parameters
const NUM_PANELS = 10 
const NUM_TIMESTEPS = 24
const NUM_ITERATIONS = 100

# 60 cells module, 1 m x 1.65 m
# Panel has 2 x 6 cells
# - L = 2 * 1.65 = 3.3 m
# - W = 1 * 6 = 6 m 
const PANEL_LENGTH = 3.3
const PANEL_WIDTH = 6
const ALBEDO = 0.1
const TRADEOFF = 1

# Plant coordinates at 40.4610687,16.7441039
# Planar azimut seems to be around 200°
const PLANAR_AZIMUTH = 10π / 9

α = rand(NUM_TIMESTEPS)
η = rand(NUM_TIMESTEPS)

ᾱ = fill(PLANAR_AZIMUTH, NUM_PANELS)

W = fill(PANEL_WIDTH, NUM_PANELS)
L = fill(PANEL_LENGTH, NUM_PANELS)

irrad = (
    dni=rand(NUM_TIMESTEPS),
    dhi=rand(NUM_TIMESTEPS),
    ghi=rand(NUM_TIMESTEPS)
)
_H = H(W, L, α, ᾱ, η)
_b = b(α, ᾱ, η, ALBEDO, irrad)

# Initial solution
x = zeros(2, NUM_PANELS, NUM_TIMESTEPS)
x[2, :, :] = ones(NUM_PANELS, NUM_TIMESTEPS)

# Iterative scheme
vi = VI(F; analytical_prox=analytical_proj)
L = norm(_H)

residual_x = zeros(NUM_ITERATIONS)

for τ in 1:NUM_ITERATIONS
    x⁺ = pg(vi, x, 1/L, TRADEOFF, _H, _b)
    residual_x[τ] = norm(x⁺ .- x)
    println("||F(x)||: $(residual_x[τ])")
    x[:] = x⁺[:] 
end

# Plotting
set_theme!(ieeetheme())

fig = Figure(
    figure_padding=1,
    size=(3.5INCHES, 2.2INCHES), 
    font=(; regular="~/.fonts/Computer-Modern/cmu.serif-roman.ttf")
)
ax_R = Makie.Axis(
    fig[1, 1], 
    xlabel=L"\text{Iterations ($\tau$)}",
    ylabel=L"\max_{t}\left(\ell_t - \sum_{i \in \mathcal{P}} \mathbf{g}_{it} \mathbf{x}^{(\tau)}\right)"
)
lines!(ax_R, residual_x)

save("fig/convergence.pdf", fig)
display(fig)
