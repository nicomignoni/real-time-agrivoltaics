using LinearAlgebra, Tullio

const e = [
    [1; 0; 0],
    [0; 1; 0],
    [0; 0; 1]
]

R(ζ) = [
    cos(ζ) -sin(ζ)
    sin(ζ) cos(ζ)
]

R₁(ζ) = [
    1 zeros(2)'
    zeros(2) R(ζ)
]

R₃(ζ) = [
    R(ζ) zeros(2)
    zeros(2)' 1
]

B(W, L) = [
    W/2 -W/2 -W/2  W/2
    L/2  L/2 -L/2 -L/2
    0    0    0    0
]

β(x) = atan.(x[1, :, :] ./ x[2, :, :])

v(β, ᾱ, W, L, d) = R₃(ᾱ) * R₁(β) * B(W, L) .+ d

n(α, η) = -R₃(α) * R₁(η) * e[2]

function M(α, η)
    _n = n(α, η) 
    return I - _n * e[3]' ./ _n[3]
end

s(β, ᾱ, W, L, α, η, d) = M(α, η) * v(β, ᾱ, W, L, d)

cosθ(β, ᾱ, α, η) = sin(β) * cos(η) * cos(α - ᾱ) + sin(η) * cos(β)

r_norm(β, ᾱ, α, η, DNI) = DNI * cosθ(β, ᾱ, α, η)
r_diff(β, DHI) = 0.5DHI * (1 + cos(β))
r_glob(β, GHI) = 0.5DHI * (1 - cos(β))

a(β, ᾱ, W, L, α, η) = W * L * (cos(β) - cos(α - ᾱ) * sin(β) / tan(η)) 

function H(W, L, α, ᾱ, η)
    num_panels, num_timesteps = length(ᾱ), length(α) 
    _H = Array{Float32}(undef, (2, 2, num_panels, num_timesteps))

    for i in 1:num_panels, t in 1:num_timesteps
        H_off_diag = cos(α[t] - ᾱ[i]) / tan(η[t])
        _H[:, :, i, t] = [
             H_off_diag^2 -H_off_diag 
            -H_off_diag    1
        ]
        _H[:, :, i, t] *= (W[i]^2 * L[i]^2)
    end
    
    return _H
end

function b(α, ᾱ, η, ρ, irrad)
    num_panels, num_timesteps = length(ᾱ), length(α) 
    _b = Array{Float32}(undef, (2, num_panels, num_timesteps))

    for i in 1:num_panels, t in 1:num_timesteps
        _b[:, i, t] = [
            cos(η[t]) * cos(α[t] - ᾱ[i])
            0.5(irrad.dhi[t] - ρ * irrad.ghi[t]) + irrad.dni[t] * sin(η[t])
        ]
    end

    return _b
end

function c(ρ, irrad)
    return 0.5(irrad.dhi + ρ * irrad.ghi)
end

# Operator
function analytical_proj(x)
    x⁺ = zero(x)

    for i in axes(x, 2), t in axes(x, 3)
        if x[:, i, t] == zeros(2)
            x⁺[:, i, t] = [0, 1] 
        elseif x[2, i, t] >= 0
            x⁺[:, i, t] = x[:, i, t] ./ norm(x[:, i, t]) 
        elseif x[2, i, t] < 0 && x[1, i, t] >= 0
            x⁺[:, i, t] = [1, 0]
        elseif x[2, i, t] < 0 && x[1, i, t] < 0
            x⁺[:, i, t] = [-1, 0]
        end
    end

    return x⁺
end

function F(x, γ, H, b)
    x⁺ = zero(x)

    for k in axes(x, 1), i in axes(x, 2), t in axes(x, 3)
        x⁺[k, i, t] = 2γ * H[k, :, i, t]' * x[:, i, t] + (1 - γ) * b[k, i, t] 
    end

    return x⁺
end
