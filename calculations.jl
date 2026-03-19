### A Pluto.jl notebook ###
# v0.20.13

using Markdown
using InteractiveUtils

# ╔═╡ 68f966c8-724b-11f0-25aa-75a78b695318
begin
	using Pkg
	Pkg.activate(".")

	using LinearAlgebra, Symbolics
end

# ╔═╡ 91d44374-f8aa-4fa2-9433-ca07bf5377ce
@variables β α ᾱ η W L d1 d2 d3

# ╔═╡ 29c33ac8-62df-4c19-840d-c33250c46308
e = [
	[1; 0; 0],
	[0; 1; 0],
	[0; 0; 1]
]

# ╔═╡ ec54ec41-6c4f-4b72-abde-cd7952b27eba
begin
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
end

# ╔═╡ 784a999e-1035-44fc-8b84-95468f95f179
n = -R₃(ᾱ) * R₁(η) * e[2]

# ╔═╡ dda4e62f-c41c-469b-a034-9abd396c08e5
P = I - n * e[3]' ./ n[3]

# ╔═╡ 8f6205d6-4193-4ab1-9efd-34d83e042b1c
begin
	b = [
		W/2 -W/2 -W/2 W/2
		L/2 L/2 -L/2 -L/2
		0 0 0 0
	]
	d = [d1; d2; d3]
end

# ╔═╡ 4e300143-f4a2-4388-a7bb-f5b1b5567bf4
v = R₃(α) * R₁(β) * b .+ d

# ╔═╡ 0ad5c372-7f23-466a-af51-e99c1ab4d0d8
# Define the vertices of the shadow
begin
	s = P * v
	s_ext = [s s[:,1]]
end

# ╔═╡ 89b63345-ffee-45c4-8a7f-f71ca5240b8e
# Calculate the area and simplify the final expression
A = sum(det([s_ext[1:2,j] s_ext[1:2,j+1]]) for j in 1:4) / 2 |> simplify

# ╔═╡ 0f8704c0-e866-404b-9cd6-7da760ded34b
(W * L * (-cos(ᾱ - α) * sin(β)/tan(η) + cos(η)) - A) |> simplify

# ╔═╡ baf0c83d-11a7-4bf1-b875-d78dcdabfa04
det([s_ext[1:2,1] s_ext[1:2,1+1]]) |> simplify

# ╔═╡ Cell order:
# ╠═68f966c8-724b-11f0-25aa-75a78b695318
# ╠═91d44374-f8aa-4fa2-9433-ca07bf5377ce
# ╠═29c33ac8-62df-4c19-840d-c33250c46308
# ╠═ec54ec41-6c4f-4b72-abde-cd7952b27eba
# ╠═784a999e-1035-44fc-8b84-95468f95f179
# ╠═dda4e62f-c41c-469b-a034-9abd396c08e5
# ╠═8f6205d6-4193-4ab1-9efd-34d83e042b1c
# ╠═4e300143-f4a2-4388-a7bb-f5b1b5567bf4
# ╠═0ad5c372-7f23-466a-af51-e99c1ab4d0d8
# ╠═89b63345-ffee-45c4-8a7f-f71ca5240b8e
# ╠═0f8704c0-e866-404b-9cd6-7da760ded34b
# ╠═baf0c83d-11a7-4bf1-b875-d78dcdabfa04
