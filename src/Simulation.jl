module Simulation

using Dates, Random, LinearAlgebra, Statistics
using Helios, Polynomials, DifferentialEquations, ComponentArrays, StaticArrays
using Makie, CairoMakie, LaTeXStrings

const INCHES = 96 # pixels

Base.@kwdef mutable struct Params{T<:Real, P<:Period}
    size::SVector{2, T}
    tradeoff::T
    azimuth::T
    roll::T
    albedo::T
    time_start::DateTime
    time_end::DateTime
    time_delta::P
    location::Location
end

panel_area(p::Params) = prod(p.size)
tspan(p::Params) = (0, Int((p.time_end - p.time_start) / p.time_delta))
always(u, t, integrator) = true

function shadow_area(tilt, solpos::SolarPosition, p::Params)
    return panel_area(p) * (
            cosd(solpos.azimuth - p.azimuth) * sind(tilt) / tand(solpos.apparent_elevation) +
            cosd(tilt)
           )
end

function power(tilt, solpos::SolarPosition, irrad::Irradiance, p::Params)
    return panel_area(p) * total_irradiance(solpos, irrad, tilt, p.roll, p.azimuth; albedo=p.albedo)
end

function objective(tilt, solpos::SolarPosition, irrad::Irradiance, p::Params) 
    return p.tradeoff * shadow_area(tilt, solpos, p)^2 + 
           (p.tradeoff - 1) * power(tilt, solpos, irrad, p)
end

function coeffs(p::Params, irrad::Irradiance, solpos::SolarPosition)
    area = panel_area(p)
    cosΔα = cosd(solpos.azimuth - p.azimuth)
    tanη = tand(solpos.apparent_elevation) 
    return [
        area^2 * p.tradeoff * (cosΔα^2 / tanη^2 - 1),
        2area^2 * p.tradeoff * cosΔα / tanη,
        (p.tradeoff - 1) * area * irrad.dni * cosd(solpos.apparent_elevation) * cosΔα,
        (p.tradeoff - 1) * area * (irrad.dni * sind(solpos.apparent_elevation) + 0.5(
            irrad.dhi - p.albedo * irrad.ghi))
    ]
end

is_valid_root(x) = x isa Real || (x isa Complex && imag(x) == 0)
root_value(x) = x isa Real ? x : real(x)

function stationary_points(p::Params, irrad::Irradiance, solpos::SolarPosition)
    δ = coeffs(p, irrad, solpos)
    poly = Polynomial([δ[3] + δ[2], 4δ[1] - 2δ[4], -(6δ[2] + δ[3]), -4δ[1], δ[2]])
    r = [root_value(x) for x in roots(poly) if is_valid_root(x)]
    return clamp.(2atand.(r), -90.0, 90.0)
end

function update_dynamics!(un, u, p, t)
    dt = p.time_start + t * p.time_delta
    solpos = spa(p.location, dt)
    irrad = clearsky_ineichen(p.location, dt; solpos=solpos) 

    un.tilt = argmin(
        β -> objective(β, solpos, irrad, p), 
        vcat([-90.0, 90.0], stationary_points(p, irrad, solpos))
    )
    un.power = power(un.tilt, solpos, irrad, p)
    un.shadow_area = shadow_area(un.tilt, solpos, p)
end

function plotting()

    function update_plot!(integrator)
        dt = integrator.p.time_start + integrator.t * integrator.p.time_delta
        push!(obs.time[], Time(dt))
        push!(obs.tilt[], integrator.u.tilt)
        push!(obs.power[], integrator.u.power)
        push!(obs.shadow_area[], integrator.u.shadow_area)
        for ob in values(obs)
            notify(ob) 
        end
        yield()
    end

    return fig, update_plot!
end

# -----------------------------------------------------------------------------------------
function main()
   theme = Theme(
        Legend = (
            labelsize = 9, 
            patchsize = (20, 10),
            framevisible=false
        ),
        Axis = (
            xticklabelsize=7,
            yticklabelsize=7,
            xlabelsize=9,
            ylabelsize=9,
            titlefont=:regular,
            titlesize=10,
            subtitlesize=10,
            palette = (color = :tab10,),
            colormap=:tab10,
            colorrange=(1, 10)
        )
    )
    set_theme!(merge(theme_latexfonts(), theme))

    params = Params(
        tradeoff = 0.0,
        size = SVector(6.0, 3.3), # meters
        azimuth = 200.0, # degrees
        roll = 0.0, # degrees
        albedo = 0.1,
        time_start = DateTime(2026, 3, 20, 4),
        time_end = DateTime(2026, 3, 20, 18),
        time_delta = Minute(1),
        location = Location(41.11148, 16.8554; altitude=6.0)
    )
    area_plot_upper_limit = 10panel_area(params)

    # Irradiance and solar position figures
    dts = map(t -> params.time_start + params.time_delta * t, range(tspan(params)...))
    solpos = map(dt -> spa(params.location, dt), dts)
    irrad = map(x -> clearsky_ineichen(params.location, x[1]; solpos=x[2]), zip(dts, solpos))

    fig = Figure(size=(3.5INCHES, 2.25INCHES), figure_padding=10)
    subplots = fig[1, 1] = GridLayout()
    axs = (
        irrad = Makie.Axis(subplots[1, 1], ylabel=L"Irrad. [W/m$^2$]", xticklabelsvisible=false),
        solpos = Makie.Axis(subplots[2, 1], ylabel=L"\mathrm{Angle \ [degrees]}", xlabel="Time"),
    )
    for (k, l) in ((:dni, "n"), (:dhi, "d"), (:ghi, "g"))
        lines!(axs.irrad, Time.(dts), getfield.(irrad, k), label=L"I_{\mathrm{%$l}}")
    end
    lines!(axs.solpos, Time.(dts), getfield.(solpos, :apparent_elevation), label=L"\eta(t)")
    lines!(axs.solpos, Time.(dts), getfield.(solpos, :azimuth), label=L"\alpha(t)")
    axislegend(axs.irrad); axislegend(axs.solpos)
    save("fig/irradiance-solpos.pdf", fig)
    display(fig)

    # Prepare the figure
    fig = Figure(size=(3.5INCHES, 3.5INCHES), figure_padding=10)
    subplots = fig[1, 1] = GridLayout()
    axs = (
        tilt = Makie.Axis(subplots[1, 1], ylabel=L"$\beta$ [degrees]", xticklabelsvisible=false),
        power = Makie.Axis(subplots[2, 1], ylabel=L"\mathrm{Power \ [W]}", xticklabelsvisible=false),
        shadow_area = Makie.Axis(subplots[3, 1], ylabel=L"Area [m$^2$]", xlabel=L"\mathrm{Time}", yscale=log)
    )
    #=ylims!(axs.shadow_area, 0, area_plot_upper_limit)=#
    hlines!(axs.tilt, [-90.0, 90.0], linestyle=:dash, color=:gray)

    # Simulate
    for (l, t) in (("Full power", 0.0), ("Tradeoff", 0.96), ("No shadows", 1.0))
        params.tradeoff = t
        solpos = spa(params.location, params.time_start)
        irrad = clearsky_ineichen(params.location, params.time_start; solpos = solpos)
        u0 = ComponentVector(
            tilt = 0.0,
            power = power(0.0, solpos, irrad, params),
            shadow_area = shadow_area(0.0, solpos, params)
        )
        prob = DiscreteProblem(update_dynamics!, u0, tspan(params), params)
        sol = solve(prob, FunctionMap())

        println("Tradeoff: $t, Avg. power: $(mean(getproperty.(sol.u, :power))), Avg. area: $(mean(abs.(getproperty.(sol.u, :shadow_area))))")

        # Add plots
        lines!(axs.power, Time.(dts), getproperty.(sol.u, :power), label=L"$\gamma =$ %$t (%$l)")
        lines!(axs.shadow_area, Time.(dts), abs.(getproperty.(sol.u, :shadow_area)), label=L"$\gamma =$ %$t (%$l)")
        lines!(axs.tilt, Time.(dts), getproperty.(sol.u, :tilt), label=L"$\gamma =$ %$t (%$l)")
    end
    Legend(subplots[4, 1], axs.tilt; nbanks=2, merge=true, orientation=:horizontal, rowgap=0)
    rowsize!(subplots, 4, Relative(0.05))
    
    save("fig/dynamics.pdf", fig)
    display(fig)
end

end # module Simulation
