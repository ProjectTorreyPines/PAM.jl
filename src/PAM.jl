module PAM

import IMAS
using Plots
import DifferentialEquations

function pellet_position(starting_position::Vector{Float64}, velocity_vector::Vector{Float64}, time::AbstractVector, tinj::Float64)
    x = starting_position[1] .+ velocity_vector[1] .* (time .- tinj)
    y = starting_position[2] .+ velocity_vector[2] .* (time .- tinj)
    z = starting_position[3] .+ velocity_vector[3] .* (time .- tinj)
    return x, y, z
end

function projected_coordinate(x::AbstractVector{Float64}, y::AbstractVector{Float64}, z::AbstractVector{Float64})
    r = sqrt.(x .^ 2.0 .+ y .^ 2.0)
    return r, z
end

"""
Preallocated buffer pool to reduce allocations
"""
mutable struct AllocationPool{T<:Real}
    nsource_buffer::Vector{T}
    nsource_max_len::Int
end

function AllocationPool(::Type{T}, surfaces::Vector{IMAS.FluxSurface}) where {T<:Real}
    max_len = maximum(length(surf.r) for surf in surfaces)
    return AllocationPool{T}(Vector{T}(undef, max_len), max_len)
end

mutable struct Pellet{A,T,N,S,B,X,P,I}
    properties::IMAS.pellets__time_slice___pellet
    Btdep::B
    update_plasma::B
    drift_model::S
    time::A
    t::T
    Bt::A
    velocity_vector::X
    r::A
    R_drift::A
    Z_drift::A
    z::A
    x::A
    y::A
    ρ::A
    ρ_interpolant::I
    Te::A
    ne::A
    radius::A
    ablation_rate::A
    density_source::N
    temp_drop::A
    pool::P
end

function Pellet(
    pelt::IMAS.pellets__time_slice___pellet,
    eqt::IMAS.equilibrium__time_slice,
    cp1d::IMAS.core_profiles__profiles_1d,
    time::Vector{Float64},
    surfaces::Vector{IMAS.FluxSurface},
    drift_model::Symbol,
    Bt_dependance::Bool,
    update_plasma::Bool
)

    # coordinates of the pellet
    # first point
    R1 = pelt.path_geometry.first_point.r
    Z1 = pelt.path_geometry.first_point.z
    ϕ1 = pelt.path_geometry.first_point.phi
    X1 = R1 * cos(ϕ1)
    Y1 = R1 * sin(ϕ1)
    # second point
    R2 = pelt.path_geometry.second_point.r
    Z2 = pelt.path_geometry.second_point.z
    ϕ2 = pelt.path_geometry.second_point.phi
    X2 = R2 * cos(ϕ2)
    Y2 = R2 * sin(ϕ2)

    starting_position = [X1, Y1, Z1]
    dist = sqrt((X2 - X1)^2 + (Y2 - Y1)^2 + (Z2 - Z1)^2)
    velocity_vector = [X2 - X1, Y2 - Y1, Z2 - Z1] .* pelt.velocity_initial ./ (dist)

    # trajectory for all time steps
    x, y, z = pellet_position(starting_position, velocity_vector, time, time[1])
    r, z = PAM.projected_coordinate(x, y, z)

    # rho interpolant
    _, _, RHO_interpolant = IMAS.ρ_interpolant(eqt)

    # check the pellet position
    rho_start = RHO_interpolant.(R1, Z1)

    if (rho_start < 1)
        error("Pellet starting inside plasma at rho = $rho_start")
    end

    #Bt = abs(eqt.eqt.global_quantities.magnetic_axis.r .b_field_tor) .* eqt.global_quantities.magnetic_axis.r ./r
    Bt = abs(eqt.global_quantities.vacuum_toroidal_field.b0) .* eqt.global_quantities.vacuum_toroidal_field.r0 ./ r

    # get plasma profiles in rho coordinates and set to zero outside of the plasma
    ρ = RHO_interpolant.(r, z)
    ne = IMAS.interp1d(cp1d.grid.rho_tor_norm, cp1d.electrons.density).(ρ)
    ne[ρ.>1.0] .= 0.0
    Te = IMAS.interp1d(cp1d.grid.rho_tor_norm, cp1d.electrons.temperature).(ρ)
    Te[ρ.>1.0] .= 0.0

    radii = cumsum([layer.thickness for layer in pelt.layer])
    @assert pelt.shape.size[1] == radii[end] "The layer's thickness don't add up to the total radius"
    radius = fill(0.0, size(time))
    radius[1] = radii[end] # Set initial radius at t=0
    ablation_rate = fill(0.0, size(time))
    temp_drop = fill(0.0, size(time))
    R_drift = fill(0.0, size(time))
    Z_drift = fill(0.0, size(time))
    density_source = fill(0.0, (length(time), length(surfaces)))

    # Initialize allocation pool
    pool = AllocationPool(Float64, surfaces)

    return Pellet(
        pelt,
        Bt_dependance,
        update_plasma,
        drift_model,
        time,
        time[1],
        Bt,
        velocity_vector,
        r,
        R_drift,
        Z_drift,
        z,
        x,
        y,
        ρ,
        RHO_interpolant,
        Te,
        ne,
        radius,
        ablation_rate,
        density_source,
        temp_drop,
        pool
    )
end

"""
    get_ilayer(pelt::Pellet, k::Int)

Return the index of the layer that is ablating during time step `k`: the layer holding the pellet
surface at the start of the step. Layers are listed from the innermost outwards.
"""
function get_ilayer(pelt::Pellet, k::Int)
    # `pelt.radius[k]` is the radius this step computes, so the surface is at `pelt.radius[k-1]`
    radius = pelt.radius[k-1]
    outer_radii = cumsum([layer.thickness for layer in pelt.properties.layer])
    return findfirst(r_outer -> radius <= r_outer, outer_radii)
end

# electrons in the shell r_new < r < r_old, summed over the layers it crosses
function ablated_electrons(pelt::Pellet, r_new, r_old)
    N = 0.0
    r_in = 0.0
    for layer in pelt.properties.layer
        r_out = r_in + layer.thickness
        if r_old <= r_in || r_new >= r_out  # layer not reached
            r_in = r_out
            continue
        end
        volume_cm3 = 4π / 3 * (clamp(r_old, r_in, r_out)^3 - clamp(r_new, r_in, r_out)^3) * 1e6
        f = [species.fraction for species in layer.species]
        ions = [IMAS.ion_properties(Symbol(species.label)) for species in layer.species]
        A = [ion.a for ion in ions]
        Z = [ion.z_n for ion in ions]
        ρ_layer = sum(f .* A) / sum(f .* A ./ solid_density.(A, Z))  # mixture density [g cm^-3]
        N += volume_cm3 * ρ_layer * 6.022e23 * sum(f .* Z) / sum(f .* A)
        r_in = r_out
    end
    return N
end

# solid density [g cm^-3] of a pellet species, by element as in dr_dt!
function solid_density(a, z)
    if z == 1 && round(a) == 2
        return pellet_mass_density("D")
    elseif z == 1 && round(a) == 3
        return pellet_mass_density("T")
    elseif z == 10
        return pellet_mass_density("Ne")
    elseif z == 6
        return pellet_mass_density("C")
    end
    error("No solid density for pellet species Z = $z, A = $a")
end

# the number of g/m^-3 # the data of mass density and atomic weight is sourced from PAM model within OMFIT
function pellet_mass_density(species::String)
    material_density = Dict("DT" => 0.257, "D" => 0.2, "T" => 0.318, "C" => 3.3, "Ne" => 1.44)
    return material_density[species]
end

function drift!(::Val{:none}, pelt::Pellet, eqt::IMAS.equilibrium__time_slice, cp1d::IMAS.core_profiles__profiles_1d, k::Int)
    pelt.R_drift[k] = 0.0
    return
end

function drift!(::Val{:HPI2}, pelt::Pellet, eqt::IMAS.equilibrium__time_slice, cp1d::IMAS.core_profiles__profiles_1d, k::Int)
    c1 = 0.116
    c2 = 0.120
    c3 = 0.368
    c4 = 0.041
    c5 = 0.015
    c6 = 1.665
    c7 = 0.439
    c8 = 0.217
    c9 = -0.038
    c10 = 0.493
    c11 = 0.193
    c12 = -0.346
    c13 = -0.204

    vp = sqrt(pelt.velocity_vector[1]^2 + pelt.velocity_vector[2]^2 + pelt.velocity_vector[3]^2)

    rp = pelt.radius[1] * 1e3  # from m to mm
    ne0 = cp1d.electrons.density[1] * 1e-19 #to 1e19 m^-3
    te0 = cp1d.electrons.temperature[1] * 1e-3
    R0 = eqt.global_quantities.vacuum_toroidal_field.r0
    B0 = eqt.global_quantities.vacuum_toroidal_field.b0
    a0 = eqt.boundary.minor_radius
    kappa = eqt.boundary.elongation
    # injection angle from the horizontal outward direction
    vR = (pelt.velocity_vector[1] * pelt.x[1] + pelt.velocity_vector[2] * pelt.y[1]) / pelt.r[1]
    alpha = atan(pelt.velocity_vector[3], vR)
    lam = minimum(pelt.ρ)
    
    dr_drift = c1 * (vp / 100)^c2 * rp^c3  * ne0^c4 * te0^c5 * (abs(abs(alpha) - c6) + c8)^c7  * (1 - lam)^c9 * a0^c10 * R0^c11 * abs(B0)^c12 * kappa^c13
    # HPI2 is a minor-radius shift: displace the cloud along the flux-surface normal
    pelt.R_drift[k], pelt.Z_drift[k] = flux_normal_shift(eqt, pelt.ρ_interpolant, pelt.r[k], pelt.z[k], dr_drift)

    return
end

# displacement along the flux-surface normal over which the minor radius changes by shift (as OMFIT get_flux_shift)
function flux_normal_shift(eqt::IMAS.equilibrium__time_slice, rho, R, Z, shift)
    p1 = eqt.profiles_1d
    r_of_rho = IMAS.interp1d(p1.rho_tor_norm, (p1.r_outboard .- p1.r_inboard) ./ 2)

    # unit normal, pointing the way a +R drift moves material: outward on the LFS, inward on the HFS
    h = 1e-4
    dR = (rho(R + h, Z) - rho(R - h, Z)) / 2h
    dZ = (rho(R, Z + h) - rho(R, Z - h)) / 2h
    sgn = dR < 0 ? -1.0 : 1.0
    eR, eZ = sgn .* (dR, dZ) ./ hypot(dR, dZ)

    # path length s at which the minor radius has changed by shift
    r0 = r_of_rho(rho(R, Z))
    s = range(0.0, 4 * shift; length=401)
    dr = [sgn * (r_of_rho(rho(R + si * eR, Z + si * eZ)) - r0) for si in s]
    i = findfirst(>=(shift), dr)
    if isnothing(i)  # not reached: go as far as the minor radius grows
        si = s[argmax(dr)]
    else
        frac = (shift - dr[i-1]) / (dr[i] - dr[i-1])
        si = s[i-1] + frac * (s[i] - s[i-1])
    end
    return si * eR, si * eZ
end

function drift!(::Val{:Parks}, pelt::Pellet, eqt::IMAS.equilibrium__time_slice, cp1d::IMAS.core_profiles__profiles_1d, k::Int)
    Raxis = eqt.global_quantities.magnetic_axis.r
    Zaxis = eqt.global_quantities.magnetic_axis.z
    RHO_interpolant = pelt.ρ_interpolant

    # ---- constants ----------------
    m_p = 1.67262192369e-27
    e = 1.602176634e-19
    mu_0 = 1.25663706212e-6

    mi = m_p * 2
    T0 = 2.0    # eV, temperature at the pellet surface (channel entrance)
    M0 = 1  # Mach number at the channel entrance, from 2007 Roman's paper, in 2000 paper M0=0.8
    c_perp = 0.02 # pellet cloud width factor taken as a constant from OMFIT
    #---------------------------------------------------------
    Ca_inf = pelt.Bt[k] / sqrt(mu_0 * pelt.ne[k] * mi)
    C_s = sqrt(e * T0 / mi)

    if pelt.Btdep
        attenuation_factor = pelt.Bt[k]^0.7
    else
        attenuation_factor = 2.0^0.7
    end

    rperp_calc = c_perp * sqrt(pelt.ablation_rate[k] / (pelt.ne[k] * pelt.Te[k]^1.5 * attenuation_factor))

    rperp = max(pelt.radius[1], rperp_calc)

    Lc0 = sqrt(Raxis * rperp)

    pfact_exp = 1.69423774
    Sigma0_exp = 0.85

    loglam = 23.5 - log((pelt.ne[k] * 1e-6)^0.5 / pelt.Te[k]^(5 / 6))
    tau_inf = 2.248882e16 * pelt.Te[k]^2 / loglam
    a1 = 0.01 * M0

    n0_0 = pelt.ablation_rate[k] / (2 * π * rperp^2 * C_s) / (a1 * (T0 / pelt.ne[k] / pelt.Te[k])^(pfact_exp) * (Lc0 / tau_inf)^(Sigma0_exp))

    n0 = n0_0^(1 / (1 + pfact_exp + Sigma0_exp))

    Sigma0 = n0 * Lc0 / tau_inf
    pe = pelt.Te[k] * pelt.ne[k] * e

    pe_rho = IMAS.interp1d(cp1d.grid.rho_tor_norm, e .* cp1d.electrons.density .* cp1d.electrons.temperature)

    function vRdot!(du, u, p, t)

        pfact_exp = 1.69423774
        Sigma0_exp = 0.85

        R0 = u[1]

        vR0 = u[2]

        Z0 = pelt.z[k]

        tbar = t / Lc0 * C_s

        rho_cloud = RHO_interpolant.(R0, Z0)[1]

        if rho_cloud > 2.0
            du[1] = 0.0
            du[2] = 0.0
            return
        end

        peinf = pe_rho(rho_cloud)
        peinf = min(e * n0 * T0, max(pe, peinf))

        Pfact = e * n0 * T0 / peinf

        a1 = 0.52296257 / Lc0 / (Sigma0^Sigma0_exp * Pfact^pfact_exp)
        a2 = 17.19090852
        Lc = 1.0 + (Sigma0^Sigma0_exp * Pfact^pfact_exp) * tbar

        PSI = a1 * (exp(-a2 * (Lc - Lc0) / Lc0 / Pfact^(2 * pfact_exp) / Sigma0^(2 * Sigma0_exp)) - 1 / Pfact) * Lc / Lc0 + (1 - a1) * (1 - 1 / Pfact)
        PSI = max(0.0, PSI)

        if PSI <= 0.0
            du[1] = 0.0
            du[2] = 0.0
        else
            du[1] = vR0
            du[2] = -2 * pelt.Bt[k]^2 / Ca_inf / mu_0 * vR0 / (mi * n0 * Lc0) + 2 / R0 * PSI * (C_s^2 / Lc0)
        end
    end

    t_eval = pelt.time[k:end] .- pelt.time[k]

    t_span = [0, (t_eval[end] - t_eval[1])]

    u0 = [pelt.r[k], pelt.velocity_vector[1]]

    prob = DifferentialEquations.ODEProblem(vRdot!, u0, t_span)


    #----------------------- Comment ---------------------------------
    #  RadauIIA5(; autodiff=false) is the most accurate method for this problem and provide nice solution, but fails during the regression
    #  test as can't work without autodiff option
    #  Tsit5() or Vern7() are able to solve the system, but the solution is oscillating, but use it as it should work for the regression test 
    sol = DifferentialEquations.solve(prob, DifferentialEquations.RadauIIA5(; autodiff=false); verbose=false)
    #sol = DifferentialEquations.solve(prob, DifferentialEquations.Tsit5(); verbose=false)
    #------------------------------------------------------------------------------------------------------------
    #sol = DifferentialEquations.solve(prob, DifferentialEquations.Vern7(); verbose=false)

    dr_drift = sol[1, end] - pelt.r[k]

    pelt.R_drift[k] = dr_drift

    return
end

function dr_dt!(pelt::Pellet, k::Int)
    ilayer = get_ilayer(pelt, k)
    layer = pelt.properties.layer[ilayer]

    # plasma along this time step
    step = k-1:k
    Te_func = IMAS.interp1d(pelt.time[step], pelt.Te[step])
    ne_func = IMAS.interp1d(pelt.time[step], pelt.ne[step])
    Bt_function = IMAS.interp1d(pelt.time[step], pelt.Bt[step])

    A = Float64[]
    Z = Float64[]
    fractions = Float64[]
    species_list = String[]

    for species in layer.species
        tmp = IMAS.ion_properties(Symbol(species.label))
        push!(A, tmp.a)
        push!(Z, tmp.z_n)
        push!(fractions, species.fraction)
        push!(species_list, species.label)

    end

    A_mean = sum(fractions .* A)
    @assert sum(fractions) == 1.0 "Species fractions don't sum up to 1.0"
    if pelt.Btdep
        Bt_exp = -0.35  #scaling of the magnetic field 
    else
        Bt_exp = 0
    end

    # species are identified by element, whatever their label ("Ne" or "Ne20", "C" or "C12") or
    # their order in the layer; the hydrogen isotopes are told apart by mass number
    iD = findfirst(i -> Z[i] == 1 && round(A[i]) == 2, eachindex(Z))
    iT = findfirst(i -> Z[i] == 1 && round(A[i]) == 3, eachindex(Z))
    iNe = findfirst(==(10), Z)
    iC = findfirst(==(6), Z)
    elements(indices...) = length(Z) == length(indices) && all(!isnothing, indices)

    # ablation model for the DT pellet
    if elements(iD, iT)
        AD = A[iD]
        AT = A[iT]
        FD = fractions[iD]
        FT = fractions[iT]
        ZD = Z[iD]
        ZT = Z[iT]
        # according equation #1 in J.McClenaghan at al Nucl.Fusion 63 (2023) 036015 (two coefficients are missing) and normalization to FUSE units

        ρ_zero = (1 - FD + FD * AD / AT) * ((1 - FD) / pellet_mass_density("T") + (FD * AD / AT) / pellet_mass_density("D"))^(-1) #[g cm^-3]
        Wratio = (1 - FD) * AT / AD + FD

        function dr_dt_DT(du, u, p, t)
            c0 = 8.358 * Wratio^0.6667 * (abs(Bt_function(t)) / 2.0)^Bt_exp
            if u[1] <= 0
                du[1] = 0.0
            else
                du[1] = (-c0 / ρ_zero * (Te_func(t) * 1e-3)^(1.6667) * (ne_func(t) * 1e-20)^(0.3333) / (u[1] * 1e2)^0.6667) * 1e-2
            end
        end

        t_span = [pelt.time[k-1], pelt.time[k]]

        u0 = [pelt.radius[k-1]]

        prob = DifferentialEquations.ODEProblem(dr_dt_DT, u0, t_span)

        sol = DifferentialEquations.solve(prob, DifferentialEquations.Tsit5(); verbose=false)

        pelt.radius[k] = sol[1, end]

    elseif elements(iNe, iD)
        ANe = A[iNe]
        AD = A[iD]
        FNe = fractions[iNe]
        FD = fractions[iD]
        ZNe = Z[iNe]
        ZD = Z[iD]

        Wratio = (1 - FD) * ANe / AD + FD

        ρ_zero = (1 - FD + FD * AD / ANe) * ((1 - FD) / pellet_mass_density("Ne") + (FD * AD / ANe) / pellet_mass_density("D"))^(-1) #[g cm^-3]

        X = FD / (2 - FD)
        AoX = 27.0 + tan(1.48 * X)

        function dr_dt_DNe(du, u, p, t)
            if u[1] <= 0
                du[1] = 0.0
            else
                c0 = AoX / (4 * π) * (abs(Bt_function(t)) / 2.0)^Bt_exp

                du[1] = (-c0 / ρ_zero * (Te_func(t) * 1e-3)^(1.6667) * (ne_func(t) * 1e-20)^(0.3333) / (u[1] * 1e2)^0.6667) * 1e-2
            end
        end

        t_span = [pelt.time[k-1], pelt.time[k]]

        u0 = [pelt.radius[k-1]]

        prob = DifferentialEquations.ODEProblem(dr_dt_DNe, u0, t_span)

        sol = DifferentialEquations.solve(prob, DifferentialEquations.Tsit5(); verbose=false)

        pelt.radius[k] = sol[1, end]

    elseif elements(iC)

        C0 = 8.146777e-9
        AC = A[iC]
        ZC = Z[iC]
        gamma = 5.0 / 3.0

        ZstarPlus1C = 2.86
        Albedo = 23.920538030089528 * log(1 + 0.20137080524063228 * ZstarPlus1C)
        flelectro = exp(-1.936)
        fL = (1.0 - Albedo / 100) * flelectro

        IstC = 60

        xiexp = 0.601
        lamdaa = 0.0933979540623963
        lamdab = -0.7127242270013098
        lamdac = -0.2437544205933372
        lamdad = -0.8534855445478313

        function dr_dt_C(du, u, p, t)
            if u[1] <= 0
                du[1] = 0.0
            else
                if Te_func(t) > 30
                    Ttmp = Te_func(t)
                else
                    Ttmp = 30
                end

                loglamCSlow = log(2.0 * Ttmp / IstC * sqrt(2.718 * 2.0))

                BLamdaq = 1 / (ZC * loglamCSlow) * (4 / (2.5 + 2.2 * sqrt(ZstarPlus1C)))

                av = 10.420403555938629 * (Ttmp / 2000.0)^lamdaa
                bv = 0.6879779829877795 * (Ttmp / 2000.0)^lamdab
                cv = 1.5870910225610804 * (Ttmp / 2000.0)^lamdac
                dv = 2.9695640286641840 * (Ttmp / 2000.0)^lamdad
                fugCG = 0.777686
                Gpr =
                    C0 * AC^(2.0 / 3.0) * (gamma - 1)^(1.0 / 3.0) * (fL * ne_func(t) * 1e-6)^(1.0 / 3.0) * (u[1] * 1e2)^(4.0 / 3.0) * (Te_func(t))^(11.0 / 6.0) *
                    BLamdaq^(2.0 / 3.0)

                CG =
                    fugCG * av * log(1 + bv * (ne_func(t) * 1e-20)^(2.0 / 3.0) * (u[1] * 1e2)^(2.0 / 3.0)) /
                    log(cv + dv * (ne_func(t) * 1e-20)^(2.0 / 3.0) * (u[1] * 1e2)^(2.0 / 3.0))

                G = xiexp * CG * Gpr * (abs(Bt_function(t)) / 2.0)^Bt_exp

                du[1] = (-G / (4.0 * π * pellet_mass_density("C") * (u[1] * 1e2)^2)) * 1e-2
            end
        end

        t_span = [pelt.time[k-1], pelt.time[k]]

        u0 = [pelt.radius[k-1]]

        prob = DifferentialEquations.ODEProblem(dr_dt_C, u0, t_span)

        sol = DifferentialEquations.solve(prob, DifferentialEquations.Tsit5(); verbose=false)

        pelt.radius[k] = sol[1, end]

    else
        error("No ablation model is implemented for the species $species_list: supported are D-T, D-Ne and C")
    end

    pelt.radius[k] = clamp(pelt.radius[k], 0.0, pelt.radius[k-1])
    # electrons lost during the step
    pelt.ablation_rate[k] = ablated_electrons(pelt, pelt.radius[k], pelt.radius[k-1]) / (pelt.time[k] - pelt.time[k-1])

    return
end

function pellet_density(pelt::Pellet, surface::IMAS.FluxSurface, k::Int)
    # cloud width set by the initial radius, as in OMFIT, not current radius
    cloudFactor = 8 # similar result for 5 (sharper peak) vs. 8

    # cloud widths along (rcloud_n) and across (rcloud_t) the drift
    rcloud_t = pelt.radius[1] * cloudFactor
    dR, dZ = pelt.R_drift[k], pelt.Z_drift[k]
    if pelt.drift_model == :HPI2  # full shift along the flux-surface normal
        shift = hypot(dR, dZ)
        eR, eZ = dR / shift, dZ / shift
        rcloud_n = rcloud_t + 0.5 * shift
        Rc, Zc = pelt.r[k] + dR, pelt.z[k] + dZ
    else  # half the major-radius shift
        eR, eZ = 1.0, 0.0
        rcloud_n = rcloud_t + 0.25 * abs(dR)
        Rc, Zc = pelt.r[k] + 0.5 * dR, pelt.z[k]
    end

    # need to normilize on the surface area under the gaussian shape
    norm = (2π)^2 * rcloud_n * Rc * rcloud_t

    # flux-surface average, segments sampled at <= sigma/4 soall particles are captured
    avg = 0.0
    for i in 1:length(surface.r)-1
        dl = surface.ll[i+1] - surface.ll[i]
        # skip segments more than 6 sigma from the cloud (< 2e-8 of the peak)
        normal = (surface.r[i] - Rc) * eR + (surface.z[i] - Zc) * eZ
        tangent = (surface.z[i] - Zc) * eR - (surface.r[i] - Rc) * eZ
        (abs(normal) > 6 * rcloud_n + dl || abs(tangent) > 6 * rcloud_t + dl) && continue
        n = max(1, ceil(Int, 4 * dl / rcloud_t))
        for j in 1:n
            t = (j - 0.5) / n
            R = surface.r[i] + t * (surface.r[i+1] - surface.r[i])
            Z = surface.z[i] + t * (surface.z[i+1] - surface.z[i])
            w = (1 - t) * surface.fluxexpansion[i] + t * surface.fluxexpansion[i+1]
            normal = (R - Rc) * eR + (Z - Zc) * eZ
            tangent = (Z - Zc) * eR - (R - Rc) * eZ
            avg += dl / n * w * exp(-0.5 * (normal^2 / rcloud_n^2 + tangent^2 / rcloud_t^2))
        end
    end

    return pelt.ablation_rate[k] * avg / (norm * surface.int_fluxexpansion_dl)
end

function ablate!(eqt::IMAS.equilibrium__time_slice, cp1d::IMAS.core_profiles__profiles_1d, pelt::Pellet, surfaces::Vector{IMAS.FluxSurface})
    pellet_source = zeros(length(pelt.time), length(surfaces))

    volume = eqt.profiles_1d.volume
    dV_edge = (volume[end] - volume[end-1]) / 2

    for k in 2:length(pelt.time)
        dt = pelt.time[k] - pelt.time[k-1]

        if pelt.ρ[k] > 1.0 && pelt.radius[k-1] > 0
            pelt.radius[k] = pelt.radius[k-1]
        else
            dr_dt!(pelt, k)

            drift!(Val(pelt.drift_model), pelt, eqt, cp1d, k)

            for (ks, surface) in enumerate(surfaces)
                pellet_source[k, ks] += pellet_density(pelt, surface, k) * dt
            end

            # normalize except when an outward drift loses material past the LCFS
            total = IMAS.trapz(volume, @view pellet_source[k, :])
            outward = pelt.ρ_interpolant(pelt.r[k] + pelt.R_drift[k], pelt.z[k] + pelt.Z_drift[k]) > pelt.ρ[k]
            if total > 0 && (!outward || pellet_source[k, end] * dV_edge < 1e-6 * total)
                pellet_source[k, :] .*= pelt.ablation_rate[k] * dt / total
            end

            #------calculate energy sink and update plasma -----------
            # pressure remains the same, causing a drop in T
            ne0 = pelt.ne[k]

            ne_new = pelt.ne[k] + sum(pellet_source[k, :]) * (pelt.time[k] - pelt.time[k-1])

            pelt.temp_drop[k] = ne0 / ne_new

            if pelt.update_plasma
                pelt.ne[k] = ne_new
                pelt.Te[k] *= pelt.temp_drop[k]
                if pelt.Te[k] < 1
                    pelt.Te[k] = 1
                end
            end

            if pelt.radius[k] <= 0.0
                @info "Pellet fully ablated at t = $(pelt.time[k]) s"
                break
            end
        end
    end
    pelt.density_source = pellet_source

    return
end

@recipe function plot_pellet_deposition(pelt::Pellet; plot_cloud=true)
    # deposition = abs.(IMAS.gradient(pelt.radius))

    deposition = sum(pelt.density_source; dims=2)

    @series begin
        label := "normilized desity source Pellet $(IMAS.index(pelt.properties))"
        linewidth := deposition ./ maximum(deposition) .* 5 .+ 0.01
        linealpha := 0.5
        pelt.r, pelt.z
    end
    if plot_cloud
        @series begin
            label := "pellet cloud trajectory Pellet $(IMAS.index(pelt.properties))"
            linewidth := 2
            arrow := true
            pelt.r + pelt.R_drift, pelt.z + pelt.Z_drift
        end
    end

    @series begin
        primary := false
        seriestype := :scatter
        markersize := pelt.radius[1] * 1000
        [pelt.r[1]], [pelt.z[1]]
    end
end

"""
    run_PAM(dd::IMAS.dd; t_start::Float64, t_finish::Float64, time_step::Float64, drift_model::Symbol, Bt_dependance::Bool, update_plasma::Bool)

Run Pellet Ablation Model and write data to 
"""
function run_PAM(dd::IMAS.dd; t_start::Float64, t_finish::Float64, time_step::Float64, drift_model::Symbol, Bt_dependance::Bool, update_plasma::Bool)
    eqt = dd.equilibrium.time_slice[]
    cp1d = dd.core_profiles.profiles_1d[]

    # generate time array for the simulations
    time = collect(range(t_start, t_finish; step=time_step))

    # define flux surfaces, will be needed for the pellet source calculations
    surfaces = IMAS.trace_surfaces(eqt, IMAS.first_wall(dd.wall)...)

    # initialize the pellet structure 
    pellet = Pellet(dd.pellets.time_slice[].pellet[1], eqt, cp1d, time, surfaces, drift_model, Bt_dependance, update_plasma)

    ablate!(eqt, cp1d, pellet, surfaces)

    return pellet
end

export run_PAM

const document = Dict()
document[Symbol(@__MODULE__)] = [name for name in Base.names(@__MODULE__; all=false, imported=false) if name != Symbol(@__MODULE__)]

end
