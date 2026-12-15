import PAM
import IMAS
using Test

@testset "PAM" begin
    dd_D3D_json = IMAS.json2imas(joinpath(@__DIR__, "..", "examples", "template_D3D_1layer_2species.json"))
    dd_D3D = IMAS.hdf2imas(joinpath(@__DIR__, "..", "examples", "template_D3D_1layer_2species.h5"))

    @test dd_D3D_json == dd_D3D

    dd_D3D.pellets.time_slice[].pellet[1].velocity_initial = 200.0

    for drift_model in (:Parks, :HPI2, :none)
        println(drift_model)
        @test begin
            PAM.run_PAM(dd_D3D;
                t_start=0.0,
                t_finish=0.0045,
                time_step=0.0001,
                drift_model,
                Bt_dependance=true,
                update_plasma=true)
            true
        end
    end

end

@testset "species detection" begin
    dd_D3D = IMAS.hdf2imas(joinpath(@__DIR__, "..", "examples", "template_D3D_1layer_2species.h5"))
    dd_D3D.pellets.time_slice[].pellet[1].velocity_initial = 200.0

    function ablation_rate(species)
        dd = deepcopy(dd_D3D)
        layer = dd.pellets.time_slice[].pellet[1].layer[1]
        resize!(layer.species, length(species))
        for (s, (label, fraction)) in zip(layer.species, species)
            s.label = label
            s.fraction = fraction
        end
        pellet = PAM.run_PAM(dd; t_start=0.0, t_finish=0.0045, time_step=0.0001, drift_model=:none, Bt_dependance=true, update_plasma=false)
        return pellet.ablation_rate
    end

    # the order of the species in the layer does not matter
    @test ablation_rate([("D", 0.6), ("T", 0.4)]) == ablation_rate([("T", 0.4), ("D", 0.6)])
    rate_DNe = ablation_rate([("D", 0.6), ("Ne20", 0.4)])
    @test maximum(rate_DNe) > 0
    @test ablation_rate([("Ne20", 0.4), ("D", 0.6)]) == rate_DNe

    # nor does the label of the element; "Ne" and "C" carry the natural isotope mix
    @test isapprox(ablation_rate([("D", 0.6), ("Ne", 0.4)]), rate_DNe; rtol=2e-2)
    @test isapprox(ablation_rate([("C", 1.0)]), ablation_rate([("C12", 1.0)]); rtol=1e-3)

    @test_throws ErrorException ablation_rate([("C12", 0.5), ("D", 0.5)])
end

@testset "get_ilayer" begin
    dd = IMAS.hdf2imas(joinpath(@__DIR__, "..", "examples", "template_D3D_1layer_2species.h5"))
    eqt = dd.equilibrium.time_slice[]
    cp1d = dd.core_profiles.profiles_1d[]
    pelt = dd.pellets.time_slice[].pellet[1]
    # two layers, innermost first: a 0.7 mm core under a 0.3 mm shell
    core = deepcopy(pelt.layer[1])
    resize!(pelt.layer, 2)
    pelt.layer[1] = core
    pelt.layer[2] = deepcopy(core)
    pelt.layer[1].thickness = 0.7e-3
    pelt.layer[2].thickness = 0.3e-3
    pelt.shape.size = [1.0e-3]
    surfaces = IMAS.trace_surfaces(eqt, IMAS.first_wall(dd.wall)...)
    pellet = GC.@preserve dd PAM.Pellet(pelt, eqt, cp1d, collect(range(0.0, 0.001; step=0.0001)), surfaces, :none, false, false)

    # the layer that ablates during step 2 is the one holding the surface at the start of the step
    for (radius, layer) in ((1.0e-3, 2), (0.8e-3, 2), (0.7e-3, 1), (0.2e-3, 1))
        pellet.radius[1] = radius
        pellet.radius[2] = 0.0
        @test PAM.get_ilayer(pellet, 2) == layer
    end
end

@testset "deposition conserves the ablated electrons" begin
    dd = IMAS.hdf2imas(joinpath(@__DIR__, "..", "examples", "template_D3D_1layer_2species.h5"))
    dd.pellets.time_slice[].pellet[1].velocity_initial = 200.0
    pellet = PAM.run_PAM(dd; t_start=0.0, t_finish=0.0045, time_step=0.0001, drift_model=:none, Bt_dependance=true, update_plasma=false)
    volume = dd.equilibrium.time_slice[].profiles_1d.volume
    dV = [(volume[min(i + 1, end)] - volume[max(i - 1, 1)]) / 2 for i in eachindex(volume)]
    deposited = sum(pellet.density_source * dV)
    ablated = sum(pellet.ablation_rate[2:end] .* diff(pellet.time))
    @test isapprox(deposited, ablated; rtol=1e-8)
    # the surface quadrature itself, before the renormalisation, integrates the cloud to its ablation rate
    surfaces = IMAS.trace_surfaces(dd.equilibrium.time_slice[], IMAS.first_wall(dd.wall)...)
    for k in findall(i -> 0.3 < pellet.ρ[i] < 0.9 && pellet.ablation_rate[i] > 0, eachindex(pellet.time))
        @test isapprox(sum(PAM.pellet_density(pellet, s, k) * w for (s, w) in zip(surfaces, dV)), pellet.ablation_rate[k]; rtol=0.01)
    end
end

@testset "burnout: the ablated electrons are the pellet's" begin
    dd_D3D = IMAS.hdf2imas(joinpath(@__DIR__, "..", "examples", "template_D3D_1layer_2species.h5"))
    dd_D3D.pellets.time_slice[].pellet[1].velocity_initial = 200.0
    for layers in ([[("D", 0.5), ("T", 0.5)]], [[("D", 0.9), ("Ne20", 0.1)]], [[("D", 0.5), ("T", 0.5)], [("D", 0.6), ("T", 0.4)]])
        dd = deepcopy(dd_D3D)
        pelt = dd.pellets.time_slice[].pellet[1]
        resize!(pelt.layer, length(layers))
        for (layer, species) in zip(pelt.layer, layers)
            layer.thickness = pelt.shape.size[1] / length(layers)
            resize!(layer.species, length(species))
            for (s, (label, fraction)) in zip(layer.species, species)
                s.label = label
                s.fraction = fraction
            end
        end
        pellet = PAM.run_PAM(dd; t_start=0.0, t_finish=0.0045, time_step=0.0001, drift_model=:none, Bt_dependance=true, update_plasma=false)
        @test pellet.radius[end] == 0.0
        @test all(isfinite, pellet.ablation_rate)
        @test isapprox(sum(pellet.ablation_rate[2:end] .* diff(pellet.time)), PAM.ablated_electrons(pellet, 0.0, pellet.radius[1]); rtol=1e-10)
    end
end

@testset "Comparison with OMFIT PAM" begin
    dd_D3D = IMAS.hdf2imas(joinpath(@__DIR__, "..", "examples", "template_D3D_1layer_2species.h5"))
    dd_D3D.pellets.time_slice[].pellet[1].velocity_initial = 200.0;

    inputs=(
        t_start = 0.0,
        t_finish = 0.001,
        time_step = 0.0001, 
        drift_model= :HPI2,
        Bt_dependance=true,
        update_plasma = false,
    )

    pellet_PAM = PAM.run_PAM(dd_D3D; inputs...);

    # Reference from OMFIT PAM
    omfit_radius = 0.01 * [0.1, 0.1, 0.09907301, 0.09514626, 0.08962336, 0.08174432, 0.07028775, 0.05297672, 0.02178495, 0.0, 0.0]
    omfit_R = [2.3, 2.28, 2.26, 2.24, 2.22, 2.2, 2.18, 2.16, 2.14, 2.12, 2.1]
    omfit_ablation_D = [0.0, 0.0, 1.15829553e+23, 1.62737315e+23, 2.03252305e+23, 2.43448343e+23, 2.64645468e+23, 2.35555840e+23,
        9.11641845e+22, 0.0, 0.0]

    # step-mean rate vs the mean of OMFIT's end-of-step rates (inside the plasma, before the burnout step)
    G_omfit = 2 * omfit_ablation_D
    @test isapprox(pellet_PAM.ablation_rate[4:8], (G_omfit[3:7] .+ G_omfit[4:8]) ./ 2, rtol=2e-2)
    @test isapprox(pellet_PAM.radius, omfit_radius, rtol=5e-3)
    @test isapprox(pellet_PAM.r, omfit_R, rtol=5e-3)

    # Regression test (with previous PAM version)
    @test isapprox(maximum(pellet_PAM.density_source), 4.786623714557132e18)
    @test isapprox(sum(pellet_PAM.density_source), 5.8470273240850576e20)

    @test isapprox(pellet_PAM.ablation_rate[4], 2.789531663120474e23)
    @test isapprox(pellet_PAM.ablation_rate[9], 3.538776956281035e23)
    @test isapprox(pellet_PAM.ne[4], 3.437934198621271e19)
    @test isapprox(pellet_PAM.Te[4],  517.7166642235971)
    @test isapprox(pellet_PAM.temp_drop[4],  0.999955269268973)
    @test isapprox(pellet_PAM.radius[4],  0.0009515680832308055)
    @test isapprox(pellet_PAM.x[4], 2.2399999999999998)
end