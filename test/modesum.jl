function test_modeterms(scenario)
    @unpack tx, rx, bfield, species, ground = scenario
    waveguide = HomogeneousWaveguide(bfield, species, ground)

    ea = TEST_MODES[scenario][1]
    modeequation = PhysicalModeEquation(ea, tx.frequency, waveguide)

    groundsampler = GroundSampler(rx.distance, rx.fieldcomponent)
    sampler = Sampler(rx.distance, rx.fieldcomponent, 0.0)

    tx1, rx1 = LMP.modeterms(modeequation, tx, sampler)
    tx2, rx2 = LMP.modeterms(modeequation, tx, groundsampler)  # specialized

    @test tx1 ≈ tx2
    @test rx1 ≈ rx2

    @test length(tx1) == 1
    @test length(rx1) == LMP.NUMFIELDCOMPONENTS

    # frequency mismatch with modeequation
    txwrong = Transmitter(15e3)
    @test_throws ArgumentError LMP.modeterms(modeequation, txwrong, sampler)
end

function test_fieldsum(scenario)
    @unpack tx, rx, bfield, species, ground = scenario
    waveguide = HomogeneousWaveguide(bfield, species, ground)

    modes = TEST_MODES[scenario]

    X = LMP.distance(rx, tx)

    E1 = LMP.fieldsum(modes, waveguide, tx, rx)

    singlerx = GroundSampler(1000e3, rx.fieldcomponent)
    E2 = LMP.fieldsum(modes, waveguide, tx, singlerx)  # specialized

    distidx = findfirst(x->x==1000e3, X)
    @test E2 == E1[:,distidx]

    singlerx3 = GroundSampler(1000e3, Fields.E)
    E3 = LMP.fieldsum(modes, waveguide, tx, singlerx3)
    @test E3 == E2
end


# A TE and a TM mode of the day guide at 30 kHz with B along -y and with B of 1e-16 T, from
# `findmodes`
const DECOUPLED_TEST_MODES = (
    (BField(50e-6, cos(-π/2), -1.0, -0.0), deg2rad(84.26223 - 0.51925im), deg2rad(84.580492 - 0.717163im)),
    (BField(1e-16, deg2rad(60), deg2rad(20)), 1.4051353133622508 - 0.011782385169018816im,
     1.4370460502708544 - 0.016083061321949338im))

# Mode terms `txterm .* rxterm` of eigenangle `θ` for emitter `tx` and sampler `rx`
modeproducts(θ, frequency, waveguide, tx, rx) =
    (*).(LMP.modeterms(PhysicalModeEquation(EigenAngle(θ), frequency, waveguide), tx, rx)...)

function test_modeterms_decoupled()
    # Day guides at 30 kHz whose TE and TM waves decouple: B along -y, as `BField(50e-6, 0, -π/2)`
    # gives it, and a negligible B (1e-16 T, which `BField(0, …)` substitutes). By the symmetry of
    # the guide about the plane of propagation, a vertical or end-on dipole excites no TE waves
    # (Ey, Hz, Hx) and a broadside dipole no TM waves (Ez, Ex, Hy), in TE and in TM modes alike.
    # The eigenangles are a TE and a TM mode of each guide from `findmodes`.
    frequency = Frequency(30e3)
    species = Species(QE, ME, z->waitprofile(z, 75, 0.32; cutoff_low=40e3), electroncollisionfrequency)
    ground = Ground(15, 0.001)
    vertical = Transmitter(30e3)
    endon = Transmitter(HorizontalDipole(0.0), 30e3, 1000)
    broadside = Transmitter(HorizontalDipole(π/2), 30e3, 1000)
    groundsampler = GroundSampler(1000e3, Fields.EH)
    sampler = Sampler(1000e3, Fields.EH, 0.0)
    TE, TM = SVector(2, 4, 6), SVector(1, 3, 5)

    for (bfield, θTE, θTM) in DECOUPLED_TEST_MODES
        waveguide = HomogeneousWaveguide(bfield, species, ground)
        products(θ, tx, rx) = modeproducts(θ, frequency, waveguide, tx, rx)

        vTM = products(θTM, vertical, groundsampler)
        eTM = products(θTM, endon, sampler)
        bTE = products(θTE, broadside, sampler)
        for θ in (θTE, θTM)
            v = products(θ, vertical, groundsampler)
            @test all(isfinite, v)
            @test v ≈ products(θ, vertical, sampler)  # the specialized and general forms
            @test maximum(abs, v[TE]) < 1e-10*maximum(abs, vTM[TM])

            e = products(θ, endon, sampler)
            @test all(isfinite, e)
            @test maximum(abs, e[TE]) < 1e-10*maximum(abs, eTM[TM])

            b = products(θ, broadside, sampler)
            @test all(isfinite, b)
            @test maximum(abs, b[TM]) < 1e-10*maximum(abs, bTE[TE])
        end

        # A TE mode has no TM waves either
        @test maximum(abs, products(θTE, vertical, groundsampler)[TM]) < 1e-10*maximum(abs, vTM[TM])
    end
end

function test_modeterms_nearlydecoupled()
    # Just outside the tolerance of `isisotropic`, at 0.5° from -y, the coupling of the TE and TM
    # waves is small. The terms of a principally TE mode must not change by much more than the
    # error of its eigenangle when the eigenangle changes by such an error.
    frequency = Frequency(30e3)
    species = Species(QE, ME, z->waitprofile(z, 75, 0.32; cutoff_low=40e3), electroncollisionfrequency)
    ground = Ground(15, 0.001)
    bfield = BField(50e-6, deg2rad(0.5), deg2rad(-90.5))
    waveguide = HomogeneousWaveguide(bfield, species, ground)
    @test !LMP.isisotropic(bfield)

    # Refine a TE mode from `findmodes` with Newton's method
    params = LMPParams(integrationparams=IntegrationParams(tolerance=1e-10))
    me = PhysicalModeEquation(frequency, waveguide)
    θ = deg2rad(84.26194 - 0.51935im)
    for _ = 1:5
        dF, R, Rg = LMP.solvedmodalequation(θ, me; params=params)
        θ -= LMP.solvemodalequation(θ, me; params=params)/dF
    end
    dF, R, Rg = LMP.solvedmodalequation(θ, me; params=params)
    @test !(abs2(1 - R[1,1]*Rg[1,1]) < abs2(1 - R[2,2]*Rg[2,2]))  # a principally TE mode

    vertical = Transmitter(30e3)
    rx = GroundSampler(1000e3, Fields.EH)
    p0 = modeproducts(θ, frequency, waveguide, vertical, rx)
    for δ in (1e-6, -1e-6)
        p1 = modeproducts(θ + δ, frequency, waveguide, vertical, rx)
        for i in eachindex(p0)
            @test abs(p1[i] - p0[i]) < 3e-4*abs(p0[i])
        end
    end
end

@testset "modesum.jl" begin
    @info "Testing modesum"

    for scn in (verticalB_scenario, resonant_scenario, nonresonant_scenario,
        multiplespecies_scenario)
        
        test_modeterms(scn)
        test_fieldsum(scn)
    end

    test_modeterms_decoupled()
    test_modeterms_nearlydecoupled()
end
