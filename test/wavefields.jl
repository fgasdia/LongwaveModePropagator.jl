function randomwavefields()
    modes = EigenAngle.(rand(TEST_RNG, ComplexF64, 10))
    heights = LMPParams().wavefieldheights

    v = rand(SVector{6,ComplexF64}, length(heights), length(modes))
    wavefields = LMP.Wavefields(v, heights, modes)

    return modes, wavefields
end

function test_Wavefields()
    _, wavefields = randomwavefields()
    @unpack wavefieldheights = LMPParams()

    @test LMP.numheights(wavefields) == length(wavefieldheights)
    @test LMP.nummodes(wavefields) == 10

    @test size(wavefields) == (length(wavefieldheights), 10)
    @test view(wavefields, 1:5) == view(wavefields.v, 1:5)

    newwavefields = similar(wavefields)
    @test size(newwavefields) == size(wavefields)
    @test LMP.heights(newwavefields) == LMP.heights(wavefields)
    @test LMP.eigenangles(newwavefields) == LMP.eigenangles(wavefields)

    newwavefields[1] = wavefields[1]*2
    @test newwavefields[1] == wavefields[1]*2

    # copy and ==
    cpwavefields = copy(wavefields)
    @test cpwavefields.heights == wavefields.heights
    @test cpwavefields.eas == wavefields.eas
    @test cpwavefields.v == wavefields.v
    @test cpwavefields == wavefields

    # isvalid
    heights = LMP.heights(wavefields)
    eas = LMP.eigenangles(wavefields)

    @test isvalid(wavefields)
    longerv = vcat(wavefields.v, rand(TEST_RNG, SVector{6,ComplexF64}, 1, length(eas)))
    badwavefields = LMP.Wavefields(longerv, heights, eas)
    @test !isvalid(badwavefields)

    widerv = hcat(wavefields.v, rand(TEST_RNG, SVector{6,ComplexF64}, length(heights)))
    badwavefields = LMP.Wavefields(widerv, heights, eas)
    @test !isvalid(badwavefields)
end

function test_WavefieldIntegrationParams(scenario)
    @unpack ea, tx, bfield, species = scenario

    params = LMPParams()
    topheight = params.topheight

    w1 = LMP.WavefieldIntegrationParams(topheight, LMP.BOTTOMHEIGHT, 0.0+0.0im, 1.0, 1.0, ea,
        tx.frequency, bfield, species, params)
    w2 = LMP.WavefieldIntegrationParams(topheight, ea, tx.frequency, bfield, species, params)

    @test w1 == w2
end

function test_integratewavefields_incomplete(scenario)
    # If the solver stops before the last height (here at `maxiters`), the wavefields that
    # were saved end above the ground and must not be returned as if they reached it
    @unpack ea, bfield, tx, species, ground = scenario
    ip = IntegrationParams(solver=Tsit5(), tolerance=1e-6, maxiters=100)
    params = LMPParams(wavefieldintegrationparams=ip)
    zs = params.wavefieldheights
    EH = Vector{SVector{6,ComplexF64}}(undef, length(zs))

    # The solver warns when it reaches `maxiters`
    Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        @test_throws "The wavefield integration stopped" LMP.integratewavefields(zs, ea, tx.frequency, bfield,
                                                            species; params=params)
        @test_throws "The wavefield integration stopped" LMP.fieldstrengths!(EH, zs, ea, tx.frequency, bfield,
                                                        species, ground; params=params)
    end
end

function test_integratewavefields_homogeneous(scenario)
    #==
    Check wavefields in homogeneous ionosphere are valid solutions to wave equation.
    Compares to Booker quartic solution.
    See, e.g. Pitteway 1965 pg 234; also Barron & Budden 1959 sec 10
    ==#

    @unpack ea, bfield, tx, ground, species = scenario
    params = LMPParams(earthcurvature=false)

    ionobottom = params.curvatureheight
    zs = 200e3:-500:ionobottom

    e = LMP.integratewavefields(zs, ea, tx.frequency, bfield, species; params=params)

    # Normalize fields so component 2 (Ey) = 1, as is used in Booker Quartic
    e1 = [s[:,1]/s[2,1] for s in e]
    e2 = [s[:,2]/s[2,2] for s in e]

    e1 = reshape(reinterpret(ComplexF64, e1), 4, :)
    e2 = reshape(reinterpret(ComplexF64, e2), 4, :)

    # Booker solution - single solution for entire homogeneous iono
    M = LMP.susceptibility(ionobottom, tx.frequency, bfield, species; params=params)
    booker = LMP.bookerwavefields(ea, M)

    @test isapprox(e1[:,end], booker[:,1]; atol=1e-6)
    @test isapprox(e2[:,end], booker[:,2]; atol=1e-6)
end

function test_integratewavefields_decoupled()
    # A TM root of the day guide at 24 kHz with B along +y, as `BField(50e-6, 0, π/2)` gives it,
    # found by `findmodes`; the starting wavefields of its TM wave had a denominator of exactly 0
    ea = EigenAngle(0.9918181826643423 - 0.023318846564193974im)
    bfield = BField(50e-6, cos(π/2), 1.0, -0.0)
    species = Species(QE, ME, z->waitprofile(z, 75, 0.32; cutoff_low=40e3), electroncollisionfrequency)
    ground = Ground(15, 0.001)
    frequency = Frequency(24e3)
    params = LMPParams()
    zs = params.wavefieldheights

    e = LMP.integratewavefields(zs, ea, frequency, bfield, species; params=params)
    @test length(e) == length(zs)
    @test all(s->all(isfinite, s), e)

    # The reflection matrix of the wavefields at the ground is that of the integration of dR/dz
    me = PhysicalModeEquation(ea, frequency, HomogeneousWaveguide(bfield, species, ground))
    @test isapprox(LMP.bookerreflection(ea, e[end]), LMP.integratedreflection(me; params=params);
                   rtol=1e-3)

    EH = LMP.fieldstrengths(zs, me; params=params)
    @test all(s->all(isfinite, s), EH)
end

function test_wavefieldreflection(scenario)
    # Confirm reflection coefficients from wavefields match with dr/dz calculation.

    @unpack ea, bfield, tx, ground, species = scenario
    params = LMPParams()
    waveguide = HomogeneousWaveguide(bfield, species, ground)
    modeequation = PhysicalModeEquation(ea, tx.frequency, waveguide)

    zs = params.wavefieldheights

    e = LMP.integratewavefields(zs, ea, tx.frequency, bfield, species; params=params)
    wavefieldRs = [LMP.bookerreflection(ea, s) for s in e]

    @unpack tolerance, solver = params.integrationparams

    Mtop = LMP.susceptibility(first(zs), tx.frequency, waveguide)
    Rtop = LMP.bookerreflection(ea, Mtop)
    prob = ODEProblem{false}(LMP.dRdz, Rtop, (first(zs), last(zs)), (modeequation, params))
    sol = solve(prob, solver; abstol=tolerance, reltol=tolerance,
                saveat=zs, save_everystep=false)

    @test isapprox(wavefieldRs, sol.u, rtol=1e-3)
end

function test_wavefieldreflection_resonant(scenario)
    @unpack ea, bfield, tx, ground, species = scenario
    params = LMPParams()

    ztop = params.topheight
    zs = ztop:-100:0.0

    e = LMP.integratewavefields(zs, ea, tx.frequency, bfield, species; params=params)
    R = LMP.bookerreflection(ea, e[end])
    Rg = LMP.fresnelreflection(ea, ground, tx.frequency)

    # Ensure we are close to mode resonance with R
    f = LMP.modalequation(R, Rg)

    @test isroot(f)
end

function test_unscalewavefields(ea, frequency, bfield, species, params)
    #==
    Near the top of the ionosphere the integration steps are much shorter than the spacing
    of the heights, so that several scalings of the wavefields fall between two heights.
    The unscaled wavefields must nevertheless be two solutions of de/dz = -ikTe, whatever
    heights they are saved at.
    ==#
    zs = params.wavefieldheights
    e = LMP.integratewavefields(zs, ea, frequency, bfield, species; params=params)

    # Integrating each unscaled wavefield from a height to the next one, without scaling,
    # gives the unscaled wavefield at the next height
    p = LMP.WavefieldIntegrationParams(params.topheight, ea, frequency, bfield, species,
                                       params)
    worst = 0.0
    for i in 1:length(zs)-1, c in 1:2
        u, v = e[i][:,c], e[i+1][:,c]
        norm(u) > 1e-250 || continue  # underflows near the top of a dense ionosphere
        prob = ODEProblem{false}(LMP.dedz, u/norm(u), (zs[i], zs[i+1]), p)
        sol = solve(prob, Tsit5(); abstol=1e-12, reltol=1e-12, save_everystep=false,
                    save_start=false)
        worst = max(worst, norm(sol.u[end]*norm(u) - v)/norm(v))
    end
    @test worst < 1e-4

    # Saving the wavefields at twice as many heights leaves them unchanged at the others
    zs2 = range(first(zs), last(zs); length=2*length(zs)-1)
    e2 = LMP.integratewavefields(zs2, ea, frequency, bfield, species; params=params)
    @test all(isapprox(e2[2i-1][:,c], e[i][:,c]; rtol=1e-6)
              for i in eachindex(zs), c in 1:2)
end

function test_boundaryscalars(scenario)
    # Check if boundaryscalars match for isotropic=false and isotropic=true when both
    # actually are isotropic

    @unpack ea, bfield, tx, ground, species = scenario
    params = LMPParams()

    ztop = params.topheight
    zs = ztop:-100:0.0

    e = LMP.integratewavefields(zs, ea, tx.frequency, bfield, species; params=params)
    R = LMP.bookerreflection(ea, e[end])
    Rg = LMP.fresnelreflection(ea, ground, tx.frequency)

    a1, a2 = LMP.boundaryscalars(R, Rg, e[end], false)
    b1, b2 = LMP.boundaryscalars(R, Rg, e[end], true)

    # return a1, a2, b1, b2

    @test a1 ≈ b1
    @test a2 ≈ b2
end

# Tolerances tight enough for the eigenangles and wavefields of the decoupled tests below
const DECOUPLED_TEST_PARAMS = LMPParams(
    integrationparams=IntegrationParams(tolerance=1e-10),
    wavefieldintegrationparams=IntegrationParams(solver=Tsit5(), tolerance=1e-10),
    finderparams=FinderParams(tol=1e-9, maxadaptivenodes=8000, maxnodes=40000,
                              numtasks=Threads.nthreads()))

# Integration tolerance for the fixed-root field test below; tighter tolerances make the
# wavefield integration fail to converge for the near-vertical fields B along ±y.
const DECOUPLED_FIELD_PARAMS = LMPParams(
    integrationparams=IntegrationParams(tolerance=1e-8),
    wavefieldintegrationparams=IntegrationParams(solver=Tsit5(), tolerance=1e-8))

function test_fieldstrengths_decoupled(scenario)
    # With the TE and TM waves decoupled, each mode is purely TM or purely TE, whichever
    # integrated wavefield carries its polarization, and its fields at the ground satisfy
    # Ampère's or Faraday's law at the impedance ground: Ex = -(√(Ng² - S²)/Ng²)Z₀Hy (TM) or
    # Z₀Hx = √(Ng² - S²)Ey (TE).
    @unpack tx, ground, species = scenario
    frequency = tx.frequency
    params = DECOUPLED_FIELD_PARAMS
    zs = params.wavefieldheights
    Ng² = complex(ground.ϵᵣ, -ground.σ/(frequency.ω*LMP.E0))
    EH = Vector{SVector{6,ComplexF64}}(undef, length(zs))

    # B along +y and -y, and negligible: `BField(B, dip, azimuth)` warns for dips within ±1°
    # of horizontal and replaces a zero field by 1e-16 T. Each `bfield` is paired with a
    # fixed root of its mode equation so the test does not depend on the randomized mode
    # search.
    dipwarning = (:warn, r"dip angles between ±1°")
    zerowarning = (:info, r"magnitude of exactly 0")
    bfields = (scenario.bfield,
               (@test_logs dipwarning BField(50e-6, 0, -π/2)),
               (@test_logs zerowarning BField(0, deg2rad(60), deg2rad(45))))
    eas = (EigenAngle(1.4741687969636261 - 0.009910765315863853im),
           EigenAngle(1.311511675307249 - 0.029742049141702646im),
           EigenAngle(1.4722784468440309 - 0.010489856799323528im))
    for (bfield, ea) in zip(bfields, eas)
        @test LMP.isisotropic(bfield)

        waveguide = HomogeneousWaveguide(bfield, species, ground)
        modeequation = PhysicalModeEquation(frequency, waveguide)
        @test isroot(LMP.solvemodalequation(ea, modeequation))

        LMP.fieldstrengths!(EH, zs, ea, frequency, bfield, species, ground; params=params)
        ex, ey, ez, hx, hy, hz = EH[end]
        q = sqrt(Ng² - ea.sin²θ)

        e = LMP.integratewavefields(zs, ea, frequency, bfield, species; params=params)
        R = LMP.bookerreflection(ea, e[end])
        Rg = LMP.fresnelreflection(ea, ground, frequency)
        paral, perp = 1 - R[1,1]*Rg[1,1], 1 - R[2,2]*Rg[2,2]
        field = SVector(ex, ey, ez, hx, hy, hz)
        if abs2(paral) < abs2(perp)  # TM mode, as `boundaryscalars` decides
            # The decoupled boundary scalars force Ey = 0 and normalize to Hy = 1
            @test max(abs(ey), abs(hx)) < 1e-6*norm(field)
            @test ex ≈ -q/Ng²*hy  rtol=1e-3
        else  # TE mode
            # The decoupled boundary scalars force Hy = 0 and normalize to Ey = 1
            @test max(abs(ex), abs(hy)) < 1e-6*norm(field)
            @test hx ≈ q*ey  rtol=1e-3
        end
    end
end

function test_boundaryscalars_nearlydecoupled(scenario)
    # Just outside the tolerance of `isisotropic` the coupled boundary scalars are well
    # conditioned, and the decoupled ones must give nearly the same field of each mode.
    @unpack tx, ground, species = scenario
    frequency = tx.frequency
    params = DECOUPLED_TEST_PARAMS
    zs = params.wavefieldheights

    bfield = BField(50e-6, cosd(90.2), sind(90.2), 0)  # horizontal, 0.2° from +y
    @test !LMP.isisotropic(bfield)
    waveguide = HomogeneousWaveguide(bfield, species, ground)
    modeequation = PhysicalModeEquation(frequency, waveguide)

    # One fixed TM mode and one fixed TE mode (the mode search is random)
    eas = (EigenAngle(1.082684989977323 - 0.02306680515110718im),
           EigenAngle(1.3727940609636156 - 0.014229869959723003im))
    for ea in eas
        @test isroot(LMP.solvemodalequation(ea, modeequation; params=params), atol=1e-4)

        e = LMP.integratewavefields(zs, ea, frequency, bfield, species; params=params)
        R = LMP.bookerreflection(ea, e[end])
        Rg = LMP.fresnelreflection(ea, ground, frequency)
        a1, a2 = LMP.boundaryscalars(R, Rg, e[end], false)
        b1, b2 = LMP.boundaryscalars(R, Rg, e[end], true)
        coupled = e[end][:,1]*a1 + e[end][:,2]*a2
        decoupled = e[end][:,1]*b1 + e[end][:,2]*b2

        # The same field up to its normalization, which differs for TE modes, and up to the
        # small coupling that the decoupled scalars neglect
        c = dot(coupled, decoupled)/dot(coupled, coupled)
        paral, perp = 1 - R[1,1]*Rg[1,1], 1 - R[2,2]*Rg[2,2]
        if abs2(paral) < abs2(perp)  # TM mode
            @test norm(decoupled - c*coupled) < 1e-3*norm(decoupled)
        else  # TE mode
            @test norm(decoupled - c*coupled) < 2e-2*norm(decoupled)
        end
    end
end

function test_fieldstrengths(scenario)
    @unpack bfield, tx, ground, species = scenario
    modes, wavefields = randomwavefields()

    modes = LMP.eigenangles(wavefields)

    LMP.fieldstrengths!(view(wavefields,:,1), LMPParams().wavefieldheights, modes[1],
                         tx.frequency, bfield, species, ground)
end

function test_fieldstrengths_coupled(scenario)
    # When the TE and TM waves are coupled, the fields of each mode at the ground must come
    # from the coupled boundary scalars, and Faraday's law at the impedance ground relates
    # their tangential components as Z₀Hx = √(Ng² - S²)Ey. Tight tolerances make the
    # eigenangles and wavefields accurate enough to check this to 1e-5.
    @unpack bfield, tx, ground, species = scenario
    frequency = tx.frequency
    params = LMPParams(integrationparams=IntegrationParams(tolerance=1e-10),
        wavefieldintegrationparams=IntegrationParams(solver=Tsit5(), tolerance=1e-10),
        finderparams=FinderParams(tol=1e-9, maxadaptivenodes=8000, maxnodes=40000,
                                  numtasks=Threads.nthreads()))
    zs = params.wavefieldheights

    @test !LMP.isisotropic(bfield)

    waveguide = HomogeneousWaveguide(bfield, species, ground)
    modeequation = PhysicalModeEquation(frequency, waveguide)
    modes = findmodes(modeequation, LMP.defaultmesh(frequency); params=params)
    @test !isempty(modes)

    Ng² = complex(ground.ϵᵣ, -ground.σ/(frequency.ω*LMP.E0))
    EH = Vector{SVector{6,ComplexF64}}(undef, length(zs))
    for ea in modes
        LMP.fieldstrengths!(EH, zs, ea, frequency, bfield, species, ground; params=params)
        ex, ey, ez, hx, hy, hz = EH[end]

        e = LMP.integratewavefields(zs, ea, frequency, bfield, species; params=params)
        R = LMP.bookerreflection(ea, e[end])
        Rg = LMP.fresnelreflection(ea, ground, frequency)
        b1, b2 = LMP.boundaryscalars(R, Rg, e[end], false)
        w = e[end][:,1]*b1 + e[end][:,2]*b2  # (Ex, -Ey, Z₀Hx, Z₀Hy) at the ground

        @test hx ≈ w[3]
        @test hx ≈ sqrt(Ng² - ea.sin²θ)*ey  rtol=1e-5
        @test abs(hx) > 1e-3*abs(hy)
    end
end

@testset "wavefields.jl" begin
    @info "Testing wavefields"

    test_Wavefields()

    for scn in (verticalB_scenario, resonant_scenario, nonresonant_scenario)
        test_WavefieldIntegrationParams(scn)
        @test_nowarn test_fieldstrengths(scn)
    end

    test_integratewavefields_decoupled()

    @testset "Integration" begin
        for scn in (verticalB_scenario, resonant_scenario, nonresonant_scenario)
            test_wavefieldreflection(scn)
        end
        for scn in (resonant_scenario, )
            test_wavefieldreflection_resonant(scn)
        end
        for scn in (resonant_scenario, verticalB_scenario)
            test_integratewavefields_incomplete(scn)
        end
        for scn in (homogeneousiono_scenario, )
            test_integratewavefields_homogeneous(scn)
        end

        for scn in (resonant_scenario, verticalB_scenario)
            test_unscalewavefields(scn.ea, scn.tx.frequency, scn.bfield, scn.species,
                                   LMPParams())
        end
        # A night ionosphere integrated from 150 km, where most steps are much shorter
        test_unscalewavefields(EigenAngle(deg2rad(85 - 0.3im)), Frequency(24e3),
            BField(50e-6, deg2rad(60), deg2rad(45)),
            Species(QE, ME, z->waitprofile(z, 85, 0.5; cutoff_low=40e3),
                    electroncollisionfrequency),
            LMPParams(topheight=150e3))

        test_fieldstrengths_decoupled(isotropicB_resonant_scenario)
        test_boundaryscalars_nearlydecoupled(isotropicB_resonant_scenario)
        @test_skip test_boundaryscalars(isotropicB_resonant_scenario)
    end

    @testset "scaling at a saved height" begin
        # A scaling applied at the same height as a saved field does not act on that field:
        # the scaling callback runs in the same step as the save, so the saved `e` is
        # already post-scaling. `unscalewavefields!` must therefore compare with a strict
        # `<`. Check the unscaled fields are still solutions of the wave equation when a
        # saved height coincides exactly with a scaling height.
        @unpack ea, tx, bfield, species = resonant_scenario
        params = LMPParams()
        frequency = tx.frequency
        zs = params.wavefieldheights

        # Find an interior height at which a scaling was applied. `scalingrecords` runs the
        # same integration and returns the recorded scalings.
        scalings = LMP.scalingrecords(zs, ea, frequency, bfield, species; params=params)
        ztie = scalings[end-1].z

        zsn = sort(unique(vcat(collect(zs), [ztie])); rev=true)
        en = LMP.integratewavefields(zsn, ea, frequency, bfield, species; params=params)

        p = LMP.WavefieldIntegrationParams(params.topheight, ea, frequency, bfield, species,
                                           params)
        worst = 0.0
        it = findfirst(==(ztie), zsn)
        for i in (it - 1, it), c in 1:2
            u, v = en[i][:,c], en[i+1][:,c]
            norm(u) > 1e-250 || continue
            prob = ODEProblem{false}(LMP.dedz, u/norm(u), (zsn[i], zsn[i+1]), p)
            sol = solve(prob, Tsit5(); abstol=1e-12, reltol=1e-12, save_everystep=false,
                        save_start=false)
            worst = max(worst, norm(sol.u[end]*norm(u) - v)/norm(v))
        end
        @test worst < 1e-4
    end

    test_fieldstrengths_coupled(azimuth90B_scenario)
end
