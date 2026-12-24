function test_bookerquarticM(scenario)
    @unpack ea, tx, bfield, species = scenario

    M = LMP.susceptibility(LMPParams().topheight, tx.frequency, bfield, species)
    q, B = LMP.bookerquartic(ea, M)

    S = ea.sinθ
    S², C² = ea.sin²θ, ea.cos²θ

    # Confirm roots of Booker quartic satisfy ``det(Γ² + I + M) = 0``
    for i in eachindex(q)
        G = [1-q[i]^2+M[1,1]    M[1,2]              S*q[i]+M[1,3];
             M[2,1]             1-q[i]^2-S²+M[2,2]  M[2,3];
             S*q[i]+M[3,1]      M[3,2]              C²+M[3,3]]

        @test isroot(det(G); atol=1e-5)  # real barely fails 1e-6 for resonant_scenario
    end

    # Confirm Booker quartic is directly satisfied
    for i in eachindex(q)
        booker = B[5]*q[i]^4 + B[4]*q[i]^3 + B[3]*q[i]^2 + B[2]*q[i] + B[1]
        @test isroot(booker; atol=1e-6)
    end
end

function test_bookerquarticT(scenario)
    @unpack ea, tx, bfield, species = scenario

    M = LMP.susceptibility(LMPParams().topheight, tx.frequency, bfield, species)
    T = LMP.tmatrix(ea, M)
    q, B = LMP.bookerquartic(T)

    S = ea.sinθ
    S², C² = ea.sin²θ, ea.cos²θ

    # Confirm roots of Booker quartic satisfy ``det(Γ² + I + M) = 0``
    for i in eachindex(q)
        G = [1-q[i]^2+M[1,1]    M[1,2]              S*q[i]+M[1,3];
             M[2,1]             1-q[i]^2-S²+M[2,2]  M[2,3];
             S*q[i]+M[3,1]      M[3,2]              C²+M[3,3]]
        @test isroot(det(G); atol=1e-6)
    end

    # eigvals is >20 times slower than bookerquartic
    @test sort(eigvals(Array(T)); by=LMP.upgoing) ≈ sort(q; by=LMP.upgoing)

    # Confirm Booker quartic is directly satisfied
    for i in eachindex(q)
        booker = B[5]*q[i]^4 + B[4]*q[i]^3 + B[3]*q[i]^2 + B[2]*q[i] + B[1]
        @test isroot(booker; atol=1e-6)
    end
end

function test_bookerquartics(scenario)
    @unpack ea, tx, bfield, species = scenario

    M = LMP.susceptibility(LMPParams().topheight, tx.frequency, bfield, species)
    T = LMP.tmatrix(ea, M)

    qM, BM = LMP.bookerquartic(ea, M)
    qT, BT = LMP.bookerquartic(T)

    sort!(qM; by=LMP.upgoing)
    sort!(qT; by=LMP.upgoing)

    @test qM ≈ qT
end

function test_bookerquarticM_deriv(scenario)
    @unpack ea, tx, bfield, species = scenario

    M = LMP.susceptibility(LMPParams().topheight, tx.frequency, bfield, species)

    for i = 1:4
        qfcn(θ) = (ea = EigenAngle(θ); (q, B) = LMP.bookerquartic(ea, M);
            sort!(q; by=LMP.upgoing); q[i])
        dqref = FiniteDiff.finite_difference_derivative(qfcn, θs, Val{:central})
        dq(θ) = (ea = EigenAngle(θ); (q, B) = LMP.bookerquartic(ea, M);
            sort!(q; by=LMP.upgoing); LMP.dbookerquartic(ea, M, q, B)[i])

        @test maxabsdiff(dq.(θs), dqref) < 1e-6
    end
end

function test_bookerquarticT_deriv(scenario)
    @unpack ea, tx, bfield, species = scenario

    M = LMP.susceptibility(LMPParams().topheight, tx.frequency, bfield, species)

    for i = 1:4
        qfcn(θ) = (ea = EigenAngle(θ); T = LMP.tmatrix(ea, M);
                   (q, B) = LMP.bookerquartic(T); LMP.sortquarticroots!(q); q[i])
        dqref = FiniteDiff.finite_difference_derivative(qfcn, θs, Val{:central})
        dq(θ) = (ea = EigenAngle(θ);
                 T = LMP.tmatrix(ea, M); dT = LMP.dtmatrix(ea, M);
                 (q, B) = LMP.bookerquartic(T);
                 LMP.sortquarticroots!(q); LMP.dbookerquartic(T, dT, q, B)[i])

        @test maxabsdiff(dq.(θs), dqref) < 1e-6
    end
end

function test_bookerwavefields(scenario)
    @unpack ea, bfield, tx, species = scenario

    topheight = first(LMPParams().wavefieldheights)
    M = LMP.susceptibility(topheight, tx.frequency, bfield, species)
    T = LMP.tmatrix(ea, M)

    # Verify bookerwavefields produces a valid solution
    e = LMP.bookerwavefields(T)
    q, B = LMP.bookerquartic(T)
    LMP.sortquarticroots!(q)

    for i = 1:2
        @test T*e[:,i] ≈ q[i]*e[:,i]
    end

    e2 = LMP.bookerwavefields(ea, M)
    @test e ≈ e2
end

function test_bookerwavefields_deriv(scenario)
    @unpack ea, tx, bfield, species = scenario

    M = LMP.susceptibility(LMPParams().topheight, tx.frequency, bfield, species)

    # Compare analytical solution with finite diff
    for i = 1:4
        eref(θ) = (ea = EigenAngle(θ); LMP.bookerwavefields(ea, M)[i])
        deref = FiniteDiff.finite_difference_derivative(eref, θs, Val{:central})
        e(θ) = (ea = EigenAngle(θ); LMP.bookerwavefields(ea, M, LMP.Dθ())[1][i])
        de(θ) = (ea = EigenAngle(θ); LMP.bookerwavefields(ea, M, LMP.Dθ())[2][i])

        @test eref.(θs) ≈ e.(θs)
        @test maxabsdiff(deref, de.(θs)) < 1e-8
    end

    # Compare functions using `M` and `T`
    de1 = Vector{SMatrix{4,2,ComplexF64,8}}(undef, length(θs))
    de2 = similar(de1)
    for i in eachindex(θs)
        ea = EigenAngle(θs[i])
        T = LMP.tmatrix(ea, M)
        dT = LMP.dtmatrix(ea, M)
        de1[i] = LMP.bookerwavefields(ea, M, LMP.Dθ())[2]
        de2[i] = LMP.bookerwavefields(T, dT, LMP.Dθ())[2]
    end
    @test de1 ≈ de2
end

function test_bookerreflection_vertical(scenario)
    @unpack ea, tx, bfield, species = scenario

    M = LMP.susceptibility(LMPParams().topheight, tx.frequency, bfield, species)
    R = LMP.bookerreflection(ea, M)

    @test R[1,2] ≈ R[2,1]
end

function sharpR!(f, R, W)
    #==
    The right side of ``2i R′ = w₂₁ + w₂₂R - Rw₁₁ - Rw₁₂R``, which can be used to solve for
    reflection from the sharply bounded ionosphere where ``dR/dz = 0``.
    ==#
    # See [^Budden1988] sec. 18.10.
    f .= W[2] + W[4]*R - R*W[1] - R*W[3]*R
end

function sharpR!(f, dR, R, dW, W)
    # ``dR/dz/dθ`` which can be used to solve for ``dR/dθ`` from a sharply bounded ionosphere.
    f .= dW[2] + W[4]*dR + dW[4]*R - R*dW[1] - dR*W[1] - R*W[3]*dR - R*dW[3]*R - dR*W[3]*R
end

function test_bookerreflection(scenario)
    @unpack ea, tx, bfield, species = scenario

    M = LMP.susceptibility(LMPParams().topheight, tx.frequency, bfield, species)

    e = LMP.bookerwavefields(ea, M)
    @test LMP.bookerreflection(ea, e) == LMP.bookerreflection(ea, M)

    # Iterative solution for sharp boundary reflection matrix
    initRs = Vector{SMatrix{2,2,ComplexF64,4}}(undef, length(θs))
    Rs = similar(initRs)
    for i in eachindex(θs)
        ea = EigenAngle(θs[i])
        T = LMP.tmatrix(ea, M)
        W = LMP.wmatrix(ea, T)

        initR = LMP.bookerreflection(ea, M)
        res = nlsolve((f,R)->sharpR!(f,R,W), Array(initR))
        R = SMatrix{2,2}(res.zero)

        initRs[i] = initR
        Rs[i] = R
    end

    for n in 1:4
        @test maxabsdiff(getindex.(initRs, n), getindex.(Rs, n)) < 1e-8
    end

    # Matrix solution
    e = LMP.bookerwavefields(ea, M)
    wavefieldR = LMP.bookerreflection(ea, e)

    Cinv = ea.secθ
    Sv_inv = SMatrix{4,4}(Cinv, 0, -Cinv, 0,
                          0, -1, 0, -1,
                          0, -Cinv, 0, Cinv,
                          1, 0, 1, 0)

    f1 = Sv_inv*e[:,1]
    f2 = Sv_inv*e[:,2]

    U = SMatrix{2,2}(f1[1], f1[2], f2[1], f2[2])
    D = SMatrix{2,2}(f1[3], f1[4], f2[3], f2[4])

    @test D/U ≈ wavefieldR
end

function test_dbookerreflection(scenario)
    @unpack ea, tx, bfield, species = scenario

    M = LMP.susceptibility(LMPParams().topheight, tx.frequency, bfield, species)

    # Iterative solution
    initdRs = Vector{SMatrix{2,2,ComplexF64,4}}(undef, length(θs))
    dRs = similar(initdRs)
    for i in eachindex(θs)
        ea = EigenAngle(θs[i])
        T = LMP.tmatrix(ea, M)
        dT = LMP.dtmatrix(ea, M)
        W = LMP.wmatrix(ea, T)
        dW = LMP.dwmatrix(ea, T, dT)

        R = LMP.bookerreflection(ea, M)

        initdR = LMP.bookerreflection(ea, M, LMP.Dθ())[2]
        resdR = nlsolve((f,dR)->sharpR!(f,dR,R,dW,W), Array(initdR))
        dR = SMatrix{2,2}(resdR.zero)

        initdRs[i] = initdR
        dRs[i] = dR
    end

    for n in 1:4
        @test maxabsdiff(getindex.(initdRs, n), getindex.(dRs, n)) < 1e-4
    end

    # Finite difference derivative
    for i = 1:4
        Rref(θ) = (ea = EigenAngle(θ); LMP.bookerreflection(ea, M)[i])
        dRref = FiniteDiff.finite_difference_derivative(Rref, θs, Val{:central})
        R(θ) = (ea = EigenAngle(θ); LMP.bookerreflection(ea, M, LMP.Dθ())[1][i])
        dR(θ) = (ea = EigenAngle(θ); LMP.bookerreflection(ea, M, LMP.Dθ())[2][i])

        @test Rref.(θs) ≈ R.(θs)
        @test maxabsdiff(dRref, dR.(θs)) < 1e-4
    end
end

# Fields along +y and -y as `BField(50e-6, 0, ±π/2)` gives them (direction cosines 6e-17, ±1,
# -0) and exactly along the axis. The TE and TM waves decouple, and the TM waves have no Ey.
const DECOUPLED_BFIELDS = (BField(50e-6, cos(π/2), 1.0, -0.0), BField(50e-6, cos(-π/2), -1.0, -0.0),
                           BField(50e-6, 0.0, 1.0, 0.0), BField(50e-6, 0.0, -1.0, 0.0))

upgoingroot(q) = LMP.upgoing(-q) < LMP.upgoing(q) ? -q : q

# Reflection matrix of a sharply bounded ionosphere whose TE and TM waves decouple, from the
# upgoing wave of the TM block [T₁₁ T₁₄; T₄₁ T₄₄] of `T` and the upgoing TE root ±√T₃₂
function decoupledreflection(ea, T)
    C = ea.cosθ
    tr = T[1,1] + T[4,4]
    disc = sqrt((T[1,1] - T[4,4])^2 + 4*T[1,4]*T[4,1])
    qTM = LMP.upgoing((tr - disc)/2) < LMP.upgoing((tr + disc)/2) ? (tr - disc)/2 : (tr + disc)/2
    qTE = upgoingroot(sqrt(T[3,2]))
    ex = -T[1,4]/(T[1,1] - qTM)  # Ex of the TM wave with Z₀Hy = 1
    return SMatrix{2,2}((C - ex)/(C + ex), 0, 0, (C - qTE)/(C + qTE))
end

# Fresnel reflection matrix of a sharply bounded isotropic medium of susceptibility `m`
function isotropicreflection(ea, m)
    C = ea.cosθ
    q = upgoingroot(sqrt(C^2 + m))
    return SMatrix{2,2}((C*(1 + m) - q)/(C*(1 + m) + q), 0, 0, (C - q)/(C + q))
end

function test_bookerwavefields_decoupled()
    frequency = Frequency(24e3)
    day = Species(QE, ME, z->waitprofile(z, 75, 0.32; cutoff_low=40e3), electroncollisionfrequency)
    night = Species(QE, ME, z->waitprofile(z, 85, 0.5; cutoff_low=40e3), electroncollisionfrequency)

    # A TM root of the day guide where the denominator of the analytical solution was 0
    eas = EigenAngle.(vcat(θs, 0.9918181826643423 - 0.023318846564193974im))

    for bfield in DECOUPLED_BFIELDS, species in (day, night), z in (110e3, 150e3)
        M = LMP.susceptibility(z, frequency, bfield, species)

        allfinite = true
        residual = 0.0
        Rerror = 0.0
        for ea in eas
            T = LMP.tmatrix(ea, M)
            q, B = LMP.bookerquartic(T)
            LMP.sortquarticroots!(q)
            e = LMP.bookerwavefields(T)
            R = LMP.bookerreflection(ea, M)
            if !(all(isfinite, e) && all(isfinite, LMP.bookerwavefields(ea, M)) && all(isfinite, R))
                allfinite = false
                continue
            end

            for i = 1:2
                Te, qe = T*e[:,i], q[i]*e[:,i]
                residual = max(residual, norm(Te - qe)/max(norm(Te), norm(qe)))
            end
            Rd = decoupledreflection(ea, T)
            Rerror = max(Rerror, maximum(abs, R - Rd)/max(1, maximum(abs, Rd)))
        end

        @test allfinite
        @test residual < 1e-12
        @test Rerror < 1e-12

        if z == 110e3
            for i = 1:8
                eref(θ) = (ea = EigenAngle(θ); LMP.bookerwavefields(ea, M)[i])
                deref = FiniteDiff.finite_difference_derivative(eref, θs, Val{:central})
                de(θ) = (ea = EigenAngle(θ); LMP.bookerwavefields(ea, M, LMP.Dθ())[2][i])
                @test all(isfinite, de.(θs))
                @test maxabsdiff(deref, de.(θs)) < 1e-6
            end
            for i = 1:4
                Rref(θ) = (ea = EigenAngle(θ); LMP.bookerreflection(ea, M)[i])
                dRref = FiniteDiff.finite_difference_derivative(Rref, θs, Val{:central})
                dR(θ) = (ea = EigenAngle(θ); LMP.bookerreflection(ea, M, LMP.Dθ())[2][i])
                @test all(isfinite, dR.(θs))
                @test maxabsdiff(dRref, dR.(θs)) < 1e-4
            end
        end
    end
end

function test_bookerwavefields_isotropic()
    # A negligible field (1e-16 T, which `BField(0, …)` substitutes) leaves the medium nearly
    # isotropic and the two upgoing roots nearly a double root; above 100 km this species is
    # absent and the medium is vacuum (with the earth curvature correction), exactly isotropic.
    frequency = Frequency(24e3)
    day = Species(QE, ME, z->waitprofile(z, 75, 0.32; cutoff_low=40e3), electroncollisionfrequency)
    vacuum = Species(QE, ME, z->(z < 100e3 ? waitprofile(z, 75, 0.32; cutoff_low=40e3) : 0.0),
                     electroncollisionfrequency)

    eas = EigenAngle.(θs)
    # With the negligible field the tolerance allows for the errors of the nearly double roots
    # of the Booker quartic
    for (species, z, tol) in ((day, 110e3, 3e-5), (day, 150e3, 3e-5), (vacuum, 110e3, 1e-10))
        for bfield in (BField(1e-16, deg2rad(60), deg2rad(20)), BField(50e-6, 0.0, 1.0, 0.0))
            species === vacuum || bfield.B < 1e-12 || continue
            M = LMP.susceptibility(z, frequency, bfield, species)
            m = (M[1,1] + M[2,2] + M[3,3])/3

            allfinite = true
            Rerror = 0.0
            for ea in eas
                R = LMP.bookerreflection(ea, M)
                R2, dR = LMP.bookerreflection(ea, M, LMP.Dθ())
                if !(all(isfinite, R) && all(isfinite, R2) && all(isfinite, dR))
                    allfinite = false
                    continue
                end
                Ri = isotropicreflection(ea, m)
                Rerror = max(Rerror, maximum(abs, R - Ri)/max(1, maximum(abs, Ri)))
            end

            @test allfinite
            @test Rerror < tol
        end
    end
end

@testset "bookerquartic.jl" begin
    @info "Testing bookerquartic"

    for scn in (verticalB_scenario, resonant_scenario, nonresonant_scenario,
        multiplespecies_scenario)
        test_bookerquarticM(scn)
        test_bookerquarticT(scn)
        test_bookerquartics(scn)
        test_bookerquarticM_deriv(scn)
        test_bookerquarticT_deriv(scn)

        test_bookerwavefields(scn)
        test_bookerwavefields_deriv(scn)

        test_bookerreflection(scn)
        test_dbookerreflection(scn)
    end

    for scn in (verticalB_scenario, )
        test_bookerreflection_vertical(scn)
    end

    test_bookerwavefields_decoupled()
    test_bookerwavefields_isotropic()
end
