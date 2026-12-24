#==
Functions related to the Booker quartic equation and the four waves associated with the
quartic roots.

Besides calculating the quartic roots themselves, this file also includes functions
related to calculating wavefields and vacuum reflection coefficients from the quartic roots.
==#

"""
    bookerquartic(ea::EigenAngle, M)
    bookerquartic(T::TMatrix)

Compute roots `q` and the coefficients `B` of the Booker quartic described by the
susceptibility tensor `M` or `T` matrix.

# References

[Budden1988]: K. G. Budden, “The propagation of radio waves: the theory of radio
    waves of low power in the ionosphere and magnetosphere,” First paperback edition.
    New York: Cambridge University Press, 1988.
"""
bookerquartic

function bookerquartic(ea::EigenAngle, M)
    S, C² = ea.sinθ, ea.cos²θ

    # Precompute
    M11p1 = 1 + M[1,1]
    M33p1 = 1 + M[3,3]

    C²pM22 = C² + M[2,2]
    C²pM33 = C² + M[3,3]

    M13pM31 = M[1,3] + M[3,1]

    M12M23 = M[1,2]*M[2,3]
    M13M31 = M[1,3]*M[3,1]
    M21M32 = M[2,1]*M[3,2]
    M23M32 = M[2,3]*M[3,2]

    # Booker quartic coefficients
    B4 = M33p1
    B3 = S*M13pM31
    B2 = -C²pM33*M11p1 + M13M31 - M33p1*C²pM22 + M23M32
    B1 = S*(M12M23 + M21M32 - C²pM22*M13pM31)
    B0 = M11p1*C²pM22*C²pM33 +
         M12M23*M[3,1] + M[1,3]*M21M32 -
         M13M31*C²pM22 - M11p1*M23M32 -
         M[1,2]*M[2,1]*C²pM33

    booker_quartic_coeffs = MVector{5}(B0, B1, B2, B3, B4)
    booker_quartic_roots = MVector{4,eltype(booker_quartic_coeffs)}(0, 0, 0, 0)

    # `roots!` dominates this functions runtime
    roots!(booker_quartic_roots, booker_quartic_coeffs, NaN, 4, false)

    return booker_quartic_roots, SVector(booker_quartic_coeffs)
end

function bookerquartic(T::TMatrix)
    # Precompute
    T34T42 = T[3,4]*T[4,2]

    # This is the depressed form of the quartic
    b3 = -T[1,1] - T[4,4]
    b2 = T[1,1]*T[4,4] - T[1,4]*T[4,1] - T[3,2]
    b1 = T[3,2]*(T[1,1] + T[4,4]) - T[1,2]*T[3,1] - T34T42
    b0 = T[1,1]*(T34T42 - T[3,2]*T[4,4]) +
        T[1,2]*(T[3,1]*T[4,4] - T[3,4]*T[4,1]) +
        T[1,4]*(T[3,2]*T[4,1] - T[3,1]*T[4,2])

    booker_quartic_coeffs = MVector{5}(b0, b1, b2, b3, 1)
    booker_quartic_roots = MVector{4,eltype(booker_quartic_coeffs)}(0, 0, 0, 0)

    roots!(booker_quartic_roots, booker_quartic_coeffs, NaN, 4, false)

    return booker_quartic_roots, SVector(booker_quartic_coeffs)
end

"""
    dbookerquartic(ea::EigenAngle, M, q, B)
    dbookerquartic(T::TMatrix, dT, q, B)

Compute derivative `dq` of the Booker quartic roots `q` with respect to ``θ`` for the
ionosphere described by susceptibility tensor `M` or `T` matrix.
"""
dbookerquartic

function dbookerquartic(ea::EigenAngle, M, q, B)
    S, C, C² = ea.sinθ, ea.cosθ, ea.cos²θ

    dS = C
    dC = -S
    dC² = -2*S*C

    dB3 = dS*(M[1,3] + M[3,1])
    dB2 = -dC²*(2 + M[1,1] + M[3,3])
    dB1 = dS/S*B[2] - S*dC²*(M[1,3] + M[3,1])
    dB0 = dC²*(2*C²*(1 + M[1,1]) + M[3,3] + M[2,2] + M[1,1]*(M[3,3] + M[2,2]) -
            M[1,3]*M[3,1] - M[1,2]*M[2,1])

    dq = similar(q)
    @inbounds for i in eachindex(dq)
        dq[i] = -(((dB3*q[i] + dB2)*q[i] + dB1)*q[i] + dB0) /
                (((4*B[5]*q[i] + 3*B[4])*q[i] + 2*B[3])*q[i] + B[2])
    end

    return SVector(dq)
end

function dbookerquartic(T::TMatrix, dT, q, B)
    dB3 = -dT[1,1] - dT[4,4]
    dB2 = T[1,1]*dT[4,4] + dT[1,1]*T[4,4] - dT[1,4]*T[4,1] - dT[3,2]
    dB1 = -(-T[3,2]*(dT[1,1] + dT[4,4]) - dT[3,2]*(T[1,1] + T[4,4]) + dT[1,2]*T[3,1] +
        dT[3,4]*T[4,2])
    dB0 = -T[1,1]*(T[3,2]*dT[4,4] + dT[3,2]*T[4,4] - dT[3,4]*T[4,2]) -
        dT[1,1]*(T[3,2]*T[4,4] - T[3,4]*T[4,2]) +
        T[1,2]*(T[3,1]*dT[4,4] - dT[3,4]*T[4,1]) + dT[1,2]*(T[3,1]*T[4,4] - T[3,4]*T[4,1]) -
        T[1,4]*(-dT[3,2]*T[4,1]) - dT[1,4]*(T[3,1]*T[4,2] - T[3,2]*T[4,1])

    dq = similar(q)
    @inbounds for i in eachindex(dq)
        dq[i] = -(((dB3*q[i] + dB2)*q[i] + dB1)*q[i] + dB0) /
                (((4*B[5]*q[i] + 3*B[4])*q[i] + 2*B[3])*q[i] + B[2])
    end

    return SVector(dq)
end

"""
    upgoing(q)

Calculate the absolute angle of `q` in radians from 315°×π/180 on the complex plane. Smaller
values indicate upgoing waves.
"""
function upgoing(q::Complex)
    # -π/4 is 315°
    a = -π/4 - angle(q)

    # angle() is +/-π
    # `a` can never be > 3π/4, but there is a region on the plane where `a` can be < -π
    a < -π && (a += 2π)
    return abs(a)
end

upgoing(q::Real) = oftype(q, π/4)

"""
    sortquarticroots!(q)

Sort array of quartic roots `q` in place such that the first two correspond to upgoing waves
and the latter two correspond to downgoing waves.

General locations of the four roots of the Booker quartic on the complex plane corresponding
to the:

    1) upgoing evanescent wave
    2) upgoing travelling wave
    3) downgoing evanescent wave
    4) downgoing travelling wave

```
          Im
      3 . |
          |
          |
  . 4     |
 ------------------Re
          |      . 2
          |
          |
          | . 1
```

Based on [Pitteway1965] fig. 5.

# References

[Pitteway1965]: M. L. V. Pitteway, “The numerical calculation of wave-fields, reflexion
    coefficients and polarizations for long radio waves in the lower ionosphere. I.,” Phil.
    Trans. R. Soc. Lond. A, vol. 257, no. 1079, pp. 219–241, Mar. 1965,
    doi: 10.1098/rsta.1965.0004.
"""
function sortquarticroots!(q)
    # It looks like we could just `sort!(q, by=real)`, but the quadrants of each root are
    # not fixed and the positions in the Argand diagram are just approximate.

    @assert length(q) == 4

    # Calculate and sort by distance from 315°
    # The two closest are upgoing and the two others are downgoing
    # This is faster than `sort!(q, by=upgoing)`
    dist = MVector{4,real(eltype(q))}(undef)
    @inbounds for i in eachindex(q)
        dist[i] = upgoing(q[i])
    end

    i = 4
    @inbounds while i > 1
        if dist[i] < dist[i-1]
            dist[i], dist[i-1] = dist[i-1], dist[i]
            q[i], q[i-1] = q[i-1], q[i]
            i = 4  # Need to restart at the end
        else
            i -= 1
        end
    end

    # Now arrange the roots so that they correspond to:
    # 1) upgoing evanescent, 2) upgoing travelling
    # 3) downgoing evanescent, and 4) downgoing travelling
    if imag(q[1]) > imag(q[2])
        q[2], q[1] = q[1], q[2]
    end
    if imag(q[3]) < imag(q[4])
        q[4], q[3] = q[3], q[4]
    end

    # NOTE: Nagano et al 1975 says that of q1 and q2, the one with the largest
    # absolute value corresponds to e1 and the other to e2, although this method
    # does not guarantee that. In fact, I find that this criteria is often not met.

    return q
end

@doc raw"""
    bookerwavefields(ea::EigenAngle, M)
    bookerwavefields(T::TMatrix)

Compute the two-column wavefields matrix `e` from the ionosphere with susceptibility tensor
`M` or `T` matrix for the two upgoing wavefields.

The first column of `e` is the evanescent wave and the second is the travelling wave.

```math
e =
    \begin{pmatrix}
         Ex₁  &  Ex₂ \\
        -Ey₁  & -Ey₂ \\
         Hx₁  &  Hx₂ \\
         Hy₁  &  Hy₂
    \end{pmatrix}
```

This function solves the eigenvalue problem ``Te = qe``. First, the Booker quartic is solved
for the roots `q`. Then they are sorted so that the roots associated with the two upgoing
waves can be selected. `e` is solved as the eigenvectors for the two `q`s. An
analytical solution is used where `e[2,:] = 1`.

A wave with no ``Ey`` cannot be normalized that way. Such are the TM waves where the TE and
TM waves decouple (``B`` along ``±y``, or negligible ``B``): the denominator of the analytical
solution vanishes there with its numerators. The column of such a wave is normalized so that
`e[4] = 1` (``Z₀Hy``) instead; see [`bookerwavefieldnormalization`](@ref). If the two upgoing
roots are a double root, as in an isotropic medium, any two independent vectors of their
eigenspace are eigenvectors; the columns are then the TE-like and TM-like vectors of
[`bookerupgoingbasis`](@ref).
"""
bookerwavefields

function bookerwavefields(T::TMatrix)
    q, B = bookerquartic(T)
    sortquarticroots!(q)
    return bookerwavefields(T, q)
end

function bookerwavefields(ea::EigenAngle, M)
    q, B = bookerquartic(ea, M)
    sortquarticroots!(q)
    T = tmatrix(ea, M)
    return bookerwavefields(T, q)
end

"""
    BOOKER_NORMALIZATION_TOLERANCE

Fraction of the bound on its error below which the denominator of a normalization of the
wavefields in [`bookerwavefields`](@ref) is not used.
"""
const BOOKER_NORMALIZATION_TOLERANCE = 1e-10

"""
    BOOKER_PARALLEL_TOLERANCE

Sine of the angle between the two eigenvectors of [`bookerwavefields`](@ref) below which they
are treated as the eigenvectors of a double root.
"""
const BOOKER_PARALLEL_TOLERANCE = 1e-3

"""
    bookerwavefieldnormalization(T::TMatrix, q)

Return how [`bookerwavefields`](@ref) normalizes the eigenvector of `T` for the root `q`:
`:ey` for `e[2] = 1`, `:hy13` or `:hy34` for `e[4] = 1` from rows 1 and 3 or from rows 3 and 4
of ``T - qI``, or `:none` if no normalization is well conditioned, as for a double root.

With `e[3] = q*e[2]` from the second row of ``Te = qe``, the vector `(e[1], e[2], e[4])` is
orthogonal, without conjugation, to the first, third and fourth rows of ``T - qI`` with their
third column folded into the second,

    r₁ = (T₁₁ - q, T₁₂, T₁₄),  r₃ = (T₃₁, T₃₂ - q², T₃₄),  r₄ = (T₄₁, T₄₂, T₄₄ - q),

and is therefore the cross product of any two of them that are independent. The cross product
of `r₁` and `r₄` gives the analytical solution with `e[2] = 1`; its denominator, the second
component `T₁₄T₄₁ - (T₁₁ - q)(T₄₄ - q)`, vanishes with its numerators for a wave with no ``Ey``.
The cross products of `r₁` and `r₃` and of `r₃` and `r₄` give solutions with `e[4] = 1`. A
normalization is used if its denominator exceeds `BOOKER_NORMALIZATION_TOLERANCE` times the
sum of the magnitudes of its terms, in which each difference such as `T₁₁ - q` counts as the
sum of the magnitudes of its parts: a bound on the error of the denominator from rounding and
from the error of `q`. The normalization `e[2] = 1` is preferred.
"""
function bookerwavefieldnormalization(T::TMatrix, q)
    a = T[1,1] - q
    b = T[4,4] - q
    s = T[3,2] - q^2
    sa = abs(T[1,1]) + abs(q)
    sb = abs(T[4,4]) + abs(q)
    ss = abs(T[3,2]) + abs2(q)
    tol = BOOKER_NORMALIZATION_TOLERANCE

    d = T[1,4]*T[4,1] - a*b
    abs(d) > tol*(abs(T[1,4])*abs(T[4,1]) + sa*sb) && return :ey

    d13 = a*s - T[1,2]*T[3,1]
    c13 = sa*ss + abs(T[1,2])*abs(T[3,1])
    d34 = T[3,1]*T[4,2] - s*T[4,1]
    c34 = abs(T[3,1])*abs(T[4,2]) + ss*abs(T[4,1])
    if abs(d13)*c34 >= abs(d34)*c13
        abs(d13) > tol*c13 && return :hy13
    else
        abs(d34) > tol*c34 && return :hy34
    end

    return :none
end

"""
    bookerwavefield(T::TMatrix, q, normalization)
    bookerwavefield(T::TMatrix, dT, q, dq, normalization)

Return the eigenvector of `T` for the root `q` with a `normalization` other than `:none` from
[`bookerwavefieldnormalization`](@ref), or the tuple of it and its derivative with respect to
``θ`` for the derivatives `dT` of `T` and `dq` of `q`.
"""
function bookerwavefield(T::TMatrix, q, normalization)
    if normalization === :ey
        d = T[1,4]*T[4,1] - (T[1,1] - q)*(T[4,4] - q)
        return SVector{4,ComplexF64}((T[1,2]*(T[4,4] - q) - T[1,4]*T[4,2])/d, 1, q,
                                     (-T[1,2]*T[4,1] + T[4,2]*(T[1,1] - q))/d)
    end

    r₃ = SVector(T[3,1], T[3,2] - q^2, T[3,4])
    if normalization === :hy13
        v = cross(SVector(T[1,1] - q, T[1,2], T[1,4]), r₃)
    else
        v = cross(r₃, SVector(T[4,1], T[4,2], T[4,4] - q))
    end

    return SVector{4,ComplexF64}(v[1]/v[3], v[2]/v[3], q*v[2]/v[3], 1)
end

function bookerwavefield(T::TMatrix, dT, q, dq, normalization)
    if normalization === :ey
        den = T[1,4]*T[4,1] - (T[1,1] - q)*(T[4,4] - q)
        den² = den^2
        dden = dT[1,4]*T[4,1] - (T[1,1]*dT[4,4] + dT[1,1]*T[4,4]) +
            q*(dT[1,1] + dT[4,4] - 2*dq) + dq*(T[1,1] + T[4,4])

        e1num = T[1,2]*(T[4,4] - q) - T[1,4]*T[4,2]
        e4num = -T[1,2]*T[4,1] + T[4,2]*(T[1,1] - q)

        # some dT terms == 0
        de1num = T[1,2]*(dT[4,4] - dq) + dT[1,2]*(T[4,4] - q) - dT[1,4]*T[4,2]
        de4num = -dT[1,2]*T[4,1] + T[4,2]*(dT[1,1] - dq)

        e = SVector{4,ComplexF64}(e1num/den, 1, q, e4num/den)
        de = SVector{4,ComplexF64}((de1num*den - e1num*dden)/den², 0, dq,
                                   (de4num*den - e4num*dden)/den²)
        return e, de
    end

    r₃ = SVector(T[3,1], T[3,2] - q^2, T[3,4])
    dr₃ = SVector(dT[3,1], dT[3,2] - 2*q*dq, dT[3,4])
    if normalization === :hy13
        r₁ = SVector(T[1,1] - q, T[1,2], T[1,4])
        dr₁ = SVector(dT[1,1] - dq, dT[1,2], dT[1,4])
        v = cross(r₁, r₃)
        dv = cross(dr₁, r₃) + cross(r₁, dr₃)
    else
        r₄ = SVector(T[4,1], T[4,2], T[4,4] - q)
        dr₄ = SVector(dT[4,1], dT[4,2], dT[4,4] - dq)
        v = cross(r₃, r₄)
        dv = cross(dr₃, r₄) + cross(r₃, dr₄)
    end

    e₂ = v[2]/v[3]
    de₂ = (dv[2]*v[3] - v[2]*dv[3])/v[3]^2
    e = SVector{4,ComplexF64}(v[1]/v[3], e₂, q*e₂, 1)
    de = SVector{4,ComplexF64}((dv[1]*v[3] - v[1]*dv[3])/v[3]^2, de₂, dq*e₂ + q*de₂, 0)
    return e, de
end

"""
    bookerupgoingbasis(T::TMatrix, q)
    bookerupgoingbasis(T::TMatrix, dT, q, dq)

Return the projections of the unit ``-Ey`` and ``Z₀Hy`` vectors onto the upgoing eigenspace of
`T`, normalized so that `e[2,1] = 1` and `e[4,2] = 1`, or the tuple of them and their
derivative with respect to ``θ`` for the derivatives `dT` of `T` and `dq` of `q`.

The projection ``(T - q₃I)(T - q₄I)`` removes the two downgoing waves. Unlike the eigenvectors
of a double root, it does not depend on the upgoing roots `q[1]` and `q[2]`, which are then
ill conditioned. Where the TE and TM waves decouple, as in an isotropic medium, the two columns
are the upgoing TE and TM waves.
"""
function bookerupgoingbasis(T::TMatrix, q)
    Tm = SMatrix{4,4,ComplexF64}(T)
    P = (Tm - q[3]*I)*(Tm - q[4]*I)
    u = P[:,2]
    v = P[:,4]

    return hcat(u/u[2], v/v[4])
end

function bookerupgoingbasis(T::TMatrix, dT, q, dq)
    Tm = SMatrix{4,4,ComplexF64}(T)
    A = Tm - q[3]*I
    B = Tm - q[4]*I
    P = A*B
    dP = (dT - dq[3]*I)*B + A*(dT - dq[4]*I)
    u, du = P[:,2], dP[:,2]
    v, dv = P[:,4], dP[:,4]

    e = hcat(u/u[2], v/v[4])
    de = hcat((du*u[2] - u*du[2])/u[2]^2, (dv*v[4] - v*dv[4])/v[4]^2)
    return e, de
end

# Whether the sine of the angle between `a` and `b` is at least `BOOKER_PARALLEL_TOLERANCE`
independentwavefields(a, b) =
    norm(b - (sum(a .* b)/sum(a .* a))*a) >= BOOKER_PARALLEL_TOLERANCE*norm(b)

function bookerwavefields(T::TMatrix, q)
    n₁ = bookerwavefieldnormalization(T, q[1])
    n₂ = bookerwavefieldnormalization(T, q[2])
    if n₁ !== :none && n₂ !== :none
        e₁ = bookerwavefield(T, q[1], n₁)
        e₂ = bookerwavefield(T, q[2], n₂)
        independentwavefields(e₁, e₂) && return hcat(e₁, e₂)
    end

    # A double root (in floating point, possibly two roots that differ by their errors)
    return bookerupgoingbasis(T, q)
end

"""
    bookerwavefields(ea::EigenAngle, M, ::Dθ)
    bookerwavefields(T::TMatrix, dT, ::Dθ)

Compute the two-column wavefields matrix `e` as well as its derivative with respect to
``θ``, returned as a tuple `(e, de)` for the ionosphere with susceptibility tensor `M` or
`T` matrix and its derivative with respect to ``θ``, `dT`.
"""
function bookerwavefields(T::TMatrix, dT, ::Dθ)
    q, B = bookerquartic(T)
    sortquarticroots!(q)
    dq = dbookerquartic(T, dT, q, B)
    return bookerwavefields(T, dT, q, dq)
end

function bookerwavefields(ea::EigenAngle, M, ::Dθ)
    q, B = bookerquartic(ea, M)
    sortquarticroots!(q)
    dq = dbookerquartic(ea, M, q, B)
    T = tmatrix(ea, M)
    dT = dtmatrix(ea, M)

    return bookerwavefields(T, dT, q, dq)
end

function bookerwavefields(T::TMatrix, dT, q, dq)
    n₁ = bookerwavefieldnormalization(T, q[1])
    n₂ = bookerwavefieldnormalization(T, q[2])
    if n₁ !== :none && n₂ !== :none
        e₁, de₁ = bookerwavefield(T, dT, q[1], dq[1], n₁)
        e₂, de₂ = bookerwavefield(T, dT, q[2], dq[2], n₂)
        independentwavefields(e₁, e₂) && return hcat(e₁, e₂), hcat(de₁, de₂)
    end

    return bookerupgoingbasis(T, dT, q, dq)
end

@doc raw"""
    bookerreflection(ea::EigenAngle, M::SMatrix{3,3})
    bookerreflection(ea::EigenAngle, e)

Compute the ionosphere reflection coefficient matrix for a sharply bounded ionosphere from
4×2 wavefields matrix `e` or the susceptibility matrix `M`.

The ionosphere reflection coefficient matrix is computed from a ratio of the downgoing to
upgoing plane waves in the free space beneath the ionosphere [Budden1988] pg. 307.
These are obtained from the two upgoing characteristic waves found from the Booker quartic.
Each make up a column of `e`.

```math
R =
    \begin{pmatrix}
        Ce₁[4] - e₁[1] &  Ce₂[4] - e₂[1] \\
       -Ce₁[2] + e₁[3] & -Ce₂[2] + e₂[3]
    \end{pmatrix}
    \begin{pmatrix}
        Ce₁[4] + e₁[1] &  Ce₂[4] + e₂[1] \\
       -Ce₁[2] - e₁[3] & -Ce₂[2] - e₂[3]
    \end{pmatrix}^{-1}
```

The reflection coefficient matrix for the sharply bounded case is commonly used as a
starting solution for integration of the reflection coefficient matrix through the
ionosphere.

# References

[Budden1988]: K. G. Budden, “The propagation of radio waves: the theory of radio
    waves of low power in the ionosphere and magnetosphere,” First paperback edition.
    New York: Cambridge University Press, 1988.

# Extended help

The set of horizontal field components ``e = (Ex, -Ey, Z₀Hx, Z₀Hy)ᵀ`` can be separated into
an upgoing and downgoing wave, each of which is generally elliptically polarized. A ratio of
the amplitudes of these two waves give a reflection coefficient, except it would only apply
for an incident wave of that particular elliptical polarization. However, the first set of
fields can be linearly combined with a second independent solution for the fields, which
will generally have a different elliptical polarization than the first. Two linear
combinations of the two sets of fields are formed with unit amplitude, linearly polarized
incident waves. The reflected waves then give the components ``R₁₁``, ``R₂₁`` or ``R₁₂``,
``R₂₂`` for the incident wave in the plane of incidence and perpendicular to it,
respectively [Budden1988] pg 552.

The process for determining the reflection coefficient requires resolving the two sets of
fields ``e₁`` and ``e₂`` into the four linearly polarized vacuum modes. The layer of vacuum
can be assumed to be so thin that it does not affect the fields. There will be two upgoing
waves and two downgoing waves, each which has one ``E`` and one ``H`` in the plane of
incidence. If ``f₁, f₂, f₃, f₄`` are the complex amplitudes of the four component waves,
then in matrix notation ``e = Lf`` where ``L`` is the appropriate transformation matrix.

For ``e₁`` and ``e₂``, we can find the corresponding vectors ``f1`` and ``f2`` by
``f1 = L⁻¹e₁``, ``f2 = L⁻¹e₂`` where the two column vectors are partitioned such that
``f1 = (u1, d1)ᵀ`` and ``f2 = (u2, d2)ᵀ`` for upgoing and downgoing 2-element vectors ``u``
and ``d``. From the definition of the reflection coefficient ``R``, ``d = Ru``. Letting
``U = (u1, u2)``, ``D = (d1, d2)``, then ``D = RU`` and the reflection coefficient is
``R = DU⁻¹``. Because the reflection coefficient matrix is a ratio of fields, either ``e₁``
and/or ``e₂`` can be independently multiplied by an arbitrary constant and the value of
``R`` is unaffected.

This function directly computes ``D`` and ``U`` and solves for ``R`` using the right
division operator `R = D/U`.

For additional details, see [Budden1988], chapter 18, section 7.
"""
bookerreflection

function bookerreflection(ea::EigenAngle, e)
    C = ea.cosθ

    # The order of the two upgoing waves doesn't matter. Swapping the first and second
    # columns of `e` will result in the same reflection coefficient matrix.

    D = SMatrix{2,2}(C*e[4,1]-e[1,1], -C*e[2,1]+e[3,1], C*e[4,2]-e[1,2], -C*e[2,2]+e[3,2])
    U = SMatrix{2,2}(C*e[4,1]+e[1,1], -C*e[2,1]-e[3,1], C*e[4,2]+e[1,2], -C*e[2,2]-e[3,2])

    R = D/U

    return R
end

function bookerreflection(ea::EigenAngle, M::SMatrix{3,3})
    e = bookerwavefields(ea, M)
    return bookerreflection(ea, e)
end

"""
    bookerreflection(ea::EigenAngle, M, ::Dθ)

Compute the ionosphere reflection coefficient matrix ``R`` for a sharply bounded
ionosphere with susceptibility tensor `M`, as well as its derivative ``dR/dθ`` returned as
the tuple `(R, dR)`.
"""
function bookerreflection(ea::EigenAngle, M, ::Dθ)
    S, C = ea.sinθ, ea.cosθ

    e, de = bookerwavefields(ea, M, Dθ())

    D = SMatrix{2,2}(C*e[4,1]-e[1,1], -C*e[2,1]+e[3,1], C*e[4,2]-e[1,2], -C*e[2,2]+e[3,2])
    dD = SMatrix{2,2}(-S*e[4,1] + C*de[4,1] - de[1,1], S*e[2,1] - C*de[2,1] + de[3,1],
                      -S*e[4,2] + C*de[4,2] - de[1,2], S*e[2,2] - C*de[2,2] + de[3,2])

    U = SMatrix{2,2}(C*e[4,1]+e[1,1], -C*e[2,1]-e[3,1], C*e[4,2]+e[1,2], -C*e[2,2]-e[3,2])
    dU = SMatrix{2,2}(-S*e[4,1] + C*de[4,1] + de[1,1], S*e[2,1] - C*de[2,1] - de[3,1],
                      -S*e[4,2] + C*de[4,2] + de[1,2], S*e[2,2] - C*de[2,2] - de[3,2])

    R = D/U
    dR = dD/U + D*(-U\dU/U)

    return R, dR
end
