"""
    readlog(file)

Read standard LWPC `.log` files and return `distance`, `amplitude`, and `phase` vectors.

The amplitude and phase at the receiver is not returned by this function.
"""
function readlog(file)
    # Search for first and last line of data
    lines = readlines(file)
    firstdataline = findfirst(startswith.(lines, "  dist   amplitude  phase")) + 1
    lastdataline = findfirst(startswith.(lines, "nc nrpt bearng")) - 1
    numdatalines = lastdataline - firstdataline + 1

    # Read log file
    raw = CSV.File(file; skipto=firstdataline, limit=numdatalines,
                   delim=' ', ignorerepeated=true, header=false,
                   on_error=:collect, ntasks=1)

    # Stack the columns together
    dist = vcat(raw.Column1, raw.Column4, raw.Column7)
    amplitude = vcat(raw.Column2, raw.Column5, raw.Column8)
    phase = vcat(raw.Column3, raw.Column6, raw.Column9)

    # Clean up end of the last column
    delidxs = ismissing.(dist)  # assuming these are at the end
    delidxs[findfirst(delidxs)-1] = true  # last valid entry is at receiver distance
    deleteat!(dist, delidxs)
    deleteat!(amplitude, delidxs)
    deleteat!(phase, delidxs)

    # If phase gets above 9999 deg in log file, there is no space between amplitude and phase
    if count(ismissing.(amplitude)) != count(ismissing.(phase))
        for i in eachindex(phase)
            if ismissing(phase[i])
                phase[i] = parse(Float64, amplitude[i][end-9:end])  # phase is 10000.0000
                amplitude[i] = parse(Float64, amplitude[i][1:end-10])
            end
        end
        # Other elements in the same column will also be string type
        for i in eachindex(amplitude)
            if amplitude[i] isa String
                amplitude[i] = parse(Float64, amplitude[i])
            end
        end
    end

    return dist, amplitude, phase
end

"""
    isroot(x; atol=1e-2)

Return `true` if `x` is approximately equal to 0 with the absolute tolerance `atol`.
"""
isroot(x; atol=1e-2, kws...) = isapprox(x, 0; atol=atol, kws...)

# Cache of mode searches keyed by the segment definition, to avoid repeating identical
# `findmodes` calls across tests.
const SEGMENT_MODES = Dict{Any,Vector{EigenAngle}}()

function modes_for(key, wvg, frequency)
    return get!(SEGMENT_MODES, key) do
        f = Frequency(frequency)
        findmodes(PhysicalModeEquation(f, wvg), LMP.defaultmesh(f))
    end
end

# Mode searches for each segment of an `ExponentialInput` or `TableInput`, as a vector of
# `Vector{EigenAngle}` suitable for passing to `buildrun` / `propagate`.
function input_modes(s::ExponentialInput)
    return [let
        i = i
        key = (:exponential, s.frequency, s.b_mags[i], s.b_dips[i], s.b_azs[i],
               s.ground_epsrs[i], s.ground_sigmas[i], s.hprimes[i], s.betas[i])
        bfield = BField(s.b_mags[i], s.b_dips[i], s.b_azs[i])
        species = Species(QE, ME, z -> waitprofile(z, s.hprimes[i], s.betas[i];
                                                    cutoff_low=40e3),
                          electroncollisionfrequency)
        ground = Ground(s.ground_epsrs[i], s.ground_sigmas[i])
        modes_for(key, HomogeneousWaveguide(bfield, species, ground), s.frequency)
    end for i in eachindex(s.segment_ranges)]
end

function input_modes(s::TableInput)
    return [let
        i = i
        key = (:table, s.frequency, s.b_mags[i], s.b_dips[i], s.b_azs[i],
               s.ground_epsrs[i], s.ground_sigmas[i], s.density[i], s.collision_frequency[i])
        bfield = BField(s.b_mags[i], s.b_dips[i], s.b_azs[i])
        ditp = interpolate(s.altitude, s.density[i], FritschButlandMonotonicInterpolation())
        citp = interpolate(s.altitude, s.collision_frequency[i],
                           FritschButlandMonotonicInterpolation())
        species = Species(QE, ME, extrapolate(ditp, Flat()), extrapolate(citp, Flat()))
        ground = Ground(s.ground_epsrs[i], s.ground_sigmas[i])
        modes_for(key, HomogeneousWaveguide(bfield, species, ground), s.frequency)
    end for i in eachindex(s.segment_ranges)]
end

input_modes(s::BatchInput) = [input_modes(input) for input in s.inputs]
