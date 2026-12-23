#==
Functions related to running and saving LMP through JSON and other files.
==#

function jsonsafe!(v)
    for i in eachindex(v)
        if isnan(v[i]) || isinf(v[i])
            v[i] = 0
        end
    end
end

"""
    Input

Abstract supertype for structs carrying information to be input to the model.
"""
abstract type Input end

"""
    ExponentialInput

Type for Wait and Spies (1964) exponential ionosphere profiles defined by [`waitprofile`](@ref).
The [`electroncollisionfrequency`](@ref) is used for the electron-neutral collision frequency
profile.

- The electron density profile begins at 40 km altitude and extends to 110 km.
- The transmitter power defaults to 1 kW, if not otherwise specified.

# Fields

- `name::String`
- `description::String`
- `datetime::DateTime`
- `segment_ranges::Vector{Float64}`: distance from transmitter to the beginning of each
    `HomogeneousWaveguide` segment in meters.
- `hprimes::Vector{Float64}`: Wait's ``h′`` parameter for each `HomogeneousWaveguide` segment.
- `betas::Vector{Float64}`: Wait's ``β`` parameter for each `HomogeneousWaveguide` segment.
- `b_mags::Vector{Float64}`: magnetic field magnitude for each `HomogeneousWaveguide` segment.
- `b_dips::Vector{Float64}`: magnetic field dip angles in radians for each
    `HomogeneousWaveguide` segment.
- `b_azs::Vector{Float64}`: magnetic field azimuth in radians "east" of the propagation
    direction for each `HomogeneousWaveguide` segment.
- `ground_sigmas::Vector{Float64}`: ground conductivity in Siemens per meter for each
    `HomogeneousWaveguide` segment.
- `ground_epsrs::Vector{Int}`: ground relative permittivity for each `HomogeneousWaveguide`
    segment.
- `frequency::Float64`: transmitter frequency in Hertz.
- `power::Float64`: transmitter power in Watts.
- `fieldcomponent::Fields.Field`: field component(s) sampled at `output_ranges` (default is `Fields.Ez`).
- `output_ranges::Vector{Float64}`: distances from the transmitter at which the field will
    be calculated.
"""
@noarg mutable struct ExponentialInput <: Input
    name::String
    description::String
    datetime::DateTime

    # All units SI
    segment_ranges::Vector{Float64}
    hprimes::Vector{Float64}
    betas::Vector{Float64}
    b_mags::Vector{Float64}
    b_dips::Vector{Float64}
    b_azs::Vector{Float64}
    ground_sigmas::Vector{Float64}
    ground_epsrs::Vector{Int}
    frequency::Float64 = NaN
    power::Float64 = 1000.0
    fieldcomponent::Fields.Field = Fields.Ez
    output_ranges::Vector{Float64}
end

"""
    TableInput <: Input

# Fields

- `name::String`
- `description::String`
- `datetime::DateTime`
- `segment_ranges::Vector{Float64}`: distance from transmitter to the beginning of each
    `HomogeneousWaveguide` segment in meters.
- `altitude::Vector{Float64}`: altitude above ground in meters for which the `density` and
    `collision_frequency` profiles are specified.
- `density::Vector{Float64}`: electron density at each `altitude` in ``m⁻³``.
- `collision_frequency::Vector{Float64}`: electron-ion collision frequency at each
    `altitude` in ``s⁻¹``.
- `b_dips::Vector{Float64}`: magnetic field dip angles in radians for each
    `HomogeneousWaveguide` segment.
- `b_azs::Vector{Float64}`: magnetic field azimuth in radians "east" of the propagation
    direction for each `HomogeneousWaveguide` segment.
- `ground_sigmas::Vector{Float64}`: ground conductivity in Siemens per meter for each
    `HomogeneousWaveguide` segment.
- `ground_epsrs::Vector{Int}`: ground relative permittivity for each `HomogeneousWaveguide`
    segment.
- `frequency::Float64`: transmitter frequency in Hertz.
- `power::Float64`: transmitter power in Watts.
- `fieldcomponent::Fields.Field`: field component(s) sampled at `output_ranges`
- `output_ranges::Vector{Float64}`: distances from the transmitter at which the field will
    be calculated.
"""
@noarg mutable struct TableInput <: Input
    name::String
    description::String
    datetime::DateTime

    # All units SI
    segment_ranges::Vector{Float64}
    altitude::Vector{Float64}
    density::Vector{Vector{Float64}} = [Vector{Float64}()]
    collision_frequency::Vector{Vector{Float64}} = [Vector{Float64}()]
    b_mags::Vector{Float64}
    b_dips::Vector{Float64}
    b_azs::Vector{Float64}
    ground_sigmas::Vector{Float64}
    ground_epsrs::Vector{Int}
    frequency::Float64 = NaN
    power::Float64 = 1000.0
    fieldcomponent::Fields.Field = Fields.Ez
    output_ranges::Vector{Float64}
end

"""
    BatchInput{T} <: Input

A collection of `inputs` with a batch `name`, `description`, and `datetime`.
"""
@noarg mutable struct BatchInput{T} <: Input
    name::String
    description::String
    datetime::DateTime

    inputs::Vector{T}
end
BatchInput() = BatchInput{Any}()

"""
    Output

Abstract supertype for structs containing information to be output from the model.
"""
abstract type Output end

"""
    BasicOutput <: Output

# Fields

- `name::String`
- `description::String`
- `datetime::DateTime`
- `output_ranges::Vector{Float64}`
- `amplitude::Vector{Float64}`
- `phase::Vector{Float64}`
"""
@noarg mutable struct BasicOutput <: Output
    name::String
    description::String
    datetime::DateTime

    output_ranges::Vector{Float64}
    amplitude::Vector{Float64}
    phase::Vector{Float64}
end


"""
    FieldsOutput <: Output

Multi-component version of BasicOutput: amplitude[i] and phase[i] are the curves for fieldcomponents[i]

# Fields

- `name::String`
- `description::String`
- `datetime::DateTime`
- `fieldcomponents::Vector{Fields.Field}`
- `output_ranges::Vector{Float64}`
- `amplitude::Vector{Vector{Float64}}`
- `phase::Vector{Vector{Float64}}`
"""
@noarg mutable struct FieldsOutput <: Output
    name::String
    description::String
    datetime::DateTime
    fieldcomponents::Vector{Fields.Field}
    output_ranges::Vector{Float64}
    amplitude::Vector{Vector{Float64}}
    phase::Vector{Vector{Float64}}
end

"""
    BatchOutput{T} <: Output

A collection of `outputs` with a batch `name`, `description`, and `datetime`.

See also: [`BatchInput`](@ref)
"""
@noarg mutable struct BatchOutput{T} <: Output
    name::String
    description::String
    datetime::DateTime

    outputs::Vector{T} = Vector{T}()
end
BatchOutput() = BatchOutput{Any}()
jsonsafe!(s::BatchOutput) = jsonsafe!(s.outputs)
jsonsafe!(v::AbstractVector{<:AbstractVector}) = foreach(jsonsafe!, v)


"""
    buildoutput(s::Input, amp, phase)

Return a `BasicOutput` when `s.fieldcomponent` is a single component, or a `FieldsOutput`
when it is a multi-component field (`Fields.E`, `Fields.H`, `Fields.EH`).
"""
function buildoutput(s, amp, phase)
    if numcomponents(s.fieldcomponent) == 1
        output = BasicOutput()
        output.amplitude = amp
        output.phase = phase
    else
        output = FieldsOutput()
        output.fieldcomponents = components(s.fieldcomponent)
        output.amplitude = [collect(c) for c in eachcol(amp)]
        output.phase = [collect(c) for c in eachcol(phase)]
    end

    output.name = s.name
    output.description = s.description
    output.datetime = Dates.now()
    output.output_ranges = s.output_ranges

    jsonsafe!(output.amplitude)
    jsonsafe!(output.phase)

    return output
end

"""
    consistentfieldcomponents(s::BatchInput)

Return `true` if every input in `s` samples the same `fieldcomponent`. A consistent batch
produces a concretely-typed `BatchOutput{BasicOutput}` or `BatchOutput{FieldsOutput}`.
"""
function consistentfieldcomponents(s::BatchInput)
    (isdefined(s, :inputs) && !isempty(s.inputs)) || return false
    fc = first(s.inputs).fieldcomponent
    return all(i -> i.fieldcomponent == fc, s.inputs)
end

# Output eltype for a (consistent) batch
batchoutputtype(s::BatchInput) =
    numcomponents(first(s.inputs).fieldcomponent) == 1 ? BasicOutput : FieldsOutput

"""
    iscomplete(s)

Return `true` if input or output struct `s` is completely defined, otherwise return `false`.
"""
function iscomplete(s)
    for fn in fieldnames(typeof(s))
        isdefined(s, fn) || return false
    end
    return true
end

function iscomplete(s::BatchInput)
    isdefined(s, :inputs) || return false
    for i in eachindex(s.inputs)
        iscomplete(s.inputs[i]) || return false
    end
    return true
end

function iscomplete(s::BatchOutput)
    isdefined(s, :outputs) || return false
    for i in eachindex(s.outputs)
        iscomplete(s.outputs[i]) || return false
    end
    return true
end

"""
    validlengths(s)

Check if field lengths of input `s` match their number of segments.
"""
validlengths

function validlengths(s::ExponentialInput)
    numsegments = length(s.segment_ranges)
    checkfields = (:hprimes, :betas, :b_mags, :b_dips, :b_azs, :ground_sigmas,
        :ground_epsrs)
    for field in checkfields
        length(getfield(s, field)) == numsegments || return false
    end
    return true
end

function validlengths(s::TableInput)
    numsegments = length(s.segment_ranges)
    checkfields = (:b_mags, :b_dips, :b_azs, :ground_sigmas, :ground_epsrs)
    for field in checkfields
        length(getfield(s, field)) == numsegments || return false
    end

    numaltitudes = length(s.altitude)
    matrixfields = (:density, :collision_frequency)
    for field in matrixfields
        v = getfield(s, field)
        length(v) == numsegments || return false
        for i = 1:numsegments
            length(v[i]) == numaltitudes || return false
        end
    end

    return true
end

function validlengths(s::BatchInput)
    isdefined(s, :inputs) || return false
    for i in eachindex(s.inputs)
        validlengths(s.inputs[i]) || return false
    end
    return true
end

"""
    parse(file)

Parse a JSON file compatible with `Input` or `Output` types.
"""
function parse(file)
    # More to less specific
    types = (ExponentialInput, TableInput,
        BatchInput{ExponentialInput}, BatchInput{TableInput}, BatchInput{Any},
        BasicOutput, FieldsOutput,
        BatchOutput{BasicOutput}, BatchOutput{FieldsOutput}, BatchOutput{Any})

    errors = []
    for t in types
        filecontents = try
            parse(file, t)
        catch e
            push!(errors, t => e)
            nothing
        end
        isnothing(filecontents) || return filecontents
    end

    msg = "\"$file\" could not be matched to a valid format."
    isempty(errors) || (msg *= "\nErrors encountered per format:\n" *
        join(("  $t: $(sprint(showerror, e))" for (t, e) in errors), "\n"))
    error(msg)
end

function parse(file, t::Type{<:Input})
    matched = false

    # To clarify the syntax here, `filecontents` is what is returned from inside
    # the `do` block; the JSON contents or `nothing`
    filecontents = open(file, "r") do f
        s = JSON.parse(f, t)
        if iscomplete(s) && validlengths(s)
            matched = true
            return s
        end
    end

    return matched ? filecontents : nothing
end

function parse(file, t::Type{<:Output})
    matched = false

    # To clarify the syntax here, `filecontents` is what is returned from inside
    # the `do` block; the JSON contents or `nothing`
    filecontents = open(file, "r") do f
        s = JSON.parse(f, t)
        if iscomplete(s)
            matched = true
            return s
        end
    end

    return matched ? filecontents : nothing
end

"""
    buildwaveguide(s::ExponentialInput, i)

Return `HomogeneousWaveguide` from the `i`th entry in each field of `s`.
"""
function buildwaveguide(s::ExponentialInput, i)
    bfield = BField(s.b_mags[i], s.b_dips[i], s.b_azs[i])
    species = Species(QE, ME, z -> waitprofile(z, s.hprimes[i], s.betas[i]; cutoff_low=40e3),
                      electroncollisionfrequency)
    ground = Ground(s.ground_epsrs[i], s.ground_sigmas[i])
    return HomogeneousWaveguide(bfield, species, ground, s.segment_ranges[i])
end

"""
    buildwaveguide(s::TableInput, i)

Return `HomogeneousWaveguide` from the `i`th entry in each field of `s` with a
FritschButland monotonic interpolation over `density` and `collision_frequency`.

Outside of `s.altitude` the nearest `s.density` or `s.collision_frequency` is used.
"""
function buildwaveguide(s::TableInput, i)
    bfield = BField(s.b_mags[i], s.b_dips[i], s.b_azs[i])

    ditp = interpolate(s.altitude, s.density[i], FritschButlandMonotonicInterpolation())
    citp = interpolate(s.altitude, s.collision_frequency[i], FritschButlandMonotonicInterpolation())

    density_itp = extrapolate(ditp, Flat())
    collision_itp = extrapolate(citp, Flat())
    species = Species(QE, ME, density_itp, collision_itp)
    ground = Ground(s.ground_epsrs[i], s.ground_sigmas[i])
    return HomogeneousWaveguide(bfield, species, ground, s.segment_ranges[i])
end

"""
    buildrun(s::ExponentialInput; modes=nothing, mesh=nothing, unwrap=true, params=LMPParams())
    buildrun(s::TableInput; modes=nothing, mesh=nothing, unwrap=true, params=LMPParams())
    buildrun(s::BatchInput; modes=nothing, mesh=nothing, unwrap=true, params=LMPParams())

Build LMP structs from an `Input` and run `LMP`.

Precomputed `modes` may be provided, matching what `propagate` accepts: a `Vector{EigenAngle}`
for a homogeneous waveguide or a vector of `Vector{EigenAngle}` for a segmented waveguide.

For `TableInput`s, a FritschButland monotonic interpolation is performed over `density` and
`collision_frequency`.
"""
buildrun

function buildrun(s::ExponentialInput; modes=nothing, mesh=nothing, unwrap=true,
    params=LMPParams())
    if length(s.segment_ranges) == 1
        # HomogeneousWaveguide
        bfield = BField(only(s.b_mags), only(s.b_dips), only(s.b_azs))
        species = Species(QE, ME, z -> waitprofile(z, only(s.hprimes), only(s.betas);
                                                   cutoff_low=40e3),
                          electroncollisionfrequency)
        ground = Ground(only(s.ground_epsrs), only(s.ground_sigmas))
        waveguide = HomogeneousWaveguide(bfield, species, ground)

        tx = Transmitter(s.frequency, s.power)
        rx = GroundSampler(s.output_ranges, s.fieldcomponent)
    else
        # SegmentedWaveguide
        waveguide = SegmentedWaveguide([buildwaveguide(s, i) for i in
                                        eachindex(s.segment_ranges)])
        tx = Transmitter(s.frequency, s.power)
        rx = GroundSampler(s.output_ranges, s.fieldcomponent)
    end

    _, amp, phase = propagate(waveguide, tx, rx; modes=modes, mesh=mesh, unwrap=unwrap,
                              params=params)

    return buildoutput(s, amp, phase)
end

function buildrun(s::TableInput; modes=nothing, mesh=nothing, unwrap=true,
    params=LMPParams())

    if length(s.segment_ranges) == 1
        # HomogeneousWaveguide
        bfield = BField(only(s.b_mags), only(s.b_dips), only(s.b_azs))

        ditp = interpolate(s.altitude, only(s.density), FritschButlandMonotonicInterpolation())
        citp = interpolate(s.altitude, only(s.collision_frequency), FritschButlandMonotonicInterpolation())

        density_itp = extrapolate(ditp, Flat())
        collision_itp = extrapolate(citp, Flat())
        species = Species(QE, ME, density_itp, collision_itp)
        ground = Ground(only(s.ground_epsrs), only(s.ground_sigmas))
        waveguide = HomogeneousWaveguide(bfield, species, ground)

        tx = Transmitter(s.frequency, s.power)
        rx = GroundSampler(s.output_ranges, s.fieldcomponent)
    else
        # SegmentedWaveguide
        waveguide = SegmentedWaveguide([buildwaveguide(s, i) for i in eachindex(s.segment_ranges)])
        tx = Transmitter(s.frequency, s.power)
        rx = GroundSampler(s.output_ranges, s.fieldcomponent)
    end

    _, amp, phase = propagate(waveguide, tx, rx; modes=modes, mesh=mesh, unwrap=unwrap,
                              params=params)

    return buildoutput(s, amp, phase)
end

function buildrun(s::BatchInput; modes=nothing, mesh=nothing, unwrap=true, params=LMPParams())

    consistentfieldcomponents(s) || throw(ArgumentError(
        "all inputs in a BatchInput must sample the same fieldcomponent"))

    batch = BatchOutput{batchoutputtype(s)}()
    batch.name = s.name
    batch.description = s.description
    batch.datetime = Dates.now()

    @progress name = "Batch inputs" for i in eachindex(s.inputs)
        input_modes = isnothing(modes) ? nothing : modes[i]
        output = buildrun(s.inputs[i]; modes=input_modes, mesh=mesh, unwrap=unwrap,
                          params=params)
        push!(batch.outputs, output)
    end

    return batch
end

"""
    buildrunsave(outfile, s::BatchInput; modes=nothing, append=false, mesh=nothing, unwrap=true, params=LMPParams())

Similar to `buildrun`, except it saves results into `outfile` as `s` is processed.

Precomputed `modes` may be provided as for `buildrun`: a vector with one element per input
in `s` (each itself a mode vector, or a vector of mode vectors for a segmented waveguide).

If `append=true`, this function parses `outfile` for preexisting results and only runs the
remaining scenarios in `s`. Otherwise, a new `BatchOutput` is created.
"""
function buildrunsave(outfile, s::BatchInput; modes=nothing, append=false, mesh=nothing,
    unwrap=true, params=LMPParams())

    consistentfieldcomponents(s) || throw(ArgumentError(
        "all inputs in a BatchInput must sample the same fieldcomponent"))
    T = batchoutputtype(s)

    if append && isfile(outfile)
        batch = open(outfile, "r") do f
            JSON.parse(f, BatchOutput{T})
        end
    else
        batch = BatchOutput{T}()
        batch.name = s.name
        batch.description = s.description
        batch.datetime = Dates.now()
    end

    skip = false
    @progress name="Batch inputs" for i in eachindex(s.inputs)
        name = s.inputs[i].name

        # Check if this case has already been run (useful for append)
        for o in eachindex(batch.outputs)
            if name == batch.outputs[o].name
                skip = true
                break
            end
        end
        if skip
            skip = false
            continue
        end

        input_modes = isnothing(modes) ? nothing : modes[i]
        output = buildrun(s.inputs[i]; modes=input_modes, mesh=mesh, unwrap=unwrap,
                          params=params)
        push!(batch.outputs, output)

        json_str = JSON.json(batch)

        open(outfile, "w") do f
            write(f, json_str)
        end
    end

    return batch
end
