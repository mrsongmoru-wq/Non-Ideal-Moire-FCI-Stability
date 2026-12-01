using Serialization

using TMBGMagneticHybridWannier
using TMBGMagneticHybridWannier.TMBGMagneticHW
using TMBGMagneticHybridWannier.TMBGIdealComponent
using TMBGMagneticHybridWannier.TMBGIdealComponentProjection
using TMBGMagneticHybridWannier.TMBGMagneticHW.TMBGHybridWannier.TMBGZeroField
using TMBGMagneticHybridWannier.TMBGMagneticHW.TMBGHybridWannier.WangContinuum

const CASE_NAME = "tmbg_pq1_20_lg11_smax5"
const LL_MATCHED_FIELD_SIGN = -1
const RECIPROCAL_GRID_SIZE = 11
const MAGNETIC_TRANSLATION_CUTOFF = 5
const ACTIVE_BAND_COUNT = 6

function build_tmbg_magnetic_model(field_sign::Int)
    parameters = TMBGParams(
        1.04,            # twist angle (degrees)
        3,               # source continuum-model shell cutoff
        0.70,            # kappa = w0/w1
        1,               # valley
        -30.0,           # hBN sublattice potential (meV)
        (1, 0, 0),       # hBN acts on the monolayer
        50.0,            # displacement potential (meV)
    )
    continuum_model = build_tmbg_wang(
        parameters;
        lg=RECIPROCAL_GRID_SIZE,
        periodic_G=false,
    )
    return build_magnetic_hw(
        continuum_model,
        FluxSpec(1, 20, field_sign);
        mesh_factor=1,
        nactive=ACTIVE_BAND_COUNT,
        nvec=collect(0:1),
        svec=collect(
            -MAGNETIC_TRANSLATION_CUTOFF:MAGNETIC_TRANSLATION_CUTOFF,
        ),
        gc=4,
    )
end

function validate_cached_model(result::MagneticHWModel, field_sign::Int)
    result.flux.p == 1 || error("Cached flux numerator is not p=1")
    result.flux.q == 20 || error("Cached flux denominator is not q=20")
    result.flux.signB == field_sign ||
        error("Cached hWF field sign differs from the requested sign. Use a different output directory.")
    result.model.lg == RECIPROCAL_GRID_SIZE ||
        error("Cached reciprocal grid is not lg=$RECIPROCAL_GRID_SIZE")
    size(result.hw.WLS, 2) == ACTIVE_BAND_COUNT ||
        error("Cached active-band count is not $ACTIVE_BAND_COUNT")
    result.svec == collect(
        -MAGNETIC_TRANSLATION_CUTOFF:MAGNETIC_TRANSLATION_CUTOFF,
    ) || error(
        "Cached magnetic-translation cutoff is not " *
        "smax=$MAGNETIC_TRANSLATION_CUTOFF",
    )
    return result
end

function write_case_parameters(path::String, field_sign::Int)
    open(path, "w") do io
        println(io, "system=tMBG")
        println(io, "theta_deg=1.04")
        println(io, "kappa=0.70")
        println(io, "displacement_potential_meV=50.0")
        println(io, "hBN_sublattice_potential_meV=-30.0")
        println(io, "flux_p=1")
        println(io, "flux_q=20")
        println(io, "hwf_field_sign=$field_sign")
        println(io, "reciprocal_grid_lg=$RECIPROCAL_GRID_SIZE")
        println(io, "magnetic_translation_smax=$MAGNETIC_TRANSLATION_CUTOFF")
        println(io, "active_band_count=$ACTIVE_BAND_COUNT")
    end
    return path
end

function write_magnetic_spectrum(result::MagneticHWModel, path::String)
    open(path, "w") do io
        println(io, "k1,k2,magnetic_band,energy_meV")
        for i2 in 1:result.l2, i1 in 1:result.l1
            momentum_index = i1 + (i2 - 1) * result.l1
            for band in axes(result.spectrum, 1)
                println(io, join((
                    (i1 - 1) / result.l1,
                    (i2 - 1) / (result.l2 * result.flux.q),
                    band,
                    result.spectrum[band, momentum_index],
                ), ','))
            end
        end
    end
    return path
end

function parse_arguments(args)
    output_directory = nothing
    field_sign = LL_MATCHED_FIELD_SIGN
    i = 1
    while i <= length(args)
        argument = args[i]
        if argument == "--field-sign"
            i < length(args) || error("--field-sign requires -1 or 1")
            i += 1
            parsed = tryparse(Int, args[i])
            parsed in (-1, 1) || error("--field-sign must be -1 or 1")
            field_sign = parsed
        elseif startswith(argument, "-") || !isnothing(output_directory)
            error("Usage: run_tmbg_stability_check.jl [output-directory] [--field-sign -1|1]")
        else
            output_directory = abspath(argument)
        end
        i += 1
    end
    return output_directory, field_sign
end

function main(args=ARGS)
    output_directory, field_sign = parse_arguments(args)
    if isnothing(output_directory)
        repository_root = normpath(joinpath(@__DIR__, ".."))
        case_name = field_sign == 1 ? CASE_NAME : CASE_NAME * "_signm1"
        output_directory = joinpath(repository_root, "results", case_name)
    end
    mkpath(output_directory)
    cache_path = joinpath(output_directory, "magnetic_hw_cache.jls")
    result = if isfile(cache_path)
        println("Reusing magnetic hybrid-Wannier cache: $cache_path")
        validate_cached_model(deserialize(cache_path), field_sign)
    else
        println("Building the tMBG magnetic hybrid-Wannier model with field sign $field_sign")
        built = build_tmbg_magnetic_model(field_sign)
        serialize(cache_path, built)
        built
    end

    parameter_path = write_case_parameters(
        joinpath(output_directory, "case_parameters.txt"), field_sign,
    )
    spectrum_path = write_magnetic_spectrum(
        result,
        joinpath(output_directory, "magnetic_spectrum.csv"),
    )
    target_band = select_isolated_target_band(result)
    geometry = compute_ideal_component(
        result;
        target_band=target_band,
        correction_bands=[target_band - 1],
        reciprocal_shift_periodic=false,
    )
    trace_summary_path, geometry_path = write_trace_condition_results(
        geometry,
        result,
        output_directory,
    )
    overlap_summary_path, overlap_path = write_overlap_diagnostics(
        geometry,
        result,
        output_directory,
    )
    projection = write_ideal_component_projection(
        result,
        joinpath(output_directory, "ideal_component_projection");
        target_band=target_band,
    )

    println("parameters=$parameter_path")
    println("magnetic_spectrum=$spectrum_path")
    println("trace_condition_summary=$trace_summary_path")
    println("quantum_geometry=$geometry_path")
    println("overlap_summary=$overlap_summary_path")
    println("overlap_diagnostics=$overlap_path")
    println("momentum_resolved_projection=$(projection.momentum_weights)")
    println("projection_summary=$(projection.summary)")
    println(read(trace_summary_path, String))
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
