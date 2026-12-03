
using Test
using SolidStateDetectors
using LegendSimflow
using LinearAlgebra  # for norm
using PropDicts
using Unitful
using LegendDataManagement

@testset "build_simulation_grid_axis" begin
    T = Float64
    boundary = 10.0
    grid_step = 1.0

    axis = build_simulation_grid_axis(boundary, grid_step)

    tol = SolidStateDetectors.ConstructiveSolidGeometry.csg_default_tol(T)
    offset = 2 * tol

    @test isa(axis, Vector{T})

    # Check extended boundary points
    @test axis[1] ≈ -offset
    @test axis[end] ≈ boundary + offset

    # Interior points lie strictly within (0, boundary)
    interior = axis[2:(end - 1)]
    @test all(x -> x > 0, interior)
    @test all(x -> x < boundary, interior)

    # Interior spacing is uniform
    steps = diff(interior)
    @test all(isapprox.(steps, steps[1]))

    # Grid step is close to requested value (up to rounding)
    @test isapprox(steps[1], grid_step; rtol = 1e-12)
end

@testset "load_detector_metadata" begin

    meta = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "tests", "dummyprod", "inputs"))

    det = "V99000A"
    opv_val = 4200.0

    meta_dict, xtal, opv = load_detector_metadata(meta, det, opv_val)

    @test isa(xtal, PropDict)
    @test isa(meta_dict, PropDict)

    @test opv_val == opv

    # test with no opv
    meta_dict, xtal, opv = load_detector_metadata(meta, det)

    @test isa(xtal, PropDict)
    @test isa(meta_dict, PropDict)

    # opv should be read from metadata and match provided value
    @test opv == Float32(meta_dict.characterization.l200_site.recommended_voltage_in_V)

    # the crystal metadata curve is kept when present
    default_curve = ["linear_boule", "a=5", "b=0.1"]
    _, xtal, _ = load_detector_metadata(meta, det, opv_val, default_impurity_curve = default_curve)
    @test xtal.impurity_curve.model == "linear_exponential_boule"

    # without a crystal file the default curve is used, with the boule origin at
    # the top face of the detector
    mktempdir() do tmp
        diodes = joinpath(tmp, "hardware", "detectors", "germanium", "diodes")
        mkpath(diodes)
        cp(joinpath(meta, "hardware", "detectors", "germanium", "diodes", "$det.yaml"), joinpath(diodes, "$det.yaml"))

        meta_dict, xtal, _ = load_detector_metadata(tmp, det, opv_val, default_impurity_curve = default_curve)
        @test xtal.impurity_curve.model == "linear_boule"
        @test xtal.impurity_curve.parameters.a == 5.0
        @test xtal.impurity_curve.parameters.b == 0.1
        @test xtal.slices.A.detector_offset_in_mm == meta_dict.geometry.height_in_mm

        # the impurity density is highest at the p+ contact (z = 0)
        sim = Simulation{Float64}(LegendData, meta_dict, xtal, HPGeEnvironment("LAr", 87.0u"K"))
        rho(z) = SolidStateDetectors.get_impurity_density(
            sim.detector.semiconductor.impurity_density_model,
            CartesianPoint{Float64}(0, 0, z)
        )
        @test abs(rho(0.0)) > abs(rho(0.07))

        # a crystal curve marked invalid is replaced by the default
        crystals = joinpath(tmp, "hardware", "detectors", "germanium", "crystals")
        mkpath(crystals)
        xtal_text = read(joinpath(meta, "hardware", "detectors", "germanium", "crystals", "V99000.yaml"), String)
        for text in (
            replace(xtal_text, "status: valid" => "status: invalid"),
            replace(xtal_text, "impurity_measurements:" => "impurity_measurements:\n  status: invalid")
        )
            write(joinpath(crystals, "V99000.yaml"), text)
            _, xtal, _ = load_detector_metadata(tmp, det, opv_val, default_impurity_curve = default_curve)
            @test xtal.impurity_curve.model == "linear_boule"
        end

        # a valid crystal curve, or one without status, is kept
        write(joinpath(crystals, "V99000.yaml"), replace(xtal_text, r"\n\s*status: valid" => ""))
        _, xtal, _ = load_detector_metadata(tmp, det, opv_val, default_impurity_curve = default_curve)
        @test xtal.impurity_curve.model != "linear_boule"
    end

end

@testset "set_impurity_curve!" begin
    meta = PropDict(Dict(:production => PropDict(Dict(:slice => "B"))))
    xtal = PropDict(Dict(:impurity_curve => PropDict(Dict(:model => "constant_boule"))))
    set_impurity_curve!(xtal, meta, "linear_boule", Dict("a" => 5, "b" => 0.1), 80)

    @test xtal.impurity_curve.model == "linear_boule"
    @test xtal.impurity_curve.parameters.a === 5.0
    @test xtal.impurity_curve.corrections.scale == 1.0
    @test xtal.slices.B.detector_offset_in_mm == 80
end

@testset "impurity_curves" begin

    impurity_curves = adjust_impurity_pars(PropDict(:a => 1, :b => 5), 2.0)

    @test impurity_curves isa PropDict

    # the constant term a is preserved, b is scaled by (1 + slope)
    @test impurity_curves.a == 1.0
    @test impurity_curves.b == 15.0

    # check that the original curve are not modified
    input = PropDict(:a => 1, :b => 5, :n => 2, :l => 3, :m=>4)
    impurity_curves = adjust_impurity_pars(input, 2.0)

    @test impurity_curves isa PropDict
    @test input.a == 1.0
    @test input.b == 5.0
    @test input.n == 2.0
    @test input.l == 3.0
    @test input.m == 4.0


end

@testset "map_generation" begin
    meta_path = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "tests", "dummyprod", "inputs"))
    det = "V99000A"
    opv_val = 4200.0
    T = Float64
    refinement_limits = [0.2, 0.1, 0.05, 0.02, 0.01]

    meta, xtal, opv = load_detector_metadata(meta_path, det, opv_val)

    sim, info = setup_hpge_simulation(meta_path, meta, xtal, opv, T, refinement_limits, threshold = 20000)

    @test isa(sim, Simulation{T})
    @test isa(sim.detector.semiconductor.charge_drift_model, ADL2016ChargeDriftModel)
    @test isa(sim.detector.semiconductor.charge_drift_model.temperaturemodel, PowerLawTemperatureModel)
    @test sim.detector.semiconductor.charge_drift_model.temperaturemodel.reference_temperature == T(87)

    @test info isa Dict
    @test haskey(info, :impurity_scaling_factor)
    @test haskey(info, :simulated_depletion_voltage_raw_in_V)
    @test haskey(info, :simulated_depletion_voltage_in_V)
    @test haskey(info, :measured_depletion_voltage_in_V)
    # depletion voltages are serialization-ready plain numbers (Unitful stripped)
    @test info[:simulated_depletion_voltage_in_V] isa Real
    @test info[:simulated_depletion_voltage_raw_in_V] isa Real

    # test valid spawn pos
    # Candidate positions include one valid and one invalid
    spawn_positions =
        [CartesianPoint(T(20/1000.0), T(0.0), T(-5/1000.0)), CartesianPoint(T(20/1000.0), T(0.5/1000.0), T(5/1000.0))]

    # Test that the valid position is returned
    pos = find_valid_spawn_position(2, spawn_positions, sim.detector; verbose = false)
    @test pos == spawn_positions[2]

    pos = find_valid_spawn_position(1, spawn_positions, sim.detector; verbose = false)
    @test pos == spawn_positions[2]

    dt_map = compute_drift_time_map(sim, meta, T, 0.0, 10/1000.0, 0)

    @test hasproperty(dt_map, :drift_time_000_deg)
    @test hasproperty(dt_map, :r)
    @test hasproperty(dt_map, :z)

    @test size(dt_map.drift_time_000_deg) == (length(dt_map.z), length(dt_map.r))

    wf_map = compute_ideal_pulse_shape_lib(sim, meta, T, 0.0, false, 10/1000.0, 0)

    @test hasproperty(wf_map, :waveform_000_deg)
    @test hasproperty(wf_map, :r)
    @test hasproperty(wf_map, :z)
    @test hasproperty(wf_map, :dt)
    @test wf_map.dt == 1.0 .* u"ns"

    @test size(wf_map.waveform_000_deg) == (5000, length(wf_map.z), length(wf_map.r))

end

@testset "extend_drift_time_map" begin
    # 3×3 drift map with NaN at corners; interior values are finite
    drift_map = [
        NaN 2.0 NaN
        1.0 3.0 4.0
        NaN 5.0 NaN
    ]
    row_axis = [0.0, 1.0, 2.0] * u"m"
    col_axis = [0.0, 1.0, 2.0] * u"m"

    result = extend_drift_time_map(drift_map, row_axis, col_axis; layers = 1)

    # Return value is a NamedTuple with the expected fields
    @test result isa NamedTuple
    @test hasproperty(result, :drift_map)
    @test hasproperty(result, :row_axis)
    @test hasproperty(result, :col_axis)

    # With layers=1: rows extended on both sides (+2 total), cols on high side only (+1)
    @test size(result.drift_map) == (5, 4)
    @test length(result.row_axis) == 5
    @test length(result.col_axis) == 4

    # Original non-NaN values are preserved (original data placed at rows 2:4, cols 1:3)
    @test result.drift_map[3, 2] ≈ 3.0  # original centre value

    # NaN corner at original [1,1] (work_map[2,1]) has non-NaN neighbours and is filled in
    @test !isnan(result.drift_map[2, 1])
end

@testset "extend_pulse_shape_lib" begin
    # 3×3 spatial grid (same NaN pattern as the drift time map test) with a
    # 2-sample constant waveform per pixel; missing pixels hold NaN waveforms
    wf_cube = fill(NaN, 2, 3, 3)
    present = Dict(
        (1, 2) => 2.0,
        (2, 1) => 1.0, (2, 2) => 3.0, (2, 3) => 4.0,
        (3, 2) => 5.0
    )
    for ((row, col), val) in present
        wf_cube[:, row, col] .= val
    end

    row_axis = [0.0, 1.0, 2.0] * u"m"
    col_axis = [0.0, 1.0, 2.0] * u"m"

    result = extend_pulse_shape_lib(wf_cube, row_axis, col_axis; layers = 1)

    # Return value is a NamedTuple with the expected fields
    @test result isa NamedTuple
    @test hasproperty(result, :waveform)
    @test hasproperty(result, :row_axis)
    @test hasproperty(result, :col_axis)

    # With layers=1: rows extended on both sides (+2), cols on high side only
    # (+1); the time axis is unchanged
    @test size(result.waveform) == (2, 5, 4)
    @test length(result.row_axis) == 5
    @test length(result.col_axis) == 4

    # Original centre waveform is preserved (original data placed at rows 2:4, cols 1:3)
    @test result.waveform[:, 3, 2] ≈ [3.0, 3.0]  # original centre value

    # NaN corner at original [1,1] (waveform[:, 2, 1]) has present neighbours
    # (1.0, 2.0, 3.0) and is filled with their element-wise mean
    @test !any(isnan, result.waveform[:, 2, 1])
    @test result.waveform[:, 2, 1] ≈ [2.0, 2.0]
end
