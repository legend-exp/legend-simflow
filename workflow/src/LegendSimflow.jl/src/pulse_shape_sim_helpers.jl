# Copyright (C) 2025 Luigi Pertoldi <gipert@pm.me>,
#                    Toby Dixon <toby.dixon.23@ucl.ac.uk> and
#                    David Hervas <david.hervas@tum.de>
#
# This program is free software: you can redistribute it and/or modify it under
# the terms of the GNU Lesser General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option) any
# later version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more
# details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# Imports needed by this library (not needed in main script)
using SolidStateDetectors
using Unitful
using Base.Threads
using LinearAlgebra
using LegendDataManagement
using Printf
using PropDicts

# 8-connectivity neighbor offsets for map extension
const NEIGHBOR_OFFSETS_8CONN = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


"""
    load_detector_metadata(meta_path::String, det::String, opv_val::Union{Real, Nothing} = nothing;
                           default_impurity_curve = String[])

Load detector and crystal metadata from legend-metadata, and set the operational voltage.
The crystal metadata is read with [`load_crystal_metadata`](@ref).

# Arguments
- `meta_path`: Path to legend-metadata
- `det`: HPGe detector name (e.g. "V03422A")
- `opv_val`: Operational voltage in V. If `nothing`, the value from metadata is used.
- `default_impurity_curve`: Fallback impurity curve, see [`load_crystal_metadata`](@ref).

# Returns
- `Tuple`: `(meta, xtal, opv_val)` where `meta` is the detector metadata (PropDict),
  `xtal` is the crystal metadata (PropDict), and `opv_val` is the operational voltage
  in V (as provided, or the metadata value as Float32)
"""
function load_detector_metadata(meta_path::String, det::String, opv_val::Union{Real,Nothing} = nothing;
    default_impurity_curve::AbstractVector{<:AbstractString} = String[])

    meta = readprops("$meta_path/hardware/detectors/germanium/diodes/$det.yaml")

    if isnothing(opv_val)
        opv_val = Float32(meta.characterization.l200_site.recommended_voltage_in_V)
        @info "No OPV provided. Using metadata default: $opv_val V"
    else
        @info "Using user-provided OPV: $opv_val V"
    end
    meta.characterization.l200_site.recommended_voltage_in_V = opv_val

    xtal = load_crystal_metadata(meta_path, meta, default_impurity_curve = default_impurity_curve)

    return meta, xtal, opv_val
end


"""
    load_crystal_metadata(meta_path::String, meta::PropDict; default_impurity_curve = String[])

Load the crystal metadata of the detector with metadata `meta`.

The curve given in `default_impurity_curve` replaces the crystal impurity curve
when there is no crystal file, the crystal file has no `impurity_curve` or no
entry for the detector slice, or `slices[slice].status` or
`impurity_measurements.status` is `invalid`. A missing `status` counts as valid.
It has the form `["linear_boule", "a=5", "b=0.1"]`: a crystal-metadata impurity
model followed by its parameters, in units of 1e9 cm^-3 and mm. The boule
coordinate is placed with its origin at the top face of the detector (the face
opposite the p+ contact), i.e. `detector_offset_in_mm` is the detector height.
An empty `default_impurity_curve` keeps the crystal metadata as it is.
"""
function load_crystal_metadata(meta_path::String, meta::PropDict;
    default_impurity_curve::AbstractVector{<:AbstractString} = String[])

    ids = Dict("bege" => "B", "coax" => "C", "ppc" => "P", "icpc" => "V")
    crystal = ids[meta.type] * @sprintf("%02d", meta.production.order) * meta.production.crystal
    xtal_file = "$meta_path/hardware/detectors/germanium/crystals/$crystal.yaml"
    xtal = isfile(xtal_file) ? readprops(xtal_file) : PropDict()

    slice = Symbol(meta.production.slice)
    is_invalid(p) = haskey(p, :status) && p.status == "invalid"
    has_curve =
        haskey(xtal, :impurity_curve) &&
        haskey(xtal, :slices) &&
        haskey(xtal.slices, slice) &&
        !is_invalid(xtal.slices[slice]) &&
        !(haskey(xtal, :impurity_measurements) && is_invalid(xtal.impurity_measurements))
    if !has_curve && !isempty(default_impurity_curve)
        model, pars... = default_impurity_curve
        parameters = Dict(Symbol(k) => parse(Float64, v) for (k, v) in split.(pars, "="))
        @warn "No valid impurity curve for $(meta.name) in the crystal metadata, using the default $model curve with $parameters"
        set_impurity_curve!(xtal, meta, model, parameters, meta.geometry.height_in_mm)
    end

    return xtal
end


"""
    set_impurity_curve!(xtal::PropDict, meta::PropDict, model, parameters, detector_offset_in_mm)

Replace the impurity curve of the crystal metadata `xtal` for the slice of the
detector with metadata `meta`. `model` and `parameters` follow the
`impurity_curve` of the crystal metadata (densities in 1e9 cm^-3, lengths in mm),
and `detector_offset_in_mm` is the position of the p+ contact along the boule.
The corrections are reset to identity.
"""
function set_impurity_curve!(xtal::PropDict, meta::PropDict, model::AbstractString, parameters::AbstractDict,
    detector_offset_in_mm::Real)
    xtal.impurity_curve = PropDict(
        Dict(
            :model => model,
            :parameters => PropDict(Dict(Symbol(k) => Float64(v) for (k, v) in parameters)),
            :corrections => PropDict(Dict(:scale => 1.0, :offset => 0.0))
        )
    )
    xtal.slices = PropDict(
        Dict(Symbol(meta.production.slice) => PropDict(Dict(:detector_offset_in_mm => detector_offset_in_mm)))
    )
    return xtal
end


"""
    extend_grid_axes(row_axis, col_axis, row_layers_low, row_layers_high, col_layers_low, col_layers_high)

Extend the (row, col) grid axes by the given number of pixel layers on each side,
preserving the original step size and physical units.

Shared by the map padding routines [`extend_drift_time_map`](@ref) and
[`extend_pulse_shape_lib`](@ref). A layer count of `0` leaves that side untouched
(e.g. the column/radius axis is typically not extended into negative values).

# Arguments
- `row_axis::AbstractVector`: Axis values corresponding to rows (e.g. z height).
- `col_axis::AbstractVector`: Axis values corresponding to columns (e.g. r radius).
- `row_layers_low::Int`, `row_layers_high::Int`: Layers to add below/above the row axis.
- `col_layers_low::Int`, `col_layers_high::Int`: Layers to add below/above the col axis.

# Returns
- `NamedTuple`: Contains the extended `:row_axis` and `:col_axis` (unit-carrying).
"""
function extend_grid_axes(
    row_axis::AbstractVector,
    col_axis::AbstractVector,
    row_layers_low::Int,
    row_layers_high::Int,
    col_layers_low::Int,
    col_layers_high::Int
)::NamedTuple
    row_vals = ustrip.(row_axis)
    col_vals = ustrip.(col_axis)

    row_step = maximum(abs.(diff(row_vals)))
    col_step = maximum(abs.(diff(col_vals)))

    extended_row_vals = vcat(
        [row_vals[1] - row_step * i for i in row_layers_low:-1:1],
        row_vals,
        [row_vals[end] + row_step * i for i in 1:row_layers_high]
    )
    extended_col_vals = vcat(
        [col_vals[1] - col_step * i for i in col_layers_low:-1:1],
        col_vals,
        [col_vals[end] + col_step * i for i in 1:col_layers_high]
    )

    return (;
        row_axis = extended_row_vals * unit(eltype(row_axis)),
        col_axis = extended_col_vals * unit(eltype(col_axis))
    )
end


"""
    extend_drift_time_map(drift_map, row_axis, col_axis; layers=1)

Extend a drift time map by adding pixel layers around the valid (non-NaN) region.
New pixel values are set to the average of neighboring non-NaN pixels (8-connectivity).
The grid is internally enlarged by `layers` on applicable sides to ensure the extended map is not clipped.
Note: The column axis (typically radius r) is not extended into negative values.

# Arguments
- `drift_map::AbstractMatrix`: 2D matrix where NaN indicates invalid regions (rows × cols)
- `row_axis::AbstractVector`: Axis values corresponding to rows (e.g., z height)
- `col_axis::AbstractVector`: Axis values corresponding to columns (e.g., r radius, must be non-negative)
- `layers::Int`: Number of pixel layers to add (default: 1)

# Returns
- `NamedTuple`: Contains extended `:drift_map`, `:row_axis`, and `:col_axis`
"""
function extend_drift_time_map(
    drift_map::AbstractMatrix,
    row_axis::AbstractVector,
    col_axis::AbstractVector;
    layers::Int = 1
)::NamedTuple
    orig_nrows, orig_ncols = size(drift_map)

    # Determine extension on each side
    # Row axis (z): extend on both sides
    # Col axis (r): only extend on high side (don't go negative)
    row_layers_low = layers
    row_layers_high = layers
    col_layers_low = 0  # Don't extend r into negative values
    col_layers_high = layers

    # Create enlarged grid
    new_nrows = orig_nrows + row_layers_low + row_layers_high
    new_ncols = orig_ncols + col_layers_low + col_layers_high
    work_map = fill(NaN, new_nrows, new_ncols)

    # Copy original data into the grid (offset by the low-side layers)
    work_map[(row_layers_low + 1):(row_layers_low + orig_nrows), (col_layers_low + 1):(col_layers_low + orig_ncols)] =
        drift_map

    # Extend the non-NaN region layer by layer
    for _ in 1:layers
        cur_nrows, cur_ncols = size(work_map)
        boundary_pixels = Tuple{Int,Int}[]
        boundary_values = Float64[]

        for row in 1:cur_nrows, col in 1:cur_ncols
            if isnan(work_map[row, col])
                neighbor_vals = Float64[]
                for (dr, dc) in NEIGHBOR_OFFSETS_8CONN
                    nr, nc = row + dr, col + dc
                    if 1 <= nr <= cur_nrows && 1 <= nc <= cur_ncols
                        val = work_map[nr, nc]
                        !isnan(val) && push!(neighbor_vals, val)
                    end
                end

                if !isempty(neighbor_vals)
                    push!(boundary_pixels, (row, col))
                    push!(boundary_values, sum(neighbor_vals) / length(neighbor_vals))
                end
            end
        end

        # Apply new values after scanning to avoid affecting current layer
        for (idx, (row, col)) in enumerate(boundary_pixels)
            work_map[row, col] = boundary_values[idx]
        end
    end

    # Extend axes to match the enlarged grid
    axes = extend_grid_axes(
        row_axis, col_axis, row_layers_low, row_layers_high, col_layers_low, col_layers_high
    )

    return (;
        drift_map = work_map,
        row_axis = axes.row_axis,
        col_axis = axes.col_axis
    )
end


"""
    extend_pulse_shape_lib(wf_cube, row_axis, col_axis; layers=1)

Extend a pulse shape library by adding pixel layers around the valid (non-NaN)
region. Each new pixel waveform is set to the element-wise average of the
neighboring present waveforms (8-connectivity). The grid is internally enlarged
by `layers` on applicable sides to ensure the extended cube is not clipped.
Note: The column axis (typically radius r) is not extended into negative values.

the waveform time samples and whose remaining two axes are the spatial (row, col)
grid. A pixel is considered missing if its waveform is all-NaN (in practice checked
via the first sample).
# Arguments
- `wf_cube::AbstractArray{<:Real,3}`: 3D array `[time, rows, cols]` where pixels
- `col_axis::AbstractVector`: Axis values corresponding to columns (e.g. r radius).
  Note: this routine does not extend the column axis further into negative values.

# Returns
- `NamedTuple`: Contains extended `:waveform`, `:row_axis`, and `:col_axis`.
"""
function extend_pulse_shape_lib(
    wf_cube::AbstractArray{<:Real,3},
    row_axis::AbstractVector,
    col_axis::AbstractVector;
    layers::Int = 1
)::NamedTuple
    T = eltype(wf_cube)
    n_time, orig_nrows, orig_ncols = size(wf_cube)

    # Determine extension on each side
    # Row axis (z): extend on both sides
    # Col axis (r): only extend on high side (don't go negative)
    row_layers_low = layers
    row_layers_high = layers
    col_layers_low = 0  # Don't extend r into negative values
    col_layers_high = layers

    # Create enlarged grid
    new_nrows = orig_nrows + row_layers_low + row_layers_high
    new_ncols = orig_ncols + col_layers_low + col_layers_high
    work = fill(T(NaN), n_time, new_nrows, new_ncols)

    # Copy original data into the grid (offset by the low-side layers)
    work[:, (row_layers_low + 1):(row_layers_low + orig_nrows), (col_layers_low + 1):(col_layers_low + orig_ncols)] =
        wf_cube

    # A pixel is missing if its waveform is NaN. Pixels are written as whole
    # waveforms (all-NaN outside the detector, all-finite inside), so the first
    # sample is decisive and we avoid scanning the full time axis.
    is_missing(row, col) = isnan(work[1, row, col])

    # Extend the present region layer by layer
    for _ in 1:layers
        cur_nrows, cur_ncols = size(work, 2), size(work, 3)
        boundary_pixels = Tuple{Int,Int}[]
        boundary_wfs = Vector{Vector{T}}()

        for row in 1:cur_nrows, col in 1:cur_ncols
            if is_missing(row, col)
                wf_sum = zeros(T, n_time)
                n_neighbors = 0
                for (dr, dc) in NEIGHBOR_OFFSETS_8CONN
                    nr, nc = row + dr, col + dc
                    if 1 <= nr <= cur_nrows && 1 <= nc <= cur_ncols && !is_missing(nr, nc)
                        @views wf_sum .+= work[:, nr, nc]
                        n_neighbors += 1
                    end
                end

                if n_neighbors > 0
                    push!(boundary_pixels, (row, col))
                    push!(boundary_wfs, wf_sum ./ n_neighbors)
                end
            end
        end

        # Apply new values after scanning to avoid affecting current layer
        for (idx, (row, col)) in enumerate(boundary_pixels)
            work[:, row, col] = boundary_wfs[idx]
        end
    end

    # Extend axes to match the enlarged grid
    axes = extend_grid_axes(
        row_axis, col_axis, row_layers_low, row_layers_high, col_layers_low, col_layers_high
    )

    return (;
        waveform = work,
        row_axis = axes.row_axis,
        col_axis = axes.col_axis
    )
end


"""
    build_simulation_grid_axis(boundary::T, grid_step::T) where {T<:AbstractFloat}

Build a grid axis for detector simulation with extended boundary points.

# Arguments
- `boundary`: Maximum value of the axis (e.g., detector radius or height in meters)
- `grid_step`: Grid spacing in meters

# Returns
- `Vector`: Grid axis including slightly out-of-bound points at both ends
"""

function build_simulation_grid_axis(boundary::T, grid_step::T)::Vector{T} where {T<:AbstractFloat}
    SSD = SolidStateDetectors
    offset = 2 * SSD.ConstructiveSolidGeometry.csg_default_tol(T)
    inner_start = 0 + offset  # Interior domain starts strictly within (0, boundary)
    inner_stop = boundary - offset

    n_intervals = max(1, round(Int, (inner_stop - inner_start) / grid_step))
    step = (inner_stop - inner_start) / n_intervals
    interior_axis = range(inner_start, step = step, length = n_intervals + 1)

    return [-offset, interior_axis..., boundary + offset]
end

"""
    spawn_points_on_grid(r_axis::Vector{T}, z_axis::Vector{T}, angle_rad::Real) where {T<:AbstractFloat}

Spawn points on a cylindrical grid defined by `r_axis` and `z_axis` on crystal axis given by `angle_rad`.

# Arguments
- `r_axis`: Radial grid axis
- `z_axis`: Z-grid axis
- `angle_rad`: Angle in radians

# Returns
- `Tuple{Vector{CartesianPoint{T}}, Vector{CartesianIndex}}`: Spawn positions and their indices
"""

function spawn_points_on_grid(r_axis::Vector{T}, z_axis::Vector{T}, angle_rad::Real) where {T<:AbstractFloat}
    spawn_positions = CartesianPoint{T}[]
    idx_spawn_positions = CartesianIndex[]
    for (i, r) in enumerate(r_axis)
        for (k, z) in enumerate(z_axis)
            push!(spawn_positions, CartesianPoint{T}(r * cos(angle_rad), r * sin(angle_rad), z))
            push!(idx_spawn_positions, CartesianIndex(i, k))
        end
    end
    return spawn_positions, idx_spawn_positions
end

"""
    find_valid_spawn_position(candidate_idx, spawn_positions, detector; verbose=true)

Find a valid spawn position outside detector contacts. If the candidate position
is inside a contact, find the nearest valid position inside the detector.

# Arguments
- `candidate_idx`: Index into `spawn_positions` array
- `spawn_positions`: Array of CartesianPoint positions
- `detector`: SolidStateDetector object

# Returns
- `CartesianPoint`: Valid position for event simulation
"""
function find_valid_spawn_position(
    candidate_idx::Int,
    spawn_positions::AbstractVector{CartesianPoint{T}},
    detector::SolidStateDetector{T};
    verbose::Bool = true
)::CartesianPoint where {T<:AbstractFloat}
    pos_candidate = spawn_positions[candidate_idx]

    in_contact = in(pos_candidate, detector.contacts)
    in_detector = in(pos_candidate, detector)

    if (!in_contact) && in_detector
        return pos_candidate
    end

    verbose && @debug "Position $pos_candidate is in contact, searching for alternative"

    # track the index rather than the point itself, to keep the loop type-stable
    min_dist = T(Inf)
    best_idx = 0

    for (i, pos) in enumerate(spawn_positions)
        if !in(pos, detector.contacts) && in(pos, detector)
            dist = norm(pos - pos_candidate)
            if dist < min_dist
                best_idx = i
                min_dist = dist
            end
        end
    end

    if best_idx == 0
        error("No valid spawn position found for candidate index $candidate_idx")
    end

    verbose && @debug "Found position $(spawn_positions[best_idx]) at distance $min_dist"

    return spawn_positions[best_idx]
end

"""
    adjust_impurity_pars(pars::PropDict, slope::Real)

Adjust the impurity parameters in a `PropDict` `pars` by a given `slope`.

The impurity profile is scaled according to

```math
I^*(z) = (1 + s) \\times (I(z) - I(0)) + I(0),
```

where I(z) is the original impurity profile, I^*(z) is the adjusted
profile, and s is the slope factor.

This means, the non-constant fraction of the impurity profile is
scaled by a factor s, while the constant offset I(0) is preserved.

# Arguments
- `pars`: the `impurity_curve.parameters` block of the crystal metadata, for one
  of the boule models: `a` (impurity density at the seed end), `b` (linear term,
  per mm), `c` (quadratic term, per mm^2), and `n`, `l`, `m` (amplitude, offset
  and scale of the exponential term, the last two in mm). Densities are in the
  units the metadata uses, 1e9 e/cm^3. `z` is the distance from the seed end of
  the boule, in mm. Only the keys present are used, so the same call works for
  the linear, parabolic and exponential variants.
- `slope`: the scaling factor s, dimensionless.

# Returns
A new `PropDict` with the same keys and units as `pars`: `b`, `c` and `n` scaled
by `(1 + s)`, and `a` shifted so the density at the seed end stays put. `pars` is
left untouched.
"""
function adjust_impurity_pars(pars::PropDict, slope::Real)

    pars_new = deepcopy(pars)
    a_new = pars.a

    if :n in keys(pars)
        a_new+=(-slope)*pars.n*exp(-pars.l/pars.m)
    end
    pars_new.a=a_new

    for par in [:b, :c, :n]
        if par in keys(pars)
            pars_new[par] = (1+slope)*pars[par]
        end
    end
    return pars_new
end

"""
    setup_hpge_simulation(meta_path, meta, xtal, opv_val, T, refinement_limits, threshold)

Set up and run the full SSD simulation for an HPGe detector: builds the simulation object,
applies the ADL charge drift model, calculates electric potential, electric field,
checks depletion voltage, and calculates weighting potential.

When a target depletion voltage is available and `recompute_corrections` is set,
the crystal impurity profile is tuned so the *simulated* depletion voltage
reproduces the target one: any pre-existing impurity-curve corrections
(`impurity_curve.corrections.scale`/`offset`) are reset to identity, the raw
(uncorrected) depletion voltage is estimated, and the impurity density is then
rescaled to match the target. The target is the `vdep` argument, or, when that is
not given, the value measured at the LNGS site
(`characterization.l200_site.depletion_voltage_in_V` in the metadata). The run
aborts if the simulated and target depletion voltages still differ by more than
`threshold`. The resulting scaling factor and the raw/corrected depletion
voltages are returned in `info`.

# Arguments
- `meta_path`: Path to legend-metadata
- `meta`: Detector metadata (PropDict)
- `xtal`: Crystal metadata (PropDict)
- `opv_val`: Operational voltage in V
- `T`: Floating-point precision type (typically Float64)
- `refinement_limits`: Vector of refinement thresholds for SSD
-  `threshold`: Maximum allowed difference between simulated and measured depletion voltage (default: 200 V)
- `medium`: Detector environment medium (default: "LAr")
- `temperature`: Detector environment temperature in K (default: 87 K)
- `vdep`: depletion voltage in V the impurity profile is tuned to (default: the
  value measured at the LNGS site, read from the metadata)
- `recompute_corrections`: when `true` (default), rescale the crystal impurity
  profile so the simulated depletion voltage matches the measured one (see
  above); when `false`, keep the impurity corrections as stored in the metadata.
# Returns
- `sim`: Fully configured SolidStateDetectors Simulation object
- `info`: dictionary of provenance on the SSD simulation, serialization-ready
  (Unitful quantities stripped to plain numbers, missing values normalized to
  `nothing`), with explicit keys:
    - `:impurity_scaling_factor`: dimensionless scaling factor applied to the
      impurities to match the measured depletion voltage (`nothing` when no
      rescaling was performed)
    - `:measured_depletion_voltage_in_V`: depletion voltage the impurities were
      tuned to, i.e. `vdep` or the value measured at the LNGS site (`nothing`
      when neither is available)
    - `:simulated_depletion_voltage_raw_in_V`: simulated depletion voltage
      before the impurity rescaling
    - `:simulated_depletion_voltage_in_V`: simulated depletion voltage after
      the impurity rescaling and bias adjustment

"""
function setup_hpge_simulation(meta_path::String,
    meta::PropDict, xtal::PropDict,
    opv_val::Real,
    T::Any,
    refinement_limits::AbstractVector;
    threshold::Real = 200,
    medium::String = "LAr",
    temperature::Real = 87.0,
    vdep::Union{Real,Nothing} = nothing,
    recompute_corrections::Bool = true)::Tuple{Simulation,Dict}

    # depletion voltage the impurity profile is tuned to: the one given by the
    # caller, or the value measured at the LNGS site when none is given
    vdep_target = vdep
    if vdep_target === nothing
        vdep_meta = meta.characterization.l200_site.depletion_voltage_in_V
        vdep_target = (vdep_meta isa PropDicts.MissingProperty) ? nothing : vdep_meta
    end

    rescale_impurities =
        recompute_corrections &&
        vdep_target !== nothing

    scale = nothing

    if rescale_impurities

        if haskey(xtal.impurity_curve, :corrections)
            xtal.impurity_curve.corrections.scale = 1.0
            xtal.impurity_curve.corrections.offset = 0.0
        end

    end
    is_depleted = false
    scale = 1.0
    sim = nothing
    dep_raw = nothing

    while !is_depleted
        xtal.impurity_curve.corrections.scale = scale

        sim = Simulation{T}(
            LegendData,
            meta,
            xtal,
            HPGeEnvironment(medium, temperature*u"K"),
            allow_cylindrical_asymmetry = false,
            operational_voltage = 6000.0*u"V"
        )
        @info "Calculating electric potential and field at 6000 V..."
        calculate_electric_potential!(sim, refinement_limits = refinement_limits, depletion_handling = true)
        calculate_electric_field!(sim)

        try
            dep_raw = estimate_depletion_voltage(sim, tolerance = 1*u"V")
            is_depleted = true
        catch
            @info "Detector was not depleted with base curve at 6 kV opv, scaling impurities by 0.8"
            scale*=0.8
        end
    end


    if rescale_impurities

        scale *= adjust_impurity_and_electric_potential_to_match_depletion!(sim, vdep_target,
            check_for_depletion = false,
            reconverge_electric_potential = false)

        @info "Rescaled impurities to match $vdep_target (at opv $opv_val) with scale: $scale"
    end

    adjust_bias_and_electric_potential!(sim, opv_val*u"V",
        check_against_depletion_voltage = false,
        reconverge_electric_potential = false
    )

    @info "Calculating electric field..."
    calculate_electric_field!(sim)

    dep = nothing
    try
        dep = estimate_depletion_voltage(sim, tolerance = 1*u"V")
    catch
        error("Detector is not depleted!")
    end
    @info "Simulated depletion voltage is $dep"

    if (vdep_target !== nothing && abs(vdep_target * u"V" - dep) > threshold * u"V")
        error("Difference between measured and simulated depletion is larger than $threshold V!")
    end

    @info "Calculating weighting potential..."
    calculate_weighting_potential!(
        sim,
        sim.detector.contacts[1].id,
        refinement_limits = refinement_limits,
        verbose = false
    )

    # normalize into a serialization-ready provenance dict with explicit names:
    # strip Unitful voltages to plain numbers (in V) and map missing measured
    # depletion voltage to `nothing`
    vdep_meas = (vdep_target === nothing) ? nothing : Float64(vdep_target)

    return sim,
    Dict(
        :impurity_scaling_factor => scale,
        :measured_depletion_voltage_in_V => vdep_meas,
        :simulated_depletion_voltage_raw_in_V => ustrip(u"V", dep_raw),
        :simulated_depletion_voltage_in_V => ustrip(u"V", dep)
    )
end


"""
    compute_ideal_pulse_shape_lib(sim, meta, T, angle_deg, only_holes, grid_size, padding;
                                  time_step, max_nsteps)

Compute a 2D pulse_shape_library (r, z ideal_waveform) at a specified azimuthal angle.

Simulates charge carrier drift for a grid of positions in cylindrical coordinates,
generating waveforms that represent the detector response. The grid is constructed
in the (r, z) plane and then rotated to the specified angle. The resulting map is
padded with `padding` extra pixel layers around the valid region to avoid grid
edge effects (see `extend_pulse_shape_lib()`).

# Arguments
- `sim`: SolidStateDetectors Simulation object
- `meta`: Detector metadata (PropDict) containing geometry fields
- `T`: Floating-point precision type (typically Float64)
- `angle_deg`: Azimuthal angle in degrees for the r-z plane rotation
- `only_holes`: If true, extract only hole contribution; if false, use full waveform
- `grid_size`: Grid spacing in meters
- `padding`: Number of pixel layers used to pad the map and avoid grid edge
  effects (see `extend_pulse_shape_lib()`)
- `time_step`: Drift time step, also the sampling period of the waveforms
- `max_nsteps`: Maximum number of drift steps per charge carrier. A carrier
  that has not reached an electrode after `time_step * max_nsteps` is dropped

# Returns
- `NamedTuple`: Contains `:r`, `:z`, `:dt` axes and `:waveform_XXX_deg` 3D array
  `[time_samples, n_z, n_r]` of normalized waveforms (dimensionless)
"""
function compute_ideal_pulse_shape_lib(
    sim::Simulation,
    meta::PropDict,
    T::Type{<:AbstractFloat},
    angle_deg::Real,
    only_holes::Bool,
    grid_size::Real,
    padding::Int;
    time_step::Unitful.Time = 1u"ns",
    max_nsteps::Int = 5000
)::NamedTuple
    @info "Computing waveform map at angle $angle_deg deg..."

    SSD = SolidStateDetectors
    angle_rad = deg2rad(angle_deg)

    # Simulation parameters
    sim_energy = 2039u"keV"
    waveform_length = max_nsteps
    # the germanium detectors are read out through a single contact
    contact_id = 1

    radius = meta.geometry.radius_in_mm / 1000
    height = meta.geometry.height_in_mm / 1000

    r_axis = build_simulation_grid_axis(T(radius), T(grid_size))
    z_axis = build_simulation_grid_axis(T(height), T(grid_size))

    spawn_positions, idx_spawn_positions = spawn_points_on_grid(r_axis, z_axis, angle_rad)


    in_idx = findall(x -> in(x, sim.detector), spawn_positions)

    n = length(in_idx)
    wf_signals_threaded = Vector{Vector{Float32}}(undef, n)

    @info "Simulating grid (r, z) at angle $(angle_deg)°..."

    # count completed iterations across threads, so progress is reported in order
    n_done = Threads.Atomic{Int}(0)
    ivf = SolidStateDetectors.interpolated_vectorfield(sim.electric_field)

    @threads for i in 1:n
        p = find_valid_spawn_position(in_idx[i], spawn_positions, sim.detector; verbose = false)

        e = SSD.Event([p], [sim_energy])

        e.drift_paths = SolidStateDetectors._drift_charges(sim.detector,
            sim.point_types.grid,
            sim.point_types,
            e.locations,
            e.energies,
            ivf,
            time_step,
            max_nsteps = max_nsteps,
            verbose = false)

        SolidStateDetectors.get_signal!(e, sim, contact_id, Δt = time_step)

        if only_holes
            wf = get_electron_and_hole_contribution(e, sim, contact_id).hole_contribution
        else
            wf = e.waveforms[contact_id]
        end

        wf_signals_threaded[i] = ustrip(add_baseline_and_extend_tail(wf, 0, waveform_length).signal)

        done = Threads.atomic_add!(n_done, 1) + 1
        if done % 1000 == 0
            pct = round(100 * done / n)
            @info "...simulated $done out of $n ($pct %)"
        end
    end

    # Initialize with NaN; pixels outside the detector will remain NaN
    wf_padded = fill(NaN32, waveform_length, length(z_axis), length(r_axis))

    for (i, idx) in enumerate(idx_spawn_positions[in_idx])
        raw_signal = wf_signals_threaded[i]

        # The map padding routine tells detector pixels from out-of-detector ones
        # by looking at the first sample only, so a waveform must never be
        # partially NaN.
        @assert !any(isnan, raw_signal) "partially NaN waveform at pixel $idx"

        # Normalize charge waveforms so that their amplitude (energy) = 1.
        # The signal is never negative, so the guard only catches all-zero waveforms.
        max_val = maximum(raw_signal)
        signal = max_val > 0 ? raw_signal ./ max_val : raw_signal
        wf_padded[:, idx[2], idx[1]] = signal
    end

    # Pad the map with extra pixel layers around the valid region to avoid grid
    # edge effects. The cube is already laid out as [time, z, r] = [time, row,
    # col], so no transpose is needed (unlike the drift time map).
    z_axis_with_units = collect(z_axis) * u"m"
    r_axis_with_units = collect(r_axis) * u"m"
    extended = extend_pulse_shape_lib(
        wf_padded, z_axis_with_units, r_axis_with_units, layers = padding
    )

    ang_str = lpad(string(Int(angle_deg)), 3, '0')
    return (;
        :r => extended.col_axis,  # column axis of extended cube (r)
        :z => extended.row_axis,  # row axis of extended cube (z)
        :dt => time_step,
        Symbol("waveform_$(ang_str)_deg") => extended.waveform * NoUnits
    )
end


"""
    compute_drift_time_map(sim, meta, T, angle_deg, grid_step, padding)

Compute a drift time map for an HPGe detector at a specific crystal axis angle.

# Arguments
- `sim`: SolidStateDetectors Simulation object
- `meta`: Detector metadata (PropDict)
- `angle_deg`: Crystal axis angle in degrees
- `grid_step`: Grid spacing in meters
- `padding`: Number of pixel layers used to pad the map and avoid grid edge
  effects (see `extend_drift_time_map()`)
- `T`: Floating-point precision type (typically Float64)

# Returns
- `NamedTuple`: Contains `:r`, `:z` axes and `:drift_time_XXX_deg` matrix 2D array
  `[n_z, n_r]` of normalized waveforms (dimensionless)
"""
function compute_drift_time_map(
    sim::Simulation,
    meta::PropDict,
    T::Type{<:AbstractFloat},
    angle_deg::Real,
    grid_step::Real,
    padding::Int
)::NamedTuple
    @info "Computing drift time map at angle $angle_deg deg..."

    SSD = SolidStateDetectors
    angle_rad = deg2rad(angle_deg)

    radius = meta.geometry.radius_in_mm / 1000
    height = meta.geometry.height_in_mm / 1000

    r_axis = build_simulation_grid_axis(T(radius), T(grid_step))
    z_axis = build_simulation_grid_axis(T(height), T(grid_step))

    # Build spawn positions grid
    spawn_positions, idx_spawn_positions = spawn_points_on_grid(r_axis, z_axis, angle_rad)

    inside_detector_idx = findall(p -> in(p, sim.detector), spawn_positions)

    # Simulation parameters
    time_step = T(1)u"ns"
    max_nsteps = 10000

    n_points = length(inside_detector_idx)
    drift_times = Vector{Int}(undef, n_points)

    @info "Simulating $n_points energy depositions on grid r=0:$grid_step:$radius, z=0:$grid_step:$height at $(angle_deg)°..."

    # count completed iterations across threads, so progress is reported in order
    n_done = Threads.Atomic{Int}(0)
    ivf = SolidStateDetectors.interpolated_vectorfield(sim.electric_field)

    @threads for i in 1:n_points
        pos = find_valid_spawn_position(inside_detector_idx[i], spawn_positions, sim.detector; verbose = false)

        event = SSD.Event([pos], [2039u"keV"])

        event.drift_paths = SolidStateDetectors._drift_charges(
            sim.detector,
            sim.point_types.grid,
            sim.point_types,
            event.locations,
            event.energies,
            ivf,
            time_step,
            max_nsteps = max_nsteps,
            verbose = false
        )
        SolidStateDetectors.get_signals!(event, sim)

        wf = get_electron_and_hole_contribution(event, sim, 1).hole_contribution
        drift_times[i] = argmax(diff(ustrip(wf.signal)))

        done = Threads.atomic_add!(n_done, 1) + 1
        if done % 1000 == 0
            pct = round(100 * done / n_points)
            @info "...simulated $done / $n_points ($pct%)"
        end
    end

    # Build drift time matrix (r × z layout)
    drift_time_matrix = fill(T(NaN), length(r_axis), length(z_axis))
    for (i, idx) in enumerate(idx_spawn_positions[inside_detector_idx])
        drift_time_matrix[idx] = drift_times[i]
    end

    # Transpose to z × r layout for output, then extend drift time map and axes
    transposed_map = transpose(drift_time_matrix)  # Now z × r
    r_axis_with_units = collect(r_axis) * u"m"
    z_axis_with_units = collect(z_axis) * u"m"

    # extend_drift_time_map expects (rows × cols) with corresponding (row_axis, col_axis)
    # transposed_map is (z × r), so pass (z_axis, r_axis)
    # Note: col_axis (r) won't be extended into negative values
    extended = extend_drift_time_map(transposed_map, z_axis_with_units, r_axis_with_units, layers = padding)

    ang_str = lpad(string(Int(angle_deg)), 3, '0')
    return (;
        :r => extended.col_axis,  # column axis of extended map (r)
        :z => extended.row_axis,  # row axis of extended map (z)
        Symbol("drift_time_$(ang_str)_deg") => extended.drift_map * u"ns"
    )
end
