# Copyright (C) 2026 Giovanna Saleh <giovanna.saleh@phd.unipd.it>,
#                    Luigi Pertoldi <gipert@pm.me>,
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

# grid spacing in mm
const DEFAULT_GRID_SIZE_IN_MM = 5.0
# crystal axis angles in degrees (<001> and <110>)
const CRYSTAL_AXIS_ANGLES = [0, 45]
# SSD adaptive-mesh refinement thresholds as fractions of the crystal radius
# matches current SSD behaviour
const DEFAULT_REFINEMENT_LIMITS = [0.2, 0.1, 0.05, 0.02]
# nr of pixels for padding around the map to avoid grid edge effects
const DEFAULT_PADDING = 3

# scan grid, as ranges of depletion-voltage shift in V and of dimensionless
# impurity-profile scaling factor; overridable via the scan settings file
const DEFAULT_DEPV_SHIFTS = -1000.0:20.0:-20.0
const DEFAULT_SLOPES = -0.9:0.2:3.0

using LegendHDF5IO
using LegendHDF5IO: setdatatype!
using ArgParse
using PropDicts
using Printf
using Unitful
using LegendSimflow
using SolidStateDetectors

"""Parse a `"start:step:stop"` scan range from the settings file."""
function parse_range(str::AbstractString)
    parts = split(str, ':')
    length(parts) == 3 || error("expected a \"start:step:stop\" range, got \"$str\"")
    vals = parse.(Float64, parts)
    return vals[1]:vals[2]:vals[3]
end

"""
    main()

Scan the ideal HPGe pulse shape library over the impurity profile and the
depletion voltage, and write it to an LH5 file.

For each scaling factor of the impurity profile (the `slope` of the scan) the
crystal impurity parameters are rescaled with [`adjust_impurity_pars`](@ref)
and the detector is simulated again. For each depletion voltage of the scan the
impurities are then rescaled to match it, and the waveform map is computed at
every crystal axis angle.

# Inputs

Command line arguments:

- `--detector`: HPGe detector name, e.g. `V05261B`
- `--metadata`: path to legend-metadata, source of the detector and crystal
  parameters
- `--opv`: operational voltage in V; read from the metadata when absent
- `--grid-size-in-mm`: spacing of the (r, z) grid, in mm (default 5)
- `--refinement-limits`: SSD adaptive-mesh refinement thresholds, see
  [`setup_hpge_simulation`](@ref) (default `0.2 0.1 0.05 0.02`)
- `--padding`: number of pixel layers added around the (r, z) grid (default 3)
- `--scan-settings`: YAML file with the scan grid, given as two Julia ranges
  written `"start:step:stop"`: `depv_shift`, the depletion voltage relative to
  the operational voltage in V, and `slope`, dimensionless. Built-in defaults
  are used when the file is absent
- `--output-file`: path of the output LH5 file, which must not exist yet

# Output

A single LH5 file holding one group named after the detector, laid out as an
SSD scan grid. The layout, its `grid_info` group and the numbering of the scan
points are specified in `legendsimflow.psl.validate_ssd_scan_grid`. Next to
`grid_info`, the group holds `impurity_curve`, the impurity curve the slopes
apply to: `model` and `parameters` as in the `impurity_curve` of the crystal
metadata, and `detector_offset_in_mm`, the position of the p+ contact along the
boule in mm.

Each scan point `psl_scan/slope_i/dep_j` holds:

```
├── r                 # radial axis, in m
├── z                 # axial axis, in m
├── dt                # waveform sampling period, 1 ns
├── impurity_scale    # scaling factor applied to the impurity profile
├── waveform_000_deg  # normalized to 1, see below for the shape
└── waveform_045_deg
```

The waveform arrays are indexed `[time, z, r]` in Julia. Julia writes them in
column-major order, so a row-major reader such as `h5py` or `lgdo` sees the
reversed shape `(n_r, n_z, n_time)`.
"""
function main()
    T = Float64

    s = ArgParseSettings()

    @add_arg_table s begin
        "--detector"
        help = "HPGe detector name"
        required = true
    end
    @add_arg_table s begin
        "--metadata"
        help = "Path to legend-metadata"
        required = true
    end
    @add_arg_table s begin
        "--output-file"
        help = "Path to output LH5 file"
        required = true
    end
    @add_arg_table s begin
        "--opv"
        help = "detector operational voltage in V (defaults to metadata value)"
    end
    @add_arg_table s begin
        "--grid-size-in-mm"
        help = "Spacing of the (r, z) grid, in mm"
        arg_type = Float64
        default = DEFAULT_GRID_SIZE_IN_MM
    end
    @add_arg_table s begin
        "--refinement-limits"
        help = "SSD adaptive-mesh refinement thresholds, one per refinement pass"
        arg_type = Float64
        nargs = '+'
        default = DEFAULT_REFINEMENT_LIMITS
    end
    @add_arg_table s begin
        "--padding"
        help = "Number of pixel layers added around the (r, z) grid"
        arg_type = Int
        default = DEFAULT_PADDING
    end
    @add_arg_table s begin
        "--scan-settings"
        help = "Path to scan settings YAML file (optional; built-in defaults used if absent or missing)"
        default = nothing
    end
    @add_arg_table s begin
        "--default-impurity-curve"
        help = "Impurity curve used when the crystal metadata has none: a crystal-metadata model followed by its parameters, e.g. `linear_boule a=5 b=0.1` (optional)"
        arg_type = String
        nargs = '*'
        default = String[]
    end
    parsed_args = parse_args(s)

    det = parsed_args["detector"]
    meta_path = parsed_args["metadata"]
    output_file = parsed_args["output-file"]

    # an interrupted run leaves a partial file behind, since the file is now
    # opened when the scan starts; start from scratch instead of refusing
    isfile(output_file) && rm(output_file)

    # extract the metadata
    raw_opv = parsed_args["opv"]
    opv_val = isnothing(raw_opv) ? nothing : parse(T, raw_opv)

    meta, xtal, opv_val =
        load_detector_metadata(meta_path, det, opv_val, default_impurity_curve = parsed_args["default-impurity-curve"])

    grid_size = parsed_args["grid-size-in-mm"] / 1000.0
    ref_limits = parsed_args["refinement-limits"]
    padding = parsed_args["padding"]

    # extract the settings of the scan
    scan_settings = parsed_args["scan-settings"]
    scan_cfg = (!isnothing(scan_settings) && isfile(scan_settings)) ? readprops(scan_settings) : PropDict()

    depv_shifts =
        haskey(scan_cfg, :depv_shift) ? parse_range(scan_cfg.depv_shift) : DEFAULT_DEPV_SHIFTS
    slopes = haskey(scan_cfg, :slope) ? parse_range(scan_cfg.slope) : DEFAULT_SLOPES


    base_xtal = deepcopy(xtal)

    time_setup = 0
    time_rescale = 0
    time_drift = 0
    time_write = 0

    output_dir = dirname(output_file)
    if !isdir(output_dir)
        @info "Creating output directory: $output_dir"
        mkpath(output_dir)
    end

    # every scan point is written as soon as it is computed and then dropped,
    # so only one pulse shape library is held in memory at a time
    lh5open(output_file, "cw") do f
        for (sidx, slope) in zip(0:(length(slopes) - 1), slopes)

            t0 = time()
            xtal.impurity_curve.parameters = adjust_impurity_pars(base_xtal.impurity_curve.parameters, slope)

            sim, impurity_info =
                setup_hpge_simulation(
                    meta_path,
                    meta,
                    xtal,
                    opv_val,
                    T,
                    ref_limits,
                    vdep = opv_val + first(depv_shifts)
                )

            impurity_scale = impurity_info[:impurity_scaling_factor]

            time_setup += time() - t0

            for (didx, depv_shift) in zip(0:(length(depv_shifts) - 1), depv_shifts)
                depv = opv_val + depv_shift

                t0 = time()
                impurity_scale_tmp = adjust_impurity_and_electric_potential_to_match_depletion!(sim,
                    depv,
                    check_for_depletion = false,
                    reconverge_electric_potential = false
                )
                impurity_scale *= impurity_scale_tmp
                calculate_electric_field!(sim)
                time_rescale += time() - t0

                t0 = time()
                point = nothing
                for a in CRYSTAL_AXIS_ANGLES
                    result = compute_ideal_pulse_shape_lib(sim, meta, T, a, false, grid_size, padding)

                    key = Symbol("waveform_$(lpad(string(a), 3, '0'))_deg")
                    if point === nothing
                        point = Dict{Symbol,Any}(pairs(result))
                    else
                        point[key] = result[key]
                    end
                end
                point[:impurity_scale] = impurity_scale
                time_drift += time() - t0

                t0 = time()
                f["$det/psl_scan/slope_$sidx/dep_$didx"] = (; point...)
                time_write += time() - t0
            end
        end

        t0 = time()
        f["$det/grid_info"] = (
            slope_min = first(slopes),
            slope_step = step(slopes),
            dep_min = opv_val + first(depv_shifts),
            dep_step = step(depv_shifts)
        )

        # the impurity curve the slopes apply to, stored with the tuning result
        f["$det/impurity_curve"] = (
            model = base_xtal.impurity_curve.model,
            detector_offset_in_mm = Float64(
                base_xtal.slices[Symbol(meta.production.slice)].detector_offset_in_mm
            ),
            parameters = (; (Symbol(k) => Float64(v) for (k, v) in base_xtal.impurity_curve.parameters)...)
        )

        # writing point by point leaves every group above a point without a
        # datatype attribute, which makes the file unreadable as LH5. Label them
        # by hand: only the field names go into the attribute
        dep_names = Tuple(Symbol("dep_$didx") for didx in 0:(length(depv_shifts) - 1))
        slope_names = Tuple(Symbol("slope_$sidx") for sidx in 0:(length(slopes) - 1))
        for sidx in 0:(length(slopes) - 1)
            setdatatype!(f.data_store["$det/psl_scan/slope_$sidx"], NamedTuple{dep_names})
        end
        setdatatype!(f.data_store["$det/psl_scan"], NamedTuple{slope_names})
        setdatatype!(f.data_store[det], NamedTuple{(:psl_scan, :grid_info, :impurity_curve)})
        return time_write += time() - t0
    end

    time_setup = round(time_setup, digits = 1)
    time_rescale = round(time_rescale, digits = 1)
    time_drift = round(time_drift, digits = 1)
    time_write = round(time_write, digits = 1)

    @info "Timing summary:"
    @info "  Setup time: $(time_setup) seconds"
    @info "  Rescale time: $(time_rescale) seconds"
    @info "  Drift time: $(time_drift) seconds"
    @info "  Write time: $(time_write) seconds"

end


main()
