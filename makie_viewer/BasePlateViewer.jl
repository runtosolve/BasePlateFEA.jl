# --------------------------------------------------------------------------------------------
# 3D viewer of BasePlateFEA results, built on ShowMeFEA.jl (~/.julia/dev/ShowMeFEA). This file only maps a
# `BasePlateFEA.Result` onto the generic viewer: shell parts (plate, upright walls), frames and fields, the test
# loads, bolts and bolt forces, the axial actuator, and the moment–rotation / force–shortening charts.
#
#   v = VizData(result; ...)             precompute once
#   export_viewer(path, v; title)        standalone HTML page (ShowMeFEA)
#   render_image(path, v, frame; ...)    still image (ShowMeFEA / GLMakie)
#   serve_viewer(v; port)                live page
# --------------------------------------------------------------------------------------------
module BasePlateViewer

using BasePlateFEA, Printf
using ShowMeFEA: ShowMeFEA, ShellPart, ShellModel, FieldDef, Overlay, Chart, Mode, VizData, curve, hline, vline, arrow_points, arc_points,
                 viewer_app, serve_viewer, export_viewer, render_image, nframes, RGBAf
const Frame = ShowMeFEA.Frame     # BasePlateFEA has its own `Frame` (a result step)
export VizData, export_viewer, render_image, serve_viewer, viewer_app

fmt(x) = abs(x) >= 100 ? @sprintf("%.0f", x) : abs(x) >= 10 ? @sprintf("%.1f", x) : abs(x) >= 1 ? @sprintf("%.2f", x) : x == 0 ? "0" : @sprintf("%.3g", x)
const ARC_N = 18
const ACTUATOR_COLORS = vcat(fill(RGBAf(0.05, 0.40, 0.45, 1), 2), fill(RGBAf(0.45, 0.45, 0.45, 0.8), 2), fill(RGBAf(0.05, 0.40, 0.45, 1), 8))

"""
    VizData(result; max_frames = 40, second_order = false, thickness_scale = 1.0, history = nothing,
            actuator_length = 0.0, curves = []) -> ShowMeFEA.VizData

Everything the viewer draws, precomputed from a `BasePlateFEA.Result`. The charts use every frame of the result;
if the result was thinned before saving, pass the full curves as `history = (; step, N, M, θ, w)`. `curves` are
extra moment–rotation curves, named tuples `(label, kind, θ, M)` with `kind = :test` or `:reference`.
`second_order` reports the base moment including `N δ` (`BasePlateFEA.base_moment`). `actuator_length` is the
hinge-to-hinge length of the axial actuator of the test rig (drawn when the upright is modelled up to the load
point). The plate is one part and all upright walls another (one "Upright" checkbox).
"""
function ShowMeFEA.VizData(res::BasePlateFEA.Result; max_frames::Int = 40, second_order::Bool = false, thickness_scale::Real = 1.0,
                           history = nothing, actuator_length::Real = 0.0, curves = [])
    m = res.model.mesh; nn = size(m.x, 1); inp = res.model.inp
    els = [e for e in 1:length(m.conn) if !m.hole[e]]
    plate_els = [e for e in els if m.part[e] == 1]; up_els = [e for e in els if m.part[e] != 1]
    steel(p) = BasePlateFEA.part_steel(inp, Int(p))
    fyv(p) = (st = steel(p); isfinite(st.fy) ? Float64(st.fy) : Inf)
    normals(es) = [Tuple(Float64.(m.frames[m.part[e]][:, 3])) for e in es]
    parts = [ShellPart("Plate", [m.conn[e] for e in plate_els]; thickness = [m.thickness[e] for e in plate_els], fy = fyv(1), normals = normals(plate_els))]
    if !isempty(up_els)
        fys = unique(fyv(m.part[e]) for e in up_els)
        length(fys) == 1 || @warn "upright walls have different yield stresses $(fys); the viewer uses $(fys[1]) for the yield band"
        push!(parts, ShellPart("Upright", [m.conn[e] for e in up_els]; thickness = [m.thickness[e] for e in up_els], fy = fys[1], normals = normals(up_els), toggle = true))
    end
    model = ShellModel(m.x, parts; up = :z)
    order = vcat(plate_els, up_els)
    nf = length(res.frames)
    lo = vec(minimum(m.x, dims = 1)); hi = vec(maximum(m.x, dims = 1)); size_ = maximum(hi - lo)
    plate_t = Float64(inp.geometry.t); master = m.master
    h1, h2 = BasePlateFEA.rounded_heights(inp)
    load_v = 1 / h2; load_m = -(1 - h1 / h2)                     # lateral force and moment at the master node per unit first-order M
    jack_a = Float64(actuator_length); has_act = jack_a > 0 && abs(load_m) < 1e-9
    Mb = [BasePlateFEA.base_moment(res.model, f; second_order) for f in res.frames]
    Nv = [f.N for f in res.frames]; M1 = [f.M for f in res.frames]; θv = [f.θ for f in res.frames]; wv = [f.w for f in res.frames]
    load_ref = max(maximum(abs, Nv), 1e-9); lat_ref = max(maximum(abs, load_v .* M1), 1e-9)
    bolt = reduce(hcat, [f.bolt_force for f in res.frames]); nb = size(bolt, 1); bolt_ref = max(maximum(bolt), 1e-9)
    ex = (1, 0, 0); ey = (0, 1, 0); ez = (0, 0, 1)
    jack(k) = (d1 = res.frames[k].u[6(master-1)+2]; β = atan(d1, jack_a - res.frames[k].u[6(master-1)+3]);
               (; β, F1 = Nv[k] / cos(β), F2 = (d1 < 0 ? -1 : 1) * (load_v * M1[k] - Nv[k] * tan(β))))

    ekeys = (:vm_top, :vm_bot, :vm_mid, :peeq, :sx, :sy, :sx_top, :sx_bot, :sy_top, :sy_bot)
    frames = Frame[]
    off_load = zeros(Float32, 3, 60, nf); off_bf = zeros(Float32, 3, 10nb, nf); off_act = zeros(Float32, 3, 12, nf)
    notes_f = String[]; notes_a = String[]
    for (k, f) in enumerate(res.frames)
        U = reshape(f.u[1:6nn], 6, nn)
        fields = Dict{Symbol,Any}(key => f.fields[key][order] for key in ekeys)
        fields[:uz] = U[3, :]
        c = fill(NaN, nn); for (i, n) in enumerate(m.bp_nodes); c[n] = f.contact_stress[i]; end; fields[:contact] = c
        bstr = join([fmt(bolt[i, k]) for i in 1:nb], ", ")
        info = (f.step == 1 ? "Axial step" : "Moment step") * @sprintf(" &nbsp; <b>N</b> %s kip &nbsp; <b>M</b> %s kip-in &nbsp; <b>θ</b> %.5f rad &nbsp; ", fmt(Nv[k]), fmt(Mb[k]), θv[k]) *
               (has_act ? (j = jack(k); @sprintf("<b>F1</b> %.3f kip &nbsp; <b>F2</b> %s kip", j.F1, fmt(j.F2))) :
                          @sprintf("<b>axial</b> %s kip &nbsp; <b>lateral</b> %s kip", fmt(Nv[k]), fmt(load_v * M1[k]))) *
               " &nbsp; <b>bolt tension</b> $bstr kip &nbsp; <b>max contact</b> $(fmt(maximum(f.contact_stress))) ksi"
        push!(frames, Frame(U[1:3, :]; fields, label = "Step $(k - 1) / $(nf - 1)", info))
        # test loads at the master node (offsets relative to its displaced position): axial force along the actuator or
        # the vertical, the lateral force, and the moment that moves the lateral force down to the top of the model
        N = Nv[k]; V = load_v * M1[k]; Mt = load_m * M1[k]; dir = ez
        if has_act
            j = jack(k); V -= N * tan(j.β); N /= cos(j.β)
            d = (m.x[master, 1] - (m.x[master, 1] + U[1, master]), m.x[master, 2] - (m.x[master, 2] + U[2, master]), m.x[master, 3] + jack_a - (m.x[master, 3] + U[3, master]))
            dl = hypot(d...); dir = d ./ dl
        end
        ln = 0.2size_ * abs(N) / load_ref
        pts = arrow_points(ln .* dir, (0, 0, 0), ex, ey; show = abs(N) > 1e-9 * load_ref)
        lv = 0.6 * 0.2size_ * abs(V) / lat_ref; sg = V >= 0 ? 1 : -1
        append!(pts, arrow_points((0, -sg * lv, 0), (0, 0, 0), ex, ez; show = abs(V) > 1e-9 * load_ref))
        sm = Mt >= 0 ? 1 : -1
        append!(pts, arc_points((0, 0, 0), 0.07size_, ey, ez, sm * 0.5, sm * 5.2; n = ARC_N, show = abs(Mt) > 1e-9 * load_ref))
        for (i, p) in enumerate(pts); off_load[:, i, k] .= p; end
        for i in 1:nb
            F = bolt[i, k]; tip = (0, 0, plate_t / 2 + 0.2)
            for (q, p) in enumerate(arrow_points(tip .+ (0, 0, 0.14size_ * max(F, 0) / bolt_ref), tip, ex, ey; show = F > 1e-6 * bolt_ref))
                off_bf[:, 10(i - 1) + q, k] .= p
            end
        end
        if has_act   # actuator: hinged at the loaded node and at a fixed point jack_a above its undeformed position
            h = 0.03size_; p0 = (m.x[master, 1], m.x[master, 2], m.x[master, 3]); top = p0 .+ (0, 0, jack_a); z = (0, 0, 0)
            apts = [z, top, p0, top, top .- (0, h, 0), top .+ (0, h, 0), top .- (h, 0, 0), top .+ (h, 0, 0), z .- (0, h, 0), z .+ (0, h, 0), z .- (h, 0, 0), z .+ (h, 0, 0)]
            for (i, p) in enumerate(apts); off_act[:, i, k] .= p; end
        end
        ht = 1 / load_v
        fh = has_act ? (j = jack(k); @sprintf("<span style=\"color:#bf0d8c\">━</span> F1, along the actuator: %.3f kip = N / cos β, %.3f%% above the axial load N = F1 cos β = %.3f kip<br>", j.F1, 100(1 / cos(j.β) - 1), Nv[k]) *
                        @sprintf("<span style=\"color:#bf0d8c\">━</span> F2, lateral jack: %s kip, acting %s in above the plate (total lateral force F2 + F1 sin β: %s kip)<br>", fmt(j.F2), fmt(ht), fmt(load_v * M1[k]))) :
                       (@sprintf("<span style=\"color:#bf0d8c\">━</span> axial component of F1 (F1 cos β): %s kip<br>", fmt(Nv[k])) *
                        @sprintf("<span style=\"color:#bf0d8c\">━</span> total lateral force (F2 + F1 sin β): %s kip%s<br>", fmt(load_v * M1[k]), ht < 1e6 ? ", acting $(fmt(ht)) in above the plate" : ""))
        abs(load_m) > 1e-9 && (fh *= @sprintf("<span style=\"color:#bf0d8c\">⟳</span> %s kip-in: lateral force moved down to the top of the modelled upright<br>", fmt(abs(Mt))))
        for i in 1:nb
            fh *= "<span style=\"color:#0b0b0b\">━</span> bolt $i tension: " * (bolt[i, k] > 1e-6 * bolt_ref ? fmt(bolt[i, k]) * " kip" : "0 (not engaged)") * "<br>"
        end
        fh *= "arrow length ∝ force, with a separate scale for the axial force, the lateral force and the bolts" * (has_act ? "; F1 is drawn along the actuator" : "")
        push!(notes_f, fh)
        if has_act
            j = jack(k); d1 = U[2, master]
            push!(notes_a, @sprintf("<span style=\"color:#0d6673\">━</span> hinged at both ends, a = %s in (%.0f mm) between hinges; grey line: its position before loading<br>lateral displacement of the load point δ1: %s in<br>tilt β = arctan(δ1 / a): %.2f°",
                                    fmt(jack_a), jack_a * 25.4, fmt(abs(d1)), abs(j.β) * 180 / π))
        end
    end
    iup = length(parts)   # the loads and the actuator sit on the upright
    overlays = [Overlay("Force vectors", :segments, fill(master, 60), off_load; requires = iup > 1 ? iup : 0, notes = notes_f),
                Overlay("Bolt forces", :segments, repeat(Int.(m.bolt_nodes), inner = 10), off_bf; color = RGBAf(0.05, 0.05, 0.05, 1), toggle = false),
                Overlay("Bolts", :markers, Int.(m.bolt_nodes), vcat(zeros(Float32, 2, length(m.bolt_nodes)), fill(Float32(plate_t / 2), 1, length(m.bolt_nodes))); color = RGBAf(0.62, 0.64, 0.67, 1), marker = (0.3, 0.18))]
    has_act && push!(overlays, Overlay("Actuator", :segments, [master, 0, 0, 0, 0, 0, 0, 0, master, master, master, master], off_act;
                                       color = ACTUATOR_COLORS, requires = iup, notes = notes_a))
    fields = [
        FieldDef(:vm_surf, "von Mises stress, shell surfaces"; unit = "ksi", top = :vm_top, bot = :vm_bot, yield = true),
        FieldDef(:vm_mid, "von Mises stress, mid-surface"; unit = "ksi", yield = true),
        FieldDef(:vm_top, "von Mises stress, top (+normal) surface"; unit = "ksi", yield = true),
        FieldDef(:vm_bot, "von Mises stress, bottom (−normal) surface"; unit = "ksi", yield = true),
        FieldDef(:peeq, "Equivalent plastic strain"),
        FieldDef(:contact, "Contact stress on the concrete"; unit = "ksi"),
        FieldDef(:sx_surf, "σx, shell surfaces (plate x / along wall)"; unit = "ksi", kind = :div, top = :sx_top, bot = :sx_bot),
        FieldDef(:sy_surf, "σy, shell surfaces (plate y / vertical)"; unit = "ksi", kind = :div, top = :sy_top, bot = :sy_bot),
        FieldDef(:sx, "σx, membrane"; unit = "ksi", kind = :div),
        FieldDef(:sy, "σy, membrane"; unit = "ksi", kind = :div),
        FieldDef(:uz, "Vertical displacement"; unit = "in", kind = :div),
    ]
    hist = history === nothing ? (step = [f.step for f in res.frames], N = Nv, M = Mb, θ = θv, w = wv) :
           (step = Int.(history.step), N = Float64.(history.N), M = Float64.(history.M), θ = Float64.(history.θ), w = Float64.(history.w))
    hh1 = something(findlast(==(1), hist.step), 1); r1 = 1:hh1; r2 = hh1:length(hist.step)
    cv = NamedTuple[]
    tests = [c for c in curves if String(c.kind) == "test"]
    for (i, c) in enumerate(tests)
        push!(cv, curve(c.θ, c.M; color = (:gray40, 0.55), linewidth = 1.0, label = i == 1 ? "Tests" : nothing))
    end
    for c in curves
        String(c.kind) == "reference" && push!(cv, curve(c.θ, c.M; color = :darkorange, linewidth = 1.6, linestyle = :dash, label = c.label))
    end
    push!(cv, curve(hist.θ[r2], hist.M[r2]; label = "Model"))
    charts = [Chart("Base moment – rotation"; xlabel = "Rotation (rad)", ylabel = "Moment (kip-in)", curves = cv, marker = (x = θv, y = Mb), legend = isempty(curves) ? :none : :rb),
              Chart("Axial force – shortening"; xlabel = "Shortening at the rotation gauges (in)", ylabel = "Axial force (kip)",
                    curves = [curve(-hist.w[r1], hist.N[r1]), curve(-hist.w[r2], hist.N[r2]; linewidth = 1.2, linestyle = :dot)], marker = (x = -wv, y = Nv))]
    i1 = something(findlast(f -> f.step == 1, res.frames), 1)
    return VizData(model, frames; fields, overlays, charts, max_frames, keep = [i1], thickness_scale)
end

ShowMeFEA.viewer_app(res::BasePlateFEA.Result; max_frames::Int = 40, second_order::Bool = false, curves = [], kw...) =
    viewer_app(VizData(res; max_frames, second_order, curves); title = "Base plate model", kw...)
ShowMeFEA.export_viewer(path::AbstractString, res::BasePlateFEA.Result; max_frames::Int = 40, second_order::Bool = false, curves = [], kw...) =
    export_viewer(path, VizData(res; max_frames, second_order, curves); title = "Base plate model", kw...)
ShowMeFEA.serve_viewer(res::BasePlateFEA.Result; max_frames::Int = 40, second_order::Bool = false, curves = [], kw...) =
    serve_viewer(VizData(res; max_frames, second_order, curves); title = "Base plate model", kw...)
ShowMeFEA.render_image(path::AbstractString, res::BasePlateFEA.Result, frame::Int = 0; max_frames::Int = 40, second_order::Bool = false, kw...) =
    (v = VizData(res; max_frames, second_order); render_image(path, v, frame == 0 ? nframes(v) : frame; kw...))

end # module
