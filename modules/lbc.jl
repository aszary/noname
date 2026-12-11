# Based on Rahul Basu original C code.
module LBC

using GLMakie
using LinearAlgebra


# -----------------------------------------------------------------------------
# coortrans — 2-D coordinate rotation by angle θ (inverse / transpose matrix)
#
#   [ cos θ   sin θ ] [ x ]
#   [-sin θ   cos θ ] [ y ]
#
# This rotates the coordinate axes by +θ, which is equivalent to rotating
# the point itself by -θ.  Used to switch between the polar-cap frame
# (tilted by th_cap) and the display frame.
# -----------------------------------------------------------------------------
function coortrans(x_in::Float64, y_in::Float64, theta::Float64)
    x_out =  x_in * cos(theta) + y_in * sin(theta)
    y_out = -x_in * sin(theta) + y_in * cos(theta)
    return x_out, y_out
end


# -----------------------------------------------------------------------------
# sparkconfig — compute spark positions and rasterize them onto a grid
#
# Arguments
# ---------
#   th_sprk_u  : flat array of angular positions for upper-track sparks
#   th_sprk_d  : flat array of angular positions for lower-track sparks
#                (ring ii occupies indices (ii-1)*trk_max+1 .. (ii-1)*trk_max+trk_max)
#   N_up, N_dn : number of active sparks on the upper / lower track per ring
#   theta_sp   : angular spacing between sparks for each ring [rad]
#   h_sprk     : spark semi-axis (radius) [m]
#   h_drft     : raster grid step size [m]
#   a_cap      : polar cap major semi-axis [m]
#   b_cap      : polar cap minor semi-axis [m]
#   th_cap     : tilt angle of the cap ellipse [rad]
#   co_angl    : co-rotation phase offset [rad]
#   x_cent     : x-coordinate of the cap centre in display frame [m]
#   y_cent     : y-coordinate of the cap centre in display frame [m]
#   N_trk      : number of concentric spark rings
#   trk_max    : stride (maximum sparks per half-ring) in the flat arrays
#
# Returns
# -------
#   spark_x, spark_y : x/y coordinates of each spark centre [m]
#   spark_size        : effective semi-axis of each spark [m]
# -----------------------------------------------------------------------------
function sparkconfig(th_sprk_u, th_sprk_d, N_up, N_dn, theta_sp,
                     h_sprk, h_drft, a_cap, b_cap, th_cap,
                     co_angl, x_cent, y_cent, N_trk, trk_max)

    # Accumulate spark centre positions and their semi-axes
    spark_x    = Float64[]   # x-coordinate of each spark centre
    spark_y    = Float64[]   # y-coordinate of each spark centre
    spark_size = Float64[]   # effective semi-axis of each spark (may shrink near cap edge)

    # Start from the outermost ring and work inward
    a_out = a_cap               # outer major semi-axis of current ring [m]
    a_in  = a_out - 2.0 * h_sprk  # inner major semi-axis of current ring [m]
    b_out = b_cap
    b_in  = b_out - b_cap / a_cap * 2.0 * h_sprk

    for ring in 1:N_trk

        # Mid-line of the current annular ring
        a_trk = 0.5 * (a_out + a_in)   # major semi-axis of track mid-line
        b_trk = 0.5 * (b_out + b_in)   # minor semi-axis of track mid-line

        # Index offset into the flat angle arrays for this ring
        u_off = (ring - 1) * trk_max
        d_off = (ring - 1) * trk_max

        # ------------------------------------------------------------------
        # Upper half-ring: angles decrease from π toward 0 (clockwise drift)
        # ------------------------------------------------------------------
        for jj in 1:N_up[ring]

            ang = th_sprk_u[u_off + jj]   # angular position of this spark [rad]

            # Default spark centre on the track mid-line
            xi = a_trk * cos(ang - th_cap)
            yi = b_trk * sin(ang - th_cap)
            xs, ys = coortrans(xi, yi, -th_cap)
            xs += x_cent;  ys += y_cent
            a_s = h_sprk   # default spark semi-axis

            # --- Spark overlaps the leading edge of the cap (ang ≈ π) ---
            # When the spark is too close to the boundary it is clipped:
            # the semi-axis shrinks and the centre shifts outward.
            if π - co_angl - ang <= theta_sp[ring] / 2
                half_gap  = 0.5 * (π - co_angl - ang) + theta_sp[ring] / 4
                a_s       = a_trk * sin(half_gap)
                trk_a     = a_trk + h_sprk - a_s          # shifted track radius
                xi = trk_a * cos(π - co_angl - half_gap - th_cap)
                yi = trk_a * b_trk / a_trk * sin(π - co_angl - half_gap - th_cap)
                xs, ys = coortrans(xi, yi, -th_cap)
                xs += x_cent;  ys += y_cent
            end

            # --- Spark overlaps the trailing edge of the cap (ang ≈ 0) ---
            if ang <= theta_sp[ring] / 2 - co_angl
                half_gap  = 0.5 * (ang + theta_sp[ring] / 2 + co_angl)
                a_s       = a_trk * sin(half_gap)
                trk_a     = a_trk + h_sprk - a_s
                xi = trk_a * cos(half_gap - th_cap - co_angl)
                yi = trk_a * b_trk / a_trk * sin(half_gap - th_cap - co_angl)
                xs, ys = coortrans(xi, yi, -th_cap)
                xs += x_cent;  ys += y_cent
            end

            push!(spark_x, xs);  push!(spark_y, ys);  push!(spark_size, a_s)
        end

        # ------------------------------------------------------------------
        # Lower half-ring: angles increase from π toward 2π (anti-clockwise)
        # ------------------------------------------------------------------
        for jj in 1:N_dn[ring]

            ang = th_sprk_d[d_off + jj]

            # Default spark centre on the track mid-line
            xi = a_trk * cos(ang - th_cap)
            yi = b_trk * sin(ang - th_cap)
            xs, ys = coortrans(xi, yi, -th_cap)
            xs += x_cent;  ys += y_cent
            a_s = h_sprk

            # --- Spark overlaps the leading edge (ang ≈ π) ---
            if ang - π + co_angl <= theta_sp[ring] / 2
                half_gap = 0.5 * (ang - π + co_angl) + theta_sp[ring] / 4
                a_s      = a_trk * sin(half_gap)
                trk_a    = a_trk + h_sprk - a_s
                xi = trk_a * cos(π - co_angl + half_gap - th_cap)
                yi = trk_a * b_trk / a_trk * sin(π - co_angl + half_gap - th_cap)
                xs, ys = coortrans(xi, yi, -th_cap)
                xs += x_cent;  ys += y_cent
            end

            # --- Spark overlaps the trailing edge (ang ≈ 2π) ---
            if 2π - ang - co_angl <= theta_sp[ring] / 2
                half_gap = 0.5 * (2π - ang - co_angl) + theta_sp[ring] / 4
                a_s      = a_trk * sin(half_gap)
                trk_a    = a_trk + h_sprk - a_s
                xi = trk_a * cos(2π - half_gap - th_cap - co_angl)
                yi = trk_a * b_trk / a_trk * sin(2π - half_gap - th_cap - co_angl)
                xs, ys = coortrans(xi, yi, -th_cap)
                xs += x_cent;  ys += y_cent
            end

            push!(spark_x, xs);  push!(spark_y, ys);  push!(spark_size, a_s)
        end

        # ------------------------------------------------------------------
        # Fill the gap at the θ = π junction between upper and lower tracks.
        # A bridging spark is inserted if the angular gap there is wide enough.
        # ------------------------------------------------------------------
        if th_sprk_d[d_off + 1] - th_sprk_u[u_off + 1] >= theta_sp[ring]
            gap_half = 0.5 * (th_sprk_d[d_off + 1] - th_sprk_u[u_off + 1])
            a_s      = 0.5 * (2 * a_trk * sin(gap_half) - 2.0 * h_sprk)
            e_trk    = a_trk + h_sprk - a_s
            xi = e_trk * cos(π - th_cap - co_angl)
            yi = e_trk * b_trk / a_trk * sin(π - th_cap - co_angl)
            xs, ys = coortrans(xi, yi, -th_cap)
            push!(spark_x, xs + x_cent);  push!(spark_y, ys + y_cent);  push!(spark_size, a_s)
        end

        # ------------------------------------------------------------------
        # Fill the gap at the θ = 0 / 2π junction (end of the ring).
        # ------------------------------------------------------------------
        last_ang_upper = th_sprk_u[u_off + N_up[ring]]          # last upper-track angle
        last_ang_lower = 2π - th_sprk_d[d_off + N_dn[ring]]     # mirrored last lower angle
        gap_sum        = last_ang_lower + last_ang_upper

        if theta_sp[ring] <= gap_sum <= 2 * theta_sp[ring]
            a_s   = 0.5 * (2 * a_trk * sin(0.5 * gap_sum) - 2.0 * h_sprk)
            e_trk = a_trk + h_sprk - a_s
            xi = e_trk * cos(2π - th_cap - co_angl)
            yi = e_trk * b_trk / a_trk * sin(2π - th_cap - co_angl)
            xs, ys = coortrans(xi, yi, -th_cap)
            push!(spark_x, xs + x_cent);  push!(spark_y, ys + y_cent);  push!(spark_size, a_s)
        end

        # Step inward to the next ring
        a_out -= 2.0 * h_sprk;  a_in -= 2.0 * h_sprk
        b_out -= b_cap / a_cap * 2.0 * h_sprk
        b_in  -= b_cap / a_cap * 2.0 * h_sprk
    end # ring end

    # ------------------------------------------------------------------
    # Central (core) spark that fills the innermost region of the cap.
    # Its size is whatever remains after all rings have been laid down.
    # ------------------------------------------------------------------
    push!(spark_x, x_cent);  push!(spark_y, y_cent)
    push!(spark_size, a_cap - N_trk * 2.0 * h_sprk - 1.5 * h_drft)

    return spark_x, spark_y, spark_size
end


struct LBCSpark
    ang::Float64    # current angular position on track [rad]
    h::Float64      # native spark semi-major axis [m]
    th_sp::Float64  # native angular spacing 2π / N_s [rad]
end

function ring_geometry(a_cap::Float64, b_cap::Float64, h::Float64, ring::Int)
    a_o = a_cap - 2.0 * (ring - 1) * h
    a_i = a_o - 2.0 * h
    b_o = b_cap * (a_o / a_cap)
    b_i = b_cap * (a_i / a_cap)
    a_sprk = h
    b_sprk = h * b_cap / a_cap
    N_s = max(1, floor(Int, 0.75 * (a_o * b_o - a_i * b_i) / (a_sprk * b_sprk)))
    return 0.5 * (a_o + a_i), 0.5 * (b_o + b_i), 2π / N_s, N_s
end

function sparkconfig_conveyor(up_tracks, dn_tracks, cur_h, cur_h_drft,
                              a_cap, b_cap, th_cap, co_angl,
                              x_cent, y_cent, N_trk)
    spark_x    = Float64[]
    spark_y    = Float64[]
    spark_size = Float64[]

    for ring in 1:N_trk
        up = up_tracks[ring]
        dn = dn_tracks[ring]

        # Upper half-ring (angles decrease from π - co_angl toward -co_angl)
        for sp in up
            a_trk = a_cap - (2 * ring - 1) * sp.h
            b_trk = b_cap * (a_trk / a_cap)
            xi = a_trk * cos(sp.ang - th_cap)
            yi = b_trk * sin(sp.ang - th_cap)
            xs, ys = coortrans(xi, yi, -th_cap)
            xs += x_cent;  ys += y_cent
            a_s = sp.h

            if π - co_angl - sp.ang <= sp.th_sp / 2
                half_gap = 0.5 * (π - co_angl - sp.ang) + sp.th_sp / 4
                a_s      = a_trk * sin(half_gap)
                trk_a    = a_trk + sp.h - a_s
                xi = trk_a * cos(π - co_angl - half_gap - th_cap)
                yi = trk_a * b_trk / a_trk * sin(π - co_angl - half_gap - th_cap)
                xs, ys = coortrans(xi, yi, -th_cap)
                xs += x_cent;  ys += y_cent
            end

            if sp.ang <= sp.th_sp / 2 - co_angl
                half_gap = 0.5 * (sp.ang + sp.th_sp / 2 + co_angl)
                a_s      = a_trk * sin(half_gap)
                trk_a    = a_trk + sp.h - a_s
                xi = trk_a * cos(half_gap - th_cap - co_angl)
                yi = trk_a * b_trk / a_trk * sin(half_gap - th_cap - co_angl)
                xs, ys = coortrans(xi, yi, -th_cap)
                xs += x_cent;  ys += y_cent
            end

            if a_s > 0.0
                push!(spark_x, xs);  push!(spark_y, ys);  push!(spark_size, a_s)
            end
        end

        # Lower half-ring (angles increase from π - co_angl toward 2π - co_angl)
        for sp in dn
            a_trk = a_cap - (2 * ring - 1) * sp.h
            b_trk = b_cap * (a_trk / a_cap)
            xi = a_trk * cos(sp.ang - th_cap)
            yi = b_trk * sin(sp.ang - th_cap)
            xs, ys = coortrans(xi, yi, -th_cap)
            xs += x_cent;  ys += y_cent
            a_s = sp.h

            if sp.ang - π + co_angl <= sp.th_sp / 2
                half_gap = 0.5 * (sp.ang - π + co_angl) + sp.th_sp / 4
                a_s      = a_trk * sin(half_gap)
                trk_a    = a_trk + sp.h - a_s
                xi = trk_a * cos(π - co_angl + half_gap - th_cap)
                yi = trk_a * b_trk / a_trk * sin(π - co_angl + half_gap - th_cap)
                xs, ys = coortrans(xi, yi, -th_cap)
                xs += x_cent;  ys += y_cent
            end

            if 2π - sp.ang - co_angl <= sp.th_sp / 2
                half_gap = 0.5 * (2π - sp.ang - co_angl) + sp.th_sp / 4
                a_s      = a_trk * sin(half_gap)
                trk_a    = a_trk + sp.h - a_s
                xi = trk_a * cos(2π - half_gap - th_cap - co_angl)
                yi = trk_a * b_trk / a_trk * sin(2π - half_gap - th_cap - co_angl)
                xs, ys = coortrans(xi, yi, -th_cap)
                xs += x_cent;  ys += y_cent
            end

            if a_s > 0.0
                push!(spark_x, xs);  push!(spark_y, ys);  push!(spark_size, a_s)
            end
        end

        # Bridging spark at the leading junction (θ = π - co_angl)
        if !isempty(up) && !isempty(dn)
            u1, d1 = up[1], dn[1]
            gap_lead   = d1.ang - u1.ang
            th_sp_lead = 0.5 * (u1.th_sp + d1.th_sp)
            if gap_lead >= th_sp_lead
                h_lead = 0.5 * (u1.h + d1.h)
                a_trk  = a_cap - (2 * ring - 1) * h_lead
                b_trk  = b_cap * (a_trk / a_cap)
                a_s    = min(cur_h, 0.5 * (2.0 * a_trk * sin(0.5 * gap_lead) - 2.0 * h_lead))
                if a_s > 0.0
                    e_trk = a_trk + h_lead - a_s
                    xi = e_trk * cos(π - th_cap - co_angl)
                    yi = e_trk * b_trk / a_trk * sin(π - th_cap - co_angl)
                    xs, ys = coortrans(xi, yi, -th_cap)
                    push!(spark_x, xs + x_cent);  push!(spark_y, ys + y_cent);  push!(spark_size, a_s)
                end
            end

            # Bridging spark at the trailing junction (θ = 2π - co_angl)
            ul, dl = up[end], dn[end]
            gap_sum   = ul.ang + (2π - dl.ang)
            th_sp_end = 0.5 * (ul.th_sp + dl.th_sp)
            if th_sp_end <= gap_sum <= 2.0 * th_sp_end
                h_end = 0.5 * (ul.h + dl.h)
                a_trk = a_cap - (2 * ring - 1) * h_end
                b_trk = b_cap * (a_trk / a_cap)
                a_s   = 0.5 * (2.0 * a_trk * sin(0.5 * gap_sum) - 2.0 * h_end)
                if a_s > 0.0
                    e_trk = a_trk + h_end - a_s
                    xi = e_trk * cos(2π - th_cap - co_angl)
                    yi = e_trk * b_trk / a_trk * sin(2π - th_cap - co_angl)
                    xs, ys = coortrans(xi, yi, -th_cap)
                    push!(spark_x, xs + x_cent);  push!(spark_y, ys + y_cent);  push!(spark_size, a_s)
                end
            end
        end
    end

    # Central core spark (skipped automatically when <= 0, e.g. at aliased P3 < 2)
    core_size = a_cap - N_trk * 2.0 * cur_h - 1.5 * cur_h_drft
    if core_size > 0.0
        push!(spark_x, x_cent);  push!(spark_y, y_cent);  push!(spark_size, core_size)
    end

    return spark_x, spark_y, spark_size
end


function generate_sparks(psr, ef; th_cap=30.0, a_cap=15.0, b_cap=5.0, co_angl=45.0,
                         h_sprk=2.6, h_drft=0.1, n_steps=100)

    th_cap  = deg2rad(th_cap)
    co_angl = deg2rad(co_angl)
    a_cap   = Float64(a_cap)
    b_cap   = Float64(b_cap)

    x_cent = sqrt((a_cap * cos(th_cap))^2 + (b_cap * sin(th_cap))^2)
    y_cent = sqrt((a_cap * sin(th_cap))^2 + (b_cap * cos(th_cap))^2)

    h0    = isa(h_sprk, AbstractArray) ? Float64(h_sprk[1])   : Float64(h_sprk)
    h_max = isa(h_sprk, AbstractArray) ? maximum(Float64.(h_sprk)) : Float64(h_sprk)
    N_trk = max(1, floor(Int, a_cap / (2.0 * h_max)))

    up_tracks = [LBCSpark[] for _ in 1:N_trk]
    dn_tracks = [LBCSpark[] for _ in 1:N_trk]

    # Initialise tracks identically to original LBC
    for ring in 1:N_trk
        _, _, th0, _ = ring_geometry(a_cap, b_cap, h0, ring)
        ang = π - th0 / 2.0 - co_angl
        while ang >= -co_angl
            push!(up_tracks[ring], LBCSpark(ang, h0, th0))
            ang -= th0
        end
        ang = π + th0 / 2.0 - co_angl
        while ang <= 2π - co_angl
            push!(dn_tracks[ring], LBCSpark(ang, h0, th0))
            ang += th0
        end
    end

    positions = Vector{Vector{Vector{Float64}}}()
    sizes     = Vector{Vector{Float64}}()

    for step in 1:n_steps
        cur_h      = isa(h_sprk, AbstractArray) ? Float64(h_sprk[mod1(step, length(h_sprk))]) : Float64(h_sprk)
        cur_h_drft = isa(h_drft, AbstractArray) ? Float64(h_drft[mod1(step, length(h_drft))]) : Float64(h_drft)

        mean_outer_radius = a_cap - cur_h
        del_theta_drift   = cur_h_drft / mean_outer_radius

        for ring in 1:N_trk
            _, _, cur_th_sp, _ = ring_geometry(a_cap, b_cap, cur_h, ring)

            # Advance upper track smoothly and spawn new sparks at the birth boundary
            up = up_tracks[ring]
            for k in eachindex(up)
                up[k] = LBCSpark(up[k].ang - del_theta_drift, up[k].h, up[k].th_sp)
            end
            filter!(sp -> sp.ang >= -co_angl, up)
            if isempty(up)
                push!(up, LBCSpark(π - cur_th_sp / 2.0 - co_angl, cur_h, cur_th_sp))
            else
                while (π - co_angl) - up[1].ang > 0.5 * (up[1].th_sp + cur_th_sp)
                    new_ang = up[1].ang + 0.5 * (up[1].th_sp + cur_th_sp)
                    pushfirst!(up, LBCSpark(new_ang, cur_h, cur_th_sp))
                end
            end

            # Advance lower track smoothly and spawn new sparks at the birth boundary
            dn = dn_tracks[ring]
            for k in eachindex(dn)
                dn[k] = LBCSpark(dn[k].ang + del_theta_drift, dn[k].h, dn[k].th_sp)
            end
            filter!(sp -> sp.ang <= 2π - co_angl, dn)
            if isempty(dn)
                push!(dn, LBCSpark(π + cur_th_sp / 2.0 - co_angl, cur_h, cur_th_sp))
            else
                while dn[1].ang - (π - co_angl) > 0.5 * (dn[1].th_sp + cur_th_sp)
                    new_ang = dn[1].ang - 0.5 * (dn[1].th_sp + cur_th_sp)
                    pushfirst!(dn, LBCSpark(new_ang, cur_h, cur_th_sp))
                end
            end
        end

        sx, sy, ss = sparkconfig_conveyor(up_tracks, dn_tracks, cur_h, cur_h_drft,
                                          a_cap, b_cap, th_cap, co_angl,
                                          x_cent, y_cent, N_trk)

        sparks_3d = Vector{Vector{Float64}}()
        for i in eachindex(sx)
            dx = ef.center_local[1] + sx[i] - x_cent
            dy = ef.center_local[2] + sy[i] - y_cent
            p  = ef.centroid + dx * ef.x_hat + dy * ef.y_hat
            push!(sparks_3d, p / norm(p) * psr.r)
        end
        push!(positions, sparks_3d)
        push!(sizes, ss)
    end

    return positions, sizes
end



# -----------------------------------------------------------------------------
# generate_sparks — compute spark positions and sizes without animation
#
# Same parameters as animate(), plus:
#   n_steps    : total number of drift steps to simulate
#
# Returns two vectors, one entry per step:
#   positions  : Vector of (spark_x, spark_y) tuples
#   sizes      : Vector of spark_size arrays
# -----------------------------------------------------------------------------
function generate_sparks2(psr, ef; th_cap=30.0, a_cap=15.0, b_cap=5.0, co_angl=45.0,
                          h_sprk=2.6, h_drft=0.1, n_steps=100)

    th_cap  = deg2rad(th_cap)
    co_angl = deg2rad(co_angl)

    a_sprk = h_sprk
    b_sprk = a_sprk * b_cap / a_cap

    x_cent = sqrt((a_cap * cos(th_cap))^2 + (b_cap * sin(th_cap))^2)
    y_cent = sqrt((a_cap * sin(th_cap))^2 + (b_cap * cos(th_cap))^2)

    N_trk = floor(Int, b_cap / (2 * b_sprk))

    theta_sp = zeros(Float64, N_trk)
    let a_o = a_cap, a_i = a_o - 2*a_sprk,
        b_o = b_cap, b_i = b_o - 2*b_sprk
        for ring in 1:N_trk
            N_s = floor(Int, 0.75 * (a_o*b_o - a_i*b_i) / (a_sprk*b_sprk))
            theta_sp[ring] = 2π / N_s
            a_o -= 2*a_sprk;  a_i -= 2*a_sprk
            b_o -= 2*b_sprk;  b_i -= 2*b_sprk
        end
    end

    trk_max = floor(Int,
        0.75 * (a_cap*b_cap - (a_cap - 2*a_sprk)*(b_cap - 2*b_sprk)) /
        (a_sprk * b_sprk) / 2) + 1

    sz        = 2 * trk_max * N_trk + 2
    th_sprk_u = zeros(Float64, sz)
    th_sprk_d = zeros(Float64, sz)
    N_up      = zeros(Int, N_trk)
    N_dn      = zeros(Int, N_trk)

    for ring in 1:N_trk
        u_off = (ring - 1) * trk_max
        d_off = (ring - 1) * trk_max
        th_sprk_u[u_off + 1] = π - theta_sp[ring] / 2 - co_angl
        N_up[ring] = 1
        while th_sprk_u[u_off + N_up[ring]] >= theta_sp[ring] - co_angl
            th_sprk_u[u_off + N_up[ring] + 1] = th_sprk_u[u_off + N_up[ring]] - theta_sp[ring]
            N_up[ring] += 1
        end
        th_sprk_d[d_off + 1] = π + theta_sp[ring] / 2 - co_angl
        N_dn[ring] = 1
        while th_sprk_d[d_off + N_dn[ring]] <= 2π - theta_sp[ring] - co_angl
            th_sprk_d[d_off + N_dn[ring] + 1] = th_sprk_d[d_off + N_dn[ring]] + theta_sp[ring]
            N_dn[ring] += 1
        end
    end

    mean_outer_radius = 0.5 * (a_cap + (a_cap - 2 * a_sprk))

    positions = Vector{Vector{Vector{Float64}}}()
    sizes     = Vector{Vector{Float64}}()

    for step in 1:n_steps
        
        # =========================================================
        # KLUCZOWA ZMIANA: POBIERANIE WŁAŚCIWEGO h_drft DLA TEGO KROKU
        # =========================================================
        current_h_drft = isa(h_drft, AbstractArray) ? h_drft[mod1(step, length(h_drft))] : h_drft
        del_theta_drift = current_h_drft / mean_outer_radius

        # h_drft may be a single constant value, or an array with one value
        # per step (to follow a P3 that changes from pulse to pulse)
        current_h_drft  = isa(h_drft, AbstractArray) ? h_drft[mod1(step, length(h_drft))] : h_drft
        del_theta_drift = current_h_drft / mean_outer_radius

        # advance angles by one drift step
        for ring in 1:N_trk
            u_off = (ring - 1) * trk_max
            d_off = (ring - 1) * trk_max
            th_sprk_u[u_off + 1] -= del_theta_drift
            if th_sprk_u[u_off + 1] < π - theta_sp[ring] - co_angl
                th_sprk_u[u_off + 1] += theta_sp[ring]
            end
            N_up[ring] = 1
            while th_sprk_u[u_off + N_up[ring]] >= theta_sp[ring] - co_angl
                th_sprk_u[u_off + N_up[ring] + 1] = th_sprk_u[u_off + N_up[ring]] - theta_sp[ring]
                N_up[ring] += 1
            end
            th_sprk_d[d_off + 1] += del_theta_drift
            if th_sprk_d[d_off + 1] > π + theta_sp[ring] - co_angl
                th_sprk_d[d_off + 1] -= theta_sp[ring]
            end
            N_dn[ring] = 1
            while th_sprk_d[d_off + N_dn[ring]] <= 2π - theta_sp[ring] - co_angl
                th_sprk_d[d_off + N_dn[ring] + 1] = th_sprk_d[d_off + N_dn[ring]] + theta_sp[ring]
                N_dn[ring] += 1
            end
        end

        # PRZEKAZUJEMY DO SPARKCONFIG TYLKO JEDNĄ, SKALARNA WARTOSC (current_h_drft)
        sx, sy, ss = sparkconfig(th_sprk_u, th_sprk_d, N_up, N_dn, theta_sp,
                                 h_sprk, current_h_drft, a_cap, b_cap, th_cap,
                                 co_angl, x_cent, y_cent, N_trk, trk_max)
        sparks_3d = Vector{Vector{Float64}}()
        for i in eachindex(sx)
            dx = ef.center_local[1] + sx[i] - x_cent
            dy = ef.center_local[2] + sy[i] - y_cent
            p = ef.centroid + dx * ef.x_hat + dy * ef.y_hat
            push!(sparks_3d, p / norm(p) * psr.r)
        end
        push!(positions, sparks_3d)
        push!(sizes, ss)
    end

    return positions, sizes
end


function animate(;ntime=200, th_cap=30.0, a_cap=15.0, b_cap=5.0, co_angl=45.0, h_sprk=2.6, h_drft=0.1)
    
    th_cap = deg2rad(th_cap)
    co_angl = deg2rad(co_angl)

    # Spark ellipticity follows the cap ellipticity
    a_sprk = h_sprk
    b_sprk = a_sprk * b_cap / a_cap

    # Centre of the polar cap ellipse in the display (rotated) coordinate frame.
    # These are the projection lengths of the cap semi-axes onto each display axis.
    x_cent = sqrt((a_cap * cos(th_cap))^2 + (b_cap * sin(th_cap))^2)
    y_cent = sqrt((a_cap * sin(th_cap))^2 + (b_cap * cos(th_cap))^2)

    # Number of concentric spark rings that fit inside the cap
    N_trk = floor(Int, b_cap / (2 * b_sprk))   # ≡ floor(a_cap / (2*h_sprk))

    println(stderr, "N_trk = $N_trk   a_cap = $a_cap   b_cap = $b_cap")

    # -------------------------------------------------------------------------
    # Angular spacing between neighbouring sparks on each ring.
    # -------------------------------------------------------------------------
    theta_sp = zeros(Float64, N_trk)
    let a_o = a_cap, a_i = a_o - 2*a_sprk,
        b_o = b_cap, b_i = b_o - 2*b_sprk
        for ring in 1:N_trk
            N_s = floor(Int, 0.75 * (a_o*b_o - a_i*b_i) / (a_sprk*b_sprk))
            theta_sp[ring] = 2π / N_s
            a_o -= 2*a_sprk;  a_i -= 2*a_sprk
            b_o -= 2*b_sprk;  b_i -= 2*b_sprk
        end
    end

    # -------------------------------------------------------------------------
    # Flat (1-D) storage for angular positions of sparks on each ring.
    # -------------------------------------------------------------------------
    trk_max = floor(Int,
        0.75 * (a_cap*b_cap - (a_cap - 2*a_sprk)*(b_cap - 2*b_sprk)) /
        (a_sprk * b_sprk) / 2) + 1

    sz        = 2 * trk_max * N_trk + 2
    th_sprk_u = zeros(Float64, sz)   # angular positions of sparks on upper half-rings
    th_sprk_d = zeros(Float64, sz)   # angular positions of sparks on lower half-rings
    N_up      = zeros(Int, N_trk)    # active spark count on upper track, per ring
    N_dn      = zeros(Int, N_trk)    # active spark count on lower track, per ring

    # -------------------------------------------------------------------------
    # Initialise spark angular positions.
    # -------------------------------------------------------------------------
    for ring in 1:N_trk
        u_off = (ring - 1) * trk_max
        d_off = (ring - 1) * trk_max

        # Upper track: first spark just inside the leading edge (θ < π)
        th_sprk_u[u_off + 1] = π - theta_sp[ring] / 2 - co_angl
        N_up[ring] = 1
        while th_sprk_u[u_off + N_up[ring]] >= theta_sp[ring] - co_angl
            th_sprk_u[u_off + N_up[ring] + 1] = th_sprk_u[u_off + N_up[ring]] - theta_sp[ring]
            N_up[ring] += 1
        end

        # Lower track: first spark just past the leading edge (θ > π)
        th_sprk_d[d_off + 1] = π + theta_sp[ring] / 2 - co_angl
        N_dn[ring] = 1
        while th_sprk_d[d_off + N_dn[ring]] <= 2π - theta_sp[ring] - co_angl
            th_sprk_d[d_off + N_dn[ring] + 1] = th_sprk_d[d_off + N_dn[ring]] + theta_sp[ring]
            N_dn[ring] += 1
        end
    end

    # -------------------------------------------------------------------------
    # Polar cap boundary ellipse (for the plot outline)
    # -------------------------------------------------------------------------
    ts      = range(0.0, 2π; length = 101)
    x_elips = [coortrans(a_cap*cos(t), b_cap*sin(t), -th_cap)[1] + x_cent for t in ts]
    y_elips = [coortrans(a_cap*cos(t), b_cap*sin(t), -th_cap)[2] + y_cent for t in ts]

    # -------------------------------------------------------------------------
    # GLMakie figure and axes
    # -------------------------------------------------------------------------
    fig       = Figure(size = (600, 600))
    title_obs = Observable("Iteration # 1")     # Observable so the title updates live
    ax = Axis(fig[1, 1];
              xlabel  = "X (m)",
              ylabel  = "Y (m)",
              title   = title_obs,
              aspect  = DataAspect())
    xlims!(ax, 0.0, 2 * x_cent)
    ylims!(ax, 0.0, 2 * y_cent)

    lines!(ax, x_elips, y_elips; color = :black, linewidth = 2)

    spark_pts   = Observable(Point2f[])   # spark centre positions
    spark_sizes = Observable(Vec2f[])     # spark diameters (major, minor) in data units
    scatter!(ax, spark_pts; markersize = spark_sizes, markerspace = :data,
             color = :steelblue, marker = :circle, rotation = -th_cap)

    display(fig)

    mean_outer_radius = 0.5 * (a_cap + (a_cap - 2 * a_sprk))

    # =========================================================================
    # Time-evolution loop
    # =========================================================================
    for step in 1:ntime
        
        # POBIERANIE DYNAMICZNEGO DRFITU DO ANIMACJI W RAMCE LBC
        current_h_drft = isa(h_drft, AbstractArray) ? h_drft[mod1(step, length(h_drft))] : h_drft
        del_theta_drift = current_h_drft / mean_outer_radius

        # h_drft may be a single constant value, or an array with one value
        # per frame (to follow a P3 that changes from pulse to pulse)
        current_h_drft  = isa(h_drft, AbstractArray) ? h_drft[mod1(step, length(h_drft))] : h_drft
        del_theta_drift = current_h_drft / mean_outer_radius   # arc length → angle [rad/frame]

        # Compute spark positions and sizes for the current angles
        sx, sy, ss = sparkconfig(th_sprk_u, th_sprk_d, N_up, N_dn, theta_sp,
                                  h_sprk, current_h_drft, a_cap, b_cap, th_cap,
                                  co_angl, x_cent, y_cent, N_trk, trk_max)

        # Push new spark data to the plot and update the frame counter in the title
        spark_pts[]   = Point2f.(sx, sy)
        spark_sizes[] = Vec2f.(2.0 .* ss, 2.0 .* ss .* b_cap ./ a_cap)   # elliptical: (major, minor) diameters
        title_obs[]   = "Iteration # $step"
        sleep(0.05)   # ~50 ms per frame — matches the delay(50) call in the C original
        println("Number of sparks: ", length(sx))

        # ---------------------------------------------------------------------
        # Advance spark angles by one drift step and rebuild the spark lists.
        # ---------------------------------------------------------------------
        for ring in 1:N_trk
            u_off = (ring - 1) * trk_max
            d_off = (ring - 1) * trk_max

            # -- Upper track --
            th_sprk_u[u_off + 1] -= del_theta_drift
            # Wrap if the first spark has drifted past the allowed range
            if th_sprk_u[u_off + 1] < π - theta_sp[ring] - co_angl
                th_sprk_u[u_off + 1] += theta_sp[ring]
            end
            # Recompute the full list of upper-track angles from the first spark
            N_up[ring] = 1
            while th_sprk_u[u_off + N_up[ring]] >= theta_sp[ring] - co_angl
                th_sprk_u[u_off + N_up[ring] + 1] = th_sprk_u[u_off + N_up[ring]] - theta_sp[ring]
                N_up[ring] += 1
            end

            # -- Lower track --
            th_sprk_d[d_off + 1] += del_theta_drift
            # Wrap if the first spark has drifted past the allowed range
            if th_sprk_d[d_off + 1] > π + theta_sp[ring] - co_angl
                th_sprk_d[d_off + 1] -= theta_sp[ring]
            end
            # Recompute the full list of lower-track angles from the first spark
            N_dn[ring] = 1
            while th_sprk_d[d_off + N_dn[ring]] <= 2π - theta_sp[ring] - co_angl
                th_sprk_d[d_off + N_dn[ring] + 1] = th_sprk_d[d_off + N_dn[ring]] + theta_sp[ring]
                N_dn[ring] += 1
            end
        end
    end

    println("Animation complete. Close the window to exit.")
    # Keep the process alive until the user closes the Makie window
    while events(fig).window_open[]
        sleep(0.1)
    end
end




end # module LBC