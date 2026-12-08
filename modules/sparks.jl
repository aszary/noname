module Sparks
    using LinearAlgebra
    using Statistics
    using PyCall
    using JLD2
    using FileIO
    import ..Lines
    include("functions.jl")
    include("field.jl")
    include("lbc.jl")


    """

    Random sparks at the polar cap (grids will be generated later!)

    # Arguments

    - min_dist: minimum distant in meters

    """
    function random_sparks!(psr; min_dist=40, trials=1000)
        sp = []

        # maximum theta
        thm = asin((psr.r_pc - min_dist) / psr.r) # plus distance from pc boundry condition
        for i in 1:trials
            phi = rand() * 2pi
            theta = rand() * thm
            car = Functions.spherical2cartesian([psr.r, theta, phi])
            md = 2 * min_dist
            for s in sp
                dist = norm([s[1], s[2], s[3]] - [car[1], car[2], car[3]])
                if dist < md
                    md = dist
                end
            end
            if md > min_dist
                push!(sp, [car[1], car[2], car[3]])
            end
        end
        psr.sparks = sp
        println("Number of sparks added: ", size(sp)[1])
    end


    """
    simple square grid, but different data size => applicable for gradient calculation
    

    # try this https://stackoverflow.com/questions/40338386/calculating-a-3d-gradient-with-unevenly-spaced-points next time?
    """
    function create_grid!(psr; size=50)
        r = psr.r # stellar radius in meters

        pc = psr.pc

        x_min, x_max = extrema(pc[1])
        y_min, y_max = extrema(pc[2])
        # TODO works only for dipole field 
        z_min = pc[3][1] # for dipole field any point should be fine  

        more = 1.2 # was 1.1 earlier

        xs = range(more*x_min, more*x_max, length=size)
        ys = range(more*y_min, more*y_max, length=size)
        gr_x = xs
        gr_y = ys
        gr_z = zeros((size, size))
        for (i, xx) in enumerate(xs)
            for (j, yy) in enumerate(ys)
                zz = sqrt(r^2 - xx^2 - yy^2)
                if zz >= z_min
                    gr_z[i, j] = zz
                else
                    gr_z[i, j] = 0  # zero used as magic number if point is outsied of polar cap
                end
            end
        end
        psr.grid = [gr_x, gr_y, gr_z]
    end


    """
    Random sparks for new grid shape (x[size], y[size], z[size, size])
    sparks only by index [i, j] -> location is in grid

    # Arguments

    - min_dist: minimum distant in meters

    """
    function random_sparks_grid!(psr; min_dist=40, trials=1000)
        gr = psr.grid
        grid_size = size(gr[1])[1]
        sp = Vector{Float64}[]
        for i in 1:trials
            ii = rand(1:grid_size)
            jj = rand(1:grid_size)
            x = gr[1][ii]
            y = gr[2][jj]
            z = gr[3][ii, jj]
            if !([ii, jj] in sp) && (z !=0) # not in sparks # remember to skip z=0
                md = 2 * min_dist
                # check distance between sparks
                for si in sp
                    sx = gr[1][round(Int,si[1])]
                    sy = gr[2][round(Int,si[2])]
                    sz = gr[3][round(Int,si[1]), round(Int,si[2])]
                    dist = norm([sx, sy, sz] - [x, y, z])
                    #println(dist)
                    if dist < md
                        md = dist
                    end
                end
                for i in 1:size(psr.pc[1])[1]
                    dist = norm([x, y, z] - [psr.pc[1][i], psr.pc[2][i], psr.pc[3][i]])
                    if dist < md
                        md = dist
                    end
                end
                if md > min_dist
                    push!(sp, [ii, jj])
                end
            end
        end
        #psr.sparks = convert(Array{Float64,1}, sp)
        psr.sparks = sp
        println("Number of sparks added: ", size(sp)[1])
    end


    """
    E×B drift velocity at surface point (x, y): v = E×B / B².

    Multiplied by |B_pole|² (= 4 for the normalised dipole, |B| = 2 at the pole) so that the
    speed at the pole is identical to the old v = E×B. Existing `speedup` values (e.g. in the
    JSON configs) therefore keep their calibration; only the spatial dependence becomes correct.
    """
    const B_POLE2 = 4.0

    function drift_velocity(E, x, y, psr)
        B = Field.bd(x, y, psr)
        return cross(E, B) .* (B_POLE2 / dot(B, B))
    end


    """
    Calculates electric potential, electric field and drift velocity for sparks locations in psr.sparks ..
    """
    function calculate_potential_sparks!(psr; bnd=nothing)

        gr = psr.grid
        grid_size = size(gr[1])[1]
        sp = psr.sparks
        spark_num = size(sp)[1]
        # auxiliary boundary charges (equipotential cap edge), see cap_boundary
        sigma = isnothing(bnd) ? nothing : boundary_charges(sp, bnd)

        vs = Array{Float64}(undef, grid_size, grid_size)

        v_min =  1e50
        v_max =  -1e50

        for i in 1:grid_size
            for j in 1:grid_size
                vv = 0
                for k in 1:spark_num
                    (ii, jj) = sp[k]
                    if (gr[3][i, j]!=0) # (ii != i) && (jj !=j) && (gr[3][i, j]!=0) # why? 0 magic number
                        sx = sp[k][1]
                        sy = sp[k][2]
                        sz = sp[k][3]
                        dist = norm([gr[1][i], gr[2][j], gr[3][i, j]] - [sx, sy, sz])
                        #vv += v(dist) # nice looking dots (Inf) in the plot, but no
                        if dist != 0
                            vv += v(dist)
                        end
                    end
                end
                if !isnothing(sigma) && gr[3][i, j] != 0
                    p = [gr[1][i], gr[2][j], gr[3][i, j]]
                    for (kq, q) in enumerate(bnd.q)
                        vv += sigma[kq] * log(norm(p - q))
                    end
                end
                if gr[3][i, j] != 0
                    vs[i, j] = vv
                else
                    vs[i, j] = 0
                end
            end
        end

        # set 0 potential (beyound the polar cap) to NaN
        for i in 1:grid_size
            for j in 1:grid_size
                if vs[i, j] == 0
                    vs[i, j] = NaN # kind of works, set to 0 for checks
                end
            end
        end

        # calculate electric field
        ex = Array{Float64}(undef, grid_size, grid_size)
        ey = Array{Float64}(undef, grid_size, grid_size)

        # julia solution
        grad_v2 = Functions.numpy_gradient_2d(vs)
        grad_vx = grad_v2[1]
        grad_vy = grad_v2[2]
        ex = - grad_vx
        ey =  - grad_vy

        # calculate drift velocity
        vdx = Array{Float64}(undef, grid_size, grid_size)
        vdy = Array{Float64}(undef, grid_size, grid_size)
        for i in 1:grid_size
            for j in 1:grid_size
                E = [ex[i, j], ey[i, j], 0]
                v = drift_velocity(E, gr[1][i], gr[2][j], psr)
                vdx[i, j] = v[1]
                vdy[i, j] = v[2]
            end
        end

        #println(typeof(grad_v2))
        psr.potential = vs
        push!(psr.potential_simulation, deepcopy(vs))
        psr.electric_field = [ex, ey]
        psr.drift_velocity = [vdx, vdy]
    end

    
    """
    Calculates electric potential, electric field and drift velocity for sparks defined by the full grid indexes...
    """
    function calculate_potential!(psr)
        gr = psr.grid
        grid_size = size(gr[1])[1]
        sp = psr.sparks
        spark_num = size(sp)[1]

        vs = Array{Float64}(undef, grid_size, grid_size)

        v_min =  1e50
        v_max =  -1e50

        for i in 1:grid_size
            for j in 1:grid_size
                vv = 0
                for k in 1:spark_num
                    (ii, jj) = sp[k]
                    if (gr[3][i, j]!=0) # (ii != i) && (jj !=j) && (gr[3][i, j]!=0) # why?
                        sx = gr[1][round(Int,ii)]
                        sy = gr[2][round(Int,jj)]
                        sz = gr[3][round(Int,ii), round(Int,jj)]
                        dist = norm([gr[1][i], gr[2][j], gr[3][i, j]] - [sx, sy, sz])
                        #vv += v(dist) # nice looking dots (Inf) in the plot, but no
                        if dist != 0
                            vv += v(dist)
                        end
                    end
                end
                if gr[3][i, j] != 0
                    vs[i, j] = vv
                else
                    vs[i, j] = 0
                end
            end
        end

        # set 0 potential (beyound the polar cap) to NaN
        for i in 1:grid_size
            for j in 1:grid_size
                if vs[i, j] == 0
                    vs[i, j] = NaN # kind of works, set to 0 for checks
                end
            end
        end

        # calculate electric field
        ex = Array{Float64}(undef, grid_size, grid_size)
        ey = Array{Float64}(undef, grid_size, grid_size)

        # julia solution
        grad_v2 = Functions.numpy_gradient_2d(vs)
        grad_vx = grad_v2[1]
        grad_vy = grad_v2[2]
        ex = - grad_vx
        ey =  - grad_vy

        # python gradient calculation
        # find julia solution (done?)
        #=
        np = pyimport("numpy")
        grad_v2 = np.gradient(vs)
        grad_vx = grad_v2[1]
        grad_vy = grad_v2[2]
        ex0 = - grad_vx
        ey0 =  - grad_vy

        # Sprawdzenie czy wyniki są identyczne
        # change vs[i, j] = NaN to vs[i, j] = 0 above

        println("ex0 == ex: ", ex0 == ex)
        println("ey0 == ey: ", ey0 == ey)

        # Sprawdzenie z tolerancją (bardziej praktyczne dla float)
        println("ex0 ≈ ex: ", isapprox(ex0, ex))
        println("ey0 ≈ ey: ", isapprox(ey0, ey))

        # Maksymalna różnica
        println("Max różnica ex: ", maximum(abs.(ex0 .- ex)))
        println("Max różnica ey: ", maximum(abs.(ey0 .- ey)))
        =#

        # calculate drift velocity
        vdx = Array{Float64}(undef, grid_size, grid_size)
        vdy = Array{Float64}(undef, grid_size, grid_size)
        for i in 1:grid_size
            for j in 1:grid_size
                E = [ex[i, j], ey[i, j], 0]
                v = drift_velocity(E, gr[1][i], gr[2][j], psr)
                vdx[i, j] = v[1]
                vdy[i, j] = v[2]
            end
        end

        psr.potential = vs
        psr.electric_field = [ex, ey]
        psr.drift_velocity = [vdx, vdy]
    end


    """

    Initiate sparks at the polar cap (grids will be generated later!)
    Same distance between sparks at the tracks

    # Arguments

    - rs: list of tracks radius
    - num: number of sparks at the inner track

    """
    function init_sparks1!(psr; rfs=[0.295, 0.5], num=3, center=true)
        sp = Vector{Float64}[]

        # at the center
        if center == true
            car = Functions.spherical2cartesian([psr.r, 0, 0])
            push!(sp, [car[1], car[2], car[3]])
        end

        c1 = nothing
        for (i, rf) in enumerate(rfs)
            r = psr.r_pc * rf
            thm = asin(r / psr.r)
            if i == 1
                c1 = 2 * pi * r
                for phi in range(0, 2pi, length=num+1)[1:num] # really?
                    car = Functions.spherical2cartesian([psr.r, thm, phi])
                    push!(sp, [car[1], car[2], car[3]])
                    #println(phi)
                end
            else
                # calculate track cicumference to adjust track radius
                ci = 2 * pi * r
                num_new = convert(Int, ceil(ci / c1) * num)
                ci_new = ceil(ci / c1) * c1
                r_new = ci_new / (2 * pi)
                println("Radius of track no. $i adjusted to $(r_new/psr.r_pc)")
                thm = asin(r_new / psr.r)
                for phi in range(0, 2pi, length=num_new+1)[1:num_new] # really?
                    car = Functions.spherical2cartesian([psr.r, thm, phi])
                    push!(sp, [car[1], car[2], car[3]])
                    #println(phi)
                end
            end
            #println("$r $c1")
        end
        psr.sparks = sp
        println("Number of sparks added: ", size(sp)[1])
    end


    """

    Initiate sparks at the elliptical polar cap defined by psr.ellipse_fit.
    Same arc-length distance between sparks at the tracks (analogous to init_sparks1!).

    # Arguments

    - rfs: list of track radii as fractions of the polar cap semi-major axis
    - num: number of sparks at the inner track
    - phase: initial azimuthal offset of the spark pattern in degrees
      (e.g. half the spark spacing, 180/num, to center the empty space
      between sparks on the line of sight)
    - num_mode: how the number of sparks at the outer tracks is derived
        * "arc"   - equidistant sparks (Gil & Sendyk 2000): the outer tracks get
                    ceil(l_o/l_i) * num sparks, so the arc-length spacing is
                    roughly preserved. P3 then differs from track to track.
        * "equal" - the same number of sparks on every track. Required by
                    solid-body-like rotation (Eq. 3 in Szary et al. 2020) and the
                    only choice that gives the observed phase locking, i.e. an
                    identical P3 in all profile components (see Section 4.1).

    """
    function init_sparks1_ellipse!(psr; rfs=[0.295, 0.5], num=3, spacing="t", phase=0.0, num_mode="arc")
        sp = Vector{Float64}[]
        ef = psr.ellipse_fit

        # Point on a scaled elliptical track in the tangent plane, projected onto the sphere
        function ellipse_3d(t, rf)
            # Ellipse in tangent plane (u, v) centered at center_local
            u = ef.center_local[1] + rf * ef.a * cos(t) * cos(ef.θ) - rf * ef.b * sin(t) * sin(ef.θ)
            v = ef.center_local[2] + rf * ef.a * cos(t) * sin(ef.θ) + rf * ef.b * sin(t) * cos(ef.θ)
            # Map from tangent plane to 3D on sphere
            p = ef.centroid + u * ef.x_hat + v * ef.y_hat
            return p / norm(p) * psr.r
        end

        # Sample the track and compute cumulative 3D arc lengths
        function track_arc_lengths(rf; n_samples=10000)
            pts = [ellipse_3d(2pi * k / n_samples, rf) for k in 0:n_samples-1]
            arcs = zeros(n_samples + 1)
            for i in 1:n_samples-1
                arcs[i+1] = arcs[i] + norm(pts[i+1] - pts[i])
            end
            arcs[end] = arcs[n_samples] + norm(pts[1] - pts[n_samples])
            return pts, arcs
        end

        # Select n_sparks points at equal arc-length intervals
        function place_equal_arc(pts, arcs, n_sparks)
            n = length(pts)
            total = arcs[end]
            result = Vector{Float64}[]
            for k in 0:(n_sparks-1)
                target = mod(total * (k / n_sparks + phase / 360), total)
                idx = searchsortedfirst(view(arcs, 1:n), target)
                push!(result, pts[clamp(idx, 1, n)])
            end
            return result
        end

        # Select n_sparks points at equal intervals of the ellipse parameter t.
        # Equal-t spacing is stationary under the solid-body rotation (uniform in t),
        # i.e. the E×B drift for the Ruderman-Sutherland gap potential V ∝ 1 - rf²,
        # so the pattern repeats exactly every P3 and no circulation sidebands arise.
        function place_equal_t(rf, n_sparks)
            return [ellipse_3d(2pi * k / n_sparks + deg2rad(phase), rf) for k in 0:(n_sparks-1)]
        end

        c1 = nothing
        for (i, rf) in enumerate(rfs)
            pts, arcs = track_arc_lengths(rf)
            ci = arcs[end]
            if i == 1
                c1 = ci
                num_new = num
            elseif num_mode == "equal"
                num_new = num
                println("Track no. $i: $num_new sparks (equal number, arc ratio $(round(ci/c1, digits=2)))")
            elseif num_mode == "arc"
                num_new = convert(Int, ceil(ci / c1) * num)
                println("Track no. $i: $num_new sparks (arc ratio $(round(ci/c1, digits=2)))")
            else
                error("Unknown num_mode: $num_mode. Use \"arc\" or \"equal\".")
            end
            if spacing == "arc"
                append!(sp, place_equal_arc(pts, arcs, num_new))
            elseif spacing == "t"
                append!(sp, place_equal_t(rf, num_new))
            else
                error("Unknown spark spacing: $spacing. Use \"arc\" or \"t\".")
            end
        end

        psr.sparks = sp
        println("Number of sparks added: ", length(sp))
    end


    """

    Initiate sparks at the polar cap (grids will be generated later!)
    Same number of sparks at all tracks

    # Arguments

    - rs: list of tracks radius
    - num: number of sparks at the inner track and all the rest

    """
    function init_sparks2!(psr; rfs=[0.235, 0.71], num=3, offset=true, center=true)
        sp = Vector{Float64}[]
        # at the center
        if center == true
            car = Functions.spherical2cartesian([psr.r, 0, 0])
            push!(sp, [car[1], car[2], car[3]])
        end

        dphi = 2pi / num
        for (i, rf) in enumerate(rfs)
            r = psr.r_pc * rf
            thm = asin(r / psr.r)
            for phi in range(0, 2pi, length=num+1)[1:num] # really?
                if offset == true
                    phi += (i % 2) * dphi / 2
                end
                car = Functions.spherical2cartesian([psr.r, thm, phi])
                push!(sp, [car[1], car[2], car[3]])
                #println(phi)
            end
            #println("$r $c1")
        end
        psr.sparks = sp
        println("Number of sparks added: ", size(sp)[1])
    end


    """
    Initiate sparks at the polar cap (grids will be generated later!)
    "Fibonacci" distribution

    # Arguments

    - num: number of sparks at the whole polar cap
    - rfmax: fraction of the polar cap radius covered by sparks

    """
    function init_sparks3!(psr; num=10, rfmax=0.7)
        sp = Vector{Float64}[]
        # TODO start here
        r = psr.r
        theta_max = rfmax * Functions.theta_max(1, psr)
        rp = r * cos(theta_max) # calculation only at the polar cap
        phi = pi * (3. - sqrt(5.))  # golden angle in radians
        for i in 1:num
            zz = r - ((i-1) / (num-1)) * (r-rp) #  # 2 * r  # z goes from r to -r
            #println(zz)
            radius = sqrt(r^2 - zz * zz)  # radius at z
            theta = phi * i  # golden angle increment
            xx = cos(theta) * radius
            yy = sin(theta) * radius
            push!(sp, [xx, yy, zz])
        end
        psr.sparks = sp
        println("Number of sparks added: ", size(sp)[1])
    end



    """
    Creates small grids around sparks to calculate gradient (for simulation)...

    # Arguments
    - prec: grid precision in meters
    - grid_size: odd number for proper spark calculation, even number for proper region calculation
    """
    function create_grids!(psr, prec=0.1, grid_size=5)

        if psr.sparks === nothing
            println("Run init_sparks! frirst..")
            return
        end

        sp = psr.sparks
        gr = []

        for s in sp
            gr_x = range(s[1] - prec*2, s[1]+prec*2, length=grid_size)
            gr_y = range(s[2] - prec*2, s[2]+prec*2, length=grid_size)
            gr_z = zeros((grid_size, grid_size))
            for (i, x) in enumerate(gr_x)
                for (j, y) in enumerate(gr_y)
                    z = sqrt(psr.r^2 - x^2 - y^2)
                    gr_z[i, j] = z
                end
            end
            push!(gr, [gr_x, gr_y, gr_z])
        end
        psr.grid = gr
    end


    """
    Calculates electric potential, electric field and drift velocity for small grids around sparks
    """
    function calculate_potentials!(psr; save=false)
        grids = psr.grid
        grids_num = size(grids)[1]
        sp = psr.sparks
        spark_num = size(sp)[1]

        potentials = []
        electric_fields = []
        drift_velocities = []
        sparks_velocities = []

        psr.pot_minmax = [1e50, -1e50]

        for ii in 1:grids_num
            gr = grids[ii]
            grid_size = size(gr[1])[1]

            vs = Array{Float64}(undef, grid_size, grid_size)

            for i in 1:grid_size
                for j in 1:grid_size
                    vv = 0
                    for k in 1:spark_num
                        sx = sp[k][1]
                        sy = sp[k][2]
                        sz = sp[k][3]
                        dist = norm([gr[1][i], gr[2][j], gr[3][i, j]] - [sx, sy, sz])
                        #vv += v(dist) # nice looking dots (Inf) in the plot, but no
                        if dist != 0
                            vv += v(dist)
                        end
                    end
                    if vv < psr.pot_minmax[1]
                        psr.pot_minmax[1] = vv
                    end
                    if vv > psr.pot_minmax[2]
                        psr.pot_minmax[2] = vv
                    end
                    vs[i, j] = vv
                    #println(ii, " ", i, " ", j, " ", vs[i, j])
                end
            end
            push!(potentials, vs)

            # calculate electric field
            ex = Array{Float64}(undef, grid_size, grid_size)
            ey = Array{Float64}(undef, grid_size, grid_size)

            # julia gradient calculation
            grad_v = Functions.numpy_gradient_2d(vs)
            grad_vx = grad_v[1]
            grad_vy = grad_v[2]
            ex = - grad_vx
            ey = - grad_vy

            # calculate drift velocity
            vdx = Array{Float64}(undef, grid_size, grid_size)
            vdy = Array{Float64}(undef, grid_size, grid_size)
            for i in 1:grid_size
                for j in 1:grid_size
                    E = [ex[i, j], ey[i, j], 0]
                    v = drift_velocity(E, gr[1][i], gr[2][j], psr)
                    #println(norm(v))
                    vdx[i, j] = v[1]
                    vdy[i, j] = v[2]
                end
            end
            ind = convert(Int, ceil(grid_size / 2)) # works for odd grid sizes
            push!(sparks_velocities, [vdx[ind, ind], vdy[ind, ind]])
            push!(electric_fields, [ex, ey])
            push!(drift_velocities, [vdx, vdy])
        end
        #println(typeof(grad_v2))
        psr.potential = potentials
        psr.electric_field = electric_fields
        psr.drift_velocity = drift_velocities # for full grids
        psr.sparks_velocity = sparks_velocities # center velocity in grids
        if save == true
            push!(psr.sparks_locations, deepcopy(psr.sparks))
        end
    end


    """
    advance position of sparks (in psr.sparks) according to psr.sparks_velocity
    """
    function step(psr; speedup=1)

        sv = psr.sparks_velocity
        for (i,s) in enumerate(psr.sparks)
            s[1] = s[1] + sv[i][1] * speedup
            s[2] = s[2] + sv[i][2] * speedup
            # at the setellar surface
            s[3] = sqrt(psr.r^2 - s[1]^2 - s[2]^2)
        end


    end


    """
    Runs MC model sparks simulation, periodiclly saving results (for better accuracy) and performing full grid calculation
    """
    function simulate_sparks_mc(psr; n_steps=1000, save_every=10, speedup=10)
        for i in 1:n_steps
            save = (i % save_every == 0)
            # small grids around sparks
            Sparks.create_grids!(psr) 
            # potentials around sparks (drift direction, etc.)
            Sparks.calculate_potentials!(psr; save=save) 
            # one step based on sparks_velocity
            Sparks.step(psr; speedup=speedup) 
            if save == true
                println("\n--- Simulation step $i/$n_steps ---")
                # full grid for potential calculation
                Sparks.create_grid!(psr) 
                # potential at the polar cap
                Sparks.calculate_potential_sparks!(psr)
            end
        end

    end


    """
    Analytic drift velocities of sparks (replaces create_grids! + calculate_potentials!).

    The potential V = Σ_k v(|p - p_k|) with v = log(r) has an analytic gradient. Points are
    constrained to the stellar surface, z = sqrt(R² - x² - y²), so the derivative along x is
        ∂/∂x log|p - p_k| = ((x - x_k) + (z - z_k) * ∂z/∂x) / |p - p_k|²,   ∂z/∂x = -x/z
    (analogously for y). The spark's own term is skipped (k ≠ i).

    # Arguments
    - scale: E = -scale * ∇V. The default 0.1 equals the old small-grid spacing (prec), because
      numpy_gradient_2d returned the gradient per grid index, not per metre. This keeps
      `speedup` values comparable with simulate_sparks_mc.
    """
    function sparks_velocities_analytic(psr; scale=0.1, bnd=nothing)
        vel = velocities_at(psr.sparks, psr; scale=scale, bnd=bnd)
        psr.sparks_velocity = vel
        return vel
    end


    """
    Equipotential polar cap boundary (method of fundamental solutions).

    Collocation points `c` are the cap boundary points from psr.pc (dipole: calculate_polarcaps!,
    anomalies: footpoints of the open lines). Auxiliary charges `q` sit outside the cap, on the
    boundary scaled by `factor` about the cap centre (works for star-shaped caps). Their strengths
    σ are chosen so that V = Σ_k log|c - p_k| + Σ_j σ_j log|c - q_j| = 0 at every collocation
    point. A depends only on the cap shape, so its pseudo-inverse P is computed once and each
    step costs σ = -P * b.

    Returns (c, q, P).
    """
    function cap_boundary(psr; factor=1.5, nmax=200, rtol=1e-12)
        pc = [[psr.pc[1][i], psr.pc[2][i], psr.pc[3][i]] for i in eachindex(psr.pc[1])]
        # drop duplicated points (e.g. phi = 0 and 2π in calculate_polarcaps!)
        pts = Vector{Vector{Float64}}()
        for p in pc
            all(norm(p - u) > 1e-6 for u in pts) && push!(pts, p)
        end
        if length(pts) > nmax
            pts = pts[round.(Int, range(1, length(pts), length=nmax))]
        end
        c3 = sum(pts) / length(pts)
        c3 = c3 / norm(c3) * psr.r
        q = map(pts) do p
            s = c3 + factor * (p - c3)
            s / norm(s) * psr.r # back onto the stellar surface
        end
        A = [log(norm(c - qj)) for c in pts, qj in q]
        P = pinv(A; rtol=rtol)
        return (c=pts, q=q, P=P)
    end


    """
    Strengths of the auxiliary boundary charges for spark positions `sp` (V = 0 on the cap edge).
    """
    function boundary_charges(sp, bnd)
        b = [sum(log(norm(c - p)) for p in sp) for c in bnd.c]
        return -(bnd.P * b)
    end


    """
    Analytic drift velocities [vx, vy] for spark positions `sp` (does not modify psr).
    See sparks_velocities_analytic for the formula. With `bnd` (from cap_boundary) the cap edge
    is an equipotential, so sparks drift along it instead of crossing it.
    """
    function velocities_at(sp, psr; scale=0.1, bnd=nothing)
        n = length(sp)
        sigma = isnothing(bnd) ? nothing : boundary_charges(sp, bnd)
        vel = Vector{Vector{Float64}}(undef, n)
        for i in 1:n
            x, y, z = sp[i]
            dzdx = -x / z
            dzdy = -y / z
            gx = 0.0
            gy = 0.0
            for k in 1:n
                k == i && continue
                dx = x - sp[k][1]
                dy = y - sp[k][2]
                dz = z - sp[k][3]
                d2 = dx^2 + dy^2 + dz^2
                gx += (dx + dz * dzdx) / d2
                gy += (dy + dz * dzdy) / d2
            end
            # auxiliary boundary charges (equipotential cap edge)
            if !isnothing(sigma)
                for (j, q) in enumerate(bnd.q)
                    dx = x - q[1]
                    dy = y - q[2]
                    dz = z - q[3]
                    d2 = dx^2 + dy^2 + dz^2
                    gx += sigma[j] * (dx + dz * dzdx) / d2
                    gy += sigma[j] * (dy + dz * dzdy) / d2
                end
            end
            E = [-scale * gx, -scale * gy, 0.0]
            v = drift_velocity(E, x, y, psr)
            vel[i] = [v[1], v[2]]
        end
        return vel
    end


    """
    Positions sp + h * vel, put back onto the stellar surface (z = sqrt(R² - x² - y²)).
    """
    function displaced(sp, vel, h, psr)
        out = Vector{Vector{Float64}}(undef, length(sp))
        for i in eachindex(sp)
            x = sp[i][1] + h * vel[i][1]
            y = sp[i][2] + h * vel[i][2]
            out[i] = [x, y, sqrt(psr.r^2 - x^2 - y^2)]
        end
        return out
    end


    """
    One classical Runge-Kutta (RK4) step of length h = speedup for all sparks (in place).
    The intermediate stages use the analytic velocities of the displaced positions.
    """
    function step_rk4!(psr; speedup=1, scale=0.1, bnd=nothing)
        sp = psr.sparks
        h = speedup
        k1 = velocities_at(sp, psr; scale=scale, bnd=bnd)
        k2 = velocities_at(displaced(sp, k1, h / 2, psr), psr; scale=scale, bnd=bnd)
        k3 = velocities_at(displaced(sp, k2, h / 2, psr), psr; scale=scale, bnd=bnd)
        k4 = velocities_at(displaced(sp, k3, h, psr), psr; scale=scale, bnd=bnd)
        vel = [(k1[i] .+ 2 .* k2[i] .+ 2 .* k3[i] .+ k4[i]) ./ 6 for i in eachindex(sp)]
        new = displaced(sp, vel, h, psr)
        for i in eachindex(sp)
            sp[i] .= new[i] # keep the same vectors (in place)
        end
        psr.sparks_velocity = k1
    end


    """
    Diagnostics of the spark system (point-vortex invariants):
    - R2 = Σ_k (x_k² + y_k²)              (angular impulse, conserved for identical vortices)
    - H  = Σ_{i<j} log|p_i - p_j|         (interaction energy, conserved)
    - rmax = max_k sqrt(x_k² + y_k²) / r_pc
    Both R2 and H are exact invariants of the planar log-potential E×B drift, so their growth
    is a measure of the integrator error (small deviations also come from surface curvature
    and the B(x, y) dependence).
    """
    function sparks_invariants(psr)
        sp = psr.sparks
        n = length(sp)
        R2 = sum(s[1]^2 + s[2]^2 for s in sp)
        H = 0.0
        for i in 1:n-1, j in i+1:n
            H += log(norm(sp[i] - sp[j]))
        end
        rmax = maximum(sqrt(s[1]^2 + s[2]^2) for s in sp) / psr.r_pc
        return (R2=R2, H=H, rmax=rmax)
    end


    """
    MC model sparks simulation with analytic drift velocities (no small grids, no finite
    differences). Full-grid potential is still calculated every `save_every` steps for plotting.

    # Arguments
    - integrator: :rk4 (default) or :euler (old Sparks.step, for comparison)
    - full_grid: calculate the full-grid potential at save steps (needed by Plot.steps2D)
    - boundary: equipotential cap edge (V = 0 on psr.pc, see cap_boundary). Without it the
      log potential knows nothing about the cap shape and, on an elliptical cap, the whole spark
      pattern rotates rigidly and leaves the cap along the minor axis.
    - boundary_factor: distance of the auxiliary charges, as a scale of the cap about its centre

    Note: R2 and H are invariants only without the boundary (the images break them), so with
    boundary=true watch rmax / the plot instead.

    Returns the diagnostics history (vectors of step, R2, H, rmax) recorded every `save_every` steps.
    """
    function simulate_sparks_mc2(psr; n_steps=1000, save_every=10, speedup=10, scale=0.1,
                                 integrator=:rk4, full_grid=true, boundary=true, boundary_factor=1.5)
        bnd = boundary ? cap_boundary(psr; factor=boundary_factor) : nothing
        inv0 = sparks_invariants(psr)
        hist = (step=Int[0], R2=Float64[inv0.R2], H=Float64[inv0.H], rmax=Float64[inv0.rmax])
        for i in 1:n_steps
            if i % save_every == 0
                push!(psr.sparks_locations, deepcopy(psr.sparks))
                inv = sparks_invariants(psr)
                push!(hist.step, i); push!(hist.R2, inv.R2); push!(hist.H, inv.H); push!(hist.rmax, inv.rmax)
                dR2 = (inv.R2 - inv0.R2) / inv0.R2
                dH = (inv.H - inv0.H) / abs(inv0.H)
                println("--- step $i/$n_steps  ΔR2/R2=$(round(dR2, sigdigits=3))  ΔH/|H|=$(round(dH, sigdigits=3))  rmax/r_pc=$(round(inv.rmax, digits=3))")
                if full_grid
                    Sparks.create_grid!(psr)
                    Sparks.calculate_potential_sparks!(psr; bnd=bnd)
                end
            end
            if integrator == :rk4
                step_rk4!(psr; speedup=speedup, scale=scale, bnd=bnd)
            elseif integrator == :euler
                sparks_velocities_analytic(psr; scale=scale, bnd=bnd)
                Sparks.step(psr; speedup=speedup)
            else
                error("Unknown integrator: $integrator. Use :rk4 or :euler.")
            end
        end
        return hist
    end

    """
    Saves sparks positions 
    """
    function save_sparks(psr; num=1)
        dir = "output/$num"
        mkpath(dir) # check if exists if not creates one
        sl = psr.sparks_locations
        sr = psr.spark_radius
        sri = psr.spark_radii
        @save "$dir/sparks_locations.jld2" sl sr sri
    end

    """
    Loads sparks positions
    """
    function load_sparks(psr; num=1) 
        @load "output/$num/sparks_locations.jld2" sl sr sri
        psr.sparks_locations = sl
        psr.spark_radius = sr
        psr.spark_radii = sri
    end


    """
    Electric potential [Filaments]

    # Arguments

    -r: distance from the spark forming region
    """
    function v(r; a=1)
        #println("R ", r)
        #println("v ", a * log(r / 10))
        return a * log(r)  # 2017 paper 
        #return a * log(r/20)
        #return - a * log(r) * exp(-(r-1)/40) # wykładnicze wygaszanie dla 150
        #return r < 150 ? - log(r) * exp(-(r-1)/40) : 0.0 # zero po 150
        #return - cos(π*r/(2*150)) # some tests
        #return - a * (r/150)^2 # solid-body like ?
    end


    """
    Calculates the base azimuthal track angle between neighbouring sparks on
    the outermost ring (independent of P3) for the SolidBody model, from the
    actual spark geometry. Divide by P3 to get the rotation angle per step.
    """
    function calculate_solidbody_track_angle(psr, ef)
        rfs = Float64[]
        for s in psr.sparks
            # Project 3D points onto the 2D tangent plane
            k = dot(ef.centroid, ef.z_hat) / dot(s, ef.z_hat)
            p_tangent = k .* s

            # Local coordinates in the tangent plane (u, v)
            d = p_tangent - ef.centroid
            u = dot(d, ef.x_hat)
            v = dot(d, ef.y_hat)

            # Transform to the ellipse axis system (rotate by -θ)
            du = u - ef.center_local[1]
            dv = v - ef.center_local[2]
            ue = du * cos(ef.θ) + dv * sin(ef.θ)
            ve = -du * sin(ef.θ) + dv * cos(ef.θ)

            # Calculate the normalized "elliptical radius" (rf)
            push!(rfs, sqrt((ue / ef.a)^2 + (ve / ef.b)^2))
        end

        # Find the outermost ring and count sparks on it
        max_rf = maximum(rfs)
        N_outer = count(rf -> abs(rf - max_rf) < 0.01 * max_rf, rfs)

        return 2 * pi / N_outer
    end



    """
    Runs sparks simulation, for simple solidbody-like rotation.
    psr.p3 holds one P3 value per pulse (a constant P3 is stored as a filled
    vector), so the rotation angle is recomputed every pulse from the current
    P3 value, allowing P3 to change over time.
    """
    function simulate_sparks_solidbody(psr)

        if isnothing(psr.sparks)
            println("Init sparks first: e.g. Sparks.init_sparks1!()...")
            return
        end

        if isnothing(psr.ellipse_fit)
            println("Generate open lines first: Lines.generate_open!()!")
            return
        end
        ef = psr.ellipse_fit

        track_angle = calculate_solidbody_track_angle(psr, ef)

        for i in 1:psr.npulse
            current_p3 = psr.p3[mod1(i, length(psr.p3))]
            angle_per_step = track_angle / current_p3

            Lines.SolidBody.rotate_sparks!(psr.sparks, ef, angle_per_step)
            push!(psr.sparks_locations, deepcopy(psr.sparks))
        end

    end


    """
    Analytically calculates the pseudo-distance (h_drft) required to force
    the LBC module to rotate at the correct angular velocity dictated by P3.
    Returns one h_drft value per pulse (Vector{Float64} of length psr.npulse),
    since psr.p3 may vary from pulse to pulse.
    """
    function calculate_lbc_drift_distance(psr, ef)
        a_sprk = psr.spark_radius
        b_sprk = a_sprk * ef.b / ef.a

        a_o = ef.a
        a_i = a_o - 2 * a_sprk
        b_o = ef.b
        b_i = b_o - 2 * b_sprk

        # Analytically predict the logic from inside the LBC module
        # to find the number of sparks on the outermost ring
        N_outer = floor(Int, 0.75 * (a_o*b_o - a_i*b_i) / (a_sprk*b_sprk))


        # Angular distance between sparks on the outermost ring
        theta_sp1 = 2 * pi / N_outer

        # Average track radius for the outermost ring
        mean_outer_radius = 0.5 * (ef.a + (ef.a - 2 * a_sprk))

        # One h_drft value per pulse, following the (possibly changing) P3
        h_drft = zeros(Float64, psr.npulse)
        for i in 1:psr.npulse
            current_p3 = psr.p3[mod1(i, length(psr.p3))]
            del_theta_drift = theta_sp1 / current_p3
            h_drft[i] = del_theta_drift * mean_outer_radius
        end

        return h_drft
    end


    """
    Runs sparks simulation, for LBC model 
    """
    function simulate_sparks_lbc(psr; n_steps=100, co_angl=30.0)

        if isnothing(psr.ellipse_fit)
            println("Generate open lines first: Lines.generate_open!()!")
            return
        end
        ef = psr.ellipse_fit

        println("Polar cap ellipse: a=$(ef.a) b=$(ef.b) θ=$(rad2deg(ef.θ))°")

        # animate in DISPLAY FRAME!

        #=
        LBC.animate(;
            ntime   = n_steps,
            a_cap   = ef.a,
            b_cap   = ef.b*0.3,
            th_cap  = rad2deg(ef.θ)+3.8,
            h_sprk  = psr.spark_radius,
            co_angl = co_angl+0.4,
            h_drft  = h_drft,
        )
        =#

        h_drft = calculate_lbc_drift_distance(psr, psr.ellipse_fit)

        println("h_drft (per pulse): ", h_drft)

        positions, sizes = LBC.generate_sparks(psr, ef;
            a_cap   = ef.a,
            b_cap   = ef.b,
            th_cap  = rad2deg(ef.θ),
            h_sprk  = psr.spark_radius,
            co_angl = co_angl,
            h_drft  = h_drft,
            n_steps=n_steps)


            psr.sparks = positions[1] # initial positions
            psr.sparks_locations = positions
            psr.spark_radii = sizes 
            #println(length(positions))
            #println(size(positions[1]))
            #println(size(sizes[1]))


    end



end # module end