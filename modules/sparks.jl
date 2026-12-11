module Sparks
    using LinearAlgebra
    using Statistics
    using PyCall
    using JLD2
    using FileIO
    import ..Lines
    import ..Functions
    import ..Field
    import ..Transformations
    import ..LBC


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
    Calculates electric potential, electric field and drift velocity for sparks locations in psr.sparks ..
    """
    function calculate_potential_sparks!(psr)
        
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
                B = Field.bd(gr[1][i], gr[1][j], psr) #* 10 # * X to have longer arrows!
                E = [ex[i, j], ey[i, j], 0]
                #println(B)
                #println(E)
                v = cross(E, B)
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
                B = Field.bd(gr[1][i], gr[1][j], psr) #* 10 # * X to have longer arrows!
                E = [ex[i, j], ey[i, j], 0]
                #println(B)
                #println(E)
                v = cross(E, B)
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

    """
    function init_sparks1_ellipse!(psr; rfs=[0.295, 0.5], num=3, spacing="t", phase=0.0)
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
            else
                num_new = convert(Int, ceil(ci / c1) * num)
                println("Track no. $i: $num_new sparks (arc ratio $(round(ci/c1, digits=2)))")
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
                    B = Field.bd(gr[1][i], gr[1][j], psr)
                    E = [ex[i, j], ey[i, j], 0]
                    #println("B $B") ~ 2
                    #println("E $E") < 1
                    # TODO v ~ 0.5 needs action? 
                    v = cross(E, B)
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


    #EXPERIMENTAL
    """
    Returns the ellipse parameter angle t (in degrees) of spark `s` on `ef`.
    """
    function spark_ellipse_angle_deg(s, ef)
        k = dot(ef.centroid, ef.z_hat) / dot(s, ef.z_hat)
        p_tangent = k .* s
        d = p_tangent - ef.centroid
        u = dot(d, ef.x_hat)
        v = dot(d, ef.y_hat)
        du = u - ef.center_local[1]
        dv = v - ef.center_local[2]
        ue =  du * cos(ef.θ) + dv * sin(ef.θ)
        ve = -du * sin(ef.θ) + dv * cos(ef.θ)
        return rad2deg(atan(ve / ef.b, ue / ef.a))
    end

    """
    Runs sparks simulation, for simple solidbody-like rotation.
    If `sparks.solidbody` defines `p3_threshold` and `num_modes = [N_slow, N_fast]`,
    the spark count switches cleanly between modes while preserving Spark #1's phase.
    """
    function simulate_sparks_solidbody(psr)

        if isnothing(psr.sparks) || isempty(psr.sparks)
            println("Init sparks first: e.g. Sparks.init_sparks1!()...")
            return
        end

        if isnothing(psr.ellipse_fit)
            println("Generate open lines first: Lines.generate_open!()!")
            return
        end
        ef = psr.ellipse_fit
        sc = psr.sparks_config
        si = sc.init

        use_modes = haskey(sc, :solidbody) && haskey(sc.solidbody, :num_modes)
        if use_modes
            p3_thresh = Float64(sc.solidbody.p3_threshold)
            n_high    = Int(sc.solidbody.num_modes[1]) # used when P3 >= p3_threshold
            n_low     = Int(sc.solidbody.num_modes[2]) # used when P3 <  p3_threshold
            rfs_vec   = collect(si.rfs)
            spacing   = get(si, :spacing, "t")
            current_n = Int(si.num)
        end

        track_angle = calculate_solidbody_track_angle(psr, ef)

        for i in 1:psr.npulse
            current_p3 = psr.p3[mod1(i, length(psr.p3))]

            if use_modes
                target_n = current_p3 >= p3_thresh ? n_high : n_low
                if target_n != current_n
                    los_ref = [psr.los_lines[end][1][end], psr.los_lines[end][2][end], psr.los_lines[end][3][end]]
                    _, closest_idx = findmin(s -> norm(s - los_ref), psr.sparks)
                    phase_deg = spark_ellipse_angle_deg(psr.sparks[closest_idx], ef)
                    init_sparks1_ellipse!(psr; rfs=rfs_vec, num=target_n, spacing=spacing, phase=phase_deg)
                    track_angle = calculate_solidbody_track_angle(psr, ef)
                    current_n = target_n
                end
            end

            angle_per_step = track_angle / current_p3

            Lines.SolidBody.rotate_sparks!(psr.sparks, ef, angle_per_step)
            push!(psr.sparks_locations, deepcopy(psr.sparks))
        end

    end


    """
    Runs sparks simulation, for simple solidbody-like rotation.
    psr.p3 holds one P3 value per pulse (a constant P3 is stored as a filled
    vector), so the rotation angle is recomputed every pulse from the current
    P3 value, allowing P3 to change over time.
    """
    function simulate_sparks_solidbody2(psr)

        if isnothing(psr.sparks) || isempty(psr.sparks)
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
    Runs sparks simulation, for simple solidbody-like rotation
    with dynamic P3 variation per pulse.
    """
    function simulate_sparks_solidbody_P3(psr)

        if isnothing(psr.sparks) || isempty(psr.sparks)
            println("Init sparks first: e.g. Sparks.init_sparks1!()...")
            return
        end

        if isnothing(psr.ellipse_fit)
            println("Generate open lines first: Lines.generate_open!()!")
            return
        end
        ef = psr.ellipse_fit
       
        # Pobieramy bazowy odcinek geometryczny między dwoma iskrami
        base_track_angle = calculate_solidbody_track_angle(psr, ef)

        for i in 1:psr.npulse
            # Pobieramy wartość P3 dla aktualnego pulsu. 
            # Funkcja mod1 zapętla tablicę, jeśli podasz w JSON mniej wartości niż wynosi npulse
            current_p3 = psr.p3[mod1(i, length(psr.p3))]
            
            # Obliczamy kąt obrotu dla TEGO KONKRETNEGO impulsu!
            angle_per_step = base_track_angle / current_p3

            Lines.SolidBody.rotate_sparks!(psr.sparks, ef, angle_per_step)
            push!(psr.sparks_locations, deepcopy(psr.sparks))
        end

    end


    """
    Computes per-pulse spark radius for LBC from `sparks.lbc` config:
      - `p3_threshold` + `radius_modes = [r_high_p3, r_low_p3]` (discrete modes)
      - `p3_ref` + `radius_gamma` (continuous scaling: r = r0 * (P3 / p3_ref)^gamma)
      - otherwise constant `psr.spark_radius`
    """
    function calculate_lbc_spark_radii(psr)
        sc = psr.sparks_config
        lbc_cfg = haskey(sc, :lbc) ? sc.lbc : (;)
        r0 = Float64(psr.spark_radius)

        if haskey(lbc_cfg, :radius_modes) && haskey(lbc_cfg, :p3_threshold)
            p3_th  = Float64(lbc_cfg.p3_threshold)
            r_high = Float64(lbc_cfg.radius_modes[1]) # used when P3 >= p3_threshold
            r_low  = Float64(lbc_cfg.radius_modes[2]) # used when P3 <  p3_threshold
            return [psr.p3[mod1(i, length(psr.p3))] >= p3_th ? r_high : r_low for i in 1:psr.npulse]
        elseif haskey(lbc_cfg, :radius_gamma) && haskey(lbc_cfg, :p3_ref)
            gamma  = Float64(lbc_cfg.radius_gamma)
            p3_ref = Float64(lbc_cfg.p3_ref)
            return [r0 * (psr.p3[mod1(i, length(psr.p3))] / p3_ref)^gamma for i in 1:psr.npulse]
        else
            return fill(r0, psr.npulse)
        end
    end

    function calculate_lbc_drift_distance(psr, ef, h_sprk_arr=fill(Float64(psr.spark_radius), psr.npulse))
        h_drft = zeros(Float64, psr.npulse)
        for i in 1:psr.npulse
            a_sprk = h_sprk_arr[mod1(i, length(h_sprk_arr))]
            b_sprk = a_sprk * ef.b / ef.a

            a_o = ef.a
            a_i = a_o - 2 * a_sprk
            b_o = ef.b
            b_i = b_o - 2 * b_sprk

            N_outer = max(1, floor(Int, 0.75 * (a_o*b_o - a_i*b_i) / (a_sprk*b_sprk)))
            theta_sp1 = 2 * pi / N_outer
            mean_outer_radius = 0.5 * (ef.a + (ef.a - 2 * a_sprk))

            current_p3 = psr.p3[mod1(i, length(psr.p3))]
            del_theta_drift = theta_sp1 / current_p3
            h_drft[i] = del_theta_drift * mean_outer_radius
        end
        return h_drft
    end

    function simulate_sparks_lbc(psr; n_steps=100, co_angl=30.0)
        if isnothing(psr.ellipse_fit)
            println("Generate open lines first: Lines.generate_open!()!")
            return
        end
        ef = psr.ellipse_fit

        println("Polar cap ellipse: a=$(ef.a) b=$(ef.b) θ=$(rad2deg(ef.θ))°")

        h_sprk_arr = calculate_lbc_spark_radii(psr)
        h_drft     = calculate_lbc_drift_distance(psr, ef, h_sprk_arr)

        positions, sizes = LBC.generate_sparks(psr, ef;
            a_cap   = ef.a,
            b_cap   = ef.b,
            th_cap  = rad2deg(ef.θ),
            h_sprk  = h_sprk_arr,
            co_angl = co_angl,
            h_drft  = h_drft,
            n_steps = n_steps)

        psr.sparks = positions[1]
        psr.sparks_locations = positions
        psr.spark_radii = sizes
    end

    """
    Analytically calculates the pseudo-distance (h_drft) required to force
    the LBC module to rotate at the correct angular velocity dictated by P3.
    Returns one h_drft value per pulse (Vector{Float64} of length psr.npulse),
    since psr.p3 may vary from pulse to pulse.
    """
    function calculate_lbc_drift_distance2(psr, ef)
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
    function simulate_sparks_lbc2(psr; n_steps=100, co_angl=30.0)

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

    """
    Analytically calculates the pseudo-distance (h_drft) required to force 
    the LBC module to rotate at the correct angular velocity dictated by P3.
    """
    function calculate_lbc_drift_distance_P3(psr, ef)
        a_sprk = psr.spark_radius
        b_sprk = a_sprk * ef.b / ef.a 
        
        a_o = ef.a
        a_i = a_o - 2 * a_sprk
        b_o = ef.b
        b_i = b_o - 2 * b_sprk
        
        # Analytically predict the logic from inside the LBC module
        # to find the number of sparks on the outermost ring
        N_outer = floor(Int, 0.75 * (a_o*b_o - a_i*b_i) / (a_sprk*b_sprk))
    

        # Angular distance between sparks
        theta_sp1 = 2 * pi / N_outer
        mean_outer_radius = 0.5 * (ef.a + (ef.a - 2 * a_sprk))
        
        # NOWOŚĆ: Zwracamy tablicę dystansów h_drft dla każdego pulsu osobno,
        # uwzględniając zmienne wartości psr.p3!
        h_drft_array = zeros(Float64, psr.npulse)
        for i in 1:psr.npulse
            current_p3 = psr.p3[mod1(i, length(psr.p3))]
            del_theta_drift = theta_sp1 / current_p3
            h_drft_array[i] = del_theta_drift * mean_outer_radius
        end
        
        return h_drft_array
    end


    """
    Runs sparks simulation, for LBC model with dynamic P3
    """
    function simulate_sparks_lbc_P3(psr; n_steps=100, co_angl=30.0)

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

        h_drft_p3 = calculate_lbc_drift_distance_P3(psr, psr.ellipse_fit)

        println("h_drft array generated for P3")

        positions, sizes = LBC.generate_sparks(psr, ef;
            a_cap   = ef.a,
            b_cap   = ef.b,
            th_cap  = rad2deg(ef.θ),
            h_sprk  = psr.spark_radius,
            co_angl = co_angl,
            h_drft  = h_drft_p3,
            n_steps = n_steps)


            psr.sparks = positions[1] # initial positions
            psr.sparks_locations = positions
            psr.spark_radii = sizes 
            #println(length(positions))
            #println(size(positions[1]))
            #println(size(sizes[1]))


    end

    function init_sparks1_ellipse_picksparksnum(psr; rfs=[0.5], num=5, spacing="t", phase=0.0)
        if isnothing(psr.ellipse_fit)
            println("Generate open lines first: Lines.generate_open!()!")
            return
        end
        ef = psr.ellipse_fit

        # Obsługa pojedynczej liczby (stare zachowanie) LUB tablicy per track (np. [4, 5])
        counts = if isa(num, AbstractVector)
            @assert length(num) == length(rfs) "Długość `num` ($(length(num))) musi być równa długości `rfs` ($(length(rfs)))!"
            Int.(collect(num))
        else
            [max(1, round(Int, num * rf / rfs[1])) for rf in rfs]
        end

        phases_deg = isa(phase, AbstractVector) ? Float64.(collect(phase)) : fill(Float64(phase), length(rfs))

        sparks = Vector{Vector{Float64}}()

        for (idx, rf) in enumerate(rfs)
            n_sp = counts[idx]
            ph0 = deg2rad(phases_deg[idx])

            # Wyznaczenie kątów parametru t na elipsie
            ts = if spacing == "t"
                [ph0 + 2π * (k - 1) / n_sp for k in 1:n_sp]
            else
                # Równe odległości łukowe wzdłuż obwodu elipsy
                n_grid = 2000
                t_grid = range(0.0, 2π, length=n_grid + 1)
                xs = rf .* ef.a .* cos.(t_grid)
                ys = rf .* ef.b .* sin.(t_grid)
                ds = hypot.(diff(xs), diff(ys))
                cum_s = vcat(0.0, cumsum(ds))
                total_s = cum_s[end]
                out_t = Float64[]
                for k in 1:n_sp
                    target_s = mod(total_s * (k - 1) / n_sp, total_s)
                    j = searchsortedlast(cum_s, target_s)
                    j = clamp(j, 1, n_grid)
                    frac = (target_s - cum_s[j]) / max(cum_s[j + 1] - cum_s[j], 1e-12)
                    push!(out_t, ph0 + t_grid[j] + frac * (t_grid[j + 1] - t_grid[j]))
                end
                out_t
            end

            for t in ts
                u = ef.center_local[1] + rf * ef.a * cos(t) * cos(ef.θ) - rf * ef.b * sin(t) * sin(ef.θ)
                v = ef.center_local[2] + rf * ef.a * cos(t) * sin(ef.θ) + rf * ef.b * sin(t) * cos(ef.θ)
                p = ef.centroid + u * ef.x_hat + v * ef.y_hat
                push!(sparks, p / norm(p) * psr.r)
            end
        end

        psr.sparks = sparks
        println("Initialized $(length(sparks)) sparks across $(length(rfs)) track(s): counts=$counts")
    end



end # module end