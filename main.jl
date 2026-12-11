module NoName

    using JSON3
    using GLMakie
    using Statistics
    
    include("modules/functions.jl")
    include("modules/transformations.jl")
    include("modules/geometry.jl")
    include("modules/solid_body.jl")
    include("modules/tools.jl")

   
    include("modules/nsfield.jl")

    include("modules/field.jl")
    include("modules/lines.jl")
    include("modules/lbc.jl")
    include("modules/sparks.jl")
    include("modules/signal.jl")
    
    
    include("modules/plot.jl")


    const DEFAULT_SPARKS_CONFIG = (
        model     = "solidbody",
        mc        = (n_steps = 2000, save_every = 40, speedup = 10.1),
        lbc       = (co_angl = 0.0,),
        init      = (method = "ellipse", rfs = [0.2, 0.5, 0.79], num = 3, spacing = "t"),
    )

    mutable struct Pulsar
        r # pulsar radius in [m]
        p # pulsar period in [s]
        pdot # pulsar period derivative in [s/s]
        r_pc # polar cap radius [in m]       
        r_lc # light cylinder radius in [m]
        alpha # inclination angle in [deg.]
        magnetic_axis # in spherical coordinates
        rotation_axis # in spherical coordinates
        nsfield # non-dipolar magneitc field structure 
        fields # magnetic and electric fields
        polar_caps # two polar caps boundries (xs, ys, zs)
        pc # single polar cap
        open_lines # magnetic lines at polar cap boundries
        sparks # sparks locations
        grid # grid at the polar cap to calculate potential # multiple grids for simulation
        potential
        electric_field
        drift_velocity
        pot_minmax # what is this? do we need it here?
        sparks_locations # locations in simulation # locations in drift2
        sparks_velocity # step in simulation)
        potential_simulation # potential for simulation step
        spark_radius # spark radius in meters
        spark_radii # spark radii in meters for e.g. LBC model [n_step][spark_num]?
        line_of_sight # line of sight points
        r_em # emission height
        beta # impact parameter in [deg.]
        los_lines # magnetic lines defined by the line of sight points
        signal # radio intensity for continous signal
        pa # position angle
        stokes_q # Stokes Q [npulse × nbins], same shape as signal
        stokes_u # Stokes U [npulse × nbins]
        stokes_v # Stokes V [npulse × nbins], model: V ∝ dI/dφ per pulse
        pulses # single pulses generated from signal
        longitudes # single pulse longitudes
        ellipse_fit # ellipse fit to the polar cap points
        p3 # drift repetation time, one value per pulse (Vector{Float64}, length npulse); constant P3 is stored as a filled vector
        npulse # number of single pulses
        noise_level # noise level in single pulses
        output_num # output directory number for save_sparks/load_sparks
        sparks_config # spark simulation model and its parameters
        amplitudes # spark amplitudes
        function Pulsar()
            r = 10_000 
            p = 1 
            pdot = 1e-15 
            r_pc = Functions.rdp(p, r)            
            r_lc = Functions.rlc(p)
            alpha = 30 
            magnetic_axis = (r, 0, 0)
            rotation_axis = (r, deg2rad(alpha), 0)
            nsfield = NSField.Field()
            fields = Field.Test() 
            fields.beq = Field.beq(p, pdot)
            polar_caps = nothing
            pc = nothing
            open_lines = []
            sparks = nothing
            grid = nothing
            potential = nothing
            electric_field = nothing
            drift_velocity = nothing
            pot_minmax = nothing
            sparks_locations = []
            sparks_velocity = nothing
            potential_simulation = []
            spark_radius = 20
            spark_radii = nothing
            line_of_sight = nothing
            r_em = 500_000 
            beta = 4.0 
            los_lines = Vector{Vector{Vector{Float64}}}() 
            signal = nothing
            pa = nothing
            stokes_q = nothing
            stokes_u = nothing
            stokes_v = nothing
            pulses = nothing
            longitudes = nothing
            ellipse_fit = nothing
            p3 = 10
            npulse = 500
            p3 = fill(10.0, npulse)
            noise_level = 0.05
            output_num = 1
            sparks_config = DEFAULT_SPARKS_CONFIG
            amplitudes = nothing
            return new(r, p, pdot, r_pc, r_lc, alpha, magnetic_axis, rotation_axis, nsfield, fields, polar_caps, pc, open_lines, sparks, grid, potential, electric_field, drift_velocity, pot_minmax, sparks_locations, sparks_velocity, potential_simulation, spark_radius, spark_radii, line_of_sight, r_em, beta, los_lines, signal, pa, stokes_q, stokes_u, stokes_v, pulses, longitudes, ellipse_fit, p3, npulse, noise_level, output_num, sparks_config, amplitudes)
        end
        
        function Pulsar(json_file)
            d = JSON3.read(read(json_file, String))
            #open("input/test.json", "w") do io
            #    JSON3.pretty(io, JSON3.write(d))
            #end
            r = d.psr.R
            p = d.psr.P0
            pdot = d.psr.PDOT
            alpha = d.psr.alpha
            beta = d.psr.beta
            r_em = d.psr.R_em
            spark_radius = d.psr.spark_radius
            spark_radii = nothing
            r_pc = Functions.rdp(p, r)            
            r_lc = Functions.rlc(p)
            magnetic_axis = (r, 0, 0)
            rotation_axis = (r, deg2rad(alpha), 0)
            nsfield = NSField.Field(d)
            fields = Field.Test() 
            fields.beq = Field.beq(p, pdot)
            polar_caps = nothing
            pc = nothing
            open_lines = []
            sparks = nothing
            grid = nothing
            potential = nothing
            electric_field = nothing
            drift_velocity = nothing
            pot_minmax = nothing
            sparks_locations = []
            sparks_velocity = nothing
            potential_simulation = []
            line_of_sight = nothing
            los_lines = Vector{Vector{Vector{Float64}}}() 
            signal = nothing
            pa = nothing
            stokes_q = nothing
            stokes_u = nothing
            stokes_v = nothing
            pulses = nothing
            longitudes = nothing
            ellipse_fit = nothing
            npulse = d.psr.npulse

            # P3 can be given as a single constant value, or as an array of
            # values (one per pulse/period) to model a changing P3. Either way
            # it is stored as a Vector{Float64} of length npulse.
            raw_p3 = d.psr.P3
            p3 = isa(raw_p3, AbstractArray) ? Float64.(collect(raw_p3)) : fill(Float64(raw_p3), npulse)

            noise_level = d.psr.noise_level
            output_num = d.psr.output_num
            sparks_config = haskey(d, :sparks) ? d.sparks : DEFAULT_SPARKS_CONFIG
            amplitudes = haskey(sparks_config, :amplitudes) ? collect(sparks_config.amplitudes) : nothing
            return new(r, p, pdot, r_pc, r_lc, alpha, magnetic_axis, rotation_axis, nsfield, fields, polar_caps, pc, open_lines, sparks, grid, potential, electric_field, drift_velocity, pot_minmax, sparks_locations, sparks_velocity, potential_simulation, spark_radius, spark_radii, line_of_sight, r_em, beta, los_lines, signal, pa, stokes_q, stokes_u, stokes_v, pulses, longitudes, ellipse_fit, p3, npulse, noise_level, output_num, sparks_config, amplitudes)
        end
    end



    function full_grid()
        psr = Pulsar()
        Field.calculate_dipole!(psr)
        Field.generate_lines!(psr)
        Lines.calculate_polarcaps!(psr)
        Lines.generate_open_obsolete!(psr)

        #Sparks.random_sparks!(psr) # cannot calculate potential (points beyond grid. do not use it, just for show) 
        Sparks.create_grid!(psr)
        Sparks.random_sparks_grid!(psr)
        
        Sparks.calculate_potential!(psr)

        Lines.init_line_of_sight(psr)
        Lines.calculate_line_of_sight_dipole(psr)
        Plot.pulsar(psr)
        #Plot.potential2D(psr)
        #Plot.potential2Dv2(psr)
    end

    function small_grids()
        psr = Pulsar()
        Field.calculate_dipole!(psr)
        Field.generate_lines!(psr)
        Lines.calculate_polarcaps!(psr)
        Lines.generate_open_obsolete!(psr)

        #Sparks.random_sparks!(psr) 
        Sparks.init_sparks1!(psr ;num=5)
        #Sparks.init_sparks2!(psr ;num=5)
        #Sparks.init_sparks3!(psr ;num=10, rfmax=0.7)
        
        # 3D simulation starts here 
        Sparks.create_grids!(psr)
        Sparks.calculate_potentials!(psr) # calculates step in sparks_velocity
        
        #Plot.small_grids(psr) # plots small grids
        Plot.steps(psr) # moving sparks not moving? repair..

       
    end

    function full_plus_smallgrids()
        psr = Pulsar()
        #Field.calculate_dipole!(psr)
        #Field.generate_lines!(psr)
        Lines.calculate_polarcaps!(psr)
        #Lines.generate_open_obsolete!(psr)

        #Sparks.random_sparks!(psr) 
        Sparks.init_sparks1!(psr ;num=5)
        #Sparks.init_sparks2!(psr ;num=5)
        #Sparks.init_sparks3!(psr ;num=30, rfmax=0.7)

        #Sparks.generate_potentials # TODO
        Sparks.simulate_sparks_mc(psr;n_steps=5000)
        Plot.steps2D(psr)
    end


    function generate_signal_dipole()
        #psr = Pulsar("input/1.json") # works only with no anomalies!!!
        psr = Pulsar()

        #Lines.calculate_polarcaps!(psr)

        Field.calculate_dipole!(psr)

        Lines.init_line_of_sight(psr, num=100)
        Lines.calculate_line_of_sight_dipole(psr)

        Lines.generate_open!(psr, num=100)

        # TODO work on n_steps + save_every for single pulses
        Sparks.init_sparks1!(psr ;num=13)
        Sparks.simulate_sparks_mc(psr; n_steps=2000, save_every=20, speedup=10)
        #Sparks.simulate_sparks_solidbody(psr; n_steps=100)
        Sparks.simulate_sparks_lbc(psr; n_steps=500, co_angl=-90.0)
        Sparks.save_sparks(psr; num=psr.output_num)

        #Plot.sparks(psr)
        Sparks.load_sparks(psr; num=psr.output_num)

        #Signal.generate_signal(psr; noise_level=psr.noise_level) # old same sizes!
        Signal.generate_signal_radii(psr; noise_level=psr.noise_level) # new
        Signal.generate_pulses(psr)
        
        #Plot.signal(psr)
        Plot.pulses(psr)
        #Plot.pulses0(psr)
        #Plot.pulses1(psr)
        
    end

    function fast_beta_scanner()
        psr = Pulsar("input/B1839-04.json")
        
        println("Generowanie pola magnetycznego (wykonuje sie tylko raz, prosze czekac)...")
        Lines.generate_open!(psr, num=psr.nsfield.nopen)
        
        println("Skanowanie parametru beta w poszukiwaniu Bi-driftingu...")
        beta_range = 0.4:0.1:3.5
        
        for b in beta_range
            psr.beta = b
            
            # Przeliczamy tylko Linię Wzroku (LOS) - to operacja natychmiastowa
            empty!(psr.los_lines)
            Lines.init_line_of_sight(psr, num=psr.nsfield.nlos)
            Lines.calculate_line_of_sight(psr)
            
            # Symulacja rotacji iskier na wybranej linii LOS
            Sparks.init_sparks1_ellipse!(psr; rfs=collect(psr.sparks_config.init.rfs), num=psr.sparks_config.init.num, phase=psr.sparks_config.init.phase)
            Sparks.simulate_sparks_solidbody(psr)
            Signal.generate_signal_new(psr; noise_level=0.0)
            
            # Automatyczna analiza nachylenia (slope)
            signal = psr.signal
            npulse, nbins = size(signal)
            
            # Zabezpieczenie przed pustym sygnałem (gdy LOS nie trafia w iskry)
            if maximum(signal) == 0.0
                continue
            end
            
            half_bin = div(nbins, 2)
            left_peaks = zeros(Int, npulse)
            right_peaks = zeros(Int, npulse)
            
            for i in 1:npulse
                left_peaks[i]  = argmax(signal[i, 1:half_bin])
                right_peaks[i] = argmax(signal[i, half_bin+1:end]) + half_bin
            end
            
            x = 1:npulse
            slope_left = sum((x .- mean(x)) .* (left_peaks .- mean(left_peaks))) / sum((x .- mean(x)).^2)
            slope_right = sum((x .- mean(x)) .* (right_peaks .- mean(right_peaks))) / sum((x .- mean(x)).^2)
            
            # Sprawdzamy czy znaki są przeciwne (jeden plus, drugi minus)
            if (slope_left * slope_right < 0) && (abs(slope_left) > 0.03) && (abs(slope_right) > 0.03)
                println(">>> BINGO! ZNALEZIONO BI-DRIFTING dla Beta = $b <<<")
                println("Lewe pasmo: $(round(slope_left, digits=3)), Prawe pasmo: $(round(slope_right, digits=3))")
            end
        end
        println("Koniec skanowania.")
    end
    

    function generate_signal()
        #psr = Pulsar("input/1.json")
        #psr = Pulsar("input/B1839-04.json")
        #psr = Pulsar("input/J1555−3134.json")
        #psr = Pulsar("input/J1555-3134_2peaks.json")
        #psr = Pulsar("input/J1555-3134_2values.json")
        psr = Pulsar("input/1555-3134_singleP3.json")
        #psr = Pulsar("input/J1555-3134_2P3_solidbody(nosep).json")
        #psr = Pulsar("input/3.json")
        #psr = Pulsar("input/4.json")
        

        Lines.init_line_of_sight(psr, num=psr.nsfield.nlos)
        Lines.calculate_line_of_sight(psr)

        Lines.generate_open!(psr, num=psr.nsfield.nopen)

        sc = psr.sparks_config
        si = sc.init
        if si.method == "ellipse"
            Sparks.init_sparks1_ellipse!(psr; rfs=collect(si.rfs), num=si.num, spacing=get(si, :spacing, "t"), phase=get(si, :phase, 0.0))
        elseif si.method == "dipolar"
            Sparks.init_sparks1!(psr; rfs=collect(si.rfs), num=si.num)
        elseif si.method == "dipolar2"
            Sparks.init_sparks2!(psr; rfs=collect(si.rfs), num=si.num)
        elseif si.method == "none"
            # skip spark initialization
        else
            error("Unknown spark init method: $(si.method). Use \"ellipse\", \"dipolar\", \"dipolar2\", or \"none\".")
        end
        if sc.model == "mc"
            Sparks.simulate_sparks_mc(psr; n_steps=sc.mc.n_steps, save_every=sc.mc.save_every, speedup=sc.mc.speedup)
        elseif sc.model == "solidbody"
            Sparks.simulate_sparks_solidbody(psr)
        elseif sc.model == "lbc"
            Sparks.simulate_sparks_lbc(psr; n_steps=psr.npulse, co_angl=sc.lbc.co_angl)
        else
            error("Unknown spark model: $(sc.model). Use \"mc\", \"solidbody\", or \"lbc\".")
        end

        #Sparks.save_sparks(psr; num=psr.output_num)
        #Plot.sparks(psr)
        #Sparks.load_sparks(psr; num=psr.output_num)


        #Signal.generate_signal(psr; noise_level=psr.noise_level) # old  obsolete same sizes! NO PA
        #Signal.generate_signal_radii(psr; noise_level=psr.noise_level, v_scale=0.3) # new with full Stokes and radii
        #Signal.generate_signal_ola(psr; noise_level=psr.noise_level, v_scale=0.3) # new with full Stokes and elliptical sparks
        Signal.generate_signal_new(psr; noise_level=psr.noise_level, v_scale=0.3) # new with full Stokes and elliptical sparks based on ellipse fit
        Signal.generate_pulses(psr)

        
        #Plot.anomalies(psr)
        #Plot.closed_lines(psr)
        #Plot.signal(psr)
        #Plot.pulses(psr, number=psr.npulse)
        #Plot.pulses0(psr)
        #Plot.pulses1(psr)
        #Plot.average_stokes(psr)
        #Plot.polarization_vector_study(psr)
        #Plot.lrfs(psr, darkness=0.3)

        #Automatic — finds the 3 strongest distinct peaks (Standard FFT)
        #Plot.lrfs2(psr, darkness=0.3, n_peaks=3, min_df=0.02, phase_thresh=0.05)

        #Manual — ignores n_peaks/min_df and plots the exact frequencies you list (Standard FFT)
        #Plot.lrfs2(psr, darkness=0.3, peak_freqs=[0.081, 0.163])

        #Automatic — relies on the built-in defaults min_df=0.02 and phase_thresh=0.05 (Flipped — matches PSRSALSA)
        #Plot.lrfs2(psr, darkness=0.3, n_peaks=3, flip_phase=true)

        # Static 4-panel SLRFS (great for sinusoidal/variable P3 runs)
        #Plot.slrfs(psr; win=64, step=1, pad_factor=2, darkness=0.6, show_true_p3=true)
        # Isolate a single profile component (e.g. leading vs trailing)
        #Plot.slrfs(psr; win=64, lon_range=(-25.0, -5.0), normalize_windows=true)

        # Interactive dashboard with live window LRFS + multi-peak phase tracks
        #Plot.slrfs_interactive(psr; win=64, step=2, n_peaks=3, flip_phase=true, darkness=0.4)

        #Plot.two_dfs(psr, darkness=0.3)


        #POD TEN 555
        # Fig. 1 equivalent: 256-pulse stack (set yreversed=false if you want pulse 1 at bottom)
        Plot.pulses(psr; start=1, number=256)
        #Plot.pulses(psr, number=psr.npulse)

        # Fig. 4 (right) equivalent: LRFS with both peaks F1 (~0.057) and F2 (~0.098)
        #Plot.lrfs2(psr; start=1, number=256, n_peaks=2, min_df=0.02, darkness=0.5)

        # Fig. 4 (left) equivalent: Sliding LRFS with 256-pulse FFT shifted by 50 pulses
        #Plot.slrfs(psr; win=256, step=50, pad_factor=1, window=:rect,
        #        darkness=0.8, show_true_p3=false)

        Plot.lrfs3(psr; start=1, number=psr.npulse,  peak_freqs=[0.0588, 0.097], min_df=0.02, darkness=0.5, flip_phase=false)

        # Interactive SLRFS explorer to inspect how the two peaks behave window by window
        #Plot.slrfs_interactive(psr; win=256, step=25, n_peaks=2, min_df=0.02, darkness=0.5)

        #Basu vibe
        #Plot.slrfs_basu(psr)
        
        #forces both peaks & trailing peak at 0°
        #Plot.slrfs_basu(psr; nfft=256, step=50, n_peaks=2, ref_lon=9.4)

    end

    function generate_signal_P3()
        #psr = Pulsar("input/11.json") #constant P3 solid_body
        #psr = Pulsar("input/8.json") #sinusoidal P3 solid_body
        #psr = Pulsar("input/10.json") #table of values P3 solid_body

        #psr = Pulsar("input/12.json") #constant P3 lbc
        psr = Pulsar("input/13.json") #sinusoidal P3 lbc
        #psr = Pulsar("input/14.json") #table of values P3 lbc

        
        Lines.init_line_of_sight(psr, num=psr.nsfield.nlos)
        Lines.calculate_line_of_sight(psr)
        Lines.generate_open!(psr, num=psr.nsfield.nopen)

        sc = psr.sparks_config
        si = sc.init
        if si.method == "ellipse"
            Sparks.init_sparks1_ellipse!(psr; rfs=collect(si.rfs), num=si.num)
        elseif si.method == "dipolar"
            Sparks.init_sparks1!(psr; rfs=collect(si.rfs), num=si.num)
        end
        
        if sc.model == "mc"
            Sparks.simulate_sparks_mc(psr; n_steps=sc.mc.n_steps, save_every=sc.mc.save_every, speedup=sc.mc.speedup)
        elseif sc.model == "solidbody"
            Sparks.simulate_sparks_solidbody_P3(psr)
        elseif sc.model == "lbc"
            Sparks.simulate_sparks_lbc_P3(psr; n_steps=psr.npulse, co_angl=sc.lbc.co_angl)
        end

        Signal.generate_signal_ellipse_P3(psr; noise_level=psr.noise_level) 
        Signal.generate_pulses(psr)

        #Plot.signal(psr)
        Plot.pulses_P3(psr)
        Plot.lrfs(psr, darkness=0.3)
    end

    


    function model_field()
        #psr = Pulsar("input/1.json")
        psr = Pulsar("input/2.json")
        #psr = Pulsar("input/3.json")

        Lines.init_line_of_sight(psr, num=psr.nsfield.nlos)
        Lines.calculate_line_of_sight(psr)

        Lines.generate_open!(psr, num=psr.nsfield.nopen)

        Lines.generate_closed!(psr)

        #println(psr.nsfield)

        #Plot.closed_lines(psr)
        Plot.anomalies(psr)
        #Plot.anomalies2D(psr)
        #Plot.polar_cap2D(psr)

       
    end

    function compare_signals()
        psr = Pulsar("input/15.json")

        Lines.init_line_of_sight(psr, num=psr.nsfield.nlos)
        Lines.calculate_line_of_sight(psr)
        Lines.generate_open!(psr, num=psr.nsfield.nopen)

        si = psr.sparks_config.init
        if si.method == "ellipse"
            Sparks.init_sparks1_ellipse!(psr; rfs=collect(si.rfs), num=si.num)
        elseif si.method == "dipolar"
            Sparks.init_sparks1!(psr; rfs=collect(si.rfs), num=si.num)
        end

        Sparks.simulate_sparks_solidbody(psr)

        # ==========================================
        # GENEROWANIE I ZAPISANIE OBU SYGNAŁÓW
        # ==========================================
        
        # Test A: Stary model 
        Signal.generate_signal_radii(psr; noise_level=0.0)
        # Kopiujemy pierwszy rząd sygnału (pierwszy puls)
        signal_old = copy(psr.signal[1, :]) 

        # Test B: Nowy model 
        Signal.generate_signal_solid_body(psr; noise_level=0.0)
        # Kopiujemy ten sam pierwszy rząd
        signal_new = copy(psr.signal[3, :]) 

        # ==========================================
        # TWORZENIE WYKRESU PORÓWNAWCZEGO W MAKIE
        # ==========================================
        fig = Figure(size = (800, 400))
        ax = Axis(fig[1, 1], 
            title="Porównanie: Okrągłe Iskry (Radii) vs Eliptyczne (Solid Body)", 
            xlabel="Biny (Faza obrotu)", 
            ylabel="Intensywność sygnału"
        )

        # Rysujemy stary sygnał (niebieska linia)
        lines!(ax, signal_old, label="Radii (Okrągłe)", color=:blue, linewidth=2)
        
        # Rysujemy nowy sygnał (czerwona przerywana linia)
        lines!(ax, signal_new, label="Solid Body (Eliptyczne)", color=:red, linewidth=2, linestyle=:dash)

        axislegend(ax, position=:rt) # Legenda w prawym górnym rogu
        screen = display(fig)
        wait(screen)
    end

   
    function animate_signals()
        psr = Pulsar("input/15.json")

        Lines.init_line_of_sight(psr, num=psr.nsfield.nlos)
        Lines.calculate_line_of_sight(psr)
        Lines.generate_open!(psr, num=psr.nsfield.nopen)


        si = psr.sparks_config.init
        if si.method == "ellipse"
            Sparks.init_sparks1_ellipse!(psr; rfs=collect(si.rfs), num=si.num)
        elseif si.method == "dipolar"
            Sparks.init_sparks1!(psr; rfs=collect(si.rfs), num=si.num)
        end

        Sparks.simulate_sparks_lbc(psr; n_steps=psr.npulse, co_angl=0)
        
        Signal.generate_signal_radii(psr; noise_level=0.0)
        #Signal.generate_signal_solid_body(psr; noise_level=0.0)
        matrix_old = copy(psr.signal) # Macierz np. 500 x 100

        #Signal.generate_signal_solid_body(psr; noise_level=0.0)
        Signal.generate_signal_new(psr; noise_level=0.0)
        matrix_new = copy(psr.signal)

        signal_num = size(matrix_old)[1] # Ilość klatek (impulsów)

        # ==========================================
        # KONFIGURACJA ANIMACJI MAKIE
        # ==========================================
        # Observable przechowują dane TYLKO dla aktualnej klatki
        obs_old = Observable(matrix_old[1, :])
        obs_new = Observable(matrix_new[1, :])

        fig = Figure(size = (800, 400))
        ax = Axis(fig[1, 1], 
            title="Animacja na żywo: Tańczące iskry vs. Czasza elipsy", 
            xlabel="Biny (Faza obrotu)", 
            ylabel="Intensywność sygnału"
        )
        
        # BARDZO WAŻNE: Blokujemy osie na stałe!
        # Gdybyśmy tego nie zrobili, wykres skakałby góra/dół przy każdej klatce.
        ylims!(ax, -0.1, 1.2) 

        # Podpinamy nasze Observable do linii
        lines!(ax, obs_old, label="Radii (Poruszające się iskry)", color=:blue, linewidth=2)
        lines!(ax, obs_new, label="Solid Body (Stała granica)", color=:red, linewidth=2, linestyle=:dash)

        axislegend(ax, position=:rt)
        
        # Wyświetlamy okno
        screen = display(fig)

        # ==========================================
        # PĘTLA ANIMACJI W TLE
        # ==========================================
        @async begin
            for i in 1:signal_num
                # Zmiana wartości w Observable automatycznie aktualizuje wykres!
                obs_old[] = matrix_old[i, :]
                obs_new[] = matrix_new[i, :]
                
                sleep(0.08) # Czekamy 0.03 sekundy (ok. 30 klatek na sekundę)
                
                # Zabezpieczenie: jeśli zamkniesz okno krzyżykiem, pętla się zatrzyma
                if !isopen(screen)
                    break
                end
            end
        end
        
        wait(screen)
    end
    
    

    

    function main()

        #full_grid()
        #small_grids()
        #full_plus_smallgrids()

        #generate_signal_dipole()
        #fast_beta_scanner()
        generate_signal()
        #generate_signal_P3()
        #compare_signals()
        #animate_signals()
        #generate_polarized_signal()

        #model_field()

        println("Bye")
    end


end # module end

NoName.main()