module SpaTs
    using ArgParse
    using Glob
    using JSON
    using Statistics
    using StatsBase


    include("modules/data.jl")
    include("modules/plot.jl")
    include("modules/tools.jl")
    include("modules/phase_modulation.jl")
    include("modules/p3fold_viterbi.jl")
    include("modules/relations.jl")
    include("modules/travel.jl")
    # 1. Load the new module
    include("modules/drift_batch.jl")
    include("modules/LrfsDiagnostics.jl")
    include("modules/lrfs_batch.jl")
    include("modules/PhaseModes.jl")
    include("modules/update_onpulse_params.jl")








    function test(outdir)
        d = Data.load_ascii("input/1.txt")
        Plot.single(d, outdir; darkness=0.3, number=256, bin_st=400, bin_end=600, start=1, name_mod="1", show_=true)
        Plot.average(d, outdir; number=256, bin_st=400, bin_end=600, start=1, name_mod="1", show_=true)
        Plot.lrfs_obsolete(d, outdir; darkness=0.1, start=1, name_mod="1", bin_st=500, bin_end=530, show_=true)
    end

    
    function test2(outdir)    
        Data.convert_psrfit_ascii("/home/psr/data/new/J1319-6105/2019-12-15-03:19:04/2019-12-15-03:19:04_00000-00255.spCF", outdir*"1.txt")  
        Data.convert_psrfit_ascii("/home/psr/data/new/J1319-6105/2019-12-15-03:19:04/2019-12-15-03:19:04_00256-00511.spCF", outdir*"2.txt")  
        Data.convert_psrfit_ascii("/home/psr/data/new/J1319-6105/2019-12-15-03:19:04/2019-12-15-03:19:04_00512-00767.spCF", outdir*"3.txt")  
        Data.convert_psrfit_ascii("/home/psr/data/new/J1319-6105/2019-12-15-03:19:04/2019-12-15-03:19:04_00768-01029.spCF", outdir*"4.txt")  
        data1 = Data.load_ascii(outdir*"1.txt")
        data2 = Data.load_ascii(outdir*"2.txt")
        data3 = Data.load_ascii(outdir*"3.txt")
        data4 = Data.load_ascii(outdir*"4.txt")
        data = vcat(data1, data2, data3, data4)
        Plot.single(data, outdir; darkness=0.5, number=nothing, bin_st=400, bin_end=600, start=1, name_mod="J1319", show_=true)
        Plot.average(data, outdir; number=nothing, bin_st=400, bin_end=600, start=1, name_mod="J1319", show_=true)
        Plot.lrfs_obsolete(data, outdir; darkness=0.1, start=1, name_mod="J1319", bin_st=400, bin_end=600, show_=true)
        folded = Tools.p3fold(data, 20, 40)
        Plot.single(folded, outdir; darkness=0.5, number=nothing, bin_st=400, bin_end=600, start=1, name_mod="J1319_p3fold", show_=true)
    end


    function test3(indir, outdir)
        p = Data.process_psrdata(indir, outdir)
        Data.convert_psrfit_ascii(joinpath(outdir, "pulsar.debase.gg"), joinpath(outdir, "pulsar.debase.txt"))

        outfile="pulsar.spCF"
        outfile = joinpath(outdir, outfile)
        debased_file = replace(outfile, ".spCF" => ".debase.gg")

        p = Tools.read_params(joinpath(outdir, "params.json"))
        d4 = Data.load_ascii_all(joinpath(outdir, "pulsar.debase.txt"))
        d1 = Data.clean(d4; threshold=0.0031)
        Plot.single(d1, outdir; darkness=0.7, number=100, bin_st=p["bin_st"], bin_end=p["bin_end"], start=210, name_mod="pulsar", show_=true)
        Plot.lrfs_obsolete(d1, outdir; darkness=0.3, start=210, name_mod="pulsar", bin_st=p["bin_st"], bin_end=p["bin_end"], show_=true)
        Data.twodfs_lrfs(debased_file, outdir, p)
        lrfs_file = replace(debased_file, "gg"=>"lrfs")
        data = Data.load_ascii_all(lrfs_file)
        Plot.lrfs(data, outdir, p; darkness=0.3, name_mod="pulsar", show_=true)
        twodfs_file = replace(debased_file, "gg"=>"1.2dfs")
        data_2dfs = Data.load_ascii_all(twodfs_file)
        Plot.twodfs(data_2dfs, outdir, p; darkness=0.3, name_mod="pulsar", show_=true)
        folded = Data.load_ascii(joinpath(outdir, "pulsar.debase.p3fold"))
        Plot.p3fold(folded, outdir; start=3, bin_st=p["bin_st"]-20, bin_end=p["bin_end"]+20, name_mod="pulsar", show_=true, repeat_num=4)        

    end

    """
    For Sardinia poster
    """
    function J1539_6322_Sard(indir, outdir)
        p = Data.process_psrdata(indir, outdir)
        Data.convert_psrfit_ascii(joinpath(outdir, "pulsar.debase.gg"), joinpath(outdir, "pulsar.debase.txt"))
        outfile="pulsar.spCF"
        outfile = joinpath(outdir, outfile)
        debased_file = replace(outfile, ".spCF" => ".debase.gg")

        p = Tools.read_params(joinpath(outdir, "params.json"))
        d4 = Data.load_ascii_all(joinpath(outdir, "pulsar.debase.txt"))
        d1 = Data.clean(d4; threshold=0.001)
        Plot.single(d1, outdir; darkness=0.9, number=150, bin_st=p["bin_st"], bin_end=p["bin_end"], start=1, name_mod="pulsar", show_=true)
    end

    function process_psrdata(indir, outdir)
        p, debased_file, outdir = Data.process_psrdata(indir, outdir)
        Data.plot_psrdata(outdir, p)
        Data.process_data_andrzej(debased_file, outdir, p)
    end

    function process_psrdata_16(indir, outdir)
        p, debased_file, outdir = Data.process_psrdata_16(indir, outdir)
    end

    function process_psrdata_single(indir, outdir)
        Data.process_psrdata_single(indir, outdir)
    end


    """
    Phase-drift vs amplitude-modulation test on already-processed data.

    Reads pulsar.debase.txt and params.json from `outdir`, computes the
    coherent phase-slope statistic at f3 = 1/P3, compares against an
    amplitude-modulation null distribution, and saves a 3-panel PDF/PNG.

    Typical call after process_psrdata:
      process_psrdata("/home/psr/data/new/J1110-5637/.../", vpmout*"J1110-5637")
      phase_modulation(vpmout*"J1110-5637")
    """
    function phase_modulation(outdir; nreal=6000, show_=true)
        txt_file = ensure_debase_file(outdir)
p    = Tools.read_params(joinpath(outdir, "params.json"))
data = Data.load_ascii(txt_file)
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        p3_error = haskey(p, "p3_error") ? Float64(p["p3_error"]) : 0.0
        result = PhaseDrift.drift_test(
            data, Float64(p["p3"]), Int(p["bin_st"]), Int(p["bin_end"]);
            p3_error=p3_error, nreal=nreal)
        println("Feature SNR:  $(round(result.snr, digits=1))")
        println("Slope:        $(round(result.slope, digits=4)) rad/bin  " *
                "($(round(rad2deg(result.slope), digits=2)) °/bin)")
        println("Significance: $(round(result.significance, digits=1)) σ")
        Plot.phase_drift(result, outdir, Int(p["nbin"]);
                         name_mod="pulsar", show_=show_)
        return result
    end


    """
    Phase-stability variant of `phase_modulation` — same data, same
    `PhaseDrift.drift_test`, same top two panels, but the bottom panel shows
    the local phase gradient dψ/dφ(φ) instead of the null-slope histogram,
    and a reduced χ² quantifies it.

    The coherent slope of `phase_modulation` collapses the whole profile into
    one number, so it cannot tell a systematic drift from a phase jump: pure
    amplitude modulation with a node produces a 180° step in ψ, which averages
    to a slope near zero and reads as "no drift". Here that case shows up as
    an isolated spike in dψ/dφ and a huge χ²_red.

      χ²_red ~ 1  – phase changes systematically (constant gradient fits)
      χ²_red ≫ 1  – phase jumps with longitude

    `snr_min` (default 3) sets which bins are trusted in that χ²; below it the
    Gaussian phase-error approximation σ_ψ ≈ σ_off/|L| breaks down. Writes
    `pulsar_phase_stability.pdf/.png`, so `phase_modulation` output is kept.

    Typical call after process_psrdata:
      process_psrdata("/home/psr/data/new/J1110-5637/.../", vpmout*"J1110-5637")
      phase_modulation2(vpmout*"J1110-5637")
    """
    function phase_modulation2(outdir; nreal=6000, snr_min=3.0, show_=true)
        txt_file = ensure_debase_file(outdir)
p    = Tools.read_params(joinpath(outdir, "params.json"))
data = Data.load_ascii(txt_file)
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        p3_error = haskey(p, "p3_error") ? Float64(p["p3_error"]) : 0.0
        result = PhaseDrift.drift_test(
            data, Float64(p["p3"]), Int(p["bin_st"]), Int(p["bin_end"]);
            p3_error=p3_error, nreal=nreal, snr_min=snr_min)
        println("Feature SNR:  $(round(result.snr, digits=1))")
        println("Slope:        $(round(result.slope, digits=4)) rad/bin  " *
                "($(round(rad2deg(result.slope), digits=2)) °/bin)")
        println("Significance: $(round(result.significance, digits=1)) σ")
        if isnan(result.chi2_red)
            println("Stability:    too few high-S/N bins for χ² " *
                    "(only $(result.chi2_n) usable increments)")
        else
            println("Stability:    χ²_red = $(round(result.chi2_red, digits=2)) " *
                    "(dof $(result.chi2_dof)) — " *
                    (result.chi2_red < 2 ? "systematic drift" : "phase jumps with longitude"))
        end
        Plot.phase_stability(result, outdir, Int(p["nbin"]);
                             name_mod="pulsar", show_=show_)
        return result
    end


    """
    Windowed phase-stability test — `phase_modulation2` for pulsars whose
    global LRFS bin is empty.

    `phase_modulation2` asks the right question (is the phase gradient
    systematic, or is it a jump?) but reads it off the single global FFT bin,
    which P3 wobble empties: the f3 feature smears over Δk ≈ k·ΔP3/P3 bins
    with k = N/P3, so at short P3 in a long observation nothing is left. For
    J2053-7200 (P3 = 3.06, k ≈ 340, wobble ±1.3% ⇒ ~9 bins) it reports 0.5σ
    and a χ² from 8 usable increments, while `phase_modulation3` sees the same
    modulation at 80σ in short windows.

    This variant measures the same increments from the *windowed* LRFS:
    dψ/dφ(φ) = arg Σ_b conj(L_b[φ])·L_b[φ+1], summing the pairwise products
    over windows instead of over longitude (`phase_modulation3` does the
    latter and gets slope(t)). The products are invariant to each window's
    absolute phase, so the sum survives P3 wobble. Goodness of fit of a
    constant gradient is Monte-Carlo calibrated against flat-phase surrogates:

      χ²_red ~ 1  – constant gradient fits → genuine drift
      χ²_red ≫ 1  – phase jumps with longitude → not a drift

    Interpret it only when the modulation is actually detected — run
    `phase_modulation3` first and check its significance. The window sum is
    coherent, so for a drifter that reverses (J1750-3503) restrict the range
    to one episode with `pulse_st`/`pulse_end`, otherwise the episodes cancel.
    See `PhaseDrift.drift_test_profile` for the synthetic calibration,
    including the one regime that stays genuinely degenerate.

    Writes `pulsar_phase_stability_windowed.pdf/.png`, so the
    `phase_modulation2` output is kept.

    Typical call after phase_modulation3 has shown a significant drift:
      phase_modulation3(vpmout*"J2053-7200")
      phase_modulation2a(vpmout*"J2053-7200")
    """
    function phase_modulation2a(outdir; window=32, stride=1, nreal=500,
                                pulse_st=nothing, pulse_end=nothing, show_=true)
        txt_file = ensure_debase_file(outdir)
p    = Tools.read_params(joinpath(outdir, "params.json"))
data = Data.load_ascii(txt_file)
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        result = PhaseDrift.drift_test_profile(
            data, Float64(p["p3"]), Int(p["bin_st"]), Int(p["bin_end"]);
            window=window, stride=stride, nreal=nreal,
            pulse_st=pulse_st, pulse_end=pulse_end)
        ptxt = result.p_value == 0 ? "p < $(round(1/nreal, sigdigits=1))" :
                                     "p = $(round(result.p_value, sigdigits=2))"
        println("Median window SNR: $(round(result.snr_med, digits=2))")
        println("Windows summed:    $(result.nwin) " *
                "(pulses $(result.pulse_range[1])-$(result.pulse_range[2]))")
        println("Gradient:          $(round(rad2deg(result.slope), digits=2)) °/bin " *
                "($(result.slope > 0 ? "positive" : "negative") drift sense)")
        println("Stability:         χ²_red = $(round(result.chi2_red, digits=2)) " *
                "($ptxt) — " *
                (result.chi2_red < 2 ? "systematic drift" : "phase jumps with longitude"))
        Plot.phase_stability_windowed(result, outdir, Int(p["nbin"]);
                                      name_mod="pulsar", show_=show_)
        return result
    end


    """
    Sliding-window, reversal-tolerant drift test — the detector that
    `phase_modulation`/`phase_modulation2` cannot be for drifters that switch
    drift direction (e.g. J1750-3503): their single coherent slope averages
    episodes of opposite sign to ~zero. Here the coherent slope statistic is
    evaluated in a short window slid pulse-by-pulse and the per-window drift
    quadratures |Im g_b| are combined incoherently, so episodes of + and −
    drift add instead of cancelling; the slope(t) panel shows the reversals
    directly. Significance comes from flat-phase surrogates whose noise is
    bootstrapped from the pulsar's own off-pulse region, shared across
    overlapping windows (see `PhaseDrift.drift_test_sliding` for the full
    construction and the caveats).

    `window` should be about half the shortest expected drift episode
    (J1750-3503: negative episodes 28±4 P → default 16). Scanning window
    ∈ {8,16,32,64,128} is a useful diagnostic, but quote the significance at
    the pre-chosen default or apply a trials correction. `stride=window`
    turns it into the disjoint-block variant.

    Typical call after process_psrdata:
      process_psrdata("/home/psr/data/new/J1750-3503/.../", vpmout*"J1750-3503")
      phase_modulation3(vpmout*"J1750-3503")
    """
    function phase_modulation3(outdir; window=32, stride=1, nreal=1000, sig_min=3.0, show_=true)
        txt_file = ensure_debase_file(outdir)
p    = Tools.read_params(joinpath(outdir, "params.json"))
data = Data.load_ascii(txt_file)
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        result = PhaseDrift.drift_test_sliding(
            data, Float64(p["p3"]), Int(p["bin_st"]), Int(p["bin_end"]);
            window=window, stride=stride, nreal=nreal, sig_min=sig_min)
        ptxt = result.p_value == 0 ? "p < $(round(1/nreal, sigdigits=1))" :
                                     "p = $(round(result.p_value, sigdigits=2))"
        npos = count(result.detected .& (result.slope .> 0))
        nneg = count(result.detected .& (result.slope .< 0))
        println("Median window SNR: $(round(result.snr_med, digits=2))")
        println("Drift detection:   $(round(result.significance, digits=1)) σ ($ptxt)")
        println("Windows ≥ $(sig_min)σ:    $(npos + nneg) of $(length(result.slope)) " *
                "($npos positive, $nneg negative drift)")
        if npos > 0 && nneg > 0
            println("                   both drift senses present — direction reverses")
        end
        Plot.phase_drift_sliding(result, outdir, Int(p["nbin"]);
                                 name_mod="pulsar", show_=show_)
        return result
    end


   
    """
    Globally-optimized P3-fold (per-pulse Viterbi phase assignment), as an
    alternative to the `pfold -p3fold` refine used elsewhere in this file
    (e.g. `Data.process_psrdata_16` / `Data.p3fold_psrdata`). See
    p3fold-refine-notes.md for the rationale.

    Reads pulsar.debase.txt and params.json from `outdir` (same convention
    as `phase_modulation`), runs `P3FoldViterbi.fold`, plots the refined
    p3-fold, and reports per-pulse confidence/margin diagnostics.

    Typical call after process_psrdata:
      process_psrdata("/home/psr/data/new/J1110-5637/.../", vpmout*"J1110-5637")
      p3fold_refine(vpmout*"J1110-5637")
    """
    function p3fold_refine(outdir; ybins=nothing, n_iter=5, continuity_weight=0.2, darkness=1.0, show_=true)
        txt_file = ensure_debase_file(outdir)
p    = Tools.read_params(joinpath(outdir, "params.json"))
data = Data.load_ascii(txt_file)
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        yb   = isnothing(ybins) ? Int(p["p3_ybins"]) : ybins
        p3   = Float64(p["p3"])
        result = P3FoldViterbi.fold(
            data, p3, Int(p["bin_st"]), Int(p["bin_end"]);
            ybins=yb, n_iter=n_iter, continuity_weight=continuity_weight)
        println("Mean confidence: $(round(sum(result.confidence)/length(result.confidence), digits=3))")
        println("Mean margin:     $(round(sum(result.margin)/length(result.margin), digits=3))")
        folded_const = Tools.p3fold(data, p3, yb)
        Plot.p3fold_compare(result.folded, folded_const, result.p3_per_pulse, p3, outdir;
                            bin_st=p["bin_st"], bin_end=p["bin_end"], darkness=darkness,
                            name_mod="pulsar_viterbi", show_=show_, repeat_num=4)
        return result
    end


    """
    Coherent, matched-filter P3-fold (`P3FoldViterbi.coherent_fold`) — for
    pulsars where the per-pulse modulation depth is too weak for any blind
    per-pulse matching (`p3fold_refine`/Viterbi, or `pfold`'s own block
    refine) to resolve, but where `phase_modulation`/`drift_test` still
    detects a highly significant *aggregate* coherent phase drift. See
    p3fold-refine-notes.md §3.3 and the conversation that motivated this.

    Reads pulsar.debase.txt and params.json from `outdir` (same convention
    as `phase_modulation`/`p3fold_refine`).

    Typical call after process_psrdata, once `phase_modulation` has
    confirmed a significant coherent drift:
      process_psrdata("/home/psr/data/new/J1110-5637/.../", vpmout*"J1110-5637")
      phase_modulation(vpmout*"J1110-5637")
      p3fold_coherent(vpmout*"J1110-5637")
    """
    function p3fold_coherent(outdir; ybins=nothing, lowpass_cutoff=1/300, filter_order=6, n_groups=4, darkness=1.0, show_=true)
        txt_file = ensure_debase_file(outdir)
p    = Tools.read_params(joinpath(outdir, "params.json"))
data = Data.load_ascii(txt_file)
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        yb   = isnothing(ybins) ? Int(p["p3_ybins"]) : ybins
        p3   = Float64(p["p3"])
        result = P3FoldViterbi.coherent_fold_jackknife(
            data, p3, Int(p["bin_st"]), Int(p["bin_end"]);
            ybins=yb, lowpass_cutoff=lowpass_cutoff, filter_order=filter_order, n_groups=n_groups)
        println("Matched-filter SNR: $(round(result.snr, digits=1))")
        folded_const = Tools.p3fold(data, p3, yb)
        intensity, _ = Tools.intensity_pulses(data[:, Int(p["bin_st"]):Int(p["bin_end"])])
        Plot.p3fold_compare(result.folded, folded_const, result.p3_per_pulse, p3, outdir;
                            bin_st=p["bin_st"], bin_end=p["bin_end"], darkness=darkness,
                            name_mod="pulsar_coherent", show_=show_, repeat_num=4,
                            label="coherent fold", p3_per_pulse_err=result.p3_per_pulse_err,
                            intensity=intensity) # , p3_ylim=(-150, 150))
        return result
    end


    """
    Controlled comparison of `Tools.p3fold` (the "constant P3" naive fold
    used inside `p3fold_coherent`/`p3fold_refine`) against PSRSALSA's own
    `pfold -p3fold_norefine`, run on the *same* archive (`pulsar.debase.gg`)
    that `pulsar.debase.txt` was dumped from — unlike the low/high
    frequency-split norefine comparison in `Data.process_psrdata_16`
    ([data.jl:711-721]), which uses a different (half-bandwidth) archive and
    can't isolate whether a "looks much worse" gap is data or algorithm.

    Both sides see: the same pulses, the same zaps (PSRSALSA via its own
    `-w`, ours via `Data.zap!`), the same nominal P3/ybins/on-pulse window.
    If they still don't match after this, the difference is genuinely
    algorithmic (PSRSALSA's norefine fold vs `Tools.p3fold`'s modulo-P3
    sum), not a data/preprocessing mismatch.

    Typical call after process_psrdata:
      process_psrdata("/home/psr/data/new/J1110-5637/.../", vpmout*"J1110-5637")
      p3fold_norefine_compare(vpmout*"J1110-5637")
    """
    function p3fold_norefine_compare(outdir; ybins=nothing, darkness=1.0, show_=true)
        p  = Tools.read_params(joinpath(outdir, "params.json"))
        p3 = Float64(p["p3"])
        yb = isnothing(ybins) ? Int(p["p3_ybins"]) : ybins

        debase_gg = joinpath(outdir, "pulsar.debase.gg")
        run(pipeline(`pfold -p3fold_norefine -p3fold "$p3 $yb" -onpulse "$(p["bin_st"]) $(p["bin_end"])" -onpulsed "/NULL" -p3foldd "/NULL" -w -oformat ascii $debase_gg`, stderr="errs.txt"))
        mv(replace(debase_gg, ".gg"=>".p3fold"), replace(debase_gg, ".gg"=>".p3fold_norefine"), force=true)
        folded_norefine = Data.load_ascii(replace(debase_gg, ".gg"=>".p3fold_norefine"))

        data = Data.load_ascii(joinpath(outdir, "pulsar.debase.txt"))
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        folded_const = Tools.p3fold(data, p3, yb)

        Plot.p3fold_compare(folded_norefine, folded_const, fill(p3, size(data, 1)), p3, outdir;
                            bin_st=p["bin_st"], bin_end=p["bin_end"], darkness=darkness,
                            name_mod="pulsar_norefine_compare", show_=show_, repeat_num=4,
                            label="psrsalsa norefine")
        return (folded_norefine=folded_norefine, folded_const=folded_const)
    end

    """
    Ensure `pulsar.debase.txt` exists in `outdir`.
    If missing:
      1. Converts `pulsar.debase.gg` via `Data.convert_psrfit_ascii` if present.
      2. Or runs `Data.debase(pulsar.spCF, params.json, p)` to produce `pulsar.debase.gg` and `.txt`.
      3. If only individual .spCF files exist, combines them first via `Data.add_psrfiles`.
    Returns the path to `pulsar.debase.txt`.
    """
    function ensure_debase_file(outdir)
        outdir = normpath(outdir)
        if isfile(outdir)
            outdir = dirname(outdir)
        end
        isdir(outdir) || error("Directory does not exist: $outdir")

        txt_file  = joinpath(outdir, "pulsar.debase.txt")
        if isfile(txt_file)
            return txt_file
        end

        debase_gg   = joinpath(outdir, "pulsar.debase.gg")
        spcf_file   = joinpath(outdir, "pulsar.spCF")
        params_file = joinpath(outdir, "params.json")
        p = isfile(params_file) ? Tools.read_params(params_file) : Tools.default_params(params_file)

        println("pulsar.debase.txt not found in $outdir. Auto-generating debase file...")

        if isfile(debase_gg)
            println("Found $debase_gg. Converting to ASCII via Data.convert_psrfit_ascii...")
            Data.convert_psrfit_ascii(debase_gg, txt_file)
        else
            if !isfile(spcf_file)
                for f in readdir(outdir)
                    if lowercase(f) in ("pulsar.spcf", "pulsar.spcf16")
                        spcf_file = joinpath(outdir, f)
                        break
                    end
                end
            end
            if !isfile(spcf_file)
                spcf_list = filter(f -> endswith(f, ".spCF") && !startswith(f, "pulsar."), readdir(outdir))
                if !isempty(spcf_list)
                    println("Found $(length(spcf_list)) .spCF files in $outdir. Combining via Data.add_psrfiles...")
                    Data.add_psrfiles(outdir, spcf_file)
                end
            end

            if isfile(spcf_file)
                println("Found $spcf_file. Running Data.debase...")
                haskey(p, "bin_st") || (p["bin_st"] = nothing)
                haskey(p, "bin_end") || (p["bin_end"] = nothing)

                try
                    Data.debase(spcf_file, params_file, p)
                catch e
                    @warn "Data.debase encountered an issue ($e). Attempting direct conversion via Data.convert_psrfit_ascii..."
                    if isfile(debase_gg)
                        Data.convert_psrfit_ascii(debase_gg, txt_file)
                    else
                        Data.convert_psrfit_ascii(spcf_file, txt_file)
                    end
                end
            end
        end

        isfile(txt_file) || error("Could not find or generate debase file ($txt_file). Ensure pulsar.spCF exists in $outdir.")
        return txt_file
    end


    """
    Mode-changing analysis for a single pulsar (Miles et al. 2022).
    Reads pulsar.spCF / pulsar.debase.txt and params.json from outdir.
    Automatically applies zaps from params.json, excises zapped subintegrations
    from S/N and bimodal likelihood calculations, and reconstructs mode templates.

    Typical call:
      phase_modes(vpmout*"J1110-5637")
    """
    function phase_modes(target_path; threshold=nothing, fap_nreal=500)
        outdir = normpath(target_path)
        if isfile(outdir)
            outdir = dirname(outdir)
        end
        isdir(outdir) || error("Directory does not exist: $outdir")

        txt_file = ensure_debase_file(outdir)
        params_file = joinpath(outdir, "params.json")
        p = isfile(params_file) ? Tools.read_params(params_file) : Tools.default_params(params_file)

        data = Data.load_ascii(txt_file)
        nbins = size(data, 2)
        total_pulses = size(data, 1)

        # On-pulse bins
        bin_st  = haskey(p, "bin_st") && !isnothing(p["bin_st"]) ? Int(p["bin_st"]) : max(1, nbins ÷ 4)
        bin_end = haskey(p, "bin_end") && !isnothing(p["bin_end"]) ? Int(p["bin_end"]) : min(nbins, 3 * nbins ÷ 4)
        on_bins = collect(bin_st:bin_end)

        # Off-pulse bins with guard bands
        buf = max(5, Int(round(0.05 * length(on_bins))))
        guard_range = max(1, bin_st - buf):min(nbins, bin_end + buf)
        off_bins = setdiff(1:nbins, guard_range)

        # Apply zaps from params.json
        zaps_str = haskey(p, "zaps") ? p["zaps"] : nothing
        Data.zap!(data; ranges=zaps_str)

        # Identify valid (unzapped) pulses vs zapped pulses
        is_valid   = [any(data[i, :] .!= 0) for i in 1:total_pulses]
        valid_idx  = findall(is_valid)
        n_zapped   = total_pulses - length(valid_idx)

        psr_name = basename(rstrip(outdir, ['/', '\\']))
        println("\n=== PhaseModes Analysis for $psr_name ===")
        println("Total pulses:    $total_pulses (Valid: $(length(valid_idx)), Zapped: $n_zapped)")
        println("Phase bins:      $nbins")
        println("On-pulse window: bins $bin_st to $bin_end ($(length(on_bins)) bins)")
        println("Off-pulse bins:  $(length(off_bins)) bins")
        if !isnothing(zaps_str) && !isempty(strip(string(zaps_str)))
            println("Zaps applied:    \"$zaps_str\"")
        end

        # Work exclusively with unzapped pulses for S/N & likelihood fitting
        data_clean = data[valid_idx, :]
        snr_valid  = PhaseModes.compute_pulse_snr(data_clean, on_bins, off_bins)
        println("Single-pulse S/N (unzapped): mean = $(round(mean(snr_valid), digits=2)), std = $(round(std(snr_valid), digits=2)), max = $(round(maximum(snr_valid), digits=2))")

        # 2. Bimodal vs Unimodal Bayesian evidence (ln B)
        println("\nEvaluating bimodal vs unimodal distribution (ln B)...")
        bf = PhaseModes.compute_bayes_factor(snr_valid, 1.0)
        println("ln B (bimodal / unimodal): $(round(bf.ln_B, digits=2))")
        if bf.ln_B > 5.0
            println("→ Evidence: STRONG bimodality / mode-changing detected (ln B > 5)")
        elseif bf.ln_B > 0.0
            println("→ Evidence: Moderate / weak indication of bimodality (0 < ln B ≤ 5)")
        else
            println("→ Evidence: Favours unimodal / no mode-changing (ln B ≤ 0)")
        end
        println("Best-fit bimodal parameters: f=$(round(bf.bim_result.params.f, digits=3)), μ1=$(round(bf.bim_result.params.μ1, digits=2)), μ2=$(round(bf.bim_result.params.μ2, digits=2))")

        # 3. Threshold classification and template generation
        f_mode = clamp(bf.bim_result.params.f, 0.01, 0.99)
        thresh = isnothing(threshold) ? quantile(snr_valid, f_mode) : Float64(threshold)
        println("\nClassifying pulses with S/N threshold = $(round(thresh, digits=2))...")
        templates = PhaseModes.classify_and_build_templates(data_clean, snr_valid, thresh, on_bins, off_bins)
        println("Weak pulses:   $(templates.n_weak) ($(round(100*templates.n_weak/length(snr_valid), digits=1))%)")
        println("Strong pulses: $(templates.n_strong) ($(round(100*templates.n_strong/length(snr_valid), digits=1))%)")
        println("Relative phase shift (Δφ): $(templates.delta_phi) bins")

        # 4. Mode transition periodicity (preserves timing timeline across zapped gaps)
        println("\nSearching for mode modulation periodicity...")
        mode_states = zeros(total_pulses)
        mode_states[valid_idx] .= [s < thresh ? 1.0 : 0.0 for s in snr_valid]
        if n_zapped > 0
            mean_state = mean(mode_states[valid_idx])
            zapped_idx = setdiff(1:total_pulses, valid_idx)
            mode_states[zapped_idx] .= mean_state
        end

        period_res = PhaseModes.detect_mode_periodicity(mode_states; fap_nreal=fap_nreal)
        println("Dominant modulation frequency: $(round(period_res.freq_mod, digits=4)) cycles/pulse")
        println("Characteristic period:        $(round(period_res.period_pulses, digits=2)) pulses")
        println("False-Alarm Probability (FAP): $(period_res.fap)")

        return (snr=snr_valid, valid_idx=valid_idx, bayes_factor=bf, templates=templates, periodicity=period_res)
    end



    """
    Automatically process pulsars found in `dataroot` in order from 1st to last.
    For each pulsar:
      1. Creates an output directory in `vpmout` (e.g. `joinpath(vpmout, psr)`).
      2. Combines all .spCF files from the observation folder into `pulsar.spCF`.
      3. Loads P3 value and error from both `drift_pulsars_P3.txt` and `p3only_pulsars_P3.txt`
         and writes them into `params.json`.
      4. Runs `pazi pulsar.spCF` so you can inspect subintegrations interactively.
      5. Prompts for and records `zaps` in `params.json`.
    """
    function analyse_all(dataroot="/home/psr/data/new/", vpmout="/home/psr/output/"; force_pazi::Bool=false)
        isdir(dataroot) || error("dataroot not found: $dataroot")

        # Robust resolution of input P3 catalogue files
        find_file(relpath) = begin
            for base in [@__DIR__, pwd(), "/home/psr/software/spats"]
                candidate = joinpath(base, relpath)
                isfile(candidate) && return candidate
                alt = joinpath(base, "input", basename(relpath))
                isfile(alt) && return alt
            end
            isfile(relpath) && return relpath
            return nothing
        end

        p3_map = Dict{String, String}()
        loaded_count = 0
        for fname in ["input/drift_pulsars_P3.txt", "input/p3only_pulsars_P3.txt"]
            fpath = find_file(fname)
            if !isnothing(fpath)
                entries_before = length(p3_map)
                for line in eachline(fpath)
                    s = strip(line)
                    (isempty(s) || startswith(s, "#")) && continue
                    parts = split(s)
                    if length(parts) >= 2
                        name = String(strip(parts[1]))
                        val  = String(strip(parts[2]))
                        p3_map[name] = val
                        p3_map[uppercase(name)] = val
                        # Also index without 'J' and with 'J' to guarantee matching
                        if startswith(uppercase(name), "J")
                            p3_map[name[2:end]] = val
                        else
                            p3_map["J" * name] = val
                        end
                    end
                end
                println("Loaded $(length(p3_map) - entries_before) entries from $fpath")
                loaded_count += 1
            else
                @warn "P3 catalogue file not found: $fname"
            end
        end
        println("Total pulsars registered in P3 catalogue: $(length(p3_map))")

        psr_dirs = sort(filter(d -> isdir(joinpath(dataroot, d)), readdir(dataroot)))
        isempty(psr_dirs) && (@warn "No pulsar directories found in $dataroot"; return)
        println("Found $(length(psr_dirs)) pulsar directories in $dataroot")

        for (idx, psr) in enumerate(psr_dirs)
            psr_path = joinpath(dataroot, psr)
            obs_dirs = sort(filter(d -> isdir(joinpath(psr_path, d)), readdir(psr_path)))
            if isempty(obs_dirs)
                @warn "[$idx/$(length(psr_dirs))] No observation subdirectory for $psr, skipping"
                continue
            end

            indir  = joinpath(psr_path, obs_dirs[1])
            outdir = joinpath(vpmout, psr)
            isdir(outdir) || mkpath(outdir)

            outfile     = joinpath(outdir, "pulsar.spCF")
            params_file = joinpath(outdir, "params.json")

            # Skip completed pulsars immediately without printing or reprocessing
            if !force_pazi && isfile(outfile) && isfile(params_file)
                try
                    p_existing = Tools.read_params(params_file)
                    z_val = get(p_existing, "zaps", nothing)
                    is_done = get(p_existing, "zapped", false) == true ||
                              (!isnothing(z_val) && !isempty(strip(string(z_val))))
                    if is_done
                        continue # Already done! Skip quietly
                    end
                catch
                end
            end

            # Look up P3 by exact name, uppercase, with J, or without J
            p3_str = get(p3_map, psr, get(p3_map, uppercase(psr), get(p3_map, startswith(psr, "J") ? psr[2:end] : "J"*psr, "unknown")))
            println("\n=== [$idx/$(length(psr_dirs))] Processing $psr (obs: $(obs_dirs[1])), P3 = $p3_str ===")

            try
                # 1. Combine all .spCF files into pulsar.spCF
                if !isfile(outfile)
                    println("Combining .spCF files from $indir into $outfile ...")
                    Data.add_psrfiles(indir, outfile; sixteen=false)
                else
                    println("Archive $outfile already exists, skipping psradd.")
                end

                # 2. Create or load params.json and populate P3
                p = isfile(params_file) ? Tools.read_params(params_file) : Tools.default_params(params_file)

                # Parse P3 value and error from "6.6(2)", "22(10)", or plain "6.6"
                m = match(r"^(\d+(?:\.\d+)?)(?:\((\d+)\))?$", p3_str)
                if !isnothing(m)
                    val_str = m.captures[1]
                    p3_value = parse(Float64, val_str)
                    if !isnothing(m.captures[2])
                        err_digits = parse(Int, m.captures[2])
                        dot_pos = findfirst('.', val_str)
                        decimal_places = isnothing(dot_pos) ? 0 : length(val_str) - dot_pos
                        p3_error = err_digits * 10.0^(-decimal_places)
                    else
                        p3_error = 0.0
                    end
                    p3_ybins = Data.Functions.find_ybins(p3_value)

                    p["p3"] = p3_value
                    p["p3_error"] = p3_error
                    p["p3_ybins"] = p3_ybins
                    println("Saved P3 to params.json: p3=$p3_value, p3_error=$p3_error, p3_ybins=$p3_ybins")
                else
                    @warn "Could not parse P3 for $psr (raw string: '$p3_str')"
                end

                # Read total number of subintegrations if available
                if isnothing(get(p, "nsubint", nothing)) && isfile(outfile)
                    try
                        Data.get_nsubint(outfile, params_file, p)
                    catch
                    end
                end

                Tools.save_params(params_file, p)

                # 3. Check if zaps are already recorded in params.json
                current_zaps = get(p, "zaps", nothing)
                has_zaps = !isnothing(current_zaps) && !isempty(strip(string(current_zaps)))

                if has_zaps && !force_pazi
                    println("Zaps already present in params.json ('$current_zaps') — skipping pazi.")
                else
                    # Run interactive pazi on the combined pulsar.spCF
                    if isfile(outfile)
                        println("No zaps found. Launching pazi for $psr ($outfile) ...")
                        run(`pazi $outfile`)

                        # 4. Prompt user to record zaps identified in pazi
                        println("Current zaps in params.json: ", isnothing(current_zaps) ? "none" : current_zaps)
                        print("Enter zaps for $psr (e.g. '49-194 532-580', or press Enter if none): ")
                        zaps_input = strip(readline())
                        p["zaps"] = isempty(zaps_input) ? "" : zaps_input
                        p["zapped"] = true
                        Tools.save_params(params_file, p)
                        if !isempty(zaps_input)
                            println("Saved zaps to $params_file -> $(p["zaps"])")
                        else
                            println("Recorded: no zaps needed for $psr.")
                        end
                    else
                        @warn "Cannot run pazi: $outfile does not exist."
                    end

                    println("Finished PSR $psr")
                    print("Continue to next pulsar? [Enter = next, q = quit]: ")
                    input = strip(readline())
                    input == "q" && break
                end

            catch e
                @warn "Failed for $psr: $e"
            end
        end
    end






    function analyse_separations_todo(vpmout; csv_file=normpath(joinpath(@__DIR__, "..", "input", "separations_todo.csv")), type="norefine")
    if !isfile(csv_file)
        for alt in [normpath(joinpath(pwd(), "input", "separations_todo.csv")),
                    normpath(joinpath(@__DIR__, "input", "separations_todo.csv")),
                    "input/separations_todo.csv"]
            if isfile(alt)
                csv_file = alt
                break
            end
        end
    end
    isfile(csv_file) || error("separations_todo.csv not found: $csv_file")
    for (i, line) in enumerate(eachline(csv_file))
        i == 1 && continue  # header
        s = strip(line)
        (isempty(s) || startswith(s, "#")) && continue
        fields = split(s, ',')
        length(fields) < 2 && continue
        
        name = String(strip(fields[1]))
        n_comp_val = tryparse(Int, strip(fields[2]))
        n_comp = isnothing(n_comp_val) ? 2 : n_comp_val
        outdir = vpmout * name * "_16"
        if !isdir(outdir)
            @warn "Output directory for $name not found: $outdir, skipping"
            continue
        end
        println("=== Running analyse_p3folds_16_new for $name (n_comp = $n_comp) ===")
        try
            Data.analyse_p3folds_16_new(outdir, type; n_comp=n_comp)
        catch e
            @warn "Failed for $name: $e"
        end
    end
end










"""
Phase-drift vs amplitude-modulation test on already-processed data.

    Reads pulsar.debase.txt and params.json from `outdir`, computes the
    coherent phase-slope statistic at f3 = 1/P3, compares against an
    amplitude-modulation null distribution, and saves a 3-panel PDF/PNG.

    Typical call after process_psrdata:
      process_psrdata("/home/psr/data/new/J1110-5637/.../", vpmout*"J1110-5637")
      phase_modulation(vpmout*"J1110-5637")
    """
    function phase_modulation(outdir; nreal=6000, show_=true)
        txt_file = ensure_debase_file(outdir)
p    = Tools.read_params(joinpath(outdir, "params.json"))
data = Data.load_ascii(txt_file)
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        p3_error = haskey(p, "p3_error") ? Float64(p["p3_error"]) : 0.0
        result = PhaseDrift.drift_test(
            data, Float64(p["p3"]), Int(p["bin_st"]), Int(p["bin_end"]);
            p3_error=p3_error, nreal=nreal)
        println("Feature SNR:  $(round(result.snr, digits=1))")
        println("Slope:        $(round(result.slope, digits=4)) rad/bin  " *
                "($(round(rad2deg(result.slope), digits=2)) °/bin)")
        println("Significance: $(round(result.significance, digits=1)) σ")
        Plot.phase_drift(result, outdir, Int(p["nbin"]);
                         name_mod="pulsar", show_=show_)
        return result
    end


    """
    Phase-stability variant of `phase_modulation` — same data, same
    `PhaseDrift.drift_test`, same top two panels, but the bottom panel shows
    the local phase gradient dψ/dφ(φ) instead of the null-slope histogram,
    and a reduced χ² quantifies it.

    The coherent slope of `phase_modulation` collapses the whole profile into
    one number, so it cannot tell a systematic drift from a phase jump: pure
    amplitude modulation with a node produces a 180° step in ψ, which averages
    to a slope near zero and reads as "no drift". Here that case shows up as
    an isolated spike in dψ/dφ and a huge χ²_red.

      χ²_red ~ 1  – phase changes systematically (constant gradient fits)
      χ²_red ≫ 1  – phase jumps with longitude

    `snr_min` (default 3) sets which bins are trusted in that χ²; below it the
    Gaussian phase-error approximation σ_ψ ≈ σ_off/|L| breaks down. Writes
    `pulsar_phase_stability.pdf/.png`, so `phase_modulation` output is kept.

    Typical call after process_psrdata:
      process_psrdata("/home/psr/data/new/J1110-5637/.../", vpmout*"J1110-5637")
      phase_modulation2(vpmout*"J1110-5637")
    """
    function phase_modulation2(outdir; nreal=6000, snr_min=3.0, show_=true)
        txt_file = ensure_debase_file(outdir)
p    = Tools.read_params(joinpath(outdir, "params.json"))
data = Data.load_ascii(txt_file)
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        p3_error = haskey(p, "p3_error") ? Float64(p["p3_error"]) : 0.0
        result = PhaseDrift.drift_test(
            data, Float64(p["p3"]), Int(p["bin_st"]), Int(p["bin_end"]);
            p3_error=p3_error, nreal=nreal, snr_min=snr_min)
        println("Feature SNR:  $(round(result.snr, digits=1))")
        println("Slope:        $(round(result.slope, digits=4)) rad/bin  " *
                "($(round(rad2deg(result.slope), digits=2)) °/bin)")
        println("Significance: $(round(result.significance, digits=1)) σ")
        if isnan(result.chi2_red)
            println("Stability:    too few high-S/N bins for χ² " *
                    "(only $(result.chi2_n) usable increments)")
        else
            println("Stability:    χ²_red = $(round(result.chi2_red, digits=2)) " *
                    "(dof $(result.chi2_dof)) — " *
                    (result.chi2_red < 2 ? "systematic drift" : "phase jumps with longitude"))
        end
        Plot.phase_stability(result, outdir, Int(p["nbin"]);
                             name_mod="pulsar", show_=show_)
        return result
    end


    """
    Windowed phase-stability test — `phase_modulation2` for pulsars whose
    global LRFS bin is empty.

    `phase_modulation2` asks the right question (is the phase gradient
    systematic, or is it a jump?) but reads it off the single global FFT bin,
    which P3 wobble empties: the f3 feature smears over Δk ≈ k·ΔP3/P3 bins
    with k = N/P3, so at short P3 in a long observation nothing is left. For
    J2053-7200 (P3 = 3.06, k ≈ 340, wobble ±1.3% ⇒ ~9 bins) it reports 0.5σ
    and a χ² from 8 usable increments, while `phase_modulation3` sees the same
    modulation at 80σ in short windows.

    This variant measures the same increments from the *windowed* LRFS:
    dψ/dφ(φ) = arg Σ_b conj(L_b[φ])·L_b[φ+1], summing the pairwise products
    over windows instead of over longitude (`phase_modulation3` does the
    latter and gets slope(t)). The products are invariant to each window's
    absolute phase, so the sum survives P3 wobble. Goodness of fit of a
    constant gradient is Monte-Carlo calibrated against flat-phase surrogates:

      χ²_red ~ 1  – constant gradient fits → genuine drift
      χ²_red ≫ 1  – phase jumps with longitude → not a drift

    Interpret it only when the modulation is actually detected — run
    `phase_modulation3` first and check its significance. The window sum is
    coherent, so for a drifter that reverses (J1750-3503) restrict the range
    to one episode with `pulse_st`/`pulse_end`, otherwise the episodes cancel.
    See `PhaseDrift.drift_test_profile` for the synthetic calibration,
    including the one regime that stays genuinely degenerate.

    Writes `pulsar_phase_stability_windowed.pdf/.png`, so the
    `phase_modulation2` output is kept.

    Typical call after phase_modulation3 has shown a significant drift:
      phase_modulation3(vpmout*"J2053-7200")
      phase_modulation2a(vpmout*"J2053-7200")
    """
    function phase_modulation2a(outdir; window=32, stride=1, nreal=500,
                                pulse_st=nothing, pulse_end=nothing, show_=true)
        txt_file = ensure_debase_file(outdir)
p    = Tools.read_params(joinpath(outdir, "params.json"))
data = Data.load_ascii(txt_file)
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        result = PhaseDrift.drift_test_profile(
            data, Float64(p["p3"]), Int(p["bin_st"]), Int(p["bin_end"]);
            window=window, stride=stride, nreal=nreal,
            pulse_st=pulse_st, pulse_end=pulse_end)
        ptxt = result.p_value == 0 ? "p < $(round(1/nreal, sigdigits=1))" :
                                     "p = $(round(result.p_value, sigdigits=2))"
        println("Median window SNR: $(round(result.snr_med, digits=2))")
        println("Windows summed:    $(result.nwin) " *
                "(pulses $(result.pulse_range[1])-$(result.pulse_range[2]))")
        println("Gradient:          $(round(rad2deg(result.slope), digits=2)) °/bin " *
                "($(result.slope > 0 ? "positive" : "negative") drift sense)")
        println("Stability:         χ²_red = $(round(result.chi2_red, digits=2)) " *
                "($ptxt) — " *
                (result.chi2_red < 2 ? "systematic drift" : "phase jumps with longitude"))
        Plot.phase_stability_windowed(result, outdir, Int(p["nbin"]);
                                      name_mod="pulsar", show_=show_)
        return result
    end


    """
    Sliding-window, reversal-tolerant drift test — the detector that
    `phase_modulation`/`phase_modulation2` cannot be for drifters that switch
    drift direction (e.g. J1750-3503): their single coherent slope averages
    episodes of opposite sign to ~zero. Here the coherent slope statistic is
    evaluated in a short window slid pulse-by-pulse and the per-window drift
    quadratures |Im g_b| are combined incoherently, so episodes of + and −
    drift add instead of cancelling; the slope(t) panel shows the reversals
    directly. Significance comes from flat-phase surrogates whose noise is
    bootstrapped from the pulsar's own off-pulse region, shared across
    overlapping windows (see `PhaseDrift.drift_test_sliding` for the full
    construction and the caveats).

    `window` should be about half the shortest expected drift episode
    (J1750-3503: negative episodes 28±4 P → default 16). Scanning window
    ∈ {8,16,32,64,128} is a useful diagnostic, but quote the significance at
    the pre-chosen default or apply a trials correction. `stride=window`
    turns it into the disjoint-block variant.

    Typical call after process_psrdata:
      process_psrdata("/home/psr/data/new/J1750-3503/.../", vpmout*"J1750-3503")
      phase_modulation3(vpmout*"J1750-3503")
    """
    function phase_modulation3(outdir; window=32, stride=1, nreal=1000, sig_min=3.0, show_=true)
        txt_file = ensure_debase_file(outdir)
p    = Tools.read_params(joinpath(outdir, "params.json"))
data = Data.load_ascii(txt_file)
        Data.zap!(data; ranges=haskey(p, "zaps") ? p["zaps"] : nothing)
        result = PhaseDrift.drift_test_sliding(
            data, Float64(p["p3"]), Int(p["bin_st"]), Int(p["bin_end"]);
            window=window, stride=stride, nreal=nreal, sig_min=sig_min)
        ptxt = result.p_value == 0 ? "p < $(round(1/nreal, sigdigits=1))" :
                                     "p = $(round(result.p_value, sigdigits=2))"
        npos = count(result.detected .& (result.slope .> 0))
        nneg = count(result.detected .& (result.slope .< 0))
        println("Median window SNR: $(round(result.snr_med, digits=2))")
        println("Drift detection:   $(round(result.significance, digits=1)) σ ($ptxt)")
        println("Windows ≥ $(sig_min)σ:    $(npos + nneg) of $(length(result.slope)) " *
                "($npos positive, $nneg negative drift)")
        if npos > 0 && nneg > 0
            println("                   both drift senses present — direction reverses")
        end
        Plot.phase_drift_sliding(result, outdir, Int(p["nbin"]);
                                 name_mod="pulsar", show_=show_)
        return result
    end




 """
    Run `phase_modulation3` on a list of pulsars (passed as a Vector of names or a file path).
    Automatically resolves output directory structure: `vpmout * name *`.
    """
    function phase_modulation3_list(vpmout, psr_input;
                                    window=32, stride=1, nreal=1000, sig_min=3.0, show_=false)
        names = String[]
        if psr_input isa AbstractString
            path = normpath(psr_input)
            if !isfile(path) && isfile(joinpath(@__DIR__, psr_input))
                path = normpath(joinpath(@__DIR__, psr_input))
            end
            isfile(path) || error("Pulsar list file not found: $psr_input")
            for line in eachline(path)
                s = strip(line)
                (isempty(s) || startswith(s, "#")) && continue
                push!(names, String(first(split(s))))
            end
        elseif psr_input isa AbstractVector
            for item in psr_input
                push!(names, String(item))
            end
        else
            error("Invalid psr_input: expected String file path or Vector of pulsar names")
        end

        results = Dict{String, Any}()

        for (i, name) in enumerate(names)
            # Try joinpath(vpmout, name), then vpmout * name * , then fallback to name without _16
            outdir = joinpath(vpmout, name)
            if !isdir(outdir)
                outdir = vpmout * name
            end
            if !isdir(outdir)
                outdir = joinpath(vpmout, name)
            end
            if !isdir(outdir)
                outdir = vpmout * name
            end

            if !isdir(outdir)
                @warn "[$i/$(length(names))] Output dir not found for $name (checked: $(joinpath(vpmout, name))), skipping."
                continue
            end

            println("\n[$i/$(length(names))] Running phase_modulation3 for PSR $name ($outdir)...")
            try
                res = phase_modulation3(outdir; window=window, stride=stride,
                                       nreal=nreal, sig_min=sig_min, show_=show_)
                results[name] = res
            catch e
                @warn "Failed for $name: $e"
            end
        end

        println("\nBatch phase_modulation3 complete: $(length(results)) / $(length(names)) processed.")
        return results
    end






    """
        _normalize_zap_ranges(val) -> Union{String, Nothing}

    Converts a zap specification from `params.json` into a space-separated
    range string suitable for `Data.zap!`, or returns `nothing` if empty.
    """
    function _normalize_zap_ranges(val)
        (isnothing(val) || ismissing(val)) && return nothing
        s = val isa AbstractVector ? join(string.(val), " ") : string(val)
        s = strip(replace(s, "," => " "))
        (isempty(s) || lowercase(s) == "none") && return nothing
        return s
    end

    """
        _apply_zaps!(data, p::AbstractDict; keys=("zaps", "zaps2_rfi"))

    Applies pulse zaps from the specified keys in `params.json`.
    """
    function _apply_zaps!(data, p::AbstractDict; keys=("zaps", "zaps2_rfi"))
        for key in keys
            if haskey(p, key)
                ranges = _normalize_zap_ranges(p[key])
                if !isnothing(ranges)
                    Data.zap!(data; ranges=ranges)
                end
            end
        end
        return data
    end

 function lrfs(outdir; start=1, number=nothing, darkness=0.3, show_=true, nfft=nothing, manual_nfft=nothing)
        txt_file = ensure_debase_file(outdir)
        p = Tools.read_params(joinpath(outdir, "params.json"))
        data = Data.load_ascii(txt_file)
        _apply_zaps!(data, p)
        bin_st = Int(p["bin_st"])
        bin_end = Int(p["bin_end"])
        psr_name = basename(rstrip(outdir, ['/', '\\']))
        # Check if nfft is specified in params.json (e.g. manual override)
        chosen_nfft = if !isnothing(manual_nfft)
            manual_nfft
        elseif !isnothing(nfft)
            nfft
        elseif haskey(p, "nfft") && !isnothing(p["nfft"])
            Int(p["nfft"])
        else
            nothing
        end
        return Plot.lrfs_obsolete(data, outdir; start=start, number=number,
                                  bin_st=bin_st, bin_end=bin_end,
                                  darkness=darkness, name_mod=psr_name, show_=show_,
                                  manual_nfft=chosen_nfft)
    end

    """
        lrfs_basu(outdir; nfft=256, shift=50, nsigma=3.0, peaks=nothing, show_=true)

    Wrapper reproducing Fig. 4 from Basu & Mitra (2018), MNRAS 475, 5098–5107.
    """
    function lrfs_basu(outdir; nfft=Plot.BASU_NFFT_DEFAULT, shift=Plot.BASU_SHIFT_DEFAULT,
                       nsigma=Plot.BASU_NSIGMA_DEFAULT, peaks=nothing, show_=true)
        txt_file = ensure_debase_file(outdir)
        p = Tools.read_params(joinpath(outdir, "params.json"))
        data = Data.load_ascii(txt_file)
        _apply_zaps!(data, p)
        bin_st = Int(p["bin_st"])
        bin_end = Int(p["bin_end"])
        psr_name = basename(rstrip(outdir, ['/', '\\']))
        peak_list = if isnothing(peaks)
            if haskey(p, "p3") && !isnothing(p["p3"]) && Float64(p["p3"]) > 1.0
                fp = 1.0 / Float64(p["p3"])
                [(name="Peak 1", fp=fp, fwhm=0.025, color="red")]
            else
                Plot.BASU_PEAKS_DEFAULT
            end
        else
            peaks
        end
        return Plot.lrfs_basu_fig4(data, outdir; nfft=nfft, shift=shift, nsigma=nsigma,
                                   peaks=peak_list, bin_st=bin_st, bin_end=bin_end,
                                   name_mod=psr_name, show_=show_)
    end

    """
        fft_length_diagnostic(outdir; N_list=[32, 64, 128, 256, 512, nothing], show_=true)

    Diagnostic tool comparing LRFS spectra for different window lengths N (32, 64, 128, 256, 512, full)
    with Hann windows and 50% overlap. Plots overlaid spectra and FWHM(N) vs 1.44/N.
    """
    function fft_length_diagnostic(outdir; N_list=[32, 64, 128, 256, 512, nothing], show_=true)
        txt_file = ensure_debase_file(outdir)
        p = Tools.read_params(joinpath(outdir, "params.json"))
        data = Data.load_ascii(txt_file)
        _apply_zaps!(data, p)
        bin_st = Int(p["bin_st"])
        bin_end = Int(p["bin_end"])
        psr_name = basename(rstrip(outdir, ['/', '\\']))
        return Plot.fft_length_diagnostic(data, outdir; N_list=N_list,
                                          bin_st=bin_st, bin_end=bin_end,
                                          name_mod=psr_name, show_=show_)
    end

    """
        _parse_param_float(p::AbstractDict, key::AbstractString) -> Union{Float64, Nothing}

    Safely extracts a floating-point parameter from a parsed `params.json` dictionary,
    returning `nothing` if the key is missing, `nothing`, `missing`, or empty.
    """
    function _parse_param_float(p::AbstractDict, key::AbstractString)
        haskey(p, key) || return nothing
        val = p[key]
        (isnothing(val) || ismissing(val)) && return nothing
        if val isa Real
            return Float64(val)
        elseif val isa AbstractString
            s = strip(val)
            isempty(s) && return nothing
            return tryparse(Float64, replace(s, "," => "."))
        end
        return nothing
    end

    """
        _parse_param_int(p::AbstractDict, key::AbstractString) -> Union{Int, Nothing}

    Safely extracts an integer parameter from a parsed `params.json` dictionary,
    returning `nothing` if the key is missing, `nothing`, `missing`, or empty.
    """
    function _parse_param_int(p::AbstractDict, key::AbstractString)
        v = _parse_param_float(p, key)
        return isnothing(v) ? nothing : round(Int, v)
    end

    """
        _pulse_windows_from_params(p::AbstractDict, nbins::Int)

    Collects valid main-pulse (`bin_st`, `bin_end`) and interpulse (`IP_start`, `IP_end`)
    bin ranges from `params.json` parameters.
    """
    function _pulse_windows_from_params(p::AbstractDict, nbins::Int)
        specs = (
            ("MP", "bin_st", "bin_end"),
            ("IP", "IP_start", "IP_end"),
        )
        windows = NamedTuple{(:label, :bin_st, :bin_end), Tuple{String, Int, Int}}[]
        for (label, st_key, en_key) in specs
            st = _parse_param_int(p, st_key)
            en = _parse_param_int(p, en_key)
            if isnothing(st) && isnothing(en)
                continue
            elseif isnothing(st) || isnothing(en)
                @warn "Incomplete $label window in params.json ($st_key=$st, $en_key=$en); skipping $label."
                continue
            elseif st < 1 || en > nbins || st > en
                @warn "Invalid $label window in params.json ($st_key=$st, $en_key=$en for nbins=$nbins); skipping $label."
                continue
            end
            push!(windows, (label=label, bin_st=st, bin_end=en))
        end
        return windows
    end

    function _lrfs_params_impl(outdir; start=1, number=nothing, darkness=0.3, show_=true,
                               pdf_pages=nothing, local_fit::Bool=false, mask_zapped::Bool=false,
                               fn_label::AbstractString="lrfs_params")
        txt_file = ensure_debase_file(outdir)
        params_file = joinpath(outdir, "params.json")
        p = Tools.read_params(params_file)
        data = Data.load_ascii(txt_file)
        _apply_zaps!(data, p; keys=("zaps2_rfi",))
        nbins = size(data, 2)
        psr_name = basename(rstrip(outdir, ['/', '\\']))

        windows = _pulse_windows_from_params(p, nbins)
        isempty(windows) && error("No valid main pulse (bin_st, bin_end) or interpulse (IP_start, IP_end) window found in $params_file.")

        # Read Nfft strictly from params.json ("fft" or "nfft")
        nfft_val = _parse_param_int(p, "fft")
        if isnothing(nfft_val) || nfft_val <= 0
            nfft_val = _parse_param_int(p, "nfft")
        end
        if isnothing(nfft_val) || nfft_val <= 0
            @warn "No valid 'fft' or 'nfft' found in $params_file, defaulting to 256."
            nfft_val = 256
        end

        p3_raw = _parse_param_float(p, "p3")
        p3_val = (!isnothing(p3_raw) && p3_raw > 1.0) ? p3_raw : nothing

        results = Dict{String, Any}()
        for w in windows
            println(">>> Running $fn_label ($(w.label): bins $(w.bin_st):$(w.bin_end)) for $psr_name with Nfft=$nfft_val, p3=$(something(p3_val, "auto")) from params.json <<<")
            results[w.label] = Plot.lrfs_obsolete(
                data, outdir;
                start=start, number=number,
                bin_st=w.bin_st, bin_end=w.bin_end,
                darkness=darkness,
                name_mod="pulsar_lrfs_$(w.label)",
                out_file="pulsar_lrfs_$(w.label).pdf",
                pdf_pages=pdf_pages,
                page_title="$(psr_name) — $(w.label) (Nfft=$(nfft_val))",
                manual_nfft=nfft_val, p3=p3_val, show_=show_,
                local_fit=local_fit, mask_zapped=mask_zapped,
            )
        end
        return results
    end

    """
        lrfs_params(outdir; start=1, number=nothing, darkness=0.3, show_=true, pdf_pages=nothing)

    Alternative LRFS function that strictly takes the FFT length (`fft` or `nfft`)
    and `p3` (when `> 1.0`, otherwise falling back to automatic peak detection)
    from `params.json` (defaulting `nfft` to 256 if unspecified), and generates
    LRFS plots for both the main pulse (`bin_st`, `bin_end`) and interpulse
    (`IP_start`, `IP_end`) when present in `params.json`, applying zaps only
    from `zaps2_rfi`. Saves only `pulsar_lrfs_MP.pdf` /
    `pulsar_lrfs_IP.pdf` in `outdir` (and optionally appends labeled pages to
    `pdf_pages`).
    """
    function lrfs_params(outdir; start=1, number=nothing, darkness=0.3, show_=true, pdf_pages=nothing)
        return _lrfs_params_impl(outdir; start=start, number=number, darkness=darkness,
                                 show_=show_, pdf_pages=pdf_pages,
                                 local_fit=false, mask_zapped=false, fn_label="lrfs_params")
    end

    """
        lrfs_params2(outdir; start=1, number=nothing, darkness=0.3, show_=true, pdf_pages=nothing)

    Improved variant of `lrfs_params` using a local, bounded Gaussian fit around
    `1 / p3` (with narrow initial width and local baseline/amplitude estimates)
    and zapped-row-masked mean subtraction so unrelated spectral power or zapped
    pulses do not pull the Gaussian fit off the target `P3` peak.
    """
    function lrfs_params2(outdir; start=1, number=nothing, darkness=0.3, show_=true, pdf_pages=nothing)
        return _lrfs_params_impl(outdir; start=start, number=number, darkness=darkness,
                                 show_=show_, pdf_pages=pdf_pages,
                                 local_fit=true, mask_zapped=true, fn_label="lrfs_params2")
    end

    function _lrfs_params_all_impl(vpmout, runner_fn; out_pdf=joinpath(vpmout, "lrfs_all.pdf"),
                                   start=1, number=nothing, darkness=0.3, show_=false,
                                   fn_label::AbstractString="lrfs_params")
        isdir(vpmout) || error("Directory does not exist: $vpmout")
        psr_dirs = sort(filter(d -> isdir(d) && isfile(joinpath(d, "params.json")), readdir(vpmout; join=true)))
        if isempty(psr_dirs)
            @warn "No pulsar directories with params.json found in $vpmout."
            return Dict{String, Any}()
        end

        results = Dict{String, Any}()
        failed = String[]
        n_plots = 0
        pdf_pages = Plot.open_pdf_pages(out_pdf)
        try
            for (i, psr_dir) in enumerate(psr_dirs)
                psr_name = basename(rstrip(psr_dir, ['/', '\\']))
                println("\n[$i/$(length(psr_dirs))] Running $fn_label for $psr_name ...")
                try
                    res = runner_fn(psr_dir; start=start, number=number,
                                    darkness=darkness, show_=show_, pdf_pages=pdf_pages)
                    results[psr_name] = res
                    n_plots += length(res)
                catch e
                    Plot.close_figures()
                    push!(failed, psr_name)
                    @warn "Failed $fn_label for $psr_name: $e"
                end
            end
        finally
            Plot.close_pdf_pages(pdf_pages)
        end

        if n_plots == 0 && isfile(out_pdf)
            rm(out_pdf; force=true)
        end

        println("\nBatch $(fn_label)_all complete: $(length(results))/$(length(psr_dirs)) pulsars succeeded, $n_plots LRFS plots written to $out_pdf")
        if !isempty(failed)
            println("Failed pulsars ($(length(failed))): ", join(failed, ", "))
        end
        return results
    end

    """
        lrfs_params_all(vpmout; out_pdf=joinpath(vpmout, "lrfs_all.pdf"), start=1, number=nothing, darkness=0.3, show_=false)

    Runs `lrfs_params` on every pulsar subdirectory in `vpmout` containing
    `params.json`, saving `pulsar_lrfs_MP.pdf` / `pulsar_lrfs_IP.pdf` in each
    pulsar directory and compiling all calculated LRFS plots (labeled with
    pulsar name and component) into a single multi-page `lrfs_all.pdf`.
    """
    function lrfs_params_all(vpmout; out_pdf=joinpath(vpmout, "lrfs_all.pdf"), start=1, number=nothing, darkness=0.3, show_=false)
        return _lrfs_params_all_impl(vpmout, lrfs_params; out_pdf=out_pdf, start=start,
                                     number=number, darkness=darkness, show_=show_, fn_label="lrfs_params")
    end

    """
        lrfs_params2_all(vpmout; out_pdf=joinpath(vpmout, "lrfs_all.pdf"), start=1, number=nothing, darkness=0.3, show_=false)

    Runs `lrfs_params2` on every pulsar subdirectory in `vpmout` containing
    `params.json`, saving `pulsar_lrfs_MP.pdf` / `pulsar_lrfs_IP.pdf` in each
    pulsar directory and compiling all calculated LRFS plots into `lrfs_all.pdf`.
    """
    function lrfs_params2_all(vpmout; out_pdf=joinpath(vpmout, "lrfs_all.pdf"), start=1, number=nothing, darkness=0.3, show_=false)
        return _lrfs_params_all_impl(vpmout, lrfs_params2; out_pdf=out_pdf, start=start,
                                     number=number, darkness=darkness, show_=show_, fn_label="lrfs_params2")
    end

    """
        lrfs_optimal(outdir; N_list=[32, 64, 128, 256, 512, nothing], show_=true)

    Performs the FWHM(N) plateau diagnostic to pick the optimal N, then creates
    the LRFS map and phase plot using that selected N.
    """
    function lrfs_optimal(outdir; N_list=[32, 64, 128, 256, 512, nothing], show_=true)
        txt_file = ensure_debase_file(outdir)
        p = Tools.read_params(joinpath(outdir, "params.json"))
        data = Data.load_ascii(txt_file)
        _apply_zaps!(data, p)
        bin_st = Int(p["bin_st"])
        bin_end = Int(p["bin_end"])
        psr_name = basename(rstrip(outdir, ['/', '\\']))
        return Plot.lrfs_optimal(data, outdir; N_list=N_list,
                                 bin_st=bin_st, bin_end=bin_end,
                                 name_mod=psr_name, show_=show_)
    end

    """
        update_onpulse_single(outdir; csv_path="input/onpulsefixing.csv", dry_run=false, only_fft=true)

    Updates `params.json` for a single pulsar directory based on `onpulsefixing.csv`:
    - By default (`only_fft=true`), updates ONLY `fft` and `nfft` without modifying `bin_st` or `bin_end`.
    - Saves a backup as `params_pre_reonpuls.json`.
    - Writes updated values to `params.json`.
    """
    function update_onpulse_single(outdir; csv_path="input/onpulsefixing.csv", dry_run=false, only_fft=true)
        pfile = joinpath(outdir, "params.json")
        if !isfile(pfile)
            @warn "params.json not found in $outdir"
            return false
        end

        psr_name = basename(rstrip(outdir, ['/', '\\']))
        # Strip suffix like _16 or _32 to match JName in CSV
        base_name = replace(psr_name, r"_\d+$" => "")

        onpulse_data = OnpulseFixer.parse_onpulse_csv(csv_path)
        if !haskey(onpulse_data, base_name)
            @warn "Pulsar $base_name not found in $csv_path"
            return false
        end

        info = onpulse_data[base_name]
        OnpulseFixer.update_single_params!(pfile, info; dry_run=dry_run, only_fft=only_fft)
        println("[OK] Zaktualizowano $pfile dla $base_name:")
        if only_fft
            if haskey(info, "fft")
                println("     FFT: fft = $(info["fft"])")
            end
        else
            println("     MP: bin_st = $(get(info, "bin_st", "N/A")), bin_end = $(get(info, "bin_end", "N/A"))")
            if haskey(info, "IP_start")
                println("     IP: IP_start = $(info["IP_start"]), IP_end = $(info["IP_end"])")
            end
            if haskey(info, "fft")
                println("     FFT: fft = $(info["fft"])")
            end
        end
        return true
    end

    """
        update_onpulse_all(vpmout; csv_path="input/onpulsefixing.csv", dry_run=false, only_fft=true)

    Updates `params.json` for all pulsars found in `vpmout` (e.g. `/home/psr/output/`)
    matching records in `onpulsefixing.csv`.
    Defaults to updating ONLY `fft` and `nfft`.
    """
    function update_onpulse_all(vpmout; csv_path="input/onpulsefixing.csv", dry_run=false, only_fft=true)
        dirs = [vpmout]
        return OnpulseFixer.update_params_files(dirs; csv_path=csv_path, dry_run=dry_run, only_fft=only_fft)
    end



















    function main()
        # output directory for VPM
        vpmout = "/home/psr/output/"

        # PSR J0034-0721
        #process_psrdata_16("/home/psr/data/new/J0034-0721/2019-10-18-22:29:51/", vpmout*"J0034-0721_16")
        #Data.analyse_p3folds_16(vpmout*"J0034-0721_16", "norefine")
        #process_psrdata(vpmout*"J0034-0721", vpmout*"J0034-0721") # P. nice
        #Data.analyse_p3folds_16_new(vpmout*"J0034-0721_16", "norefine"; n_comp=2)
        #Data.analyse_p3folds_16_new(vpmout*"J0034-0721_16", "refine"; n_comp=2)
        #Data.position_angle(vpmout*"J0034-0721_16")
        #Data.geometry_analysis(vpmout*"J0034-0721_16")
        #test(vpmout)
        #test2(vpmout)
        #Data.process_all_data(vpmout)
        #Data.combine_pngs_to_pdf(vpmout)
        #Data.combine_pngs(vpmout)
        #Data.remove_folders(vpmout)
        #Data.remove_notinteresting("input/pulsars_interesting.txt", vpmout)

        #Tools.clean_all(vpmout)
        #nalyse_all("/home/psr/data/new/", vpmout)

        #Data.analyse_p3folds_16_new(vpmout*"J1539-6322_16", "norefine", n_comp=2)

        #Data.analyse_separations_todo(vpmout; csv_file=joinpath(@__DIR__, "..", "input", "separations_todo.csv"), type="norefine")













        # P-Pdot diagram based on the ATNF catalogue (input/psrcat.db)
        #Plot.ppdot("output")
        # the same diagram with the component offsets (input/offsets.csv)
        #Plot.ppdot_offsets("output")
        
        #Plot.ppdot_w50("output"; mode=:w50, name_mod="w50_ms")

        # Parameter relations distinguishing Drifting vs P3-only pulsars
        #Relations.plot_all_relations("output")

        
        
        
        #phase_modulation3(vpmout*"J1750-3503"; show_=true)
        #phase_modes(vpmout*"J1750-3503")



        #phase_modulation3(vpmout*"J1555-3134"; show_=true)
        #phase_modes(vpmout*"J1555-3134")
        
        
        #phase_modulation3_list(vpmout, "input/pulsars.txt")
        #Travel.travel_test(vpmout*"J1750-3503")
        


        #list_file = "input/drift_pulsars_P3.txt"
        #csv_output = "drift_classifications_olddrift.csv"

        #DriftBatch.batch_analyze_drift(vpmout, list_file, csv_output)

        # 3. Generate the chart!
        #DriftBatch.plot_drift_results("drift_classifications_olddrift.csv", "drift_chart_olddrift.pdf")








        # LRFS Fig 4 according to Basu & Mitra (2018) for J1555-3134
        #lrfs_basu(vpmout*"J1555-3134"; show_=false)
        #lrfs(vpmout*"J1555-3134"; show_=false)

        # FFT length diagnostic (spectra overlay and FWHM vs 1.44/N) for J1555-3134
        #fft_length_diagnostic(vpmout*"J1555-3134"; N_list=[32, 64, 128, 256, 512, nothing], show_=false)

        # LRFS with optimal N automatically selected from FWHM(N) plateau
        #lrfs_optimal(vpmout*"J1555-3134"; N_list=[32, 64, 128, 256, 512, nothing], show_=false)







        #lrfs(vpmout*"J0034-0721"; show_=true)

        # FFT length diagnostic (spectra overlay and FWHM vs 1.44/N) for J1555-3134
        #fft_length_diagnostic(vpmout*"J0034-0721"; N_list=[32, 64, 128, 256, 512, nothing], show_=true)

        # LRFS with optimal N automatically selected from FWHM(N) plateau
        #lrfs_optimal(vpmout*"J0034-0721"; N_list=[32, 64, 128, 256, 512, nothing], show_=true)




        # LRFS Phase-Track batch — mirrors DriftBatch above
        #LrfsBatch.batch_analyze_lrfs(vpmout, list_file, "lrfs_classifications_olddriftfix.csv")
        #LrfsBatch.plot_lrfs_results("lrfs_classifications_olddrift.csv", "lrfs_chart_olddriftfix.pdf")

        # ----------------------------------------------------------------------
        # Aktualizacja on-pulse regions (MP / IP) oraz FFT na podstawie onpulsefixing.csv:
        # 1. Test aktualizacji pojedynczego pulsara:
         #update_onpulse_single(vpmout*"J0034-0721")
        #
        # 2. Aktualizacja dla calosci danych w katalogu wyjsciowym:
         #update_onpulse_all(vpmout)
        #
        # 3. Uruchomienie LRFS z dlugoscia FFT pobrana z zaktualizowanego params.json:
         #lrfs_params(vpmout*"J1932+1059"; show_=true)
        
        
         #lrfs_params2(vpmout*"J0108-1431"; show_=true)
         lrfs_params2(vpmout*"J0629+2415"; show_=true)
        # 4. Uruchomienie LRFS dla wszystkich pulsarow i zapis zbiorczego lrfs_all.pdf:
         
        
        #lrfs_params_all(vpmout)
         #lrfs_params2_all(vpmout)
        # ----------------------------------------------------------------------
    end

    

end # module

SpaTs.main()

println("Bye")