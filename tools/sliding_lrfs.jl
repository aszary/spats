# LRFS z poprawionym panelem fazy + sliding LRFS (okno 256 impulsów, krok 1) dla wybranych pulsarów.
#   ENV["SPATS_NO_MAIN"]="1"; include("spats.jl"); include("tools/sliding_lrfs.jl"); sliding_lrfs_run()
# Dane: surowe impulsy (kanały jak w pazur2), wycięte TYLKO RFI (zaps2_rfi), nulle zostają (jak w publikacjach).
# Dla każdego pulsara w /home/psr/data/OUTPUT/sliding_lrfs/<psr>/:
# trzy wersje:
#   V1 nasza (te same rodzaje wykresów, nasze założenia): _v1_nasza_lrfs.pdf (LRFS, poprawiony panel fazy),
#                   _v1_nasza_psrsalsa_lrfs.pdf (plik pspec), _v1_nasza_sliding.pdf (sliding LRFS krok 1: moc/szum,
#                   jasność impulsów, faza przy P3), _v1_nasza_tracks.pdf (amplituda i faza przy fp, krok 1, jedna
#                   częstotliwość na okno), _v1_nasza_phase.pdf (histogram faz, bloki 64 bez selekcji S/N)
#   V2 Basu&Mitra:  _v2_basu_mitra_sliding.pdf (rys. 2 lewy: okno 256, krok 50, średni szczyt = 1),
#                   _v2_basu_mitra_tracks.pdf (rys. 2 prawy: amplituda i faza przy fp dla okien, 0 w szczycie profilu)
#   V3 TPA XX:      _v3_tpa_lrfs.pdf (rys. 2: FFT 200, DC = 0, max = 1, skala log), _v3_tpa_2dfs.pdf (rys. 3),
#                   _v3_tpa_phase.pdf (rys. 4: fazy w blokach 64, wyrównane, histogram + średnia, reszta dudnień)
# Na koniec wszystko w jednym pliku: sliding_lrfs/wszystkie.pdf (pdfunite).
isdefined(Main, :F7_DIR) || include(joinpath(@__DIR__, "final_v7.jl"))
# wczytane tutaj (na poziomie pliku), nie wewnatrz funkcji: inaczej "method too new" (world age)
isdefined(Main, :_debased_spcf) || Base.include(Main, joinpath(@__DIR__, "..", "modules", "zap_verify.jl"))
SL_DIR = F6_ROOT * "sliding_lrfs/"
# cztery pulsary z Basu & Mitra (2018) do porównania + znane dryfujące / z nullami / zmianami P3
SL_PSRS = ["J0820-1350", "J1034-3224", "J1555-3134", "J1720-2933",
           "J0034-0721", "J1750-3503", "J1727-2739", "J2007+0910", "J1539-6322", "J2053-7200",
           "J1944+1755", "J0304+1932",
           "J1901-0906", "J1514-4834"]                       # TPA XX (Hsu+2026) i H25: wspolistniejace okresowosci
# znane cechy z publikacji (P3 w okresach) - fazy w blokach 64 impulsow jak w TPA XX; pozostale: szczyty z widma
SL_P3S = Dict("J1901-0906" => [3.05, 5.31, 7.33])          # F1, F2, F3 (TPA XX, Tabela 1, C1); F1 = F2 + F3

"Impulsy z wyciętym tylko RFI (wiersze zerowe) i parametry z pazur2."
function _sl_data(psr)
    p = SpaTs.Tools.read_params(joinpath(F6_ROOT, "pazur2", psr, "params.json"))
    D = Float64.(_f6_load(psr, p))
    for (a, b) in SpaTs.Data.zaps_to_ranges(SpaTs.Data.zaps_rfi_of(p))
        D[max(1, a + 1):min(size(D, 1), b + 1), :] .= 0.0
    end
    return D, p
end

function sliding_lrfs_run(psrs=SL_PSRS; window=nothing, step=1, basu_step=50, outdir=SL_DIR)
    mkpath(outdir)
    PL = SpaTs.Plot
    pdfs = String[]; summary = String[]
    for psr in psrs
        t0 = time()
        try
            D, p = Base.invokelatest(_sl_data, psr)
            od = joinpath(outdir, psr); mkpath(od)
            N = size(D, 1)
            w = PL.sl_window(p, window)   # okno = params["fft"]
            bst, bend = Int(p["bin_st"]), Int(p["bin_end"])
            push!(summary, "$psr  N=$N  P3 (params) = $(get(p, "p3", "brak"))")
            # ---------- V1: nasza wersja - LRFS z poprawionym panelem fazy + sliding LRFS (krok 1)
            Y, _ = PL._demeaned(D)
            F = rfft(Y, 1)
            arr = cat(real.(F), imag.(F); dims=3)
            Base.invokelatest(PL.lrfs, arr, od, p; name_mod="$(psr)_v1_nasza", pulses=D)
            push!(pdfs, joinpath(od, "$(psr)_v1_nasza_lrfs.pdf"))
            sf = joinpath(F6_ROOT, "pazur2", psr, "pulsar.debase.lrfs")
            if isfile(sf)
                d3 = SpaTs.Data.load_ascii_all(sf)
                Base.invokelatest(PL.lrfs, d3, od, p; name_mod="$(psr)_v1_nasza_psrsalsa", pulses=D)
                push!(pdfs, joinpath(od, "$(psr)_v1_nasza_psrsalsa_lrfs.pdf"))
            end
            N > w || (push!(summary, "    za mało impulsów na okno $w"); continue)
            r1 = Base.invokelatest(PL.sliding_lrfs, D, od, p; window=w, step=step, name_mod=psr, style=:nasza)
            push!(pdfs, joinpath(od, "$(psr)_v1_nasza_sliding.pdf"), joinpath(od, "$(psr)_v1_nasza_tracks.pdf"))
            push!(summary, "    V1 nasza: " * r1.info)
            # histogram faz jak w TPA XX, ale po naszemu: bloki 64 bez selekcji S/N, 0 w szczycie profilu
            p3s1 = get(SL_P3S, psr, [1 / t.fp for t in r1.tracks])
            b1 = Base.invokelatest(PL.lrfs_phase_blocks, D, bst, bend, p3s1; snr_min=-Inf)
            if b1.nblocks >= 3
                dl = 360 * (bend - bst + 1) / size(D, 2)
                lon1 = collect(range(-dl / 2, dl / 2, length=bend - bst + 1)); lon1 .-= lon1[b1.jref]
                Base.invokelatest(PL.lrfs_phase_blocks_plot, b1, lon1, joinpath(od, "$(psr)_v1_nasza_phase.pdf");
                                  title_="$psr: nasza wersja - bloki 64 impulsów, wszystkie ($(b1.nblocks)), bez selekcji S/N
" *
                                         "faza: nasza konwencja (rosnąca = dryf ku późniejszym długościom), 0 w szczycie profilu")
                push!(pdfs, joinpath(od, "$(psr)_v1_nasza_phase.pdf"))
            end
            # ---------- V2: jak Basu & Mitra (2018) - okno 256, krok jak u nich (50), rys. 2 lewy i prawy
            res = Base.invokelatest(PL.sliding_lrfs, D, od, p; window=w, step=basu_step, name_mod=psr, style=:basu)
            push!(pdfs, joinpath(od, "$(psr)_v2_basu_mitra_sliding.pdf"), joinpath(od, "$(psr)_v2_basu_mitra_tracks.pdf"))
            push!(summary, "    V2 Basu & Mitra: " * res.info)
            # ---------- V3: jak TPA XX (Hsu+2026) - LRFS (FFT 200, rys. 2) + fazy w blokach 64 (rys. 4)
            Base.invokelatest(PL.lrfs_tpa_plot, D, bst, bend, joinpath(od, "$(psr)_v3_tpa_lrfs.pdf");
                              nfft=200, title_="$psr: LRFS jak TPA XX rys. 2b (FFT 200, DC = 0, max = 1, skala log)")
            Base.invokelatest(PL.tdfs_tpa_plot, D, bst, bend, joinpath(od, "$(psr)_v3_tpa_2dfs.pdf");
                              nfft=200, title_="$psr: 2DFS jak TPA XX rys. 3 (FFT 200, |F|, DC = 0, max = 1, skala do 50%, odbite w poziomie)")
            push!(pdfs, joinpath(od, "$(psr)_v3_tpa_lrfs.pdf"), joinpath(od, "$(psr)_v3_tpa_2dfs.pdf"))
            p3s = get(SL_P3S, psr, [1 / t.fp for t in res.tracks])
            bl = Base.invokelatest(PL.lrfs_phase_blocks, D, bst, bend, p3s)
            if bl.nblocks >= 3
                lon = (collect(bst:bend) .- 1) .* (360 / size(D, 2))     # dlugosc bezwzgledna, jak w TPA XX
                tl = "$psr: jak TPA XX rys. 4 - bloki $(bl.block) impulsów, użyte $(bl.nblocks) (S/N ≥ 7 w ≥ 60/64)\n" *
                     "faza: konwencja TPA XX (rosnąca = dryf ku późniejszym długościom)" *
                     (length(p3s) == 3 ? (bl.beat_ok ? ", dół: reszta dudnień φ1−(φ2+φ3)" : ", biny k1 ≠ k2+k3 - bez reszty dudnień") : "")
                Base.invokelatest(PL.lrfs_phase_blocks_plot, bl, lon, joinpath(od, "$(psr)_v3_tpa_phase.pdf"); title_=tl, pub=true,
                                  xlab="pulse longitude (°)")
                push!(pdfs, joinpath(od, "$(psr)_v3_tpa_phase.pdf"))
                bs = isnothing(bl.beat) ? "" : @sprintf(", reszta dudnień: mediana |φ1−(φ2+φ3)| = %.0f° (losowo 90°)", median(abs.(filter(isfinite, bl.beat))))
                push!(summary, "    V3 TPA XX: bloki 64: $(bl.nblocks) użytych, cechy P3 = " *
                               join([@sprintf("%.2f", 1 / f.f) for f in bl.feats], ", ") * bs)
            else
                push!(summary, "    V3 TPA XX: za mało bloków 64 impulsów z S/N ≥ 7 w ≥ 60/64 ($(bl.nblocks))")
            end
            @printf("%-12s ok (%.0f s)\n", psr, time() - t0)
        catch e
            e isa InterruptException && rethrow()
            println("$psr BŁĄD: ", first(sprint(showerror, e), 300))
            push!(summary, "$psr  BŁĄD: " * first(sprint(showerror, e), 200))
        end
        flush(stdout)
    end
    write(joinpath(outdir, "podsumowanie.txt"), join(summary, "\n") * "\n")
    println("\n", join(summary, "\n"))
    all_ = joinpath(outdir, "wszystkie.pdf")
    ex = filter(isfile, pdfs)
    if !isempty(ex) && Sys.which("pdfunite") !== nothing
        run(`pdfunite $ex $all_`); println("\nWszystko w jednym pliku: $all_")
    end
end

"""
    sliding_lrfs_final(psrs=SL_PSRS; window=nothing)

Wersja koncowa: dla kazdego pulsara 2 strony - sliding LRFS w naszej wersji (krok 1, jasnosc impulsow z
nullami automatu, mapa widma, mapa fazy przy fp, srednie widmo, profil) i tracks jak Basu & Mitra 2018
(okno 256, krok 50, najsilniejsza czestotliwosc w kazdym binie, faza 0 w szczycie profilu, nachylenia
w skladowych). Wynik: sliding_lrfs/<psr>/<psr>_final.pdf, wszystko razem: sliding_lrfs/final.pdf,
liczby: sliding_lrfs/final.txt.
"""
function sliding_lrfs_final(psrs=SL_PSRS; window=nothing, outdir=SL_DIR)
    mkpath(outdir)
    PL = SpaTs.Plot
    pdfs = String[]; summary = String[]
    for psr in psrs
        t0 = time()
        try
            D, p = Base.invokelatest(_sl_data, psr)
            od = joinpath(outdir, psr); mkpath(od)
            N = size(D, 1)
            w = PL.sl_window(p, window)   # okno = params["fft"]
            N > w || (push!(summary, "$psr  N=$N  za mało impulsów na okno $w"); continue)
            nul = Int[]
            for (a, b) in SpaTs.Data.zaps_to_ranges(SpaTs.Data.zaps_null_of(p)); append!(nul, a:b); end
            Base.invokelatest(PL.sliding_lrfs, D, od, p; window=w, step=1, name_mod=psr, style=:nasza, nulls=nul)
            res = Base.invokelatest(PL.sliding_lrfs, D, od, p; window=w, step=50, name_mod=psr, style=:basu,
                                    track_sign=1)          # faza w naszej konwencji, jak na mapie fazy
            f1 = joinpath(od, "$(psr)_v1_nasza_sliding.pdf"); f2 = joinpath(od, "$(psr)_v2_basu_mitra_tracks.pdf")
            fo = joinpath(od, "$(psr)_final.pdf")
            ex = filter(isfile, [f1, f2])
            if !isempty(ex) && Sys.which("pdfunite") !== nothing
                run(`pdfunite $ex $fo`); push!(pdfs, fo)
            else
                append!(pdfs, ex)
            end
            push!(summary, "$psr  N=$N  nulli: $(length(nul))  " * res.info)
            @printf("%-12s ok (%.0f s)\n", psr, time() - t0)
        catch e
            e isa InterruptException && rethrow()
            println("$psr BŁĄD: ", first(sprint(showerror, e), 300))
            push!(summary, "$psr  BŁĄD: " * first(sprint(showerror, e), 200))
        end
        flush(stdout)
    end
    write(joinpath(outdir, "final.txt"), join(summary, "\n") * "\n")
    println("\n", join(summary, "\n"))
    all_ = joinpath(outdir, "final.pdf")
    if !isempty(pdfs) && Sys.which("pdfunite") !== nothing
        run(`pdfunite $pdfs $all_`); println("\nWszystko w jednym pliku: $all_")
    end
end

# ---------------------------------------------------------------------------------------------------------
# Sliding LRFS dla WSZYSTKICH pulsarow z katalogu z params.json (np. ~/data/OUTPUT/pazur/).
#   cd("/home/psr/software/spats"); ENV["SPATS_NO_MAIN"]="1"; include("spats.jl"); include("tools/sliding_lrfs.jl")
#   sliding_lrfs_all()                      # wszystkie, 16 procesow, wznawialne (gotowe pulsary pomija)
#   sliding_lrfs_all(only=["J1355-5153"])   # tylko wybrane, w tym procesie
# Okno = params["fft"] (albo "nfft", inaczej 256). Dane: surowe impulsy, wyciete tylko RFI (zaps2_rfi) i kanaly
# (zap_chans16); nulle zostaja i sa zaznaczone (zaps2_null). Na okno 2 strony jak sliding_lrfs_final:
# nasza wersja (krok 1) + tracks jak Basu & Mitra (krok 50).
# Glowny impuls (bin_st-bin_end) -> pulsar_slrfs_MP.pdf; jesli w params sa IP_start i IP_end, drugi wykres dla
# interpulsu -> pulsar_slrfs_IP.pdf (tlo impulsu wtedy liczone poza oboma oknami).
# Gotowe pdf kopiowane do <dir>/<psr>/ (tylko te pliki, nic innego nie ruszane; to_dir=false wylacza).
# Robocze: <outdir>/<psr>/, wszystko: <outdir>/all_slrfs.pdf (kopia w <dir>/all_slrfs.pdf), lista: <outdir>/podsumowanie.csv,
# opis cech (P3, nachylenia): <outdir>/info.txt
# ---------------------------------------------------------------------------------------------------------
SLA_DIR = F6_ROOT * "sliding_lrfs_all/"

"Okno interpulsu z params (klucze IP_start/IP_end, wielkosc liter dowolna) albo nothing."
function _sla_ip(p)
    ks = collect(keys(p))
    find(re) = (k = findfirst(k -> occursin(re, k), ks); k === nothing ? nothing : p[ks[k]])
    a = find(r"^ip_st(art)?$"i); b = find(r"^ip_end$"i)
    (a === nothing || b === nothing) && return nothing
    a isa AbstractString && (a = tryparse(Int, strip(a))); b isa AbstractString && (b = tryparse(Int, strip(b)))
    (a === nothing || b === nothing || b <= a) && return nothing
    return Int(a), Int(b)
end

"Jeden sliding LRFS (krok 1 + tracks krok 50) dla okna bst:bend -> plik pdf."
function _sla_plot(D, p, bst, bend, w, nul, od, tag, psr; excl=Tuple{Int,Int}[])
    PL = SpaTs.Plot
    q = copy(p); q["bin_st"] = bst; q["bin_end"] = bend
    tag == "IP" && (q["p3"] = get(p, "IP_p3", nothing))       # P3 glownego impulsu nie narzucamy interpulsowi
    nm = "$(psr)_slrfs_$tag"          # nazwa pulsara w tytule wykresu
    Base.invokelatest(PL.sliding_lrfs, D, od, q; window=w, step=1, name_mod=nm, style=:nasza, nulls=nul, off_exclude=excl)
    res = Base.invokelatest(PL.sliding_lrfs, D, od, q; window=w, step=50, name_mod=nm, style=:basu, track_sign=1,
                            off_exclude=excl)
    ex = filter(isfile, [joinpath(od, "$(nm)_v1_nasza_sliding.pdf"), joinpath(od, "$(nm)_v2_basu_mitra_tracks.pdf")])
    fo = joinpath(od, "$(nm).pdf")
    if length(ex) > 1 && Sys.which("pdfunite") !== nothing
        run(`pdfunite $ex $fo`)
    elseif !isempty(ex)
        cp(ex[1], fo; force=true)
    end
    return fo, replace(res.info, "
" => " ")
end

function _sla_one(psr, dir, outdir; to_dir=true)
    p = SpaTs.Tools.read_params(joinpath(dir, psr, "params.json"))
    (get(p, "bin_st", nothing) === nothing || get(p, "bin_end", nothing) === nothing) && return ("brak_okna,,,,", "")
    isdir(joinpath(F6_DATA, psr)) || return ("brak_danych,,,,", "")
    D = Float64.(_f6_load(psr, p))
    N, nb = size(D)
    ip = _sla_ip(p)
    bst, bend = Int(p["bin_st"]), Int(p["bin_end"])
    if ip !== nothing
        # tlo kazdego impulsu liczone poza OBOMA oknami (inaczej interpuls wchodzi do tla glownego i odwrotnie)
        off = setdiff(1:nb, bst:bend, ip[1]:ip[2])
        for i in 1:N
            any(!iszero, @view D[i, :]) && (D[i, :] .-= mean(@view D[i, off]))
        end
    end
    for (a, b) in SpaTs.Data.zaps_to_ranges(SpaTs.Data.zaps_rfi_of(p))
        D[max(1, a + 1):min(N, b + 1), :] .= 0.0
    end
    w = SpaTs.Plot.sl_window(p)
    note = ""
    if N <= w
        # za malo impulsow na okno fft: bierzemy najwieksza potege 2 mniejsza od N (params.json bez zmian)
        w0 = w; w = prevpow(2, N - 1)
        w < 32 && return ("za_malo_impulsow,$N,$w0,,$(ip === nothing ? "" : "IP")", "")
        note = " (okno zmniejszone z $w0: N=$N)"
    end
    nul = Int[]
    for (a, b) in SpaTs.Data.zaps_to_ranges(SpaTs.Data.zaps_null_of(p)); append!(nul, a:b); end
    od = joinpath(outdir, psr); mkpath(od)
    fm, im = _sla_plot(D, p, bst, bend, w, nul, od, "MP", psr; excl=ip === nothing ? Tuple{Int,Int}[] : [ip])
    info = "$psr  N=$N  okno=$w$note  nulli: $(length(nul))  MP: $im"
    files = [fm]
    if ip !== nothing
        fi, ii = _sla_plot(D, p, ip[1], ip[2], w, nul, od, "IP", psr; excl=[(bst, bend)])
        info *= "  |  IP $(ip[1])-$(ip[2]): $ii"
        push!(files, fi)
    end
    # do katalogu pulsara (np. ~/data/OUTPUT/pazur/<psr>/) kopiujemy TYLKO gotowe pdf - nic innego nie ruszamy
    to_dir && foreach(f -> isfile(f) && cp(f, joinpath(dir, psr, replace(basename(f), psr => "pulsar")); force=true), files)
    return ("ok,$N,$w,$(length(nul)),$(ip === nothing ? "" : "IP $(ip[1])-$(ip[2])")$(isempty(note) ? "" : " okno zmniejszone")", info)
end

function _sla_part(dir, outdir, k, n; only=nothing, to_dir=true)
    mkpath(outdir)
    f = joinpath(outdir, "part_$k.csv"); fi = joinpath(outdir, "info_$k.txt")
    done = isfile(f) ? Set(split(l, ",")[1] for l in Iterators.drop(eachline(f), 1)) : Set{String}()
    isfile(f) || open(io -> println(io, "pulsar,status,N,okno,nulle,interpuls"), f, "w")
    psrs = only === nothing ? sort(filter(d -> isfile(joinpath(dir, d, "params.json")), readdir(dir)))[k:n:end] : only
    for psr in (only === nothing ? filter(!in(done), psrs) : psrs)   # wybrane pulsary liczymy zawsze od nowa
        t0 = time()
        st, info = try
            _sla_one(psr, dir, outdir; to_dir=to_dir)
        catch e
            e isa InterruptException && rethrow()
            ("blad,,,,," * replace(first(sprint(showerror, e), 120), "," => ";" , "\n" => " "), "")
        end
        open(io -> println(io, "$psr,$st"), f, "a")
        isempty(info) || open(io -> println(io, info), fi, "a")
        @printf("[%s] %-12s %s (%.0f s)\n", Libc.strftime("%H:%M", time()), psr, st, time() - t0); flush(stdout)
        GC.gc()
    end
end

"""
    sliding_lrfs_all(; dir="/home/psr/data/OUTPUT/pazur/", outdir=SLA_DIR, n=16, only=nothing, redo=false)

Sliding LRFS dla wszystkich pulsarow z `dir` (okno = params["fft"]). Rownolegle `n` procesow, wznawialne:
pulsary juz zapisane w part_*.csv sa pomijane (`redo=true` liczy wszystko od nowa).
"""
function sliding_lrfs_all(; dir="/home/psr/data/OUTPUT/pazur/", outdir=SLA_DIR, n=16, only=nothing, redo=false, to_dir=true)
    endswith(dir, "/") || (dir *= "/"); endswith(outdir, "/") || (outdir *= "/")
    mkpath(outdir)
    redo && foreach(f -> occursin(r"^(part|info)_\d+\.(csv|txt)$", basename(f)) && rm(f), readdir(outdir; join=true))
    if only !== nothing
        _sla_part(dir, outdir, 0, 1; only=only, to_dir=to_dir)
    else
        isdefined(Main, :_run_parallel) || Base.include(Main, "modules/zap_verify.jl")
        np = count(d -> isfile(joinpath(dir, d, "params.json")), readdir(dir))
        println("Sliding LRFS: $np pulsarów z $dir (okno = params[\"fft\"]) -> $outdir, $n procesów")
        codes = [F7_PRE * "include(\"tools/sliding_lrfs.jl\"); Base.invokelatest(_sla_part, \"$dir\", \"$outdir\", $k, $n; to_dir=$to_dir)" for k in 1:n]
        Base.invokelatest(Main._run_parallel, codes, outdir * "logs", "sla"; every=120)
    end
    rows = String[]; info = String[]
    for f in readdir(outdir; join=true)
        occursin(r"^part_\d+\.csv$", basename(f)) && append!(rows, collect(Iterators.drop(eachline(f), 1)))
        occursin(r"^info_\d+\.txt$", basename(f)) && append!(info, readlines(f))
    end
    # ten sam pulsar policzony kilka razy (only=...): zostaje ostatni wpis
    last_by(v, key) = (d = Dict{String,String}(); foreach(x -> d[key(x)] = x, v); collect(values(d)))
    rows = last_by(rows, r -> split(r, ",")[1]); info = last_by(info, l -> first(split(l)))
    sort!(rows); sort!(info)
    write(outdir * "podsumowanie.csv", "pulsar,status,N,okno,nulle\n" * join(rows, "\n") * "\n")
    write(outdir * "info.txt", join(info, "\n") * "\n")
    st(r) = split(r, ",")[2]
    println("\nGotowe: ok $(count(r -> st(r) == "ok", rows)), za mało impulsów $(count(r -> st(r) == "za_malo_impulsow", rows)), " *
            "brak okna $(count(r -> st(r) == "brak_okna", rows)), brak danych $(count(r -> st(r) == "brak_danych", rows)), " *
            "błędy $(count(r -> st(r) == "blad", rows)) z $(length(rows))")
    pdfs = String[]
    for r in rows
        st(r) == "ok" || continue
        ps = split(r, ",")[1]
        append!(pdfs, [joinpath(outdir, ps, "$(ps)_slrfs_$t.pdf") for t in ("MP", "IP")])
    end
    pdfs = filter(isfile, pdfs)
    if !isempty(pdfs) && Sys.which("pdfunite") !== nothing
        fa = outdir * "all_slrfs.pdf"
        run(`pdfunite $pdfs $fa`); println("Wszystkie sliding LRFS w jednym pliku: $fa")
        if to_dir
            cp(fa, dir * "all_slrfs.pdf"; force=true); println("    kopia: $(dir)all_slrfs.pdf")
        end
    end
    println("Lista: $(outdir)podsumowanie.csv   cechy: $(outdir)info.txt")
end
