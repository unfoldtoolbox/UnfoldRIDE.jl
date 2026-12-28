# MATLAB-faithful re-implementation of the RIDE_call C-latency curve for one channel (ch44, outer iteration 1),
# then ablations that switch single steps to what UnfoldRIDE's c_pattern_matching does.
using HDF5, Statistics, FFTW, DSP
const MD = joinpath(@__DIR__, "mdbg")
const REPO = normpath(joinpath(@__DIR__, "..", ".."))
m = h5open(
    f -> Dict(
        k => (
            f[k] isa HDF5.Group ?
            Dict(kk => read(f[k][kk]) for kk in keys(f[k])) : read(f[k])
        ) for k in keys(f)
    ),
    joinpath(MD, "dbg_ch44.h5"),
)
src = joinpath(REPO, "dev", "data", "matlab_ride_samp_face.h5")
epochs = h5read(src, "/dataset_data")[:, 44, :]   # 550 x trials
rt = vec(h5read(src, "/dataset_rt"))
ntr = size(epochs, 2);
d1 = 550

it = parse(Int, get(ARGS, 1, "1"))
comp = m["it$it"]["comp"][:, 1, :]         # 550 x 3 (s, c, r)
lat = vec(m["it$it"]["lat_used"])
mcur = m["it$it"]["curves"]
rlat = round.(Int, rt ./ 2 .- median(rt ./ 2))

function filtering10(x, a, b)          # MATLAB filtering10 (band 'a'..'b' bins, 10x zero padding)
    x = x .- mean(x)
    n = 10 * length(x)
    Y = fft(vcat(x, zeros(n - length(x))))
    H = zeros(ComplexF64, n)
    H[(a+1):(b+1)] = Y[(a+1):(b+1)]
    H[(n-b+1):(n-a+1)] = Y[(n-b+1):(n-a+1)]
    return real(ifft(H))[1:length(x)]
end
function ride_detrend(x, t)            # MATLAB RIDE_detrend
    a = mean(x[t[1]:t[2]])
    b = mean(x[t[3]:t[4]])
    d = (t[4] + t[3]) / 2 - (t[2] + t[1]) / 2
    y = x .- (1:length(x)) .* ((b - a) / d)
    return y .- mean(y[t[1]:t[2]])
end
move(v, s) = s >= 0 ? vcat(zeros(s), v[1:(end-s)]) : vcat(v[(1-s):end], zeros(-s))
function xcov_coeff(x, y, maxlag)
    x = x .- mean(x)
    y = y .- mean(y)
    n = length(x)
    c = [
        sum(x[max(1, 1+k):min(n, n+k)] .* y[max(1, 1-k):min(n, n-k)]) for
        k = (-maxlag):maxlag
    ]
    return c ./ sqrt(sum(abs2, x) * sum(abs2, y))
end
fix(::Type{Int}, x) = trunc(Int, x)
peaks(x) = [i for i = 2:(length(x)-1) if x[i] > x[i-1] && x[i] > x[i+1]]
nearest(x, ref) = (p = peaks(x); isempty(p) ? missing : p[argmin(abs.(p .- ref))])

twd = (101, 499);
L = twd[2] - twd[1]
bcut = round(Int, 10 * 4 * d1 * 2 / 1000)
opts0 = (
    data_filter = :matlab,
    templ = :full,
    detrend_edges = :matlab,
    xcov_template_len = :full,
    curve_filter = :matlab,
)

function curve(l, o)
    x = epochs[:, l] .- comp[:, 1] .- move(comp[:, 3], rlat[l])
    x = filtering10(x, 1, bcut)
    if o.detrend_edges == :matlab
        x = ride_detrend(
            x,
            (twd[1], twd[1] + fix(Int, L * 0.2), twd[1] + fix(Int, L * 0.8), twd[2]),
        )
    else # UnfoldRIDE: window 101:501, edge floor(401*0.2)=80
        x = ride_detrend(x, (101, 180, 422, 501))
    end
    t = filtering10(comp[:, 2], 1, bcut)
    if o.templ == :window   # UnfoldRIDE: only the C window is low-passed (cut back to the window)
        w = zeros(d1)
        tw = comp[101:501, 2]
        xw = tw .- mean(tw)
        n = 10 * length(xw)
        Y = rfft(vcat(xw, zeros(n - length(xw))))
        Y[(floor(Int, 4*n/500)+2):end] .= 0
        w[101:501] = irfft(Y, n)[1:401] .+ mean(tw)
        t = w
    end
    if o.xcov_template_len == :window   # template mean removed over the window only, zeros outside stay zero
        tw = t[101:501] .- mean(t[101:501])
        t = zeros(d1)
        t[101:501] = tw
        xx = x .- mean(x)
        c =
            [
                sum(xx[max(1, 1+k):min(d1, d1+k)] .* t[max(1, 1-k):min(d1, d1-k)]) for
                k = -275:275
            ] ./ sqrt(sum(abs2, xx) * sum(abs2, tw))
    else
        c = xcov_coeff(x, t, 275)
    end
    if o.curve_filter == :matlab
        c = filtering10(c, 1, bcut)
    else
        n = 10 * length(c)
        cm = mean(c)
        Y = rfft(vcat(c .- cm, zeros(n - length(c))))
        Y[(floor(Int, 4*n/500)+2):end] .= 0
        c = irfft(Y, n)[1:length(c)] .+ cm
    end
    c = ride_detrend(c, (1, fix(Int, 551 * 0.2), fix(Int, 551 * 0.8), 551))
    return c[77:474]
end

function report(name, o)
    cur = [curve(l, o) for l = 1:ntr]
    rr = [cor(cur[l], mcur[:, l]) for l = 1:ntr]
    cj = [nearest(cur[l], lat[l] + 199) for l = 1:ntr]
    cm = [nearest(mcur[:, l], lat[l] + 199) for l = 1:ntr]
    ok = .!ismissing.(cj) .& .!ismissing.(cm)
    d = abs.(cj[ok] .- cm[ok])
    println(
        rpad(name, 58),
        "curve r median ",
        round(median(rr), digits = 5),
        "  peak exact ",
        round(100 * mean(d .== 0), digits = 1),
        "%  ±2 ",
        round(100 * mean(d .<= 2), digits = 1),
        "%  max ",
        maximum(d),
    )
    return cur
end

println("iteration $it, ch44")
report("MATLAB-faithful", opts0)
report("+ detrend edges like UnfoldRIDE", merge(opts0, (detrend_edges = :unfold,)))
report("+ template low-passed within window only", merge(opts0, (templ = :window,)))
report(
    "+ template mean over window, no zero padding",
    merge(opts0, (xcov_template_len = :window,)),
)
report("+ curve low-pass keeps DC (UnfoldRIDE)", merge(opts0, (curve_filter = :unfold,)))
report(
    "all UnfoldRIDE variants",
    (
        data_filter = :matlab,
        templ = :window,
        detrend_edges = :unfold,
        xcov_template_len = :window,
        curve_filter = :unfold,
    ),
)
