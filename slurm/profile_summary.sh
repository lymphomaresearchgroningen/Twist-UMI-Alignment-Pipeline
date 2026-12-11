#!/usr/bin/env bash
# ==============================================================================
# profile_summary.sh -- turn profile_monitor.sh output into per-step / per-tool tables and a sizing advice
#
#   profile_summary.sh [--out-dir DIR] [--margin PCT] PROFILE.tsv [PROFILE.tsv ...]
#
#   One file : job totals, a table per pipeline step and a table per tool for that sample.
#   Several  : one line per sample, the steps and tools across samples (median / max) and advice for
#              --mem / --time of the next run.
#   --out-dir: also write the tables as TSV files there (samples.tsv, steps.tsv, tools.tsv and
#              <sample>.steps.tsv / <sample>.tools.tsv per profile).
#   --margin : safety margin on the measured memory peak for the --mem advice (default 20 %).
#
# What the numbers are (all from samples taken every --interval seconds, so short peaks can be missed):
#   wall      time the step / tool was seen running (number of samples x interval)
#   cpu       CPU seconds; cgroup CPU when available (includes processes too short to be sampled)
#   avg cores cpu / wall;  peak cores = highest CPU use between two samples
#   mem       the larger of (cgroup anonymous memory) and (sum of RSS of the sampled processes);
#             page cache is NOT included: the kernel can drop it, so it does not cause OOM kills
#   peak proc rss   highest VmHWM (peak RSS) of one process of that tool
#   read / write    bytes the processes of that tool read / wrote (rchar / wchar: page cache included)
# Portable awk (mawk / gawk); no gawk extensions.
# ==============================================================================
set -euo pipefail

OUTDIR="" MARGIN=20
while [[ $# -gt 0 ]]; do
    case "$1" in
        --out-dir) OUTDIR="$2"; shift 2 ;;
        --margin)  MARGIN="$2"; shift 2 ;;
        -h|--help) awk 'NR > 2 && /^# ====/ { exit } NR > 2 { sub(/^# ?/, ""); print }' "$0"; exit 0 ;;
        --) shift; break ;;
        -*) echo "profile_summary.sh: unknown option '$1'" >&2; exit 2 ;;
        *)  break ;;
    esac
done
[[ $# -ge 1 ]] || { echo "usage: profile_summary.sh [--out-dir DIR] [--margin PCT] PROFILE.tsv [...]" >&2; exit 2; }
[[ "$MARGIN" =~ ^[0-9]+$ ]] || { echo "profile_summary.sh: --margin must be a whole number" >&2; exit 2; }
for f in "$@"; do [[ -r "$f" ]] || { echo "profile_summary.sh: cannot read $f" >&2; exit 1; }; done
[[ -n "$OUTDIR" ]] && mkdir -p "$OUTDIR"

read -r -d '' AWK_PROG <<'AWK_EOF' || true
function gb(kb)  { return kb / 1048576 }
function ceil(x,   c) { c = int(x); if (c < x) c++; return c }
function med(a, n,   b, i, j, t) {
    if (n < 1) return 0
    for (i = 1; i <= n; i++) b[i] = a[i]
    for (i = 2; i <= n; i++) { t = b[i]; j = i - 1; while (j >= 1 && b[j] > t) { b[j + 1] = b[j]; j-- } b[j + 1] = t }
    if (n % 2) return b[(n + 1) / 2]
    return (b[n / 2] + b[n / 2 + 1]) / 2
}
function maxof(a, n,   i, m) { m = 0; for (i = 1; i <= n; i++) if (a[i] > m) m = a[i]; return m }
function safe(s) { gsub(/[^A-Za-z0-9._+-]/, "_", s); return s }

function start_file() {
    nf++
    delete meta; delete lastcpu; delete lastr; delete lastw
    delete st_idx; delete st_name; delete st_wall; delete st_cpu; delete st_pkc; delete st_pkm; delete stt_cpu
    delete tl_idx; delete tl_name; delete tl_wall; delete tl_cpu; delete tl_pkc; delete tl_conc; delete tl_hwm
    delete tl_read; delete tl_write; delete tl_nproc
    st_n = 0; tl_n = 0
    cur_epoch = ""; prev_tick = ""; first_epoch = ""; end_epoch = ""
    clk = 100; interval = 15
    jprev = -1; jfirst = -1; jend = -1; j_reported_peak = -1; has_j = 0
    j_wall = 0; j_cpu = 0; j_pkc = 0; j_pkm = 0; p_cpu = 0; pk_rss_sum = 0; pk_anon = -1
    busy_half = 0; ticks = 0; alloc_c = 0
}

function open_tick(ep, step) {
    cur_epoch = ep; cur_step = step
    t_cpu = 0; t_rss = 0; t_jd = -1; t_anon = -1
    delete tt_cpu; delete tt_rss; delete tt_seen
    if (first_epoch == "") first_epoch = ep
}

function close_tick(   dt, dtc, cs, cores, mem, tl, c) {
    if (cur_epoch == "") return
    ticks++
    dt  = (prev_tick == "") ? 0 : cur_epoch - prev_tick      # wall time this sample stands for
    dtc = (dt > 0) ? dt : interval                           # divisor for cores
    cs  = (t_jd >= 0) ? t_jd / 1000000 : t_cpu / clk         # CPU seconds since the previous sample
    cores = cs / dtc
    mem = t_rss; if (t_anon > mem) mem = t_anon
    if (!(cur_step in st_idx)) { st_idx[cur_step] = ++st_n; st_name[st_n] = cur_step }
    st_wall[cur_step] += dt; st_cpu[cur_step] += cs
    if (cores > st_pkc[cur_step] + 0) st_pkc[cur_step] = cores
    if (mem   > st_pkm[cur_step] + 0) st_pkm[cur_step] = mem
    for (tl in tt_seen) {
        if (!(tl in tl_idx)) { tl_idx[tl] = ++tl_n; tl_name[tl_n] = tl }
        tl_wall[tl] += dt
        c = tt_cpu[tl] / clk / dtc
        if (c > tl_pkc[tl] + 0) tl_pkc[tl] = c
        if (tt_rss[tl] > tl_conc[tl] + 0) tl_conc[tl] = tt_rss[tl]
        stt_cpu[cur_step SUBSEP tl] += tt_cpu[tl] / clk
    }
    j_wall += dt; j_cpu += cs; p_cpu += t_cpu / clk
    if (cores > j_pkc) j_pkc = cores
    if (mem > j_pkm) j_pkm = mem
    if (t_rss > pk_rss_sum) pk_rss_sum = t_rss
    if (t_anon > pk_anon) pk_anon = t_anon
    if (alloc_c > 0 && dt > 0 && cores >= alloc_c / 2) busy_half += dt
    prev_tick = cur_epoch
}

function row(   kind, ep, step, key, tl, rss, hwm, cpu, rch, wch, d, h) {
    kind = $1; ep = $2 + 0; step = $3; tl = $6; rss = $7 + 0; hwm = $8 + 0; cpu = $9 + 0; rch = $11 + 0; wch = $12 + 0
    if (kind == "J" && step == "end") {                       # the final cgroup row: totals only
        if (cpu >= 0) jend = cpu
        if (hwm > j_reported_peak) j_reported_peak = hwm
        end_epoch = ep
        return
    }
    if (cur_epoch == "" || ep != cur_epoch) { close_tick(); open_tick(ep, step) }
    if (kind == "J") {
        has_j = 1
        if (cpu >= 0) { if (jprev >= 0 && cpu >= jprev) t_jd = cpu - jprev; if (jfirst < 0) jfirst = cpu; jprev = cpu }
        if (rss >= 0) t_anon = rss
        if (hwm > j_reported_peak) j_reported_peak = hwm
        return
    }
    key = $4 SUBSEP tl
    if (!(key in lastcpu)) { lastcpu[key] = 0; lastr[key] = 0; lastw[key] = 0; tl_nproc[tl]++ }
    d = cpu - lastcpu[key]; if (d < 0) { d = cpu; tl_nproc[tl]++ }           # pid re-used by a new process
    lastcpu[key] = cpu
    if (rch >= 0) { h = rch - lastr[key]; if (h < 0) h = rch; tl_read[tl]  += h; lastr[key] = rch }
    if (wch >= 0) { h = wch - lastw[key]; if (h < 0) h = wch; tl_write[tl] += h; lastw[key] = wch }
    tl_cpu[tl] += d / clk
    t_cpu += d; t_rss += rss
    tt_cpu[tl] += d; tt_rss[tl] += rss; tt_seen[tl] = 1
    h = (hwm > rss) ? hwm : rss                               # VmHWM, or RSS where the kernel gives no HWM
    if (h > tl_hwm[tl] + 0) tl_hwm[tl] = h
}

function top_tools(step, k,   i, k2, tl, best, bestv, used, out, v) {
    out = ""
    for (k2 = 1; k2 <= k; k2++) {
        best = ""; bestv = 0.5                                # ignore tools below 0.5 CPU s
        for (i = 1; i <= tl_n; i++) {
            tl = tl_name[i]; v = stt_cpu[step SUBSEP tl] + 0
            if (!(tl in used) && v > bestv) { best = tl; bestv = v }
        }
        if (best == "") break
        used[best] = 1
        out = out (out == "" ? "" : ", ") best
    }
    return (out == "") ? "-" : out
}

function finish_file(   i, s, tl, wall, cpu, f, src, lines) {
    close_tick()
    wall = j_wall; if (end_epoch != "" && first_epoch != "" && end_epoch - first_epoch > wall) wall = end_epoch - first_epoch
    cpu  = j_cpu;  if (jend >= 0 && jfirst >= 0 && jend >= jfirst) cpu = (jend - jfirst) / 1000000
    src  = has_j ? "cgroup+processes" : "processes"
    F_sample[nf] = (meta["sample"] != "") ? meta["sample"] : FILENAME_prev
    F_wall[nf] = wall; F_cpu[nf] = cpu; F_pkm[nf] = j_pkm; F_pkc[nf] = j_pkc; F_src[nf] = src
    F_alloc_c[nf] = alloc_c; F_alloc_m[nf] = meta["alloc_mem_mb"] + 0; F_busy[nf] = (wall > 0) ? busy_half / wall : 0
    F_cgpeak[nf] = j_reported_peak; F_host[nf] = meta["host"]; F_interval[nf] = interval

    for (i = 1; i <= st_n; i++) {
        s = st_name[i]
        if (!(s in G_idx)) { G_idx[s] = ++G_n; G_name[G_n] = s }
        G_cnt[s]++
        G_wall[s, G_cnt[s]] = st_wall[s]; G_cpu[s, G_cnt[s]] = st_cpu[s]
        G_pkm[s, G_cnt[s]] = st_pkm[s];  G_pkc[s, G_cnt[s]] = st_pkc[s]
        for (k = 1; k <= tl_n; k++) G_stt[s SUBSEP tl_name[k]] += stt_cpu[s SUBSEP tl_name[k]]
        S_top[i] = top_tools(s, 2)
    }
    for (i = 1; i <= tl_n; i++) {
        tl = tl_name[i]
        if (!(tl in T_idx)) { T_idx[tl] = ++T_n; T_name[T_n] = tl }
        T_cnt[tl]++
        T_cpu[tl, T_cnt[tl]] = tl_cpu[tl]; T_hwm[tl, T_cnt[tl]] = tl_hwm[tl]; T_conc[tl, T_cnt[tl]] = tl_conc[tl]
        T_read[tl, T_cnt[tl]] = tl_read[tl]; T_write[tl, T_cnt[tl]] = tl_write[tl]; T_wall[tl, T_cnt[tl]] = tl_wall[tl]
    }

    # ---- per-file detail (printed in END when only one file was given; written to --out-dir always)
    lines = sprintf("%-22s %9s %9s %9s %10s %11s  %s\n", "step", "wall_min", "cpu_min", "avg_cores", "peak_cores", "peak_mem_GB", "busiest tools (CPU)")
    for (i = 1; i <= st_n; i++) {
        s = st_name[i]
        lines = lines sprintf("%-22s %9.1f %9.1f %9.2f %10.2f %11.2f  %s\n", s, st_wall[s] / 60, st_cpu[s] / 60,
                              (st_wall[s] > 0 ? st_cpu[s] / st_wall[s] : 0), st_pkc[s], gb(st_pkm[s]), S_top[i])
    }
    D_steps[nf] = lines
    lines = sprintf("%-34s %8s %8s %9s %10s %12s %12s %8s %8s %6s\n", "tool", "seen_min", "cpu_min", "avg_cores", "peak_cores",
                    "peak_proc_GB", "peak_conc_GB", "read_GB", "write_GB", "procs")
    for (i = 1; i <= tl_n; i++) {
        tl = tl_name[i]
        lines = lines sprintf("%-34s %8.1f %8.1f %9.2f %10.2f %12.2f %12.2f %8.1f %8.1f %6d\n", tl, tl_wall[tl] / 60, tl_cpu[tl] / 60,
                              (tl_wall[tl] > 0 ? tl_cpu[tl] / tl_wall[tl] : 0), tl_pkc[tl], gb(tl_hwm[tl]), gb(tl_conc[tl]),
                              tl_read[tl] / 1073741824, tl_write[tl] / 1073741824, tl_nproc[tl])
    }
    D_tools[nf] = lines

    if (outdir != "") {
        f = outdir "/" safe(F_sample[nf]) ".steps.tsv"
        printf "step\twall_s\tcpu_s\tavg_cores\tpeak_cores\tpeak_mem_kb\ttop_tools\n" > f
        for (i = 1; i <= st_n; i++) { s = st_name[i]
            printf "%s\t%d\t%.1f\t%.3f\t%.3f\t%d\t%s\n", s, st_wall[s], st_cpu[s], (st_wall[s] > 0 ? st_cpu[s] / st_wall[s] : 0), st_pkc[s], st_pkm[s], S_top[i] > f }
        close(f)
        f = outdir "/" safe(F_sample[nf]) ".tools.tsv"
        printf "tool\tseen_s\tcpu_s\tavg_cores\tpeak_cores\tpeak_proc_rss_kb\tpeak_concurrent_rss_kb\tread_bytes\twrite_bytes\tprocesses\n" > f
        for (i = 1; i <= tl_n; i++) { tl = tl_name[i]
            printf "%s\t%d\t%.1f\t%.3f\t%.3f\t%d\t%d\t%.0f\t%.0f\t%d\n", tl, tl_wall[tl], tl_cpu[tl], (tl_wall[tl] > 0 ? tl_cpu[tl] / tl_wall[tl] : 0),
                   tl_pkc[tl], tl_hwm[tl], tl_conc[tl], tl_read[tl], tl_write[tl], tl_nproc[tl] > f }
        close(f)
    }
}

BEGIN { FS = "\t"; nf = 0; G_n = 0; T_n = 0 }
FNR == 1 { if (nf > 0) finish_file(); start_file() }
{ FILENAME_prev = FILENAME }
/^#/ {
    line = substr($0, 3); eq = index(line, "=")
    if (eq > 0) {
        k = substr(line, 1, eq - 1); v = substr(line, eq + 1); meta[k] = v
        if (k == "clk_tck" && v + 0 > 0)    clk = v + 0
        if (k == "interval_s" && v + 0 > 0) interval = v + 0
        if (k == "alloc_cpus") alloc_c = v + 0
    }
    next
}
$1 == "kind" { next }
$1 == "P" || $1 == "J" { row(); next }

END {
    if (nf > 0) finish_file()
    # ---------------------------------------------------------------- per sample
    print "== Samples =="
    printf "%-28s %8s %8s %9s %6s %8s %9s %11s %12s %9s\n", "sample", "wall_h", "cpu_h", "avg_cores", "alloc", "cpu_eff", "busy>=50%", "peak_mem_GB", "alloc_mem_GB", "mem_used"
    if (outdir != "") { fs = outdir "/samples.tsv"
        printf "sample\thost\twall_s\tcpu_s\tavg_cores\talloc_cpus\tcpu_eff\tfrac_time_half_busy\tpeak_mem_kb\talloc_mem_mb\tpeak_cores\tcgroup_peak_incl_cache_kb\tsource\n" > fs }
    for (i = 1; i <= nf; i++) {
        avg = (F_wall[i] > 0) ? F_cpu[i] / F_wall[i] : 0
        eff = (F_alloc_c[i] > 0) ? sprintf("%7.0f%%", 100 * avg / F_alloc_c[i]) : "      -"
        mused = (F_alloc_m[i] > 0) ? sprintf("%8.0f%%", 100 * gb(F_pkm[i]) / (F_alloc_m[i] / 1024)) : "        -"
        printf "%-28s %8.2f %8.2f %9.2f %6s %8s %8.0f%% %11.2f %12s %9s\n", substr(F_sample[i], 1, 28), F_wall[i] / 3600, F_cpu[i] / 3600, avg,
               (F_alloc_c[i] > 0 ? F_alloc_c[i] : "-"), eff, 100 * F_busy[i], gb(F_pkm[i]),
               (F_alloc_m[i] > 0 ? sprintf("%.0f", F_alloc_m[i] / 1024) : "-"), mused
        if (outdir != "") printf "%s\t%s\t%d\t%.1f\t%.3f\t%d\t%.3f\t%.3f\t%d\t%d\t%.3f\t%d\t%s\n", F_sample[i], F_host[i], F_wall[i], F_cpu[i], avg,
               F_alloc_c[i], (F_alloc_c[i] > 0 ? avg / F_alloc_c[i] : 0), F_busy[i], F_pkm[i], F_alloc_m[i], F_pkc[i], F_cgpeak[i], F_src[i] > fs
        W[i] = F_wall[i] / 3600; M[i] = gb(F_pkm[i]); C[i] = F_cpu[i] / 3600; A[i] = avg
    }
    if (outdir != "") close(fs)
    print "  cpu_eff = avg_cores / allocated cores; busy>=50% = share of the wall time with at least half the cores busy;"
    print "  peak_mem = highest of (cgroup anonymous memory, sum of process RSS) in any sample; page cache not included."

    if (nf == 1) {
        print ""; print "== Steps (" F_sample[1] ") =="; printf "%s", D_steps[1]
        print ""; print "== Tools (" F_sample[1] ") =="; printf "%s", D_tools[1]
    } else {
        # ------------------------------------------------------------ steps across samples
        print ""; print "== Steps across samples (median / max) =="
        printf "%-22s %3s %18s %10s %10s %20s  %s\n", "step", "n", "wall_min med/max", "avg_cores", "peak_cores", "peak_mem_GB med/max", "busiest tools (CPU, all samples)"
        if (outdir != "") { fst = outdir "/steps.tsv"
            printf "step\tn\twall_s_median\twall_s_max\tavg_cores_median\tpeak_cores_max\tpeak_mem_kb_median\tpeak_mem_kb_max\ttop_tools\n" > fst }
        for (g = 1; g <= G_n; g++) {
            s = G_name[g]; n = G_cnt[s]
            delete vw; delete vc; delete vm; delete vk
            for (j = 1; j <= n; j++) { vw[j] = G_wall[s, j]; vm[j] = G_pkm[s, j]; vk[j] = G_pkc[s, j]; vc[j] = (G_wall[s, j] > 0 ? G_cpu[s, j] / G_wall[s, j] : 0) }
            # busiest tools over all samples
            delete used; top = ""
            for (r = 1; r <= 2; r++) { best = ""; bestv = 0.5
                for (t = 1; t <= T_n; t++) { tl = T_name[t]; v = G_stt[s SUBSEP tl] + 0; if (!(tl in used) && v > bestv) { best = tl; bestv = v } }
                if (best == "") break; used[best] = 1; top = top (top == "" ? "" : ", ") best }
            if (top == "") top = "-"
            printf "%-22s %3d %8.1f / %7.1f %10.2f %10.2f %9.2f / %8.2f  %s\n", s, n, med(vw, n) / 60, maxof(vw, n) / 60, med(vc, n), maxof(vk, n),
                   gb(med(vm, n)), gb(maxof(vm, n)), top
            if (outdir != "") printf "%s\t%d\t%.0f\t%.0f\t%.3f\t%.3f\t%.0f\t%.0f\t%s\n", s, n, med(vw, n), maxof(vw, n), med(vc, n), maxof(vk, n), med(vm, n), maxof(vm, n), top > fst
        }
        if (outdir != "") close(fst)
        # ------------------------------------------------------------ tools across samples
        print ""; print "== Tools across samples =="
        printf "%-34s %3s %16s %14s %16s %14s %14s\n", "tool", "n", "cpu_min med/max", "avg_cores med", "peak_proc_GB max", "read_GB med", "write_GB med"
        if (outdir != "") { ftl = outdir "/tools.tsv"
            printf "tool\tn\tcpu_s_median\tcpu_s_max\tavg_cores_median\tpeak_proc_rss_kb_max\tread_bytes_median\twrite_bytes_median\n" > ftl }
        for (t = 1; t <= T_n; t++) {
            tl = T_name[t]; n = T_cnt[tl]
            delete vc; delete vh; delete vr; delete vw2; delete va
            for (j = 1; j <= n; j++) { vc[j] = T_cpu[tl, j]; vh[j] = T_hwm[tl, j]; vr[j] = T_read[tl, j]; vw2[j] = T_write[tl, j]; va[j] = (T_wall[tl, j] > 0 ? T_cpu[tl, j] / T_wall[tl, j] : 0) }
            printf "%-34s %3d %7.1f / %6.1f %14.2f %16.2f %14.1f %14.1f\n", tl, n, med(vc, n) / 60, maxof(vc, n) / 60, med(va, n), gb(maxof(vh, n)),
                   med(vr, n) / 1073741824, med(vw2, n) / 1073741824
            if (outdir != "") printf "%s\t%d\t%.1f\t%.1f\t%.3f\t%d\t%.0f\t%.0f\n", tl, n, med(vc, n), maxof(vc, n), med(va, n), maxof(vh, n), med(vr, n), med(vw2, n) > ftl
        }
        if (outdir != "") close(ftl)
    }

    # ---------------------------------------------------------------- advice
    mx_m = maxof(M, nf); mx_w = maxof(W, nf)
    mem_rec = ceil(mx_m * (1 + margin / 100)) + 1; if (mem_rec < 4) mem_rec = 4
    t_rec = ceil(mx_w * 1.5); if (t_rec < 1) t_rec = 1
    t_str = (t_rec >= 24) ? sprintf("%d-%02d:00:00", int(t_rec / 24), t_rec % 24) : sprintf("%02d:00:00", t_rec)
    print ""
    print "== Advice for the next run (from " nf " profile(s); measured, not predicted) =="
    printf "  --mem  %dG   = highest peak (%.1f GB) + %d%% margin + 1 GB\n", mem_rec, mx_m, margin
    printf "  --time %s   = longest wall time (%.2f h) x 1.5\n", t_str, mx_w
    printf "  cores: median avg_cores %.2f, median cpu_h %.2f per sample.\n", med(A, nf), med(C, nf)
    print  "         A low cpu_eff means cores sit idle outside the steps that use many threads (see the step table):"
    print  "         fewer cores per sample, or separate jobs per stage, use them better. The profile cannot tell how"
    print  "         much longer a step takes with fewer threads; test that on a pilot sample."
    if (nf < 3) print "  Caution: fewer than 3 profiles. Profile samples that span the range of FASTQ sizes before sizing a whole run."
    printf "  Sampling interval %s s: memory peaks shorter than that can be missed, hence the margin.\n", F_interval[1]
}
AWK_EOF

awk -v outdir="$OUTDIR" -v margin="$MARGIN" "$AWK_PROG" "$@"
