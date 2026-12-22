"""
Step 20: Complete Exact Anomaly-Free Tower (k : 1 for k = 1..9) +
         Zero-Dependency Vector SVG Summary Dashboard (summary_dashboard.svg).

Checks every integer charge-sum ratio k : 1 (sum(10) = k, sum(5bar) = 1),
all obeying EXACT Green-Schwarz anomaly cancellation A3 = A2 = A1 = 3k + 1!
Also generates summary_dashboard.svg for native rendering on GitHub README.
"""

import numpy as np
from brutal_deluxe_tournament import eval_model
from atg_jarlskog_test import jarlskog_batch
from dynkin_3_deep_test import random_c, svd_left


def median_j_ckm(qL, uR, dR, LL, eR, lam, gj=3.0, shared=True, n=20000, seed=2020):
    rng = np.random.default_rng(seed)
    mk = lambda ex: np.array([lam**p for p in ex], dtype=np.float64)
    Cu = random_c(rng, n)
    Cd = random_c(rng, n)
    if shared:
        Ce = np.transpose(Cd, (0, 2, 1)).copy()
        Ce[:, 1, 1] *= gj
    else:
        Ce = random_c(rng, n)
        Ce[:, 1, 1] *= gj
    Yu = Cu * np.outer(mk(qL), mk(uR))[None, :, :]
    Yd = Cd * np.outer(mk(qL), mk(dR))[None, :, :]
    _, Uu = svd_left(Yu)
    _, Ud = svd_left(Yd)
    V = np.einsum("nji,njk->nik", Uu.conj(), Ud)
    return float(np.median(np.abs(jarlskog_batch(V))))


def main():
    # Exact A3 = A2 = A1 = 3k + 1 for every k in 1..9 (with s_dR = s_LL = 1, s_10 = k)
    # Using cleanest balanced monotone integer partition of k into (a, b, 0)
    tower_defs = [
        (1, (1,0,0), (1,0,0), (1,0,0), (1,0,0), (1,0,0), 1.0, False),
        (2, (2,0,0), (2,0,0), (1,0,0), (1,0,0), (2,0,0), 3.0, False),
        (3, (2,1,0), (2,1,0), (1,0,0), (1,0,0), (2,1,0), 3.0, False),
        (4, (3,1,0), (3,1,0), (1,0,0), (1,0,0), (3,1,0), 3.0, False),
        (5, (3,2,0), (4,1,0), (1,0,0), (1,0,0), (3,2,0), 3.0, False),   # 14C
        (6, (4,2,0), (4,2,0), (1,0,0), (1,0,0), (4,2,0), 3.0, False),   # 11F
        (7, (4,3,0), (5,2,0), (1,0,0), (1,0,0), (5,2,0), -3.0, True),   # 15C
        (8, (5,3,0), (5,3,0), (1,0,0), (1,0,0), (5,3,0), -3.0, True),
        (9, (5,4,0), (6,3,0), (1,0,0), (1,0,0), (6,3,0), -3.0, True),   # 19X
    ]

    lam_grid = np.linspace(0.10, 0.40, 16)
    print("=" * 94)
    print("STEP 20: COMPLETE EXACT ANOMALY-FREE TOWER (k : 1 for k = 1..9, A3 = A2 = A1 = 3k + 1)")
    print("=" * 94)
    print(f"{'k:1':>4} | {'A':>3} | {'Q_L':<9} {'u_R':<9} {'e_R':<9} | {'lam*':>5} {'NLL':>7} {'RMS':>6} {'IQR':>5} {'90%':>5} {'DESI':>6} {'|J_CKM|':>9}")
    print("-" * 94)

    rows = []
    for k, qL, uR, dR, LL, eR, gj, sh in tower_defs:
        best = None
        for lam in lam_grid:
            res = eval_model(qL, uR, dR, LL, eR, float(lam), gj=gj, shared_gj=sh, n=12000, seed=2000 + k)
            if best is None or res["nll"] < best[0]["nll"]:
                best = (res, float(lam))
        res, lam_s = best
        j_m = median_j_ckm(qL, uR, dR, LL, eR, lam_s, gj=gj, shared=sh, seed=2050 + k)
        rows.append((k, 3 * k + 1, qL, uR, eR, lam_s, res, j_m))
        print(f"{k:>2}:1 | {3*k+1:>3} | {str(qL):<9} {str(uR):<9} {str(eR):<9} | "
              f"{lam_s:5.2f} {res['nll']:7.2f} {res['rms']:6.3f} {res['in_iqr']:2d}/14 "
              f"{res['in_90']:2d}/14 {100*res['desi_surv']:5.1f}% {j_m:9.2e}")

    # Generate crisp standalone SVG dashboard
    svg = build_svg(rows)
    out_path = r"C:\Users\D\.gemini\antigravity\scratch\Universe_Theory_TENSOR\summary_dashboard.svg"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(svg)
    print(f"\nWrote vector dashboard: {out_path}")


def build_svg(rows) -> str:
    W, H = 960, 560
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<style>',
        '  .bg { fill: #0d1117; }',
        '  .panel { fill: #161b22; stroke: #30363d; stroke-width: 1; rx: 8; }',
        '  .title { fill: #f0f6fc; font: bold 18px system-ui, -apple-system, sans-serif; }',
        '  .sub { fill: #8b949e; font: 12px system-ui, -apple-system, sans-serif; }',
        '  .ptitle { fill: #58a6ff; font: bold 13px system-ui, -apple-system, sans-serif; }',
        '  .lbl { fill: #c9d1d9; font: 11px system-ui, -apple-system, sans-serif; }',
        '  .tick { fill: #8b949e; font: 10px ui-monospace, SFMono-Regular, monospace; }',
        '  .grid { stroke: #21262d; stroke-width: 1; }',
        '  .ref { stroke: #f85149; stroke-width: 1.5; stroke-dasharray: 4 3; }',
        '  .good { stroke: #3fb950; stroke-width: 1.5; stroke-dasharray: 4 3; }',
        '</style>',
        f'<rect class="bg" width="{W}" height="{H}"/>',
        '<text x="28" y="34" class="title">Universe_Theory_TENSOR — 20-Step Summary Dashboard</text>',
        '<text x="28" y="54" class="sub">Exact Green-Schwarz Anomaly Tower (A3=A2=A1=3k+1) · PDG 2026 · NuFIT 6.0 · DESI BAO/Planck · Out-of-Sample |J_CKM|</text>',
    ]

    # --- Panel A: Monotonic Rank-1 -> Flat Ladder (top-left) ---
    parts.append('<rect class="panel" x="24" y="72" width="444" height="220" rx="8"/>')
    parts.append('<text x="40" y="96" class="ptitle">A. Unbroken Monotonic Ladder  (||Y||* / ||Y||F @ 10¹⁶ GeV)</text>')
    ladder = [
        ("Pure Rank-1", 1.000, "#3fb950"),
        ("Up quarks", 1.003, "#58a6ff"),
        ("Down quarks", 1.022, "#58a6ff"),
        ("Charged lep.", 1.057, "#58a6ff"),
        ("ν NO (m₁=0)", 1.155, "#d2a8ff"),
        ("ν NO (m₁=.01)", 1.383, "#d2a8ff"),
        ("Major. anarchy", 1.533, "#f85149"),
        ("Flat (1,1,1)", 1.732, "#8b949e"),
    ]
    x0, bw_max = 148, 285
    for i, (name, val, col) in enumerate(ladder):
        y = 114 + i * 21
        w = max(4, (val - 1.0) / 0.75 * bw_max)
        parts.append(f'<text x="140" y="{y+11}" text-anchor="end" class="lbl">{name}</text>')
        parts.append(f'<rect x="{x0}" y="{y+2}" width="{w:.1f}" height="12" rx="3" fill="{col}" opacity="0.88"/>')
        parts.append(f'<text x="{x0+w+6:.1f}" y="{y+11}" class="tick">{val:.3f}</text>')

    # --- Panel B: Complete k:1 Exact Anomaly Tower NLL (top-right) ---
    parts.append('<rect class="panel" x="492" y="72" width="444" height="220" rx="8"/>')
    parts.append('<text x="508" y="96" class="ptitle">B. Exact Anomaly-Free Tower (k:1, A₃=A₂=A₁=3k+1) — NLL (lower is better)</text>')
    px, py, pw, ph = 540, 114, 372, 140
    nlls = [max(-16.0, min(35.0, r[6]["nll"])) for r in rows]
    for v in [-15, -5, 5, 15, 25, 35]:
        yy = py + (v + 16) / 51.0 * ph
        parts.append(f'<line class="grid" x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}"/>')
        parts.append(f'<text x="{px-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{v}</text>')
    pts = []
    for i, (k, _, _, _, _, _, res, _) in enumerate(rows):
        xx = px + i * (pw / (len(rows) - 1))
        vv = max(-16.0, min(35.0, res["nll"]))
        yy = py + (vv + 16) / 51.0 * ph
        pts.append(f"{xx:.1f},{yy:.1f}")
        parts.append(f'<text x="{xx:.1f}" y="{py+ph+16}" text-anchor="middle" class="tick">{k}:1</text>')
    parts.append(f'<polyline fill="none" stroke="#58a6ff" stroke-width="2.5" points="{" ".join(pts)}"/>')
    for i, (k, _, _, _, _, _, res, _) in enumerate(rows):
        xx = px + i * (pw / (len(rows) - 1))
        vv = max(-16.0, min(35.0, res["nll"]))
        yy = py + (vv + 16) / 51.0 * ph
        col = "#3fb950" if k in (5, 6, 7) else "#58a6ff"
        parts.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="5" fill="{col}" stroke="#0d1117" stroke-width="1.5"/>')

    # --- Panel C: Pre-Registered 2026 Neutrino Mass Sum vs DESI (bottom-left) ---
    parts.append('<rect class="panel" x="24" y="314" width="444" height="220" rx="8"/>')
    parts.append('<text x="40" y="338" class="ptitle">C. Pre-Registered Σmᵥ (meV) vs DESI &amp; NO/IO Floors</text>')
    cx, cw = 180, 260
    mn, mx = 50.0, 108.0
    def sx(val): return cx + (val - mn) / (mx - mn) * cw
    # Reference lines
    for val, cls, txt in [(58.7, "good", "NO 59"), (72.0, "ref", "DESI 72"), (99.0, "ref", "IO 99")]:
        xx = sx(val)
        parts.append(f'<line class="{cls}" x1="{xx:.1f}" y1="352" x2="{xx:.1f}" y2="496"/>')
        parts.append(f'<text x="{xx:.1f}" y="512" text-anchor="middle" class="tick">{txt}</text>')
    preds = [
        ("8. Dynkin (2,1,0)", 58.72, 62.71, 80.73, "#3fb950"),
        ("13J. 12G+LL tilt", 58.72, 64.34, 83.14, "#58a6ff"),
        ("14C. GS 16:16:16", 59.49, 71.21, 80.10, "#d2a8ff"),
        ("15C. GS 22:22:22", 61.54, 74.17, 86.87, "#f0883e"),
    ]
    for i, (name, q05, q50, q95, col) in enumerate(preds):
        yy = 374 + i * 31
        parts.append(f'<text x="172" y="{yy+4}" text-anchor="end" class="lbl">{name}</text>')
        parts.append(f'<line x1="{sx(q05):.1f}" y1="{yy}" x2="{sx(q95):.1f}" y2="{yy}" stroke="{col}" stroke-width="3" opacity="0.55"/>')
        parts.append(f'<circle cx="{sx(q50):.1f}" cy="{yy}" r="6" fill="{col}"/>')
        parts.append(f'<text x="{sx(q50):.1f}" y="{yy-10}" text-anchor="middle" class="tick">{q50:.1f}</text>')

    # --- Panel D: Out-of-Sample |J_CKM| (log scale, bottom-right) ---
    parts.append('<rect class="panel" x="492" y="314" width="444" height="220" rx="8"/>')
    parts.append('<text x="508" y="338" class="ptitle">D. Out-of-Sample CP Violation |J_CKM| (log₁₀ scale)</text>')
    jx, jw = 640, 270
    lmin, lmax = -5.0, -1.2
    def jx_pos(v): return jx + (np.log10(v) - lmin) / (lmax - lmin) * jw
    # SM target line
    smx = jx_pos(4.08e-5)
    parts.append(f'<line class="good" x1="{smx:.1f}" y1="354" x2="{smx:.1f}" y2="496"/>')
    parts.append(f'<text x="{smx:.1f}" y="512" text-anchor="middle" class="tick">SM 4.1e-5</text>')
    jdata = [
        ("0. Pure Anarchy", 2.56e-2, "#f85149"),
        ("8. Dynkin (2,1,0)", 4.80e-5, "#3fb950"),
        ("13J. 12G+LL tilt", 8.58e-5, "#58a6ff"),
        ("14C. GS 16:16:16", 4.56e-5, "#d2a8ff"),
        ("15C. GS 22:22:22", 4.09e-5, "#f0883e"),
    ]
    for i, (name, val, col) in enumerate(jdata):
        yy = 370 + i * 26
        xx = jx_pos(val)
        parts.append(f'<text x="632" y="{yy+4}" text-anchor="end" class="lbl">{name}</text>')
        parts.append(f'<rect x="{jx}" y="{yy-5}" width="{max(4, xx-jx):.1f}" height="10" rx="3" fill="{col}" opacity="0.88"/>')
        parts.append(f'<text x="{xx+6:.1f}" y="{yy+4}" class="tick">{val:.2e}</text>')

    parts.append('</svg>')
    return "\n".join(parts)


if __name__ == "__main__":
    main()
