"""Write the two docs diagrams (pipeline.svg, bc_quarter.svg) into the given directory."""
import math
import random
import sys
from pathlib import Path

OUT = Path(sys.argv[1])

STYLE = """<style>
.dg text { font-family: -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; font-size: 13px; fill: var(--fg, #1f2328); }
.dg .mono { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; }
.dg .tool { font-size: 15px; font-weight: 600; fill: var(--head, #1f2328); }
.dg .muted { fill: var(--muted, #59636e); }
.dg .small { font-size: 12px; }
.dg .sec { fill: var(--sec, #8a5a00); }
.dg .key { fill: var(--key, #1b6e78); }
.dg .box { fill: var(--side, #f6f8fa); stroke: var(--line, #d1d9e0); stroke-width: 1.5; }
.dg .frame { fill: none; stroke: var(--line, #d1d9e0); stroke-width: 1.5; stroke-dasharray: 6 4; }
.dg .edge { fill: none; stroke: var(--muted, #59636e); stroke-width: 1.5; }
.dg .patch { fill: none; stroke-width: 4; stroke-linecap: round; }
.dg .dom { fill: var(--side, #f6f8fa); stroke: none; }
.dg .lead { fill: none; stroke: var(--line, #d1d9e0); stroke-width: 1; }
.dg .head { fill: var(--muted, #59636e); }
.dg .bead { fill: var(--muted, #59636e); opacity: 0.55; }
</style>"""

MARKER = ('<defs><marker id="{id}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" '
          'markerHeight="7" orient="auto-start-reverse"><path class="head" d="M0,0 L10,5 L0,10 z"/>'
          '</marker></defs>')


def svg(w, h, label, body, mid, y0=0):
    return (f'<svg class="dg" xmlns="http://www.w3.org/2000/svg" viewBox="0 {y0} {w} {h}" '
            f'role="img" aria-label="{label}">\n{STYLE}\n{MARKER.format(id=mid)}\n{body}\n</svg>\n')


def text(x, y, s, cls="", anchor="start"):
    c = f' class="{cls}"' if cls else ""
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}"{c}>{s}</text>'


def pipeline():
    steps = [  # tool, description lines, output files
        ("validate", ["check the case"], ["problems, with", "their line"]),
        ("build", ["the slots the", "case needs"], ["build/install/", "&lt;name&gt;/bin"]),
        ("rflumap", ["split the grid", "into N × n regions"], ["&lt;case&gt;.map", "rflumap.log"]),
        ("rflupart", ["write the", "region grids"], ["rflupart.log"]),
        ("rfluinit", ["write the", "initial flow"], ["rfluinit.log"]),
        ("rflump", ["the simulation,", "N × n ranks"], ["restart_data/", "&lt;case&gt;.&lt;job&gt;.out"]),
        ("rflupost", ["convert for", "ParaView"], ["post/", "collection.pvd"]),
    ]
    bw, gap, x0, by, bh = 118, 22, 12, 112, 84
    xs = [x0 + i * (bw + gap) for i in range(len(steps))]
    out = []
    # case directory
    out.append(text(12, 26, "Case directory", "muted"))
    files = ["&lt;case&gt;.inp", "&lt;case&gt;.bc", "&lt;case&gt;.hyb.asc", "points.dat"]
    out.append(text(118, 26, "&#160;&#160;&#160; ".join(files), "mono"))
    out.append(f'<path class="edge" d="M{xs[0] + bw / 2},36 V{by - 2}" marker-end="url(#ap)"/>')
    # groups
    gA = (xs[0] - 8, xs[4] + bw + 8)
    gB = (xs[5] - 8, xs[6] + bw + 8)
    for (a, b), lab, cmd in [(gA, "Login node", "./rocflu.sh run"), (gB, "Slurm job", "&lt;case&gt;.sbatch")]:
        out.append(f'<rect class="frame" x="{a}" y="62" width="{b - a}" height="230" rx="10"/>')
        out.append(f'<text x="{a + 12}" y="282"><tspan class="muted">{lab}</tspan>'
                   f'<tspan dx="8" class="mono">{cmd}</tspan></text>')
    # boxes
    for i, (tool, desc, outs) in enumerate(steps):
        x, cx = xs[i], xs[i] + bw / 2
        out.append(f'<rect class="box" x="{x}" y="{by}" width="{bw}" height="{bh}" rx="6"/>')
        out.append(text(cx, by + 26, tool, "mono tool", "middle"))
        for k, line in enumerate(desc):
            out.append(text(cx, by + 48 + 16 * k, line, "", "middle"))
        for k, f in enumerate(outs):
            out.append(text(cx, by + bh + 24 + 16 * k, f, "mono small muted", "middle"))
        if i < len(steps) - 1:
            out.append(f'<path class="edge" d="M{x + bw + 2},{by + bh / 2} H{xs[i + 1] - 2}" '
                       'marker-end="url(#ap)"/>')
    # stamp bracket under rflumap..rfluinit
    a, b, y = xs[2] + 6, xs[4] + bw - 6, 262
    out.append(f'<path class="lead" d="M{a},{y - 6} V{y} H{b} V{y - 6}"/>')
    out.append(text((a + b) / 2, y + 18, "skipped when already done (.rocflu_pre.stamp)", "small muted", "middle"))
    # options below the groups
    out.append(f'<text x="{gA[1]}" y="318" text-anchor="end" class="small muted">'
               f'<tspan class="mono">-t pre_process</tspan> stops here</text>')
    out.append(f'<text x="{gB[1]}" y="318" text-anchor="end" class="small muted">'
               f'<tspan class="mono">--no-post</tspan> skips rflupost</text>')
    w = xs[6] + bw + 12
    return svg(w, 330, "Steps of rocflu.sh run: validate, build, rflumap, rflupart and rfluinit on the "
               "login node, then rflump and rflupost in the Slurm job", "\n".join(out), "ap")


def bc_quarter():
    ox, oy, ri, ro = 300, 400, 62, 300
    pt = lambda r, deg: (ox + r * math.cos(math.radians(deg)), oy - r * math.sin(math.radians(deg)))
    out = []
    # domain
    out.append(f'<path class="dom" d="M{ox + ri},{oy} H{ox + ro} A{ro},{ro} 0 0 0 {ox},{oy - ro} '
               f'V{oy - ri} A{ri},{ri} 0 0 1 {ox + ri},{oy} z"/>')
    # particle bed: a thin annulus of beads
    rng = random.Random(3)
    for _ in range(520):
        r = math.sqrt(rng.uniform(118 ** 2, 158 ** 2))
        x, y = pt(r, rng.uniform(1.5, 88.5))
        out.append(f'<circle class="bead" cx="{x:.1f}" cy="{y:.1f}" r="1.8"/>')
    # patches, coloured by role
    out.append(f'<path class="patch" style="stroke: var(--head, #1f2328)" d="M{ox + ri},{oy} '
               f'A{ri},{ri} 0 0 0 {ox},{oy - ri}"/>')
    out.append(f'<path class="patch" style="stroke: var(--head, #1f2328)" d="M{ox + ro},{oy} '
               f'A{ro},{ro} 0 0 0 {ox},{oy - ro}"/>')
    out.append(f'<path class="patch" style="stroke: var(--head, #1f2328); stroke-dasharray: 14 7; stroke-linecap: butt" d="M{ox + ri},{oy} H{ox + ro}"/>')
    out.append(f'<path class="patch" style="stroke: var(--head, #1f2328); stroke-dasharray: 14 7; stroke-linecap: butt" d="M{ox},{oy - ri} V{oy - ro}"/>')
    # inflow arrows, along the inward face normals (NORMAL 1)
    for d in (15, 45, 75):
        a, b = pt(ri + 6, d), pt(ri + 34, d)
        out.append(f'<path class="edge" d="M{a[0]:.1f},{a[1]:.1f} L{b[0]:.1f},{b[1]:.1f}" marker-end="url(#ab)"/>')
    # rotation that takes patch 4 onto patch 3
    a, b = pt(218, 84), pt(218, 6)
    out.append(f'<path class="edge" style="stroke-dasharray: 5 4" d="M{a[0]:.1f},{a[1]:.1f} '
               f'A218,218 0 0 1 {b[0]:.1f},{b[1]:.1f}" marker-end="url(#ab)"/>')
    m = pt(232, 45)
    out.append(text(m[0] + 4, m[1] - 4, "−90° about z", "small muted"))
    # axes
    out.append(f'<path class="edge" d="M{ox},{oy} H{ox - 2}"/>')
    out.append(f'<circle cx="{ox}" cy="{oy}" r="3" class="head"/>')
    out.append(text(ox - 8, oy + 18, "z axis", "small muted", "end"))

    def label(anchor_pt, tx, ty, num, sec, keys, align="start"):
        out.append(f'<path class="lead" d="M{anchor_pt[0]:.1f},{anchor_pt[1]:.1f} L{tx - (6 if align == "start" else -6):.1f},{ty - 4:.1f}"/>')
        out.append(f'<text x="{tx}" y="{ty}" text-anchor="{align}"><tspan class="muted">patch {num}</tspan>'
                   f'<tspan dx="6" class="mono sec"># {sec}</tspan></text>')
        out.append(f'<text x="{tx}" y="{ty + 18}" text-anchor="{align}" class="mono small">{keys}</text>')

    label(pt(ri, 60), 285, 445, 1, "BC_INFLOW_TOTANG",
          '<tspan class="key">PTOT</tspan> <tspan class="key">TTOT</tspan> <tspan class="key">NORMAL</tspan> 1', "end")
    label(pt(ro, 30), 630, 210, 2, "BC_OUTFLOW", '<tspan class="key">TYPE</tspan> 0')
    label(pt(ro * 0.78, 0), 520, 440, 3, "BC_PERIODIC",
          '<tspan class="key">RELPATCH</tspan> 4 4&#160;&#160; <tspan class="key">ANGLE</tspan> -90.0&#160;&#160; <tspan class="key">AXIS</tspan> 3')
    label(pt(ro * 0.78, 90), 250, 70, 4, "BC_PERIODIC",
          '<tspan class="key">RELPATCH</tspan> 3 3&#160;&#160; <tspan class="key">ANGLE</tspan> 90.0&#160;&#160; <tspan class="key">AXIS</tspan> 3', "end")
    out.append(f'<text x="630" y="330"><tspan class="muted">patches 5, 6</tspan>'
               f'<tspan dx="6" class="mono sec"># BC_VIRTUAL</tspan></text>')
    out.append(text(630, 348, "the two z faces of a 2D mesh", "small muted"))
    out.append(text(630, 380, "dots: a particle bed, for scale", "small muted"))
    return svg(840, 425, "Quarter cylinder with its five patch sections: reservoir inflow on the inner arc, "
               "outflow on the outer arc, a periodic pair on the two flat sides, virtual z faces",
               "\n".join(out), "ab", y0=48)


(OUT / "pipeline.svg").write_text(pipeline())
(OUT / "bc_quarter.svg").write_text(bc_quarter())
