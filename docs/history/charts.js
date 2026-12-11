// The history chart of the home page: changes per year since 2001. Drag across
// years to zoom in; "Reset zoom" shows them all again.
(() => {
  const script = document.getElementById("legacy-data");
  if (!script) return;
  const { years: all, gaps, groups, centers, events } = JSON.parse(script.textContent);
  const fig = document.querySelector(".legacy"), svg = fig.querySelector("svg");
  const tip = fig.querySelector(".legacy-tip"), reset = fig.querySelector(".legacy-reset");
  const NS = "http://www.w3.org/2000/svg";
  const el = (tag, attrs, parent = svg) => {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    parent.append(e);
    return e;
  };
  const esc = s => s.replace(/[<>&]/g, c => ({ "<": "&lt;", ">": "&gt;", "&": "&amp;" })[c]);
  const W = 880, H = 490, L = 44, R = 8, T = 176, B = 110, AX = H - B, RAIL = AX + 34;
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  const gap = d => gaps.includes(d.y);
  const lastLog = Math.min(...gaps) - 1, firstGit = Math.max(...gaps) + 1;
  let years, slot, x, xd, hits = [];

  function draw(first, last) {
    svg.replaceChildren();
    tip.hidden = true;
    years = all.filter(d => d.y >= first && d.y <= last);
    reset.hidden = first === all[0].y && last === all.at(-1).y;
    const top = Math.max(...years.map(d => d.n), ...years.map(d => d.p), 1);
    const step = [10, 20, 50, 100, 200, 500, 1000].find(s => top / s <= 4.5);
    const max = Math.ceil(top / step) * step;
    slot = (W - L - R) / years.length;
    x = i => L + i * slot + slot / 2;
    xd = t => x(0) + (t - first - 0.5) * slot;
    const y = n => AX - n / max * (AX - T), x0 = L, x1 = W - R;
    const clip = (a, b) => [Math.max(xd(a), x0), Math.min(b == null ? x1 : xd(b), x1)];
    const inside = t => t >= first && t < last + 1;

    // where the group is, research centers, grid, eras, years
    groups.forEach(([a, b, name], k) => {
      const [g0, g1] = clip(a, b);
      if (g1 <= g0) return;
      el("rect", { class: "inst" + (k ? "" : " first"), x: g0 + 1, y: 34, width: g1 - g0 - 2, height: 18, rx: 3 });
      const label = el("text", { class: "instl", x: g0 + 7, y: 47 });
      label.textContent = name;
      if (label.getComputedTextLength() > g1 - g0 - 12) label.remove();
      if (k && inside(a)) el("line", { class: "move", x1: xd(a), x2: xd(a), y1: 52, y2: AX });
    });
    for (const [a, b, ext, name] of centers) {
      const [c0, c1] = clip(a, b), [e0, e1] = ext ? clip(b, ext) : [0, 0];
      if (c1 > c0) {
        el("rect", { class: "band", x: c0, y: T - 14, width: c1 - c0, height: AX - T + 14 });
        el("rect", { class: "bandtop", x: c0, y: T - 14, width: c1 - c0, height: 3 });
      }
      if (e1 > e0) {
        el("rect", { class: "band ext", x: e0, y: T - 14, width: e1 - e0, height: AX - T + 14 });
        el("rect", { class: "bandtop ext", x: e0, y: T - 14, width: e1 - e0, height: 3 });
      }
      const s0 = Math.min(c0, e1 > e0 ? e0 : c0), s1 = Math.max(c1, e1);
      if (s1 <= s0) continue;
      const right = s0 + 90 > x1;
      el("text", { class: "bandl", x: right ? s1 : s0, y: T - 20, "text-anchor": right ? "end" : "start" }).textContent = name;
    }
    for (let v = 0; v <= max; v += step) {
      el("line", { class: "grid", x1: x0, x2: x1, y1: y(v), y2: y(v) });
      el("text", { x: L - 8, y: y(v) + 4, "text-anchor": "end" }).textContent = v;
    }
    for (const [a, b, label] of [[all[0].y, lastLog, "Revision logs in the source"], [firstGit, all.at(-1).y, "Git"]]) {
      const e0 = Math.max(a, first), e1 = Math.min(b, last);
      if (e1 < e0) continue;
      const g = el("g", { class: "era" }), l0 = x(e0 - first) - slot / 2 + 2, l1 = x(e1 - first) + slot / 2 - 2;
      el("line", { x1: l0, x2: l1, y1: 22, y2: 22 }, g);
      el("line", { x1: l0, x2: l0, y1: 18, y2: 26 }, g);
      el("line", { x1: l1, x2: l1, y1: 18, y2: 26 }, g);
      el("text", { x: l0, y: 14 }, g).textContent = label;
    }
    const every = years.length > 12 ? 5 : years.length > 6 ? 2 : 1;
    years.forEach((d, i) => { if (d.y % every === 0 || i === 0 || i === years.length - 1)
      el("text", { x: x(i), y: AX + 18, "text-anchor": "middle" }).textContent = d.y; });

    // events: Rocflu and ppiclF above the plot, computing on a rail below the years
    el("line", { class: "grid", x1: x0, x2: x1, y1: RAIL, y2: RAIL });
    const placer = (below, rows) => {
      const placed = [];
      const clash = (r, a, b, px) => a < x0 || b > x1 || placed.some(p =>
        (p.r === r && a < p.b + 6 && b > p.a - 6) ||
        (!below && p.r > r && px >= p.a - 3 && px <= p.b + 3) ||
        (!below && p.r < r && p.px >= a - 3 && p.px <= b + 3));
      return (px, w) => {
        for (let r = 0; r < rows; r++)
          for (const left of [false, true]) {
            const a = left ? px + 4 - w : px - 4, b = left ? px + 4 : px + w;
            if (!clash(r, a, b, px)) { const spot = { r, a, b, px, left }; placed.push(spot); return spot; }
          }
        return null;
      };
    };
    const above = placer(false, 6), under = placer(true, 4);
    const world = e => e[1] === "world";
    const order = events.filter(e => inside(e[0]))
      .sort((p, q) => world(p) - world(q) || (world(p) ? p[0] - q[0] : q[0] - p[0]));
    for (const [t, kind, label] of order) {
      const px = xd(t), low = kind === "world";
      el("circle", { class: "evd " + kind, cx: px, cy: low ? RAIL : AX, r: 3.5 });
      if (!label) continue;
      const probe = el("text", { class: "evl " + kind, x: 0, y: -50 });
      probe.textContent = label;
      const w = probe.getComputedTextLength() + 2;
      probe.remove();
      const spot = (low ? under : above)(px, w);
      if (!spot) continue;
      const ly = low ? RAIL + 18 + spot.r * 14 : 70 + spot.r * 15;
      if (!low) el("line", { class: "ev " + kind, x1: px, x2: px, y1: ly + 3, y2: AX });
      const tx = low ? (spot.left ? px + 4 : px - 4) : (spot.left ? px - 4 : px + 4);
      el("text", { class: "evl " + kind, x: tx, y: ly, "text-anchor": spot.left ? "end" : "start" }).textContent = label;
    }

    // Rocflu and ppiclF
    const path = pts => pts.map(([i, n], k) => `${k ? "L" : "M"}${x(i).toFixed(1)},${y(n).toFixed(1)}`).join("");
    let line = "", area = "", run = [];
    const flush = () => { if (run.length) { const p = path(run); line += p;
      area += `${p}L${x(run.at(-1)[0])},${y(0)}L${x(run[0][0])},${y(0)}Z`; run = []; } };
    years.forEach((d, i) => { if (gap(d)) flush(); else run.push([i, d.n]); });
    flush();
    el("path", { class: "area", d: area });
    el("path", { class: "line rocflu", d: line });
    const pi = years.map((d, i) => [i, d.p]).filter(([i, p]) => p || years[i - 1]?.p || years[i + 1]?.p);
    if (pi.length) el("path", { class: "line ppiclf", d: path(pi) });
    const peak = key => years.reduce((b, d, i) => (d[key] > years[b][key] ? i : b), 0);
    const ip = peak("p"), ir = peak("n");
    if (years[ip].p) el("text", { class: "series", x: x(ip) + 8, y: y(years[ip].p) - 4 }).textContent = "ppiclF";
    if (years[ir].n) el("text", { class: "series", x: x(ir) + 10, y: y(years[ir].n) - 2 }).textContent = "Rocflu";
    const pts = years.map((d, i) => [
      gap(d) ? null : el("circle", { class: "pt rocflu", cx: x(i), cy: y(d.n), r: 4 }),
      d.p ? el("circle", { class: "pt ppiclf", cx: x(i), cy: y(d.p), r: 4 }) : null]);

    // hover: the year's numbers, events and people
    hits = years.map((d, i) => {
      const hit = el("rect", { class: "hit", x: x(i) - slot / 2, y: T - 14, width: slot, height: AX - T + 14 });
      hit.addEventListener("pointerenter", () => {
        if (drag) return;
        pts.forEach((p, j) => p.forEach(c => c?.classList.toggle("on", j === i)));
        const parts = [gap(d) ? "no Rocflu record" : `Rocflu ${d.n} changes`];
        if (d.p) parts.push(`ppiclF ${d.p} commits`);
        const ev = [...centers.filter(c => d.y >= Math.floor(c[0]) && d.y <= (c[2] ?? c[1] ?? 1e4) - (c[2] || c[1] ? 1 : 0))
                       .map(c => ["center", c[4]]),
                    ...events.filter(e => Math.floor(e[0]) === d.y).map(e => [e[1], e[3]])];
        const who = [...d.who, ...d.pwho].sort((a, b) => b[1] - a[1]).slice(0, 4);
        tip.innerHTML = `<div><strong>${d.y}</strong> <span class="d">· ${parts.join(" · ")}</span></div>` +
          (ev.length ? `<ul>${ev.map(([k, t]) => `<li class="${k}">${esc(t)}</li>`).join("")}</ul>` : "") +
          (who.length ? `<table>${who.map(([a, n]) => `<tr><td>${esc(a)}</td><td class="n">${n}</td></tr>`).join("")}</table>` : "");
        tip.hidden = false;
        const box = svg.getBoundingClientRect(), fb = fig.getBoundingClientRect(), s = box.width / W;
        const cx = box.left - fb.left + x(i) * s, right = cx + 14;
        tip.style.left = (right + tip.offsetWidth <= fig.clientWidth ? right : Math.max(0, cx - 14 - tip.offsetWidth)) + "px";
        tip.style.top = (box.top - fb.top + T * s) + "px";
      });
      return hit;
    });
    svg.onpointerleave = () => { tip.hidden = true; pts.forEach(p => p.forEach(c => c?.classList.remove("on"))); };
  }

  // zoom: drag across years, at least two
  let drag = null;
  const yearAt = ev => {
    const box = svg.getBoundingClientRect(), px = (ev.clientX - box.left) * W / box.width;
    return Math.min(years.length - 1, Math.max(0, Math.floor((px - L) / slot)));
  };
  svg.addEventListener("pointerdown", ev => {
    if (ev.button !== 0) return;
    drag = { from: yearAt(ev), rect: el("rect", { class: "select", y: T - 14, height: AX - T + 14 }) };
    svg.setPointerCapture(ev.pointerId);
    tip.hidden = true;
    ev.preventDefault();
  });
  svg.addEventListener("pointermove", ev => {
    if (!drag) return;
    const to = yearAt(ev), a = Math.min(drag.from, to), b = Math.max(drag.from, to);
    drag.to = to;
    drag.rect.setAttribute("x", x(a) - slot / 2);
    drag.rect.setAttribute("width", (b - a + 1) * slot);
  });
  svg.addEventListener("pointerup", () => {
    if (!drag) return;
    const to = drag.to ?? drag.from, a = Math.min(drag.from, to), b = Math.max(drag.from, to);
    drag.rect.remove();
    drag = null;
    if (b > a) draw(years[a].y, years[b].y);
  });
  reset.addEventListener("click", () => draw(all[0].y, all.at(-1).y));
  draw(all[0].y, all.at(-1).y);
})();
