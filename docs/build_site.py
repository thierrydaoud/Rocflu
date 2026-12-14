#!/usr/bin/env python3
"""Build the documentation website from docs/*.md and tests/README.md.

    python3 docs/build_site.py

writes docs/site/index.html and one page per Markdown file, with a sidebar
listing the pages and the sections of the current page. The figures and the
manual are copied into docs/site/, so the directory is the whole website (it is
what .github/workflows/docs.yml publishes on GitHub Pages); links to other files
of the repository point at them on GitHub. The Markdown files stay the source:
re-run the script after editing them. Needs the Python package 'markdown'
(pip install --user markdown).

Text is coloured by what it is, the same in prose, tables and code: headings
(--head), input-file section names such as `# PICL` or `BC_OUTFLOW` (--sec),
input keys such as `QSFORCE` (--key), comments (--muted) and links (--link,
nothing else is blue). Code blocks are coloured by their language: ```inp
for input-file examples, ```bash for shell ('#' starts a comment), ```text
and ```python stay plain. A key is any name used as a key in an ```inp
example or listed in a table column headed 'Key...' or 'Required'; a name
used nowhere else stays plain. A name that is both (MATERIAL, TIMESTEP) is a
section when written `# NAME`, a key otherwise. The history chart adds three
roles of its own: --rocflu, --ppiclf (the two codes) and --center (research
centers). docs/lint_docs.py checks the style rules the pages follow.

The home page shows the changes per year since 2001 (docs/history/charts.js):
Rocflu's commits from git, the rest from docs/history/history.json (written
by docs/history/extract.py), the events, centers and names from
docs/history/events.json.
"""

import html
import json
import os
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import markdown
import markdown.extensions.toc

DOCS = Path(__file__).resolve().parent
SITE = DOCS / "site"
HISTORY = DOCS / "history"
REPO = DOCS.parent
GITHUB = "https://github.com/thierrydaoud/Rocflu/blob"

# Pages in sidebar order: (Markdown file relative to docs/, generated page,
# short title for the sidebar).
PAGES = [
    ("News.md", "News.html", "News"),
    ("GettingStarted.md", "GettingStarted.html", "Getting started"),
    ("Running.md", "Running.html", "Running a simulation"),
    ("InputFile.md", "InputFile.html", "Input file"),
    ("BoundaryConditions.md", "BoundaryConditions.html", "Boundary conditions"),
    ("Improvements.md", "Improvements.html", "Recent improvements and fixes"),
    ("../tests/README.md", "tests.html", "Regression tests"),
]

TOP_ITEM = re.compile(r"^([-*+]|\d+\.) ")
FENCE = re.compile(r"^\s*(```|~~~)")
NAME = r"[A-Z][A-Z0-9_]*"
HEADER = re.compile(rf"#( {NAME})?")
NEWS_ITEM = re.compile(r"<li><strong>(\d{4}-\d{2}-\d{2})</strong> — (.*?)</li>", re.S)
HOME_NEWS = 6


def indent_of(line):
    return len(line) - len(line.lstrip(" "))


def normalise(text):
    """Adapt GitHub-style Markdown to Python-Markdown.

    Python-Markdown keeps a line inside a list item only under a 4-space indent
    and starts a list only after a blank line; the docs indent list content
    (nested items, tables, paragraphs, code) by 2 and start lists straight after
    a paragraph line. Inside a list, indents are doubled; code inside a fence is
    shifted with its fence so its own indentation is kept.
    """
    lines, in_fence, in_list, loose, shift, previous = [], False, False, False, 0, ""
    for line in text.splitlines():
        if in_fence:
            if line.strip():
                line = " " * shift + line
            if FENCE.match(line):
                in_fence = False
        else:
            if not line.strip():
                loose = in_list
            elif not line.startswith(" "):
                if TOP_ITEM.match(line):
                    # A list item after a paragraph line, or after an item that
                    # holds blank lines, needs a blank line before it.
                    if previous.strip() and (loose or not in_list):
                        lines.append("")
                    loose = loose and in_list
                    in_list = True
                else:
                    in_list = loose = False
            shift = indent_of(line) if in_list and line.startswith(" ") else 0
            line = " " * shift + line
            in_fence = bool(FENCE.match(line))
        lines.append(line)
        previous = line
    return "\n".join(lines) + "\n"


def slugify(value, separator):
    """GitHub's heading anchors, so the docs' own #links keep working."""
    value = html.unescape(value).strip().lower()
    value = re.sub(r"[^\w\- ]", "", value)
    return value.replace(" ", separator)


def unique(id, ids, counters=None):
    """GitHub's anchors for repeated headings: name, name-1, name-2, ..."""
    base, count = id, 0
    while id in ids:
        count += 1
        id = f"{base}-{count}"
    ids.add(id)
    return id


markdown.extensions.toc.unique = unique


def branch():
    """The branch the links to repository files point at on GitHub."""
    name = os.environ.get("GITHUB_REF_NAME")
    if not name:
        name = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--abbrev-ref", "HEAD"],
                              capture_output=True, text=True).stdout.strip()
    return name if name and name != "HEAD" else "main"


def updated():
    """Date of the latest commit, for the page footer; empty outside a git checkout."""
    stamp = subprocess.run(["git", "-C", str(REPO), "log", "-1", "--format=%cs"],
                           capture_output=True, text=True).stdout.strip()
    if not stamp:
        return ""
    return "Last updated: " + datetime.strptime(stamp, "%Y-%m-%d").strftime("%B %-d, %Y")


def asset(file):
    """Copy a file of docs/ (a figure, the manual) into the site; its path there."""
    relative = Path(file).relative_to(DOCS)
    (SITE / relative).parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(file, SITE / relative)
    return relative.as_posix()


def rewrite_links(body, source):
    """Point links to the Markdown pages at the generated pages, files of docs/
    at their copy in the site, and other files of the repository at GitHub."""
    pages = {os.path.normpath(DOCS / md): page for md, page, _ in PAGES}
    here = (DOCS / source).parent

    def link(match):
        attr, target = match.group(1), match.group(2)
        path, _, anchor = target.partition("#")
        if re.match(r"^[a-z]+:|^#", target):
            return match.group(0)
        file = os.path.normpath(here / path)
        if file in pages:
            target = pages[file] + ("#" + anchor if anchor else "")
        elif Path(file).is_relative_to(DOCS):
            target = asset(file)
        else:
            target = (f"{GITHUB}/{branch()}/{Path(file).relative_to(REPO).as_posix()}"
                      + ("#" + anchor if anchor else ""))
        return f'{attr}="{target}"'

    return re.sub(r'(href|src)="([^"]*)"', link, body)


def drop_contents(body):
    """Remove each page's hand-written 'Contents' list; the sidebar replaces it."""
    return re.sub(r'<h2 id="contents">Contents</h2>\s*<ul>.*?</ul>\s*(?=<h[12])',
                  "", body, count=1, flags=re.S)


def inline_svgs(body):
    """Put SVG figures into the page itself, so they take the page colours."""
    def figure(match):
        return '<figure class="diagram">' + (SITE / match.group(1)).read_text() + "</figure>"
    return re.sub(r'<p><img alt="[^"]*" src="([^"]+\.svg)" /></p>', figure, body)


def render(text, source):
    md = markdown.Markdown(
        extensions=["tables", "fenced_code", "toc", "sane_lists"],
        extension_configs={"toc": {"slugify": slugify, "toc_depth": "2-3"}},
    )
    body = md.convert(normalise(text))
    return inline_svgs(drop_contents(rewrite_links(body, source))), md.toc_tokens


def input_names(bodies):
    """Section names and keys of the input files, as the pages use them."""
    sections, keys = set(), set()
    for body in bodies:
        sections.update(re.findall(rf"<code># ({NAME})</code>", body))
        for block in re.findall(r'<pre><code class="language-inp">(.*?)</code></pre>', body, re.S):
            for line in block.split("\n"):
                if line.startswith("# "):
                    sections.update(re.findall(rf"# ({NAME})", line))
                else:
                    keys.update(re.findall(rf"^({NAME})\s", line))
        for table in re.findall(r"<table>.*?</table>", body, re.S):
            heads = re.findall(r"<th[^>]*>(.*?)</th>", table)
            columns = [i for i, h in enumerate(heads) if h.startswith("Key") or h == "Required"]
            for row in re.findall(r"<tr>(.*?)</tr>", table, re.S):
                cells = re.findall(r"<td[^>]*>(.*?)</td>", row, re.S)
                for i in columns:
                    if i < len(cells):
                        keys.update(re.findall(rf"<code>({NAME})", cells[i]))
    sections.discard("NAME")
    return sections, keys


def span(role, text):
    return f'<span class="{role}">{text}</span>' if text else ""


def deck_line(line):
    """Colour one line of an input-file example."""
    code, comment = re.fullmatch(r"(.*?)((?<!\S)!.*)?", line).groups()
    if code.startswith("#"):
        if all(HEADER.fullmatch(part) for part in re.split(r"\s{2,}", code.strip())):
            code = HEADER.sub(lambda m: span("sec", m.group(0)), code)
        return code + span("cmt", comment)
    code, note = re.fullmatch(r"(.*?)((?<=\s\s)#.*)?", code).groups()
    code = re.sub(rf"^{NAME}(?=\s)", lambda m: span("key", m.group(0)), code)
    return code + span("cmt", note) + span("cmt", comment)


def colour(body, sections, keys):
    """Mark section names, keys and comments in code blocks and inline code."""
    def block(match):
        if "language-bash" in match.group(1):
            lines = [re.sub(r"(^|\s)(#.*)$", lambda m: m.group(1) + span("cmt", m.group(2)), line)
                     for line in match.group(2).split("\n")]
        elif "language-inp" in match.group(1):
            lines = [deck_line(line) for line in match.group(2).split("\n")]
        else:
            return match.group(0)
        return match.group(1) + "\n".join(lines) + "</code></pre>"

    def inline(match):
        text = match.group(1)
        name = text.removeprefix("# ")
        if text.startswith("# ") and name in sections:
            return f'<code class="sec">{text}</code>'
        if re.fullmatch(rf"{NAME}( +-?[\d.]+)?", text) and text.split()[0] in keys:
            return f'<code class="key">{text}</code>'
        if name in sections or re.fullmatch(r"T?BC_[A-Z_]+", name):
            return f'<code class="sec">{text}</code>'
        return match.group(0)

    parts = re.split(r"(<pre><code[^>]*>.*?</code></pre>)", body, flags=re.S)
    return "".join(re.sub(r"(<pre><code[^>]*>)(.*?)</code></pre>", block, p, flags=re.S)
                   if p.startswith("<pre>") else re.sub(r"<code>([^<]*)</code>", inline, p)
                   for p in parts)


def news_rows(body):
    """The News page's entries as dated rows, and the page with them in place."""
    rows = [f'<li><span class="date">{date}</span><span>{text}</span></li>'
            for date, text in NEWS_ITEM.findall(body)]
    body = re.sub(r"<ul>\s*<li><strong>\d.*?</ul>", f'<ul class="news">{"".join(rows)}</ul>',
                  body, count=1, flags=re.S)
    return body, rows


def history():
    """Data of the history chart: Rocflu's commits from git, the stored history
    and the events. Returns the years, the years with no Rocflu record and the
    events."""
    events = json.loads((HISTORY / "events.json").read_text())
    stored = json.loads((HISTORY / "history.json").read_text())
    names = events["names"]
    log = subprocess.run(["git", "log", "--format=%aI%x1f%an"], cwd=REPO,
                         capture_output=True, text=True, check=True).stdout
    days = defaultdict(Counter)
    for day, authors in stored["repos"].items():
        days[day].update(authors)
    for line in log.splitlines():
        stamp, author = line.split("\x1f")
        day = datetime.fromisoformat(stamp).astimezone(timezone.utc).strftime("%Y-%m-%d")
        days[day][names.get(author, author)] += 1
    rocflu = defaultdict(Counter)
    for year, authors in stored["logs"].items():
        rocflu[int(year)].update(authors)
    for day, authors in days.items():
        rocflu[int(day[:4])].update(authors)
    ppiclf = {int(year): Counter(authors) for year, authors in stored["ppiclf"].items()}
    first, last = min(rocflu), max(*rocflu, *ppiclf)
    gaps = [y for y in range(max(map(int, stored["logs"])) + 1, int(min(days)[:4])) if y not in rocflu]
    years = [{"y": y, "n": sum(rocflu[y].values()), "who": rocflu[y].most_common(4),
              "p": sum(ppiclf.get(y, Counter()).values()), "pwho": ppiclf.get(y, Counter()).most_common(3)}
             for y in range(first, last + 1)]
    return years, gaps, events


def chart_data(name, data):
    """The data of a chart, in the page, for charts.js."""
    text = json.dumps(data, ensure_ascii=False).replace("</", "<\\/")
    return f'<script type="application/json" id="{name}-data">{text}</script>'


def legacy_chart(years, gaps, events):
    rocflu, ppiclf = sum(d["n"] for d in years), sum(d["p"] for d in years)
    data = {"years": years, "gaps": gaps,
            **{k: events[k] for k in ("groups", "centers", "events")}}
    return ('<h2>History</h2><figure class="legacy"><div class="legacy-head">'
            f'<p class="legacy-total"><strong>{rocflu + ppiclf:,}</strong> changes since {years[0]["y"]}'
            f'<span>Rocflu {rocflu:,} · ppiclF {ppiclf:,}</span></p>'
            '<button type="button" class="legacy-reset" hidden>Reset zoom</button></div>'
            '<svg role="img" aria-label="Changes to Rocflu and ppiclF per year, with research '
            'centers, the group\'s institution and events"></svg>'
            '<p class="legacy-key"><span class="k-rocflu">Rocflu</span><span class="k-ppiclf">ppiclF</span>'
            '<span class="k-center">Research center</span>'
            '<span class="k-inst">Dr. S. Balachandar\'s group</span><span class="k-world">Computing</span></p>'
            '<div class="legacy-tip" hidden></div>'
            '<figcaption>Changes per year. Rocflu until 2017 from the revision logs kept at the bottom of '
            'the source files (one change per date, author and message), since 2020 from git: Rocflu and '
            'the earlier RocfluMacro, RocfluMacroGPU and Rocflupicl, each commit counted once. ppiclF from '
            'its own git history. Hover a year for its events and who worked on it; drag across years to zoom in.</figcaption></figure>'
            + chart_data("legacy", data))


def chart_assets():
    return (f'<link rel="stylesheet" href="{asset(HISTORY / "charts.css")}">'
            f'<script src="{asset(HISTORY / "charts.js")}" defer></script>')


def sidebar(current, toc):
    items = []
    for _, page, short in PAGES:
        here = ' aria-current="page"' if page == current else ""
        items.append(f'<li><a href="{page}"{here}>{html.escape(short)}</a>')
        if page == current and toc:
            items.append(toc_list(toc))
        items.append("</li>")
    home = ' aria-current="page"' if current == "index.html" else ""
    return (f'<a class="home" href="index.html"{home}>Rocflu</a>'
            f'<ul class="pages">{"".join(items)}</ul>')


def toc_list(tokens):
    # The tokens are the page's sections (h2, with their h3); 'Contents' is skipped.
    out = ['<ul class="toc">']
    for t in tokens:
        if t["id"] == "contents":
            continue
        out.append(f'<li><a href="#{t["id"]}">{t["name"]}</a>')
        if t["children"]:
            out.append("<ul>")
            out += [f'<li><a href="#{c["id"]}">{c["name"]}</a></li>'
                    for c in t["children"]]
            out.append("</ul>")
        out.append("</li>")
    out.append("</ul>")
    return "".join(out)


def write_page(name, title, nav, body, toc=None):
    aside = (f'<aside><p class="label">On this page</p>{toc_list(toc)}</aside>'
             if toc else "")
    (SITE / name).write_text(TEMPLATE.format(
        title=html.escape(title), layout="with-toc" if toc else "", nav=nav,
        body=body, aside=aside, footer=updated()))


def main():
    SITE.mkdir(exist_ok=True)
    cards = []
    texts = [(DOCS / md_name).read_text() for md_name, _, _ in PAGES]
    rendered = [render(text, md_name) for text, (md_name, _, _) in zip(texts, PAGES)]
    sections, keys = input_names(body for body, _ in rendered)
    news = []
    years, gaps, events = history()
    for (md_name, page, short), text, (body, toc) in zip(PAGES, texts, rendered):
        body = colour(body, sections, keys)
        title = re.search(r"^# (.+)$", text, re.M).group(1).replace("`", "")
        if page == "News.html":
            body, news = news_rows(body)
        write_page(page, title, sidebar(page, toc), body, toc)
        print(f"wrote {SITE / page}")
        if page == "News.html":
            continue
        intro = re.search(r"<p>(.*?)</p>", body, re.S).group(1)
        intro = intro.replace('href="#', f'href="{page}#')
        cards.append(f'<li><a href="{page}"><strong>{html.escape(short)}</strong></a>'
                     f'<p>{intro}</p></li>')

    video, poster = asset(DOCS / "figures/anim_miao2d_C.mp4"), asset(DOCS / "figures/anim_miao2d_C.jpg")
    index = ('<h1>Rocflu documentation</h1>'
             '<figure class="hero">'
             f'<video src="{video}" poster="{poster}" muted loop playsinline preload="metadata" '
             'aria-label="Particle bed dispersing in a two-dimensional Rocflu run"></video>'
             '<figcaption><ul>'
             '<li>20 bar (Mach 1.82) high-pressure charge</li>'
             '<li>4.8M soda-lime glass particles, with four-way coupling</li>'
             '<li>1120 ranks (CPUs) on Dane, LLNL</li>'
             '</ul></figcaption></figure>'
             + legacy_chart(years, gaps, events) + chart_assets() +
             '<h2>News</h2>'
             f'<ul class="news">{"".join(news[:HOME_NEWS])}</ul>'
             '<p><a href="News.html">All news</a></p>'
             '<h2>Pages</h2>'
             f'<ul class="cards">{"".join(cards)}</ul>'
             '<p>The full RocfluMP manual is a PDF: '
             f'<a href="{asset(DOCS / "Rocflu_manual.pdf")}">Rocflu_manual.pdf</a>.</p>')
    write_page("index.html", "Rocflu documentation",
               sidebar("index.html", None), index)
    print(f"wrote {SITE / 'index.html'}")


TEMPLATE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
:root {{
  --bg: #ffffff; --fg: #1f2328; --muted: #59636e; --line: #d1d9e0;
  --side: #f6f8fa; --code: #eff1f3; --link: #0969da;
  --head: #1f2328; --key: #1b6e78; --sec: #8a5a00;
  --rocflu: #257de0; --ppiclf: #00b894; --center: #f47230;
}}
@media (prefers-color-scheme: dark) {{
  :root {{
    --bg: #08090b; --fg: #c9ced4; --muted: #858c95; --line: #2c3138;
    --side: #0e1013; --code: #16191d; --link: #4493f8;
    --head: #e3e6ea; --key: #7fb9be; --sec: #d4a35c;
    --rocflu: #338ced; --ppiclf: #00a888; --center: #e76624;
  }}
}}
* {{ box-sizing: border-box; }}
body {{
  margin: 0; background: var(--bg); color: var(--fg);
  font: 16px/1.6 -apple-system, "Segoe UI", Helvetica, Arial, sans-serif;
  display: grid; grid-template-columns: 18rem minmax(0, 1fr);
}}
nav {{
  position: sticky; top: 0; height: 100vh; overflow-y: auto;
  background: var(--side); border-right: 1px solid var(--line);
  padding: 1.25rem 1rem; font-size: 0.9rem;
}}
nav ul {{ list-style: none; margin: 0; padding: 0; }}
nav .pages > li {{ margin: 0.25rem 0; }}
nav .pages > li > a {{ color: var(--fg); font-weight: 500; }}
nav .toc {{ margin: 0.25rem 0 0.75rem 0.75rem; border-left: 1px solid var(--line); }}
nav .toc li {{ padding-left: 0.6rem; }}
nav .toc ul li {{ padding-left: 1rem; }}
nav .toc a {{ color: var(--muted); }}
nav .pages a[aria-current] {{ color: var(--link); }}
nav .home {{ display: block; font-size: 1.1rem; font-weight: 700;
  color: var(--fg); margin-bottom: 1rem; }}
main {{ width: 100%; max-width: 68rem; margin: 0 auto; padding: 2rem 2.5rem 4rem; }}
aside {{ display: none; }}
aside .label {{ margin: 0 0 0.5rem; color: var(--head); font-weight: 500; }}
aside ul {{ list-style: none; margin: 0; padding: 0; }}
aside > ul {{ border-left: 1px solid var(--line); }}
aside a {{ display: block; margin-left: -1px; padding: 0.125rem 0 0.125rem 0.75rem;
  border-left: 2px solid transparent; color: var(--muted); line-height: 1.4;
  transition: color 120ms ease, border-color 120ms ease; }}
aside ul ul a {{ padding-left: 1.5rem; }}
aside a:hover {{ color: var(--fg); text-decoration: none; }}
aside a.active {{ color: var(--link); border-left-color: var(--link); }}
@media (min-width: 1200px) {{
  body.with-toc {{ grid-template-columns: 16rem minmax(0, 1fr) 18rem; }}
  body.with-toc nav .toc {{ display: none; }}
  body.with-toc aside {{ display: block; position: sticky; top: 0; height: 100vh;
    overflow-y: auto; padding: 2rem 1rem; border-left: 1px solid var(--line);
    font-size: 0.85rem; }}
}}
footer {{ margin-top: 3rem; padding-top: 1rem; border-top: 1px solid var(--line);
  color: var(--muted); font-size: 0.85rem; }}
a {{ color: var(--link); text-decoration: none; }}
a:hover {{ text-decoration: underline; }}
h1, h2, h3, h4 {{ color: var(--head); line-height: 1.25; scroll-margin-top: 1rem; }}
h1 {{ font-size: 2rem; border-bottom: 1px solid var(--line); padding-bottom: 0.3em; }}
h2 {{ font-size: 1.5rem; border-bottom: 1px solid var(--line); padding-bottom: 0.3em;
  margin-top: 2.5rem; }}
code {{ font: 0.875em/1.45 ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  background: var(--code); padding: 0.15em 0.35em; border-radius: 4px; }}
pre {{ background: var(--code); padding: 0.9rem 1rem; border-radius: 6px;
  overflow-x: auto; }}
pre code {{ padding: 0; background: none; }}
.code {{ position: relative; }}
.code .copy {{ position: absolute; top: 0.5rem; right: 0.5rem; opacity: 0;
  font: 0.8rem/1 -apple-system, "Segoe UI", Helvetica, Arial, sans-serif;
  color: var(--muted); background: var(--bg); border: 1px solid var(--line);
  border-radius: 4px; padding: 0.3rem; line-height: 0; cursor: pointer; transition: opacity 120ms ease; }}
.code:hover .copy, .code .copy:focus-visible {{ opacity: 1; }}
.code .copy:hover {{ color: var(--fg); }}
@media (hover: none) {{ .code .copy {{ opacity: 1; }} }}
.key {{ color: var(--key); }}
.sec {{ color: var(--sec); }}
.cmt {{ color: var(--muted); }}
table {{ border-collapse: collapse; display: block; overflow-x: auto;
  margin: 1rem 0; font-size: 0.92rem; }}
th, td {{ border: 1px solid var(--line); padding: 0.35rem 0.7rem; vertical-align: top; }}
th {{ background: var(--side); text-align: left; }}
img {{ max-width: 100%; height: auto; background: #fff; border-radius: 4px; }}
.diagram {{ margin: 1.5rem 0; }}
.diagram svg {{ display: block; width: 100%; height: auto; }}
blockquote {{ margin: 1rem 0; padding: 0 1rem; color: var(--muted);
  border-left: 0.25rem solid var(--line); }}
.hero {{ display: grid; gap: 1.5rem; margin: 1.5rem 0 2rem; align-items: center; }}
.hero video {{ width: 100%; max-width: 32rem; aspect-ratio: 1; border-radius: 8px;
  background: var(--code); }}
.hero video {{ display: block; }}
.hero figcaption {{ color: var(--muted); }}
.hero figcaption ul {{ margin: 0; padding-left: 1.25rem; }}
.hero figcaption li + li {{ margin-top: 0.5rem; }}
@media (min-width: 900px) {{ .hero {{ grid-template-columns: minmax(0, 32rem) minmax(0, 1fr); }} }}
.news {{ list-style: none; padding: 0; margin: 1rem 0; }}
.news li {{ display: grid; grid-template-columns: 7rem minmax(0, 1fr); gap: 1rem;
  padding: 0.5rem 0; border-top: 1px solid var(--line); }}
.news .date {{ color: var(--muted); font: 0.875em/1.8 ui-monospace, SFMono-Regular, Menlo,
  Consolas, monospace; font-variant-numeric: tabular-nums; }}
.cards {{ list-style: none; padding: 0; }}
.cards li {{ border: 1px solid var(--line); border-radius: 6px;
  padding: 0.75rem 1rem; margin: 0.75rem 0; }}
.cards p {{ margin: 0.3rem 0 0; color: var(--muted); }}
@media (max-width: 800px) {{
  body {{ display: block; }}
  nav {{ position: static; height: auto; border-right: 0;
    border-bottom: 1px solid var(--line); }}
  main {{ padding: 1.25rem 1rem 3rem; }}
}}
</style>
</head>
<body class="{layout}">
<nav>{nav}</nav>
<main>
{body}
<footer>{footer}</footer>
</main>
{aside}
<script>
// Highlight the section being read in "On this page" and keep it in view.
(() => {{
  const aside = document.querySelector("aside");
  if (!aside) return;
  const links = [...aside.querySelectorAll("a")];
  const heads = links.map(a => document.getElementById(decodeURIComponent(a.hash.slice(1))));
  let active = null, queued = false;
  function update() {{
    queued = false;
    let current = 0;
    heads.forEach((h, i) => {{ if (h && h.getBoundingClientRect().top < 32) current = i; }});
    if (innerHeight + scrollY >= document.documentElement.scrollHeight - 2) current = links.length - 1;
    const link = links[current];
    if (link === active) return;
    if (active) active.classList.remove("active");
    link.classList.add("active");
    active = link;
    const box = aside.getBoundingClientRect(), row = link.getBoundingClientRect();
    if (row.top < box.top + 48 || row.bottom > box.bottom - 48)
      aside.scrollTop += row.top - box.top - aside.clientHeight / 3;
  }}
  addEventListener("scroll", () => {{
    if (!queued) {{ queued = true; requestAnimationFrame(update); }}
  }}, {{ passive: true }});
  update();
}})();
</script>
<script>
for (const v of document.querySelectorAll(".hero video"))
  if (!matchMedia("(prefers-reduced-motion: reduce)").matches) v.play();
</script>
<script>
// A copy button on every code block.
const COPY = '<svg viewBox="0 0 16 16" width="16" height="16" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.4" stroke-linejoin="round"><rect x="5.5" y="5.5" width="8" height="8" rx="1.5"/><path d="M10.5 5.5V3.5a1 1 0 0 0-1-1h-6a1 1 0 0 0-1 1v6a1 1 0 0 0 1 1h2"/></svg>', DONE = '<svg viewBox="0 0 16 16" width="16" height="16" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round"><path d="M3 8.5l3.2 3L13 4.5"/></svg>';
for (const pre of document.querySelectorAll("main pre")) {{
  const box = document.createElement("div");
  box.className = "code";
  pre.replaceWith(box);
  box.append(pre);
  const button = document.createElement("button");
  button.className = "copy";
  button.type = "button";
  button.innerHTML = COPY;
  button.title = "Copy";
  button.setAttribute("aria-label", "Copy");
  button.addEventListener("click", async () => {{
    await navigator.clipboard.writeText(pre.innerText.replace(/\\n$/, ""));
    button.innerHTML = DONE;
    button.title = "Copied";
    setTimeout(() => {{ button.innerHTML = COPY; button.title = "Copy"; }}, 1500);
  }});
  box.append(button);
}}
</script>
</body>
</html>
"""

if __name__ == "__main__":
    main()
