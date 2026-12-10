#!/usr/bin/env python3
"""Check the documentation's style and that what it refers to still exists.

    python3 docs/lint_docs.py

checks docs/*.md and tests/README.md (the pages of build_site.py) and prints
one 'file:line: problem' per finding; exits 1 if there is any. Rules:

  headings    sentence case; at most 32 characters (one sidebar line); no code,
              '#', ':' or parentheses; the same for the sidebar titles in PAGES
  fences      every code block names its language, one of FENCES
  links       links to pages and files exist, and #anchors name a real heading
  paths       repository paths in `code` exist (lines that say 'removed' are
              skipped)
  inputs      section names, and keys inside a section, in ```inp examples and
              in table columns headed 'Key...' or 'Required' are read by
              Rocflu's Fortran readers
              (sections headed 'Removed ...' are skipped)
  commands    every ./rocflu.sh command named in the docs exists
  news        each News.md entry is '- **YYYY-MM-DD** — plain words ([commit](link))',
              newest first, with no code; its commits exist (skipped in a
              shallow clone)

Needs the Python package 'markdown', like build_site.py.
"""

import re
import subprocess
import sys
from pathlib import Path

from build_site import DOCS, PAGES, REPO, FENCE, render

FENCES = {"bash", "inp", "text", "python"}
MAX_HEADING = 32
# Words a sentence-case heading may still capitalise after its first word.
PROPER = {"Rocflu", "ParaView", "CMake", "Slurm", "HiPerGator", "Dane", "Python",
          "Fortran", "GitHub", "Gunn", "Sun", "Sun's", "Reynolds", "Nusselt",
          "Lagrangian", "Eulerian", "Euler", "Mach", "Hertz", "Barth", "Jespersen",
          "Venkatakrishnan", "Rodriguez", "Miao"}
NAME = r"[A-Z][A-Z0-9_]*"


def sources():
    """(path, lines) of every page's Markdown."""
    for md, _, _ in PAGES:
        path = (DOCS / md).resolve()
        yield path, path.read_text().splitlines()


def where(path, number):
    return f"{path.relative_to(REPO)}:{number}"


def outside_fences(lines):
    """(line number, line, heading path) of the lines outside code blocks."""
    fenced, heading = False, ""
    for number, line in enumerate(lines, 1):
        if FENCE.match(line):
            fenced = not fenced
            continue
        if fenced:
            continue
        match = re.match(r"(#{1,6}) (.+)", line)
        if match:
            heading = match.group(2)
        yield number, line, heading


def fenced_blocks(lines):
    """(line number of the opening fence, language, [(number, line)]) per block."""
    block = None
    for number, line in enumerate(lines, 1):
        match = FENCE.match(line)
        if match and block is None:
            block = (number, line.strip()[3:].strip(), [])
        elif match:
            yield block
            block = None
        elif block is not None:
            block[2].append((number, line))


def heading_problems(text):
    problems = []
    plain = text.replace("`", "")
    if "`" in text or "#" in text:
        problems.append("heading has code or '#'")
    if ":" in plain or "(" in plain:
        problems.append("heading has ':' or parentheses")
    if len(plain) > MAX_HEADING:
        problems.append(f"heading longer than {MAX_HEADING} characters ({len(plain)})")
    words = re.findall(r"[A-Za-z0-9][\w'’.-]*", re.sub(r"`[^`]*`", "", text))
    parts = [p for i, w in enumerate(words) for j, p in enumerate(w.split("-")) if i or j]
    capitals = [p for p in parts if p[:1].isupper() and p not in PROPER
                and not re.search(r"[A-Z0-9]", p[1:])]
    if capitals:
        problems.append(f"heading not in sentence case ({', '.join(capitals)})")
    return [f"{p}: {text}" for p in problems]


def check_headings(path, lines):
    errors = []
    for number, line, _ in outside_fences(lines):
        match = re.match(r"(#{1,6}) (.+)", line)
        if match and match.group(2) != "Contents":
            errors += [f"{where(path, number)}: {p}"
                       for p in heading_problems(match.group(2).strip())]
    return errors


def check_page_titles():
    """The sidebar titles of PAGES in build_site.py follow the heading rules."""
    return [f"docs/build_site.py: PAGES title: {p}"
            for _, _, title in PAGES for p in heading_problems(title)]


def check_fences(path, lines):
    return [f"{where(path, number)}: code block needs a language ({', '.join(sorted(FENCES))})"
            + (f", not '{language}'" if language else "")
            for number, language, _ in fenced_blocks(lines) if language not in FENCES]


def anchors():
    """Heading ids of every page, as build_site.py writes them."""
    ids = {}
    for md, _, _ in PAGES:
        path = (DOCS / md).resolve()
        body, _ = render(path.read_text(), md)
        ids[path] = set(re.findall(r'<h\d id="([^"]+)"', body))
    return ids


def check_links(path, lines, ids):
    errors = []
    for number, line, _ in outside_fences(lines):
        for target in re.findall(r"\]\(([^)\s]+)\)", re.sub(r"`[^`]*`", "", line)):
            if re.match(r"[a-z]+:", target):
                continue
            file, _, anchor = target.partition("#")
            linked = (path.parent / file).resolve() if file else path
            if not linked.exists():
                errors.append(f"{where(path, number)}: link to a missing file: {target}")
            elif anchor and linked in ids and anchor not in ids[linked]:
                errors.append(f"{where(path, number)}: link to a missing heading: {target}")
    return errors


def check_paths(path, lines, tracked):
    top = {p.split("/")[0] for p in tracked if "/" in p}
    errors = []
    for number, line, _ in outside_fences(lines):
        if "removed" in line.lower():
            continue
        for span in re.findall(r"`([^`\s]+)`", line):
            if span.split("/")[0] not in top or "/" not in span or "<" in span:
                continue
            pattern = re.escape(span.rstrip("/")).replace(r"\*", "[^/]*")
            ignored = subprocess.run(["git", "-C", str(REPO), "check-ignore", "-q", span]
                                     ).returncode == 0
            if not ignored and not any(re.fullmatch(pattern + "(/.*)?", p) for p in tracked):
                errors.append(f"{where(path, number)}: no such file in the repository: {span}")
    return errors


def reader_names():
    """Section names and keys that Rocflu's input readers know."""
    sections, keys = set(), set()
    for source in REPO.rglob("*.F90"):
        text = source.read_text(errors="replace")
        sections.update(re.findall(rf"'# ({NAME})'", text))
        keys.update(re.findall(r"[kK]eys\(\s*\d+\s*\)\s*=\s*'([A-Z][A-Z0-9_ ]*)'", text))
        keys.update(re.findall(rf"line\(1:\d+\)\s*==\s*'({NAME})'", text))
    return sections, keys


def check_inputs(path, lines, sections, keys):
    errors = []
    heading, under = "", {}
    for number, line in enumerate(lines, 1):
        heading = line[line.index(" ") + 1:] if re.match(r"#{1,6} ", line) else heading
        under[number] = heading
    for opening, language, block in fenced_blocks(lines):
        if language != "inp" or under[opening].startswith("Removed"):
            continue
        inside = False
        for number, line in block:
            if line.startswith("#"):
                inside = bool(re.match(rf"# {NAME}", line))
            for name in re.findall(rf"# ({NAME})", line):
                if name not in sections:
                    errors.append(f"{where(path, number)}: Rocflu reads no section # {name}")
            # Keys only inside a section; a line naming a BC section starts a # TBC_ section.
            name = re.match(r"[A-Z][A-Z0-9_ ]*?(?=\s{2,}|\s+[-\d.]|\s*!|$)", line)
            if (inside and name and not line.startswith("#") and name.group(0) not in keys
                    and "BC_" + name.group(0).split()[0] not in sections):
                errors.append(f"{where(path, number)}: Rocflu reads no key {name.group(0)}")
    columns = []
    for number, line, heading in outside_fences(lines):
        if not line.lstrip().startswith("|"):
            columns = []
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if not columns and not re.fullmatch(r"[-: |]+", line.strip()):
            columns = [i for i, c in enumerate(cells) if c.startswith("Key") or c == "Required"]
            columns = columns or [-1]
            continue
        if heading.startswith("Removed") or columns == [-1]:
            continue
        for i in columns:
            if i < len(cells):
                for span in re.findall(r"`([A-Z][A-Z0-9_ .-]*)`", cells[i]):
                    name = re.sub(r"( -?[\d.]+)+$", "", span)
                    if name not in keys:
                        errors.append(f"{where(path, number)}: Rocflu reads no key {name}")
    return errors


def check_commands(path, lines, commands):
    return [f"{where(path, number)}: rocflu.sh has no command '{command}'"
            for number, line in enumerate(lines, 1)
            for command in re.findall(r"rocflu\.sh (\w+)", line) if command not in commands]


NEWS_ENTRY = re.compile(r"- \*\*(\d{4}-\d{2}-\d{2})\*\* — ([^`]+) \(((?:\[[0-9a-f]{7,}\]"
                        r"\(https://github\.com/thierrydaoud/Rocflu/commit/[0-9a-f]{7,}\)(?:, )?)+)\)")


def check_news():
    path = DOCS / "News.md"
    shallow = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--is-shallow-repository"],
                             capture_output=True, text=True).stdout.strip() == "true"
    errors, previous = [], "9999-99-99"
    for number, line in enumerate(path.read_text().splitlines(), 1):
        if not line.startswith("- "):
            continue
        match = NEWS_ENTRY.fullmatch(line)
        if not match:
            errors.append(f"{where(path, number)}: news entry not in the form "
                          "'- **YYYY-MM-DD** — plain words ([commit](link))'")
            continue
        date = match.group(1)
        if date > previous:
            errors.append(f"{where(path, number)}: news entry {date} is newer than the one above")
        previous = date
        for commit in re.findall(r"\[([0-9a-f]+)\]", match.group(3)):
            if not shallow and subprocess.run(
                    ["git", "-C", str(REPO), "cat-file", "-e", f"{commit}^{{commit}}"],
                    capture_output=True).returncode:
                errors.append(f"{where(path, number)}: no commit {commit}")
    return errors


def main():
    tracked = subprocess.run(["git", "-C", str(REPO), "ls-files"],
                             capture_output=True, text=True).stdout.split()
    script = (REPO / "rocflu.sh").read_text()
    commands = set(re.findall(r"rocflu\.sh (\w+)\$\{PLAIN\}", script))
    sections, keys = reader_names()
    ids = anchors()
    errors = check_page_titles() + check_news()
    for path, lines in sources():
        errors += check_headings(path, lines)
        errors += check_fences(path, lines)
        errors += check_links(path, lines, ids)
        errors += check_paths(path, lines, tracked)
        errors += check_inputs(path, lines, sections, keys)
        errors += check_commands(path, lines, commands)
    print("\n".join(errors) if errors else "docs: no problems found")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
