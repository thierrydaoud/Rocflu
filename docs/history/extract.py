#!/usr/bin/env python3
"""Write docs/history/history.json, the history that no longer changes:

    python3 docs/history/extract.py

- logs: changes per year and author from the CVS revision logs at the bottom of
  the source files (2001-2017), one change per date, author and message;
- repos: commits per day and author of RocfluMacro, RocfluMacroGPU and
  Rocflupicl that are not in Rocflu, each counted once;
- ppiclf: commits per year and author of ppiclF.

Only counts are stored, never commit messages: RocfluMacro is private. A commit
is the same in two repositories when its author time and subject match. Reads
the repositories with the GitHub CLI (gh), which must be logged in with access
to RocfluMacro. Run it in a full clone of Rocflu (main); build_site.py reads
Rocflu's own commits from git at each build. Author names are mapped with the
"names" table of events.json.
"""

import json
import re
import subprocess
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
OLD_REPOS = ["RocfluMacro/RocfluMacro", "thierrydaoud/RocfluMacroGPU", "thierrydaoud/Rocflupicl"]
PPICLF = "dpzwick/ppiclF"
SOURCES = (".F90", ".f90", ".F", ".f", ".h", ".C", ".c", ".inc")
REVISION = re.compile(r"Revision [\d.]+\s+(\d{4}/\d\d/\d\d)\s+[\d:]+\s+(\S+)")


def utc(stamp):
    return datetime.fromisoformat(stamp.replace("Z", "+00:00")).astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S")


def git(*args):
    return subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True, check=True).stdout


def cvs_logs(names):
    """Changes per year and author in the revision logs of the source files."""
    changes = set()
    for name in git("ls-files").split():
        if not name.endswith(SOURCES):
            continue
        lines = (REPO / name).read_text(errors="replace").splitlines()
        for i, line in enumerate(lines):
            m = REVISION.search(line)
            if m:
                message = re.sub(r"^[!cC*#/ ]+", "", lines[i + 1]).strip() if i + 1 < len(lines) else ""
                changes.add((m.group(1), names.get(m.group(2), m.group(2)), message))
    years = defaultdict(Counter)
    for date, author, _ in changes:
        years[date[:4]][author] += 1
    return {y: dict(c.most_common()) for y, c in sorted(years.items())}


def commits(slug):
    """(UTC author time, author, subject) of every commit on the default branch."""
    out = subprocess.run(["gh", "api", "--paginate", f"repos/{slug}/commits?per_page=100", "--jq",
                          '.[] | [.commit.author.date, .commit.author.name, (.commit.message | split("\\n")[0])]'],
                         capture_output=True, text=True, check=True).stdout
    return [json.loads(line) for line in out.splitlines()]


def main():
    names = json.loads((HERE / "events.json").read_text())["names"]
    seen = {(utc(t), s.strip()) for t, s in
            (line.split("\x1f", 1) for line in git("log", "--format=%aI%x1f%s", "origin/main").splitlines())}
    repos = defaultdict(Counter)
    for slug in OLD_REPOS:
        for stamp, author, subject in commits(slug):
            key = (utc(stamp), subject.strip())
            if key not in seen:
                seen.add(key)
                repos[key[0][:10]][names.get(author, author)] += 1
    ppiclf = defaultdict(Counter)
    for stamp, author, _ in commits(PPICLF):
        ppiclf[utc(stamp)[:4]][names.get(author, author)] += 1
    history = {
        "logs": cvs_logs(names),
        "repos": {d: dict(c) for d, c in sorted(repos.items())},
        "ppiclf": {y: dict(c.most_common()) for y, c in sorted(ppiclf.items())},
    }
    (HERE / "history.json").write_text(json.dumps(history, indent=1, ensure_ascii=False) + "\n")
    total = lambda part: sum(sum(c.values()) for c in history[part].values())
    print(f"wrote {HERE / 'history.json'}: {total('logs')} logged changes, {total('repos')} commits "
          f"of {', '.join(OLD_REPOS)} not in Rocflu, {total('ppiclf')} of {PPICLF}")


if __name__ == "__main__":
    main()
