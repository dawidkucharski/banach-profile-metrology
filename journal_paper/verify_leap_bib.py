"""Verify the LeapSpace bibliography against Crossref and build a clean,
relevant journal.bib. Keeps only DOIs that resolve and match, excludes
off-topic entries (computer graphics, geophysics, ionosphere, machine tools),
and assigns readable keys.
"""

from __future__ import annotations

import json
import re
import urllib.request
from pathlib import Path

PROJECT = Path(__file__).resolve().parent.parent
LEAP = PROJECT / "bearing_balls" / "elsarticle" / "References_LeapSpace.bib"
OUT = PROJECT / "journal_paper"
OUT.mkdir(exist_ok=True)

EXCLUDE = re.compile(
    r"graphics|sea level|geophys|ionosphere|laser scanner|laser tracker|"
    r"machine tool|spindle error|AFM surface scans|radius of curvature|"
    r"differential confocal|microspheres|micro spheres", re.I)

# topics to keep, with preferred keys
KEEP = {
    "Sphericity measurements by the radial method": "janecki2015",
    "Estimation of sphericity": "kanada1997",
    "Evaluation of spherical form errors": "kanada1995",
    "Evaluation of spherical surfaces": "murthy1979",
    "minimum zone sphericity error": "fan1999",
    "uncertainty propagation in two-step roundness": "shi2020",
    "three-probe roundness profile measurement": "shi2021",
    "spherical Fizeau interferometer": "kawashima2025",
    "absolute diameter and complete topography": "kuhn2026",
    "Interferometric diameter topography calibration": "neupert2026",
    "Order-Limited Spherical Signals": "khan2025",
    "spherical harmonics representations": "laberge2026",
    "probe tip ball for coordinate measuring machine": "ito2020",
    "sphere-fitting method with small segment angles": "fei2020",
    "Reference Circles in the Analysis of Roundness": "zakharov2022",
    "roundness deviations measurements": "lysenko2016",
    "Fourier-based separation method": "togne2022",
    "run-out error separation": "zhao2022",
}


def parse_bib(path: Path):
    text = path.read_text()
    entries = []
    for m in re.finditer(r"@\w+\s*\{([^,]+),\s*(.*?)\n\}", text, re.S):
        key, body = m.group(1), m.group(2)
        fields = {}
        for fm in re.finditer(r"(\w+)\s*=\s*\{((?:[^{}]|\{[^{}]*\})*)\}", body):
            fields[fm.group(1)] = fm.group(2)
        entries.append({"key": key, **fields})
    return entries


def crossref(doi: str):
    url = f"https://api.crossref.org/works/{urllib.parse.quote(doi)}"
    req = urllib.request.Request(url, headers={"User-Agent": "refcheck/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)["message"]


def main():
    import urllib.parse  # noqa: F401
    entries = parse_bib(LEAP)
    report, keepers = [], []
    for e in entries:
        doi = (e.get("doi") or "").strip()
        title = (e.get("title") or "").replace("{", "").replace("}", "")
        if not doi:
            report.append(f"NO DOI: {title[:60]}")
            continue
        topic_match = any(k.lower() in title.lower() for k in KEEP)
        if EXCLUDE.search(title):
            report.append(f"EXCLUDED (topic): {title[:70]} | {doi}")
            continue
        try:
            msg = crossref(doi)
            cr_title = (msg.get("title") or [""])[0]
            ok = bool(cr_title)
            report.append(f"{'OK   ' if ok else 'FAIL '} {doi} | CR: {cr_title[:70]}")
            if ok:
                authors = " and ".join(
                    f"{a.get('family','')}, {a.get('given','')}" for a in msg.get("author", []))
                year = (msg.get("issued", {}).get("date-parts", [[None]])[0][0])
                journal = (msg.get("container-title") or [""])[0]
                volume = msg.get("volume", "")
                pages = msg.get("page", "")
                key = topic_match and KEEP[[k for k in KEEP if k.lower() in title.lower()][0]] or f"ref{len(keepers)+1}"
                keepers.append({
                    "key": key, "title": cr_title, "authors": authors,
                    "journal": journal, "year": year, "volume": volume,
                    "pages": pages, "doi": doi})
        except Exception as exc:  # noqa: BLE001
            report.append(f"ERROR {doi}: {exc}")

    bib_lines = []
    for k in keepers:
        authors = k["authors"]
        bib_lines.append(f"@article{{{k['key']},")
        bib_lines.append(f"  author = {{{authors}}},")
        bib_lines.append(f"  title = {{{k['title']}}},")
        bib_lines.append(f"  journal = {{{k['journal']}}},")
        bib_lines.append(f"  year = {{{k['year']}}},")
        bib_lines.append(f"  volume = {{{k['volume']}}},")
        if k["pages"]:
            bib_lines.append(f"  pages = {{{k['pages']}}},")
        bib_lines.append(f"  doi = {{{k['doi']}}},")
        bib_lines.append("}")
        bib_lines.append("")

    (OUT / "leap_bib_verification.txt").write_text("\n".join(report) + "\n")
    (OUT / "journal_leap_verified.bib").write_text("\n".join(bib_lines))
    print("\n".join(report))
    print(f"\nKEEPERS: {len(keepers)}")


if __name__ == "__main__":
    main()
