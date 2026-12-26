"""Check typeset manuscripts and the links between them (PyMuPDF 1.26).

Run from the repository root after latexmk. This checks destinations and
numbering, not the truth of any mathematical statement or an external URL.
"""
import argparse
from collections import Counter
import gzip
from pathlib import Path
import re

import pymupdf as pdf


BUILD = Path("build")
DOCS = ("sl2-logcy", "quadric-modifications", "complements", "degree-estimates")
# Numbers used in the reading guide and the citation across the two manuscripts.
LABELS = {
    "sl2-logcy": {
        "th:complete": "1.1", "th:counter": "1.2", "th:simultaneous": "40.10",
        "lem:recover-ring": "41.5", "th:relative-quadric": "41.6",
        "prop:one-ambient": "46.1", "cor:single-test": "46.3",
        "prop:link-test": "46.4", "cor:complete-link": "46.5",
    },
    "quadric-modifications": {
        "th:main-modification": "1.1", "prop:one-ambient": "2.1",
        "th:quadric-topology": "3.1", "cor:carry-link": "5.4",
        "prop:cone-specialization": "6.1", "eq:costalk-hom": "6.2",
        "prop:cone-characters": "7.2", "lem:cone-product": "7.3",
        "lem:cone-thickening": "8.2", "th:cone-comparison": "8.3",
        "prop:link-test": "9.1",
    },
}


def check_build(name):
    for ext in (".log", ".blg"):
        for line in (BUILD / (name + ext)).read_text().splitlines():
            if re.search(r"Warning|[Oo]verfull|[Uu]nderfull|[Ee]rror:|undefined|"
                         r"Missing character|multiply defined|rerun to get", line):
                raise ValueError(f"{name}{ext}: {line}")
    with gzip.open(BUILD / (name + ".synctex.gz")) as stream:
        if not stream.read().startswith(b"SyncTeX"):
            raise ValueError(f"Invalid SyncTeX for {name}")
    aux = (BUILD / (name + ".aux")).read_text()
    labels = dict(re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}", aux))
    for key, number in LABELS.get(name, {}).items():
        if labels.get(key) != number:
            raise ValueError(f"Check the references to {name}, {key} ({number})")


def check_pages(name, doc, destinations):
    if not len(doc) or doc.is_repaired:
        raise ValueError(f"Incomplete or damaged PDF: {name}")
    counts = Counter()
    contents = set()
    for page in doc:
        where = f"{name} p.{page.number+1}"
        for link in page.get_links():
            kind = link["kind"]
            counts[kind] += 1
            if kind in (pdf.LINK_GOTO, pdf.LINK_NAMED):
                dest = link.get("nameddest")
                if link.get("page", -1) not in range(len(doc)) or (
                        dest and dest not in destinations[name]):
                    raise ValueError(f"Unresolved internal link at {where}: {link}")
                if name == DOCS[0] + ".pdf" and page.number == 7:
                    contents.add(dest)
            elif kind == pdf.LINK_LAUNCH:
                path, _, dest = link["file"].partition("#nameddest=")
                if dest not in destinations.get(Path(path).name, set()):
                    raise ValueError(f"Unresolved cross-volume link at {where}: {link}")
            elif kind != pdf.LINK_URI:
                raise ValueError(f"Inspect this link at {where}: {link}")
        text = page.get_text()
        if not text.strip() or "??" in text or "\ufffd" in text:
            raise ValueError(f"Check text extraction at {where}")
        if any(w[0] < 54 or w[2] > 541 or w[1] < 30 or w[3] > 832
               for w in page.get_text("words")):
            raise ValueError(f"Check page margins at {where}")
    if name == DOCS[0] + ".pdf" and contents != {f"section.{i}" for i in range(1, 47)}:
        raise ValueError("Check the 46 links in the contents on page 8")
    print(f"{name}: {len(doc)} pages, "
          f"{counts[pdf.LINK_GOTO]+counts[pdf.LINK_NAMED]} internal links, "
          f"{counts[pdf.LINK_LAUNCH]} cross-volume links")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quadric-only", action="store_true",
                        help="Check only the standalone paper on exotic affine spheres.")
    args = parser.parse_args()
    stems = ("quadric-modifications",) if args.quadric_only else DOCS
    files = {stem + ".pdf": pdf.open(BUILD / (stem + ".pdf")) for stem in stems}
    destinations = {name: set(doc.resolve_names()) for name, doc in files.items()}
    for name, doc in files.items():
        check_build(Path(name).stem)
        check_pages(name, doc, destinations)


if __name__ == "__main__":
    main()
