"""Number references in first citation order, using the checked BibTeX fields."""

from pathlib import Path
import re

root = Path(__file__).parent
bib = (root / "references.bib").read_text(encoding="utf8")
entries = {
    b.split(",", 1)[0]: dict(re.findall(r"^  (\w+) = \{(.*)\},?$", b, re.M))
    for b in re.split(r"@\w+\{", bib)[1:]
}
keys = list(
    dict.fromkeys(
        re.findall(
            r"\\cite\{([^}]+)\}", (root / "nirs_report.tex").read_text(encoding="utf8")
        )
    )
)
assert set(keys) == set(entries)
out = [r"\begin{thebibliography}{99}\setlength{\itemsep}{0pt}\setlength{\parsep}{0pt}"]


def author(a):
    if "," not in a:
        return a
    family, first = a.split(",", 1)
    return " ".join(w[0] + "." for w in first.split()) + " " + family


for k in keys:
    r = entries[k]
    names = [author(a) for a in r["author"].split(" and ")]
    people = (
        names[0] + r" \textit{et al.}"
        if len(names) > 3
        else ", ".join(names[:-1]) + " and " + names[-1]
        if len(names) > 1
        else names[0]
    )
    text = people + ", “" + r["title"] + ",” "
    if "doi" in r:
        text += r"\textit{" + r["journal"] + "}, vol. " + r["volume"]
        if "number" in r:
            text += ", no. " + r["number"]
        if "pages" in r:
            text += (", pp. " if "-" in r["pages"] else ", Art. no. ") + r["pages"]
        text += (
            ", "
            + r["year"]
            + r", doi: \href{https://doi.org/"
            + r["doi"]
            + "}{"
            + r["doi"]
            + "}."
        )
    else:
        text += (
            r.get("note", r.get("howpublished", ""))
            + (", " + r["year"] if "year" in r else "")
            + r" [Online]. \href{"
            + r["url"]
            + "}{Source}"
        )
    out.append(r"\bibitem{" + k + "} " + text)
(root / "nirs_refs.tex").write_text(
    "\n".join(out + [r"\end{thebibliography}"]) + "\n", encoding="utf8"
)
