"""Publish reviewed artifacts locally and package only explicit project inputs."""

import argparse
from pathlib import Path
import shutil
import zipfile

ROOT = Path(__file__).resolve().parents[3]


def web_data():
    public = ROOT / "web/public"
    outputs = ROOT / "analysis/outputs"
    for path in [
        outputs / "results.json",
        outputs / "results_summary.json",
        *(outputs / "cohorts").glob("*.json"),
    ]:
        dest = public / "data" / path.relative_to(outputs)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, dest)
    shutil.copyfile(ROOT / "report/report.pdf", public / "report.pdf")


def submission_files():
    explicit = [
        "README.md",
        "ARCHITECTURE.md",
        "Makefile",
        "analysis/MODEL.md",
        "analysis/pyproject.toml",
        "report/report.tex",
        "report/report_ru.tex",
        "report/references.bib",
        "report/results_macros.tex",
        "report/report.pdf",
        "web/public/report.pdf",
        "web/package.json",
        "web/package-lock.json",
        "web/next.config.ts",
        "web/tsconfig.json",
        "web/postcss.config.mjs",
        "web/AGENTS.md",
        "web/public/data/results.json",
        "web/public/data/results_summary.json",
    ]
    files = {ROOT / name for name in explicit}
    for folder in (
        "analysis/data/processed",
        "analysis/src/pdxmodel",
        "analysis/outputs",
        "analysis/notebooks",
        "analysis/tests",
        "web/lib",
        "web/app",
        "web/scripts",
        "web/public/data/cohorts",
    ):
        for path in (ROOT / folder).rglob("*"):
            if (
                path.is_file()
                and not any(
                    part.startswith(".") or part == "__pycache__"
                    for part in path.relative_to(ROOT).parts
                )
                and path.suffix.lower()
                in {
                    ".py",
                    ".csv",
                    ".json",
                    ".tex",
                    ".ipynb",
                    ".png",
                    ".svg",
                    ".tsx",
                    ".ts",
                    ".css",
                    ".ico",
                    ".mjs",
                }
            ):
                files.add(path)
    return sorted(files)


def make_zip():
    archive = ROOT / "submission.zip"
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for path in submission_files():
            z.write(path, path.relative_to(ROOT).as_posix())
    print(archive)
    return archive


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["web-data", "zip"])
    if parser.parse_args().action == "web-data":
        web_data()
    else:
        make_zip()


if __name__ == "__main__":
    main()
