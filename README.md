# Synergy or simple addition?

[Report](report/report.pdf) | [Interactive site](https://endterm-bio.vercel.app) | [Model](analysis/MODEL.md) | [Architecture](ARCHITECTURE.md)

Secondary analysis of BYL719 and LJM716 in [Gao et al. (2015)](https://doi.org/10.1038/nm.3954). BRCA-29 is the primary cohort. GC-23 tests transfer to another cancer in the same screen. The original ten-line BRCA analysis remains archived in analysis/outputs/results.json.

The logistic reference fit suggests a positive interaction at the nominal combination dose. Its trajectory bootstrap interval includes zero, and the estimated interaction changes with exposure and growth assumptions. Gompertz gives the lowest joint AICc in all three cohorts. The single mouse per arm limits inference. Missing biomarker entries remain unknown.

## Reproduce

Use Python 3.12 or newer (CI tests 3.12) in an activated virtual environment, plus Node 24, npm and GNU Make. Run from the repository root.

```sh
make setup
ruff check analysis/src analysis/tests
pytest -q analysis/tests
make validation compare report web-data web-build zip
```

These steps reuse the committed processed inputs and completed fits. The first build downloads dependencies and Tectonic support files. Run `make all` to also verify or download the official workbook (about 122 MB) and extract all cohorts. For a local copy use `python -m pdxmodel.data --standard-cohorts --source path/to/original.xlsx`. The workbook and submission.zip stay outside Git.

```sh
make fit-brca10 fit-brca29 fit-gc23
python -m pdxmodel.pipeline --cohort brca29 --workers 2 --refit
python -m pdxmodel.export --cohort brca29 --sweep-only --workers 2
make compare report web-data zip
```

The second command replaces a tagged fit and can take hours. Refit after changing model code. Section flags include --baselines-only, --assumptions-only, --lolo-only, --cv-only, --diagnostics-only, --bootstrap-only and --power-only. Use BRCA-29 for the reference power grid. Untagged data and fit targets are legacy entry points that regenerate the original paths.

## Inspect

Open [the notebook](analysis/notebooks/main.ipynb) in a Python kernel with pandas. [Tables](analysis/outputs/tables) and [figures](analysis/outputs/figures) contain the comparison and per-line diagnostics. Run `make verify-parity` after installing web dependencies. The static export is in web/out. The Russian TeX file is a layout template pending institutional requirements.

## Local competition documents

Install the optional dependencies with `python -m pip install -e "analysis[nirs]"`. The Russian report uses Times New Roman. Copy report/nirs_meta.example.tex to report/nirs_meta.tex locally and fill in the private fields. Run `make nirs` to rebuild the PDF and unsigned Word forms. Save completed forms separately before rebuilding. The private metadata, generated competition PDF and nirs_submission directory are excluded from Git. Keep these files outside the website and public archive.
