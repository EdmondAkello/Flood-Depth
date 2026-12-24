# Contributing to FloodDepth

Thanks for taking an interest in FloodDepth. Bug reports, questions, test cases, surveyed flood marks and code are all welcome.

## Reporting a problem or asking a question

Open an [issue](https://github.com/EdmondAkello/Flood-Depth/issues). For a bug, include:
- the QGIS version and operating system;
- the FloodDepth version (Plugins > Manage and Install Plugins);
- the tool and its parameters (the `run.json` written by the run is ideal);
- the satellite scene and DEM, by name and date if they are public;
- what you expected and what happened, with the Processing log.

Please don't attach client or project data you are not free to share. A public scene or a synthetic case that shows the same behaviour is enough.

## Changing the code

1. Open an issue first for anything beyond a small fix, so the approach can be agreed before you write it.
2. Fork the repository and work on a branch (`fix/...`, `feat/...`, `docs/...`).
3. Open a pull request against `main` that refers to the issue. CI runs the pure test suites, the QGIS smoke test on QGIS 3.44 and 4.2, flake8 and Bandit on every pull request, and all must pass.

### Ground rules

- **No subprocesses and no pip packages.** FloodDepth runs inside QGIS on NumPy and GDAL. SciPy is used when it is installed, through `core/accel.py`, and every such call has a NumPy or GDAL fallback that gives the same answer.
- **`core/` runs without QGIS.** Only `processing_provider/` and `plugin.py` depend on it, so the methods can be tested with plain Python.
- **Uncertainty is reported, not hidden.** A new depth or extent method says what its error comes from, and takes part in the ensemble where that makes sense.
- **Results that change are announced.** If the same input gives a different answer after your change, say so in the CHANGELOG.
- **Every change ships with tests.** Use a pure suite in `tests/test_<name>.py`, in the existing `check()` style, with a synthetic site whose answer is known where possible. Add checks in `tests/qgis_smoke.py` for new Processing tools, and update the README, DOCUMENTATION.md, the user guide and CHANGELOG.md.

### Running the tests

You need Python with NumPy and GDAL (the Python that ships with QGIS works). The clone can have any name.

```bash
git clone https://github.com/<you>/Flood-Depth.git
cd Flood-Depth
bash tools/dev/ci_pure.sh                            # the 19 pure suites
FLOODDEPTH_NO_SCIPY=1 bash tools/dev/ci_pure.sh      # the same without SciPy
bash tools/dev/run_tests.sh                          # adds flake8, Bandit and the QGIS smoke test (Docker or a QGIS Python)
```

### AI-assisted contributions

If you are contributing from outside the project and an AI tool wrote a substantial part of your change, mention it in the pull request and name the tool. You remain responsible for the change: you have read it, tested it and can explain it. This keeps the project's record of how the software was written accurate.

## Code of conduct

Everyone taking part is expected to follow the [code of conduct](CODE_OF_CONDUCT.md).

## Maintainer

FloodDepth is maintained by Edmond Akello. Decisions on scope and design are made in issues and pull requests, in public.
