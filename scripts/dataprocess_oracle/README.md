# MS-DIAL verification oracle (development only)

This project reads the **existing deployed MS-DIAL DLLs**. It is not imported,
compiled, or executed by `LipidExplorer.dataprocess`. Production processing
remains Python/Numba. Keep this tool outside the runtime dependency graph.

Use the SDK under `web/LipidExploreBE/algorithms/msdial/.dotnet-linux` if it is
not on PATH. The default `RunnerDir` points at the archived Website runner;
select another directory with `-p:RunnerDir=/absolute/path/to/runner`.

```bash
dotnet build scripts/dataprocess_oracle/Oracle.csproj -c Release
# Fresh DDA processing; Single fields are widened to double for exact comparison.
dotnet scripts/dataprocess_oracle/bin/Release/net8.0/Oracle.dll sample.mzML reference.json Negative
# Inspect the actual stored top-three candidates and container representative.
dotnet scripts/dataprocess_oracle/bin/Release/net8.0/Oracle.dll stored sample.pai2 stored.json
# Inspect alignment boundaries, noise, and sample values (.arf may resolve .arf2).
dotnet scripts/dataprocess_oracle/bin/Release/net8.0/Oracle.dll aligned project.arf alignment_internal.json
```

The baseline single-file parameters are those listed in `Program.cs` and the
migration audit. An optional fourth argument is a JSON object of parameter
overrides (enum names are strings; nested properties use dotted names).
`AcquisitionType` configures the analysis file; `TargetCE` selects the explicit
Ms2Dec target. Pass `--debug` after that JSON path to inspect the precursor and
spectrum CE fields separately. The old PeakSpotting/Ms2Dec implementations cap their algorithm
workers at two. `algorithm_seconds` excludes JSON export; it is different from
the Website's full `lcms` command including annotation and EIC/table exports.

`aligned` maps the real `MS1RawSpectrumIdTop` to native `ms1_scan`. The unused
legacy `MS1RawSpectrumID` field is zero in the archived runner. Missing MS2 in a
gap has raw .NET default zero; the native contract explicitly uses -1. This
sentinel mapping is not a numerical tolerance. Other exported values remain
unchanged. Retain the original alignment JSON to independently compare all its
fields without this mapping.

Record SHA-256 checksums of the DLLs, mzMLs, MSP, and parameters. A newer source
checkout or DLL is a different reference version.

## Profile and DIA/AIF validation

`centroid`, `fit-model`, and `deconvolve` accept an input case array JSON and
an output path. They call the old DLL's DataAccess, MSDecProcess and MSDecHandler.
`align-mode <profile|swath|aif> <sample_a> <sample_b> <output.json>` runs the
controlled 490–510 m/z method through PeakSpotting/MS2Dec/PeakAligner directly.
It exports both legacy scientific fields and full-precision internal values.

The Website AIF wrapper can fail on mzML because RawSpectrum.CollisionEnergy
remains zero even when RawPrecursor.CollisionEnergy is populated. The direct
`align-mode aif` oracle uses target CE=-1 and validates the data core, not that
automatic multi-CE wrapper. Keep this distinction in reports.

`python scripts/verify_dataprocess_modes.py --output /tmp/modes_check
--public-dir experiments/dataprocess_modes/input --alignment` runs all checks
without downloading data. See `LipidExplorer/docs/DATAPROCESS_MODES_MIGRATION.md`.

## Completion checks

`multi-ce <sample.mzML> <output.json> [method.json]` invokes the **actual archived
internal SpectrumDeconvolutionProcess**. It exports every collection, its raw
spectrum IDs and, with `MspPath`, StandardAnnotationProcess's actual candidates.
`CollisionEnergySource="precursor"` explicitly copies precursor CE to spectrum
CE, identically in both implementations; the default does not copy it.
`SpectrumCEValues` is a test-only provider override for rounding/order boundaries.

`align-mode` accepts an optional method JSON after its output path. `MultiCe=true`
selects the same archived wrapper. It supports `MspPath`, `CollisionEnergySource`,
`SampleTypes`, `SampleClasses`, and filter parameters, and exports all representative
CE spectra separately. The explicitly chosen minimum-CE primary view is not a
claim about the old Website's first written DCL file.

`nominal`, `isotopes`, and `filters` accept input-case array JSON and an output path.
They execute IsotopeCalculator, IsotopeEstimator and the archived SpotFilter
classes. Their output is the independent reference for UInt64 overflow, IUPAC
C/H profiles, Br/Cl, float thresholds and zero-blank behavior.

```bash
python scripts/verify_dataprocess_completion.py --output /tmp/completion_check
python -m pytest -q tests/test_dataprocess_exactness.py \
  tests/test_dataprocess_modes.py tests/test_dataprocess_completion.py \
  tests/test_dataprocess_inputs.py
```

Only `--write-fixtures path.json` regenerates the persistent reference file,
and its expected values come exclusively from the archived DLL, never Python.

## Input decoding and real-run trace audit

`read <input.mzML> <output.json>` calls the archived RawDataAccess directly and
exports decoded arrays plus separate spectrum/precursor CE values. Failures
are recorded with `ok=false`, rather than reinterpreted as successful decoding.
The old deployed reader cannot correctly decode Numpress/integer arrays; the
encoding verifier checks the actual algorithms on a lossless float64 expression
of independently decoded arrays instead. See `dataprocess_numpress_oracle/`.

The ordinary single-file command accepts `--stages=PeakID,PeakID,...` after the
method path. It writes `<output.json>.stages.json`, using the old classes to
extract width summary, MS1 bounds and smoothed product-ion traces before fitting.
This helped locate the real DIA upper-median and ABCDE spike-filter differences.

```bash
dotnet scripts/dataprocess_oracle/bin/Release/net8.0/Oracle.dll \
  read sample.mzML decoded_reference.json
dotnet scripts/dataprocess_oracle/bin/Release/net8.0/Oracle.dll \
  sample.mzML reference.json Negative method.json --stages=32,51
python scripts/verify_dataprocess_inputs.py --output /tmp/input_check
python scripts/verify_dataprocess_real_modes.py --output /tmp/real_check \
  --mode both --technical-alignment
```

The real-run verifier uses the two files already retained in
`experiments/dataprocess_real_modes/`; it does not download more files. AIF
comparison applies the same activation CE mapping to both sides. Optional
alignment uses two local technical duplicates and independently verified
single-file results on Python; it is a correctness check, not an end-to-end
performance measurement or a biological batch validation.
