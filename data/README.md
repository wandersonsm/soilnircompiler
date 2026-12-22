# Data

Spectra and reference soil data are **not stored in this GitHub repository**.
They are archived on Zenodo: <https://doi.org/10.5281/zenodo.25522683>.

Download the dataset and place these files here before running
`scripts/01_calibration_pipeline.R`:

| File | Description |
|---|---|
| `asd_vnir_raw_all.csv` | ASD FieldSpec 4 reflectance spectra, 350–2500 nm (1 nm), one row per sample |
| `isc_nir_raw_all.csv` | NIRVascan reflectance spectra, 901–1700 nm (native wavelengths), one row per sample |
| `db_soil_analysis_all.csv` | Reference soil data: total C (%), total N (%), pH (H2O), plant-available P (double lactate, mg 100 g⁻¹) |
| `profile_map.csv` | Sample-to-profile assignment used for the leave-profile-out split |
| `profile_map_full.csv` | As above, with sampling depth and ecosystem |

`id` links all files. `id = 0` is the Lucky Bay soil spectral standard (spectra
only); `id = 1–110` are the USA grassland samples and `id = 111–253` the German
peat samples. Column definitions are given in the README of the Zenodo record.

The OSSL case study downloads OSSL v1.3 (KSSL) into `data/ossl_v1.3/` on first
run; these files are not tracked in git.
