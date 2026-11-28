# Scripts de Análisis y Disección

Todos los scripts deben ejecutarse desde la raíz del proyecto (`Rscript scripts/...`) para que `.Rprofile` active `renv` y cargue los módulos compartidos en `R/`.

## Inventario Inicial
- `00_inspect_raw_bundle.R`: Inventaría los `.RData` de `data/raw/` en `results/tables/`.

## Benchmark `expom_1` (`scripts/01_expom1/`)
1. `01_audit_expom1.R`: Audita `expom_1.RData`, resultados embebidos, missingness y varianza génica.
2. `02_test_tidyexposomics_api.R`: Evalúa funciones clave de `tidyexposomics` con `run_safe_step()`.
3. `03_validate_expom1_results.R`: Extrae y valida asociaciones y DEGs vía `extract_results()`.

## Disección `hca_lung` (`scripts/02_hca_lung/`)
1. `01_profile_hca_lung.R`: Perfilado estructural, de donantes/estudios y de las 12 exposiciones.
2. `02_run_hca_qc_and_pca.R`: Pruebas empíricas de `pivot_*`, `plot_missing`, `run_normality_check` y `run_pca`.
3. `03_run_hca_core_exwas.R`: Core ExWAS (`run_exposure_omics_association`) sin ajustar, con covariables con `NA`, sin `NA` y filtro por varianza.
