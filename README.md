# tidyexposomics-pruebas

Proyecto para la disección, evaluación y benchmarking de **`tidyexposomics` (`v1.0.0`)** y su viabilidad para integración transcriptómica scRNA-seq / pseudobulk + exposoma (con foco en `hca_lung.RData` y benchmark base en `expom_1.RData`).

## Estructura del Proyecto

```text
tidyexposomics-pruebas/
├── README.md                                  # Documentación general y flujo de trabajo
├── .gitignore                                 # Exclusiones de Git (reporte principal incluido)
├── tidyexposomics-pruebas.Rproj               # Configuración RStudio
├── renv.lock / renv/                          # Dependencias reproducibles con renv
├── R/                                         # Funciones helper puras y reutilizables
│   ├── io_helpers.R                           # Carga aislada (.RData) y gestión de directorios
│   ├── audit_helpers.R                        # Auditoría de MultiAssayExperiment, ensayos y colData
│   └── exwas_helpers.R                        # Wrappers tryCatch sin <<-, completitud y resúmenes ExWAS
├── data/
│   ├── raw/                                   # Datos originales de Zenodo (inmutables)
│   └── processed/                             # Datos derivados opcionales
├── scripts/
│   ├── README.md                              # Orden de ejecución de scripts
│   ├── 00_inspect_raw_bundle.R                # Inventario global de todos los .RData en data/raw/
│   ├── 01_expom1/                             # Benchmark validado sobre expom_1.RData
│   │   ├── 01_audit_expom1.R
│   │   ├── 02_test_tidyexposomics_api.R
│   │   └── 03_validate_expom1_results.R
│   └── 02_hca_lung/                           # Disección Core ExWAS sobre hca_lung.RData
│       ├── 01_profile_hca_lung.R
│       ├── 02_run_hca_qc_and_pca.R
│       └── 03_run_hca_core_exwas.R
├── results/
│   ├── expom_1/                               # Salidas del benchmark expom_1
│   ├── hca_lung/                              # Tablas y figuras de hca_lung
│   ├── tables/                                # Inventario global del bundle raw
│   └── reports/
│       └── hca_lung_dissection_report.md      # Reporte técnico y biológico (versionado en Git)
└── tests/
    └── testthat/
        └── test-resultados.R                  # Pruebas unitarias y de consistencia de salidas
```

## Ejecución y Pruebas

```bash
Rscript scripts/00_inspect_raw_bundle.R
Rscript scripts/01_expom1/01_audit_expom1.R
Rscript scripts/01_expom1/02_test_tidyexposomics_api.R
Rscript scripts/01_expom1/03_validate_expom1_results.R
Rscript scripts/02_hca_lung/01_profile_hca_lung.R
Rscript scripts/02_hca_lung/02_run_hca_qc_and_pca.R
Rscript scripts/02_hca_lung/03_run_hca_core_exwas.R

Rscript -e 'testthat::test_dir("tests/testthat", stop_on_failure = TRUE)'
```
