# Per-Source Curated Literature Data (`ADH1_Sc`)

Each subfolder (`<ref_id>_<FirstAuthor><Year>/`) contains the human-verified factual data extracted from a single publication or thesis:

- `values.csv`: Tabulated kinetic constants, assay conditions, and notation-conversion provenance following [`templates/EXTRACTION_TEMPLATE.md`](../../../../templates/EXTRACTION_TEMPLATE.md).
- `*_digitized.csv` / `*_constants.csv` / `*_raw_rates.csv`: Additional primary rate curves or supplementary tables used for validation and global inhibition refitting. Every digitized figure CSV reports both the **original chart-axis coordinates and labels** (`plot_x`, `plot_x_label`, `plot_y`, `plot_y_label`) for direct visual checking against `overlays/*.png` and **separate standardized-unit columns** (`*_mM`, `rate`, `value`) together with an explicit **`conversion_note`** column documenting the exact transformation.
- `calib/*.json`: Affine tick-mark pixel-to-data calibration maps for digitized or overlaid figures.
- `overlays/*.png`: Back-projection verification overlays plotting extracted CSV points onto the cropped source figure panel so data extraction accuracy can be visually verified. *(Third-party figure backgrounds are excluded from CC BY 4.0; see `COPYRIGHT_NOTICE.txt`.)*

Copyrighted source PDFs, raw full-page scans, and internal draft working notes are intentionally excluded from this repository.
