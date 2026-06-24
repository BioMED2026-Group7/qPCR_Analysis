# qPCR Data Analysis — Relative Expression

An interactive web app for analysing quantitative PCR (qPCR) results and
computing **relative mRNA expression** over time, with plots and CSV/PNG 
export.

The app is built with [Shiny for Python](https://shiny.posit.co/py/) and lives
entirely in a single file, [app.py].

---

## What the project does

You upload a qPCR result CSV files and the app walks you through the
full relative-expression workflow:

1. **Ingests qPCR CSVs.** Encoding, column separator and decimal separator are
   auto-detected (and can be overridden per file). The relevant columns
   (Sample, Target/Gene, Ct/Cq/Cp, and an optional Property/Task column) are
   located automatically from common column-name keywords.
2. **Verifies sample metadata.** Each Sample ID is parsed into a cell line and a
   timepoint. Negative controls (flagged in the Property column) and
   unparseable IDs are pre-selected for exclusion so you can confirm them before
   the analysis runs.
3. **Computes the analysis.** Mean Ct, a combined housekeeping-gene (HKG) Ct,
   ΔCt, ΔΔCt and relative expression **2^(-ΔΔCt)** (Livak & Schmittgen, 2001).
   Optionally, relative expression can be computed with **primer-efficiency
   correction** (Pfaffl / geometric-mean method). *Note: primer-efficiency
   values are not measured by the app — determine them in advance and enter them
   per gene and cell line.*
4. **Visualises & exports.** Renders an interactive Plotly figure with extensive
   appearance controls (per-group colours/markers/labels, axis ranges, ticks,
   grid, reference line, replicate overlay) and exports the result tables as a
   single annotated **CSV** and the figure as a high-resolution **PNG**.

The whole analysis is wired as a chain of reactive calculations, so changing any
input only recomputes the steps that actually depend on it.

## Why the project is useful

- **No coding required.** A point-and-click interface for a workflow that is
  otherwise done by hand in spreadsheets or one-off scripts.
- **Handles messy real-world exports.** Auto-detection of encoding (defaults to
  `latin1` so the micro sign `µ` never breaks parsing), separators and decimal
  commas means most instrument exports load without manual cleanup.
- **Transparent and reproducible.** Every intermediate table (mean Ct, HKG mean,
  ΔCt, ΔΔCt, normalised ratios) can be exported, so the numbers behind the plot
  are fully traceable.
- **Two established methods** in one place: the standard ΔΔCt method and
  efficiency-corrected quantification.

## Getting started

### Prerequisites

- Python 3.9 or newer
- The following Python packages:
  - `shiny`
  - `pandas`
  - `numpy`
  - `plotly`
  - `kaleido` 

### Running the app from the command line
Type in the following command and adjust your file path.
   shiny run "yourfilepath\app.py"

Then open the URL printed in the terminal (usually <http://127.0.0.1:8000>) in
your browser.

### Using the app

1. **1 · Upload & File Settings** — Upload aCSV files. The file's
   name (without the extension) becomes its dose / condition label. Check the
   auto-detected encoding, decimal and separator settings in the per-file
   preview, and click **Re-parse** if you adjust them.
2. **2 · Sample ID Verification** — Review the parsed Cell Line / Timepoint for
   each Sample ID, tick any samples to exclude (negative controls are
   pre-selected), then click **Confirm & proceed to analysis**.
3. **Controls** (left sidebar) — Choose the target gene, the housekeeping/
   reference gene(s), the analysis method (ΔΔCt or efficiency-corrected), the 
   reference timepoint, and the cell lines / doses to display. For the 
   efficiency method, enter primer efficiencies per gene and cell line.
4. **3 · Plot** — Inspect the interactive figure, tweak its appearance under
   *Plot Appearance*, and use the camera button to download a high-resolution
   PNG. Depending on the user needs, optical improvements, regarding plot design
   (e.g. axis appearance) might be necessary.
6. **4 · Export** — Select which result tables to include and download them as a
   single annotated CSV.

#### Expected input format

CSV files should contain at least the columns the app looks for by keyword:

| Purpose            | Recognised column-name keywords          |
| ------------------ | ----------------------------------------- |
| Sample             | `sample`, `probe`                         |
| Target / gene      | `target`, `gene`, `detector`, `assay`     |
| Ct value           | `ct`, `cq`, `cp`                          |
| Well type (opt.)   | `property`, `task`, `content`, `type`     |

Sample IDs are expected to follow a `CellLine ... Timepoint` convention (split on
whitespace; the first token is the cell line, the last token supplies the
numeric timepoint, e.g. `HeLa 24h`). Negative controls should be marked in the
Property column (e.g. `Neg.` / `Negative`).

## Where to get help

- **Method background:** Livak & Schmittgen (2001) for the ΔΔCt method;
  Pfaffl (2001) & Vandesompele (2002) for efficiency-corrected quantification.
- **Framework documentation:** [Shiny for Python](https://shiny.posit.co/py/)
  and [Plotly Python](https://plotly.com/python/).
- **Project-specific questions:** contact the maintainer (see below). If you hit
  a parsing problem, the in-app warning notifications usually point to the cause
  (missing Sample/Gene/Ct columns, wrong decimal separator, or a Sample ID with
  no extractable timepoint).

## Maintainers and contributors

This app was developed as part of the module **BWB 27A — Projektlernlabor
BioMED** at Reutlingen University. It was written by the project team
using Claude Code (Model: Opus 4.8). Review and verification of accurate 
calculation were done by the maintainers. 

- **Maintainer:** 
   Project Team: Emilia Sautter, Moritz Grube, Malina Gottmann, Maren Hageloch, 
                 Janne Lippok, Nele Tatsch


Contributions or suggestions are welcome — please get in touch with the 
maintainer.
