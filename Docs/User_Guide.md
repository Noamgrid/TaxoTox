# TaxoTox User Guide

TaxoTox is an R Shiny application for aquatic mixture toxicity screening. Given a table of
pollutant concentrations, it calculates Toxic Units (TU) and the Pollution Toxicity Index
(PTI) for algae, crustaceans, and fish, using species-sensitivity data from the US EPA
ECOTOX Knowledgebase.

This guide walks through using the app end to end.

**Live app**: [https://yairsuari.shinyapps.io/TaxoTox/](https://yairsuari.shinyapps.io/TaxoTox/)


---

## Quick Start

The app is a single page of cards, read top to bottom. Each step card explains itself and
stays locked until the previous step is done. A progress bar under the header stays visible
as you scroll: it shows which step you're on, and clicking a step jumps to it. Finished steps
fold into a one-line summary; click **Change** to open one again.

1. **Upload your data** — pick the data layout that matches your file (an example of each
   layout is shown), then click **"Upload samples"**.
2. **Check CASRN matches & calculate** — review the matched CAS Registry Numbers, fill in any
   missing ones, then click **"Submit selected lines and calculate toxicity"**.
3. **Results** — how to read the PTI, the plots and tables, and **"Download results (Excel)"**.

The sections below cover each step in detail.

---

## Running TaxoTox

Open the hosted app — nothing to install: [https://yairsuari.shinyapps.io/TaxoTox/](https://yairsuari.shinyapps.io/TaxoTox/)

---

## Preparing Your Input File

**Accepted formats**: CSV, TSV, TXT, XLS, XLSX.

> ⚠️ **All concentrations must be in ng/L** (nanograms per litre). The app does not
> convert units for you — values entered in µg/L, mg/L, ppb, or any other unit will be
> silently treated as ng/L and produce incorrect Toxic Unit / PTI results. Convert your
> data to ng/L before uploading.

> ⚠️ **The data must be clean.** The table may contain only pollutant names, sample names
> and numeric values. Remove any metadata (units, notes, detection limits, extra header
> rows) and any signs such as `<`, `>` or `-` before uploading.

The app accepts two layouts and auto-detects which one you're using:

**Layout A — pollutant names in the first column (default)**

| Compound    | Station1 | Station2 | ... |
|---|---|---|---|
| Caffeine    | 10.5 | 18.2 | ... |
| Atrazine    | 2.1  | 0.5  | ... |
| Bisphenol A | 2.1  | 0.3  | ... |

**Layout B — station names in the first column**

| Station  | Caffeine | Atrazine | Bisphenol A | ... |
|---|---|---|---|---|
| Station1 | 10.5 | 2.1 | 2.1 | ... |
| Station2 | 18.2 | 0.5 | 0.3 | ... |

Layout B is automatically transposed to Layout A before processing. If more than 75% of
the names in the first column aren't recognised as compounds, the app will offer to
transpose the data for you — a useful signal that the wrong layout was selected.

---

## Step 1 — Upload Your Data

In the **Upload your data** card (step 1), choose the matching **Data layout** radio
button (the card shows an example of the selected layout), leave **"Search PubChem for
unrecognised pollutant names"** ticked unless you want to skip the online lookup, then click
**"Upload samples"**. The app immediately resolves compound names to CAS Registry Numbers
(CASRNs) and scrolls down to step 2.

> 🎥 **Screencast — Preparing & Uploading Your Data**
> Shows: formatting an input file (choosing Layout A vs Layout B, confirming concentrations
> are in ng/L), selecting the matching data layout, and uploading the file.
> `[ADD YOUTUBE LINK]`

---

## Step 2 — Resolve CASRN Matches

This happens in the **Check CASRN matches & calculate** card (step 2). Compound names are
resolved through up to three layers:

1. **Known_CAS (instant, always on)** — a curated internal table of commonly monitored
   compounds. Exact matches are confirmed automatically.
2. **PubChem REST API (optional)** — toggle with the **"Search PubChem for unrecognised
   pollutant names"** checkbox in the step 1 card. PubChem suggestions appear pre-ticked in the
   matching table; untick any incorrect ones.
3. **Manual entry** — names with no match appear as **Manual** rows at the top of the table.
   Type the CASRN (e.g. `107-13-1`) and tick the row.

The table lists only the names that need you. Names matched automatically from Known_CAS
are folded under **"✓ N compounds matched automatically — show list"**.

Then click **"Submit selected lines and calculate toxicity"**: the ticked rows are confirmed and
the toxicity is calculated in one step. Rows left without a CASRN are left out of the
calculation and listed in a form below the table, where you can still add a CASRN
(**"Add CASRN"**) and click **"Recalculate toxicity"**. The full matching log is under
**Matching log**.

The **Advanced assessment** checkbox (off by default), just above the button, adds the
optional methods described below.

If two rows resolve to the same CASRN (e.g. a compound listed under two synonyms), the app
shows a duplicate-CASRN warning — both rows will still be summed into the PTI, effectively
double-counting that compound, so remove one before proceeding.

> 🎥 **Screencast — Resolving CASRN Matches**
> Shows: reviewing PubChem candidates, submitting selected matches, and manually entering
> a CASRN for an unmatched compound.

[![Watch: Resolving CASRN Matches](https://img.youtube.com/vi/Md_Fhz-2pRQ/0.jpg)](https://youtu.be/Md_Fhz-2pRQ)

---

## Step 3 — Calculate Toxicity

The calculation runs when you click **"Submit selected lines and calculate toxicity"** (or
**"Calculate toxicity"** when there is nothing to review). For each compound *i*, sample *j*, and taxonomic group
*g* (algae, crustacean, fish):

```
TUᵢⱼ = Cᵢⱼ (ng/L) / median LC50ᵢ (ng/L)
PTIⱼ = Σᵢ TUᵢⱼ
```

**Risk interpretation:**

| PTI | Interpretation |
|---|---|
| ≥ 1.0 | Acute risk — mixture may cause lethal or immobilisation effects |
| 0.1 – 1.0 | Chronic risk — sub-lethal effects on sensitive species possible |
| < 0.1 | Low risk — mixture unlikely to cause measurable toxicity |

Compounds with no ECOTOX data but a modelled prediction (CompTox/OPERA) are flagged with
a `~` prefix (e.g. `~ibuprofen`) in table headers and Excel exports, denoting extra
uncertainty in that value.

**Where to find the results:**

- **In the app** — the **Results** card (step 3) unlocks and the page scrolls to it. It has
  **Plots** (the most toxic samples per taxonomic group, split by compound contribution) and
  **Tables** (full per-compound TU/PTI tables, colour-coded by the risk thresholds above).
  See *Step 4 — Viewing Results* below for details.
- **In Excel** — clicking **"Download results"** exports the same per-compound TU/PTI
  values (plus the original data, CASRN report, and toxicity coverage) as a multi-sheet
  workbook. See *Step 4 — Viewing Results → Download Results* below for the full sheet
  layout.

> 🎥 **Screencast — Calculating Toxicity**
> Shows: clicking "2. Calculate Toxicity", the results populating the Toxicity Plots and
> Toxicity Tables tabs, and the corresponding output in the downloaded Excel workbook.

[![Watch: Calculating Toxicity](https://img.youtube.com/vi/oRKlXdP2H1E/0.jpg)](https://youtu.be/oRKlXdP2H1E)

---

## Step 4 — Viewing Results

The **Results** card (step 3) starts with one summary tile per taxonomic group (algae,
crustaceans, fish, in the plot colours). Each tile shows the highest PTI and how many samples
are acute (≥ 1) or chronic (0.1–1); click a tile to jump to that group's plot. Then come the
risk-interpretation table above and:

- **Plots** — one stacked bar chart per taxonomic group (algae, crustaceans,
  fish), titled in the group's colour (algae green, crustaceans red, fish blue). Each chart
  shows the top 5, the top 10 or all samples by RQtg (the summed Toxic Units; choose with the
  **Top 5 / Top 10 / All samples** selector), with each bar split into the contribution of that
  group's five most toxic compounds (ranked by their summed TU across the samples shown)
  and a grey **Other** segment for the remaining compounds. A compound keeps the same colour
  in every chart. Dashed lines mark the chronic (0.1, orange) and acute (1.0, red) thresholds;
  the acute line is drawn only when a sample reaches at least 0.5.
- **Tables** — full per-compound TU / PTI tables per group, colour-coded by
  the risk thresholds above (orange ≥ 0.1, red ≥ 1.0).

Read the disclaimer at the bottom of the Results card before interpreting results —
TaxoTox is a research screening tool, not a basis for regulatory decisions on its own.

> 🎥 **Screencast — Viewing Results**
> Shows: navigating the Toxicity Plots and Toxicity Tables tabs, hovering a plot,
> filtering a table, then clicking "3. Download Results" and opening the resulting
> workbook (or zip, if Advanced Assessment was used).

[![Watch: Viewing Results](https://img.youtube.com/vi/KDTR450KU7w/0.jpg)](https://youtu.be/KDTR450KU7w)

### Download Results

Click **"Download results (Excel)"** in the Results card. The standard export is a single Excel workbook with these
sheets:

- **Legend** — formulas, risk thresholds and the disclaimer
- **Plots** — the three charts from the app, using the Top 5 / Top 10 /
  All samples choice selected in the app when you download
- **Original data** — the uploaded concentration matrix (ng/L)
- **Algae / Crustacean / Fish toxicity** — per-compound TU and PTI per sample
- **CASRN Report** — matched and unmatched compounds with CASRNs
- **Toxicity Coverage** — which taxonomic groups have ECOTOX data for each compound

If any Advanced Assessment method is enabled, a second workbook (one sheet per method ×
taxonomic group) is produced and both files are bundled into a single `.zip`.

---

## Optional — Advanced Assessment

In step 2, tick **"Advanced assessment"** (off by default) and choose the methods to run
alongside the standard calculation on the same button press:

- **HC5-based TU/PTI** — uses the 5th-percentile Species Sensitivity Distribution
  (HC5) instead of the median LC50 as the denominator, a more protective, regulatory-style
  threshold. Produces systematically higher PTI values than the standard method. The HC5
  worksheet also includes an **`msPAF_EC50`** column next to `PTI` — the multi-substance
  Potentially Affected Fraction (de Zwart & Posthuma, 2005), the probability that a
  randomly drawn species from that taxon's community is at or above its own EC50, read
  directly off the underlying Species Sensitivity Distribution rather than just whether
  the toxic-unit sum crosses 1. It's built from the same acute LC50/EC50/IC50 SSD fits as
  HC5 itself (per-taxon effect-code filtered — see `TaxoTox_Technical_Methods.md` Section
  5.4) — a second way of reading the same computation, not a separate method — so it
  shares HC5's coverage and caveats. It is **not** the same metric as the chronic
  "msPAF-NOEC" reported elsewhere in the ecotoxicology literature (a different,
  chronic-endpoint SSD with its own ~5%-protective calibration convention); do not compare
  the two directly. See `TaxoTox_Technical_Methods.md` Section 5.5 for the formula and
  derivation.
- **Benchmark Hazard Index** — replaces the LC50 denominator with a national regulatory
  benchmark: **US EPA Aquatic Life Benchmarks**, the only framework this method offers —
  checking the box is all that's needed, there's no separate framework to pick. Three
  other frameworks (EU EQS, AU ANZG, CA CCME) were evaluated and removed because their
  compound coverage in TaxoTox's reference table was too low to be useful (each under 3%,
  vs. US EPA's ~9–10%) — see `TaxoTox_Technical_Methods.md` Section 6.3.
- **Independent Action (IA)** — an alternative to the default Concentration Addition
  model; treats compounds as acting independently rather than additively. More appropriate
  when a mixture is dominated by one or two potent, specifically-acting compounds.
- **CAMA** — applies Concentration Addition within groups of compounds sharing the same
  mode of action, then Independent Action across groups. Mode of Action groups come from
  a real, externally curated database (Kramer et al. 2024) rather than a fixed category
  list, and compounds it doesn't classify get an explicit `unknown` group rather than
  being assumed to act by baseline narcosis. Real classifications currently cover only
  ~11% of TaxoTox's compound universe, so CAMA produces **two output variants** per
  taxonomic group: one including the `unknown`-MoA compounds as their own group, and one
  ("known MoA") excluding them entirely — compare the two to see how much the
  unclassified compounds are driving the result. Expect CAMA's `E_mix` to track the
  standard PTI closely for most samples regardless of coverage — the two mathematically
  converge whenever every mode-of-action group's toxic-unit sum stays well below 1 (true
  for the great majority of real water samples); CAMA meaningfully diverges from PTI only
  when one mode-of-action group is concentrated enough on its own to approach or exceed a
  toxic-unit sum of 1. See `TaxoTox_Technical_Methods.md` Section 10.5 for details and a
  worked diagnostic against TaxoTox's own sample datasets.
- **Nowell PTI — Sensitive & Median (Nowell et al. 2014)** — uses the USGS NAWQA
  Pesticide Toxicity Index (PTI) methodology (Nowell, Norman, Moran, Martin & Stone,
  2014, *Sci. Total Environ.* 476–477:144–157), the reference method behind the
  published NWQN/RSQA PTI values many USGS water-quality studies report. This one
  checkbox always computes **two** denominators, both read directly from Nowell et
  al.'s own published reference table (their Supplementary Appendix B), not recomputed
  from ECOTOX:
  - **Sensitive-PTI** (denominator: "sensitive toxicity concentration", STC) — the
    screening index used by Covert et al. (2020) and NWQN reports.
  - **Median-PTI** (denominator: "median toxicity concentration", MTC) — robust to
    outliers, better for comparing samples/sites; needed to reproduce an external
    validation study for cladocerans that Sensitive-PTI alone did not match.

  Results appear in four Excel sheets — `Nowell Sens-PTI (Fish)`, `Nowell Sens-PTI
  (Cladoceran)`, `Nowell Median-PTI (Fish)`, `Nowell Median-PTI (Cladoceran)` — each
  labeled with its index so the two are never confused. Covers **fish and cladocerans
  only** (Nowell's method doesn't include algae, and TaxoTox doesn't model their third
  taxon, benthic invertebrates); the cladoceran denominator is restricted to the 17
  cladoceran genera Nowell et al. tested, not TaxoTox's full crustacean group, so
  results are directly comparable to published cladoceran-PTI values in a way the
  Benchmark Hazard Index method (a cross-invertebrate regulatory value) is not.
  Coverage is narrower than the other methods since it's limited to the ~480 fish and
  ~460 cladoceran-genus pesticides/degradates Nowell et al. published STC/MTC values
  for. See `TaxoTox_Technical_Methods.md` Section 10.6 for the full algorithm.

Full formulas, data sources, and validation for each method are in
`TaxoTox_Technical_Methods.md` (Sections 5, 5.5, 6, 10, 10.5).

> 🎥 **Screencast — Advanced Assessment**
> Shows: enabling an advanced method (e.g. Benchmark Hazard Index) and locating the
> corresponding sheet in the downloaded workbook.

[![Watch: Advanced Assessment](https://img.youtube.com/vi/9EwMXNivGl0/0.jpg)](https://youtu.be/9EwMXNivGl0)

---

## Troubleshooting / FAQ

**Nothing matched after upload / most compounds are unresolved.**
Check that you selected the correct data layout (Layout A vs B). If more than 75% of the
first-column names are unrecognised, the app will prompt you to transpose automatically.

**The "Calculate toxicity" button stays greyed out.**
No compound has a CASRN yet. Tick at least one row in the step 2 table, or enter a CASRN
for a Manual row.

**I see a duplicate-CASRN warning.**
Two rows in your file resolved to the same compound (usually two synonyms). Remove one
before calculating, or the compound's concentration will be double-counted in the PTI.

**A compound in my results has a `~` in front of its name.**
No ECOTOX experimental data exists for that compound; the denominator is a modelled
(CompTox/OPERA) prediction instead, which carries additional uncertainty.

**A compound has no PTI contribution at all in one taxonomic group.**
Neither ECOTOX data nor a model prediction exists for that compound in that group (most
commonly algae, since no OPERA endpoint exists for algae). It contributes zero to that
group's PTI, which may underestimate risk — see the Limitations section of
`TaxoTox_Technical_Methods.md`.

**Can I contribute a new CASRN back to the shared reference table?**
Yes — manually entered CASRNs are logged automatically for later curation into
`Known_CAS`. No action needed on your part beyond entering them correctly.

---

## Citing TaxoTox

See the accompanying journal paper for the citation. Methodological detail, data
provenance, and validation results are documented in
[`TaxoTox_Technical_Methods.md`](TaxoTox_Technical_Methods.md).
