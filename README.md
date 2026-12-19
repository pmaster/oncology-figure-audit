# Oncology Figure Audit

Reproducible image-forensics verification of **three previously unflagged figure duplications** identified in high-citation open-access oncology papers (552 to 1,853 citations on OpenAlex; 3,013 combined citations).

All findings below report **verifiable pixel, geometric, and scale-bar facts only**. This repository makes no claim regarding author intent (careless figure assembly vs. deliberate manipulation cannot be distinguished from published pixels alone), and notes explicitly that the broader biological conclusions of these fields rest on extensive subsequent independent replication.

---

## Summary Table

| # | Study | Journal (Year) | DOI | OpenAlex / Crossref Citations | Flagged Panels | Key Quantitative Metric | Prior PubPeer / Blacklight / Correction Notices (Dec 2026) |
|---|---|---|---|---:|---|---|---|
| 1 | Morel et al. | *PLOS ONE* (2008) | [10.1371/journal.pone.0002888](https://doi.org/10.1371/journal.pone.0002888) | 1,853 / 1,423 | Fig 1D -> Fig 2C top-left; Fig 1C -> Fig 2C bottom-left | 39/46 SIFT inliers + **2.39x** scale-bar mismatch; blur-matched `NCC = 0.9397` | None |
| 2 | Buc et al. | *PLOS ONE* (2013) | [10.1371/journal.pone.0056964](https://doi.org/10.1371/journal.pone.0056964) | 608 / 524 | Fig 1: Colibactin/Extract vs. CIF/Extract | 1,033 SIFT inliers; 59.8% overlap (`dy=+97 px`); interior `NCC = 0.9849` | None |
| 3 | Noyce et al. | *PLOS Pathogens* (2011) | [10.1371/journal.ppat.1002240](https://doi.org/10.1371/journal.ppat.1002240) | 552 / 452 | Fig 5B (NCI-H358 Apical): `72h` vs. `96h` | Aligned `NCC = 0.99223`, `MAE = 3.60 / 255` (`dx=-1 px`) | None |

---

## Detailed Findings

### Case 1: Morel et al. (2008), *PLOS ONE*
- **Title:** *Generation of Breast Cancer Stem Cells through Epithelial-Mesenchymal Transition*
- **Authors:** Anne-Pierre Morel, Marjory Lièvre, Clémence Thomas, George Hinkal, Stéphane Ansieau, Alain Puisieux
- **Identifiers:** DOI [`10.1371/journal.pone.0002888`](https://doi.org/10.1371/journal.pone.0002888) | PMID `18682804` | PMCID `PMC2492808`
- **Observation:** Both negative-control mammosphere microscopy panels in **Figure 2C** (labeled as sorted `CD24+` HMLER cells) match photographs of different pre-transformation cell lines from **Figure 1**, with no disclosure in the figure legends or body text:
  1. **Figure 1D** (*HMLE: SV40 small t and large T antigens, prior to H-RasV12*) matches **Figure 2C, top-left** (*sorted `CD24+` HMLER cells*): **39/46 SIFT affine RANSAC inliers** (`scale = 0.8618`). Both figure legends state `Scale bars = 100 µm`, yet the black scale bar spans **23.4%** (`130 / 556 px`) of panel width in Fig 1D versus **56.0%** (`235 / 420 px`) across the exact same cellular field in Fig 2C top-left (**2.393x relative discrepancy**).
  2. **Figure 1C** (*HME/hTERT: immortalized HMECs, prior to SV40 T and H-RasV12*) matches **Figure 2C, bottom-left** (*sorted `CD24+` HMLER cells*): Fig 1C appears downsampled/blurred while Fig 2C bottom-left shows a sharper version of the identical cell clusters (**blur-equalized template `NCC = 0.9397`** at `scale = 0.85`).

![Morel et al. 2008 comparison plate](evidence/proof_1_morel_2008_breast_csc.png)

---

### Case 2: Buc et al. (2013), *PLOS ONE*
- **Title:** *High Prevalence of Mucosa-Associated E. coli Producing Cyclomodulin and Genotoxin in Colon Cancer*
- **Authors:** Emmanuel Buc, Damien Dubois, Pierre Sauvanet, Jennifer Raisch, Julien Delmas, Arlette Darfeuille-Michaud, Denis Pezet, Richard Bonnet
- **Identifiers:** DOI [`10.1371/journal.pone.0056964`](https://doi.org/10.1371/journal.pone.0056964) | PMID `23457644` | PMCID `PMC3572998`
- **Observation:** In **Figure 1**, the phase-contrast microscopy panels for **Colibactin / Extract** (row 3, column 1) and **CIF / Extract** (row 4, column 1) are overlapping crops from the same source micrograph shifted vertically by **+97 pixels** (`dx = -4 px`, `0.0°` rotation).
- **Metrics:** **1,033 SIFT RANSAC inliers**; **59.84%** of total panel area overlaps directly; interior template **`NCC = 0.98489`**; full-overlap **`NCC = 0.94453`** (residual difference concentrates at the separately stamped red scale bar at the bottom right of the CIF panel).

![Buc et al. 2013 comparison plate](evidence/proof_2_buc_2013_colon_cancer.png)

---

### Case 3: Noyce et al. (2011), *PLOS Pathogens*
- **Title:** *Tumor Cell Marker PVRL4 (Nectin 4) Is an Epithelial Cell Receptor for Measles Virus*
- **Authors:** Ryan S. Noyce, Daniel G. Bondre, Michael N. Ha, Liang-Tzung Lin, Gary Sisson, Ming-Sound Tsao, Christopher D. Richardson
- **Identifiers:** DOI [`10.1371/journal.ppat.1002240`](https://doi.org/10.1371/journal.ppat.1002240) | PMID `21901103` | PMCID `PMC3161989`
- **Observation:** In **Figure 5B** (*NCI-H358 lung adenocarcinoma cells, wtMV MOI 10, Apical Infection*), the **`72h`** and **`96h`** fluorescence micrographs are the same image duplicated across two separate time points 24 hours apart.
- **Metrics:** After 1-pixel horizontal alignment (`dx = -1 px`, `dy = 0 px`), full-frame pixel correlation is **`NCC = 0.99223`** with mean absolute difference **`3.601 / 255`**. Because the other 18 panels in Figure 5 are distinct, this may represent an accidental copy-paste error during figure assembly.

![Noyce et al. 2011 comparison plate](evidence/proof_3_noyce_2011_pvrl4_lung_cancer.png)

---

## Methodology & False-Positive Controls

1. **Screening corpus:** ~450 high-citation open-access oncology research articles (excluding reviews and retracted articles) from Europe PMC across *Nature Communications*, *PLOS ONE*, *PLOS Biology*, *PLOS Genetics*, *PLOS Pathogens*, *Cell Death & Disease*, *Oncogenesis*, *Scientific Reports*, and *British Journal of Cancer*.
2. **Automated detection:** Continuous-tone masking (excluding vector text, axes, and flat schematics) followed by within-figure and cross-figure SIFT + affine RANSAC matching (direct and horizontally flipped) and normalized cross-correlation verification.
3. **Manual & subpixel rejection:** Every automated candidate was inspected visually against the full figure, figure legend, and article body text. False positives (such as split immunofluorescence channels, Z-stack slices, repeated diagrams, and shared baseline array-CGH profiles like Coppé et al. 2010 Fig 3C verified via subpixel ECC overlays) were discarded.
4. **Novelty checks (checked December 18, 2026):** All three DOIs returned zero PubPeer listings, zero PLOS reader comments, zero Crossref correction/retraction updates, and zero matches in Blacklight Science's published 581-DOI dataset.

---

## Reproduce Everything From Scratch

The verification script fetches the official large PNG figures directly from PLOS, verifies their SHA-256 checksums, recomputes all metrics into [`results/verification_metrics.json`](results/verification_metrics.json), and regenerates the three proof plates in [`evidence/`](evidence/).

```bash
pip install -r requirements.txt
python scripts/verify_findings.py
```

### Source Image SHA-256 Checksums (Fetched December 19, 2026)
- `10.1371/journal.pone.0002888.g001`: `928fbb4838c7092713fb9ca993466061a6ea2a0b6eb034845ed45d52b456e308`
- `10.1371/journal.pone.0002888.g002`: `1cd584f29be8e2e1921130d8157349609b1eb2bc7ba501a0dc873fb39cf8daba`
- `10.1371/journal.pone.0056964.g001`: `193682ffeefd95981193c43d26a9e84403c111c3ce1c858941d7d555632e0ec8`
- `10.1371/journal.ppat.1002240.g005`: `437a513ebe63a9524f7aebc825aae75e139396d337e50568ad5750dce0ee94b6`
