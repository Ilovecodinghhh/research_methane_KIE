# Methane KIE Integration into 3D Chemical Transport Models (CTMs)
## Technical Data for Isotope-Enabled Atmospheric Modeling

**Date:** 2026-05-11  
**Scope:** Kinetic parameters, source signatures, the α_OH controversy, stratospheric enrichment, and isotope-enabled models

---

## 1. Best-Estimate Kinetic Parameters for the Three Main Sinks

### 1.1 Arrhenius Coefficients for CH₄ + OH

The dominant tropospheric sink. Rate constant for total CH₄:

| Parameter | Value | Source |
|---|---|---|
| k(298K) | 6.3 × 10⁻¹⁵ cm³ molecule⁻¹ s⁻¹ | JPL 19-5 (Burkholder et al., 2020) |
| A | 2.45 × 10⁻¹² cm³ molecule⁻¹ s⁻¹ | JPL 19-5 |
| E_a/R | 1775 K | JPL 19-5 |
| k(T) | 2.45 × 10⁻¹² exp(−1775/T) | JPL 19-5 |
| f(298) | 1.10 | JPL 19-5 (uncertainty factor) |

**Isotopologue-specific KIE (CH₄ + OH):**

| Isotopologue | α (= k_light/k_heavy) | ε (‰) | Source |
|---|---|---|---|
| ¹³CH₄ | 1.0039 ± 0.0004 | −3.9 ± 0.4 | Saueressig et al. (2001) |
| ¹³CH₄ (alternative) | 1.0054 ± 0.0009 | −5.4 ± 0.9 | Cantrell et al. (1990) |
| CH₃D | 1.294 ± 0.018 | −227 ± 14 | Saueressig et al. (2001) |
| CH₃D (T-dependent) | 1.097 · exp(49/T) | — | Saueressig et al. (2001) |

### 1.2 Arrhenius Coefficients for CH₄ + Cl

Important in marine boundary layer and stratosphere:

| Parameter | Value | Source |
|---|---|---|
| k(298K) | 1.0 × 10⁻¹³ cm³ molecule⁻¹ s⁻¹ | JPL 19-5 |
| A | 7.3 × 10⁻¹² cm³ molecule⁻¹ s⁻¹ | JPL 19-5 |
| E_a/R | 1280 K | JPL 19-5 |
| k(T) | 7.3 × 10⁻¹² exp(−1280/T) | JPL 19-5 |

**Isotopologue-specific KIE (CH₄ + Cl):**

| Isotopologue | α | ε (‰) | T-dependence | Source |
|---|---|---|---|---|
| ¹³CH₄ | 1.066 ± 0.02 (297K) | −62 ± 19 | 1.043 · exp(6.455/T) | Saueressig et al. (1995) |
| ¹³CH₄ | 1.059 ± 0.003 (298K) | −56 ± 3 | — | Crowley et al. (1999) |
| CH₃D | 1.508 ± 0.04 (297K) | −337 ± 18 | 1.278 · exp(51.31/T) | Saueressig et al. (2001) |

### 1.3 Arrhenius Coefficients for CH₄ + O(¹D)

Stratospheric sink (minor in troposphere):

| Parameter | Value | Source |
|---|---|---|
| k(298K) | 1.75 × 10⁻¹⁰ cm³ molecule⁻¹ s⁻¹ | JPL 19-5 |
| Branching: CH₃ + OH | 0.75 ± 0.15 | JPL 19-5 |
| Branching: CH₃O/CH₂OH + H | 0.20 ± 0.10 | JPL 19-5 |
| Branching: CH₂O + H₂ | 0.05 ± 0.05 | JPL 19-5 |

**Isotopologue-specific KIE (CH₄ + O(¹D)):**

| Isotopologue | α | ε (‰) | T-dependence | Source |
|---|---|---|---|---|
| ¹³CH₄ | 1.013 ± 0.002 | −12.9 ± 2 | Negligible (223–295K) | Saueressig et al. (2001) |
| CH₃D | 1.066 ± 0.002 | −64 ± 2 | Negligible (223–295K) | Saueressig et al. (2001) |

### 1.4 Soil Sink

| Isotopologue | α | ε (‰) | Source |
|---|---|---|---|
| ¹³CH₄ | ~1.020 | ~−20 | Tyler et al. (1994); Snover & Quay (2000) |
| CH₃D | ~1.066 | ~−66 | Snover & Quay (2000); Reeburgh et al. (1997) |

### 1.5 Best-Estimate Summary Table for CTM Implementation

| Sink | ε¹³C (‰) | εD (‰) | Recommended α¹³C | Recommended αD | Notes |
|---|---|---|---|---|---|
| OH (troposphere) | −3.9 (or −5.4) | −227 | 1.0039 (or 1.0054) | 1.294 | See §3 for controversy |
| Cl (MBL + stratosphere) | −62 | −337 | 1.066 | 1.508 | Strong T-dependence |
| O(¹D) (stratosphere) | −13 | −64 | 1.013 | 1.066 | Weak T-dependence |
| Soil | −20 | −66 | 1.020 | 1.066 | Variable by ecosystem |

---

## 2. Isotopic Source Signatures — The "Global Isotopic Map"

### 2.1 Key Databases

| Database | Coverage | Reference |
|---|---|---|
| Sherwood et al. (2017) — ESSD v2017 | 10,706 samples (8,734 fossil, 1,972 non-fossil) from 190 published references. δ¹³C and δ²H for fossil fuel, microbial, and biomass burning sources. | [10.5194/essd-9-639-2017](https://doi.org/10.5194/essd-9-639-2017) |
| Sherwood/Lan (2020) — NOAA GML update | 9,477 measurements, expanded non-fossil and geographic coverage. | [NOAA GML ARC #135](https://gml.noaa.gov/ccgg/arc/?id=135) |
| Schwietzke et al. (2016) | Re-analysis of global CH₄ budget using weighted source signatures. Showed fossil fuel emissions ~50% higher than previously estimated due to lighter δ¹³C. | [10.1038/nature19797](https://doi.org/10.1038/nature19797) |
| ESSD Preprint 2025 (Copernicus) | New global gridded δ¹³C-CH₄ dataset (1998–2022) with sensitivity analysis for inversions. Coupled with CIF/LMDz. | [10.5194/essd-2025-668](https://doi.org/10.5194/essd-2025-668) |

### 2.2 Global Mean δ¹³C Source Signatures (Model Inputs)

| Source Category | δ¹³C-CH₄ (‰ VPDB) | δ²H-CH₄ (‰ VSMOW) | Notes |
|---|---|---|---|
| **Fossil fuel (conventional gas)** | −44 ± 10 | −180 ± 40 | Lighter than previously assumed; Sherwood 2017 mean |
| **Fossil fuel (coal)** | −37 ± 7 | −170 ± 30 | Thermogenic; variable by basin |
| **Fossil fuel (shale gas)** | −42 ± 8 | −150 ± 30 | Increasing with thermal maturity |
| **Wetlands (tropical)** | −58 ± 5 | −310 ± 30 | CO₂-reduction pathway dominates |
| **Wetlands (boreal)** | −68 ± 4 | −326 ± 19 | More depleted than tropical |
| **Rice paddies** | −63 ± 5 | −320 ± 20 | Acetoclastic + CO₂-reduction |
| **Ruminants** | −65 ± 5 | −320 ± 30 | Acetoclastic methanogenesis |
| **Termites** | −63 ± 5 | −380 ± 20 | CO₂-reduction |
| **Landfills/waste** | −55 ± 5 | −300 ± 20 | Mix of pathways |
| **Biomass burning** | −25 ± 3 | −215 ± 35 | Pyrogenic; C₃ vs C₄ vegetation matters |
| **Geological seepage** | −40 ± 15 | −180 ± 50 | Wide range; abiotic to thermogenic |

**Critical finding (Schwietzke et al. 2016):** A 5‰ downward adjustment in the global weighted average fossil fuel δ¹³C signature increases modeled fossil fuel emissions from ~100 to ~150 Tg/yr — demonstrating extreme sensitivity of budget inversions to source signatures.

---

## 3. The α_OH Controversy and the "Methane Paradox"

### 3.1 The Core Discrepancy

Two laboratory determinations of the OH kinetic isotope effect for ¹³C disagree significantly:

| Study | ε_OH (‰) | α_OH | Method | 95% CI |
|---|---|---|---|---|
| Cantrell et al. (1990) | −5.4 | 0.9946 | Flow-tube, artificially high [OH] | ±0.9‰ |
| Saueressig et al. (2001) | −3.9 | 0.9961 | Smog chamber, UV photolysis | ±0.4‰ |

This 1.5‰ difference propagates to a **~1‰ shift in modeled tropospheric δ¹³C**, which is enormous given the observed global mean of −47.3‰ and its ~0.1‰/yr trend.

### 3.2 Impact on the "Methane Paradox" Post-2007

Since ~2007, atmospheric CH₄ has resumed growth while δ¹³C has declined. Two competing explanations:

| Hypothesis | Requires ε_OH = | Key Paper |
|---|---|---|
| **Increased biogenic emissions** (wetlands, agriculture) | Either value works; lighter sources drive δ¹³C down | Schaefer et al. (2016), Nisbet et al. (2016) |
| **Decreased OH** (reduced oxidative capacity) | −5.4‰ (Cantrell) preferred | Rigby et al. (2017), Turner et al. (2017) |
| **Increased fossil fuel** (with lighter signatures) | −3.9‰ (Saueressig) preferred | Schwietzke et al. (2016) |

### 3.3 Key Papers on the Controversy

| Paper | Finding | DOI |
|---|---|---|
| Turner et al. (2017) | Ambiguity in the cause of recent methane increases: biogenic vs. fossil vs. OH changes. Demonstrated that choice of ε_OH shifts the partitioning entirely. | [10.1073/pnas.1616020114](https://doi.org/10.1073/pnas.1616020114) |
| Rigby et al. (2017) | Role of atmospheric oxidation in recent methane growth. Suggested declining OH could explain both CH₄ growth and δ¹³C decline. | [10.1073/pnas.1616426114](https://doi.org/10.1073/pnas.1616426114) |
| Lan et al. (2021) | Improved constraints on global methane emissions using δ¹³C-CH₄ in GEOS-Chem + TM5. Tested both ε_OH values; fossil fuel estimates shift by 33–65 Tg/yr between the two. | [10.1029/2021GB007000](https://doi.org/10.1029/2021GB007000) |
| Allan et al. (2007) | CH₄ carbon isotope effects caused by atomic chlorine in the MBL. Tropospheric Cl can partially compensate for a weaker ε_OH. | [10.1029/2006JD007369](https://doi.org/10.1029/2006JD007369) |
| Strode et al. (2020) | Strong sensitivity of isotopic composition to plausible range of tropospheric Cl. Adding Cl sink shifts ε_eff closer to Cantrell value. | [10.5194/acp-20-8405-2020](https://doi.org/10.5194/acp-20-8405-2020) |
| Thanwerdas et al. (2024) | Investigation of renewed methane growth post-2007 with high-resolution inversions using LMDz. KIE uncertainty dominates δ¹³C model-data mismatch. | [10.5194/acp-24-2129-2024](https://doi.org/10.5194/acp-24-2129-2024) |

### 3.4 The Transferability Problem

As noted by Allan et al. (2001, ACPD preprint):
- Both determinations use artificially high [OH] (~10¹⁰ cm⁻³ vs. ~10⁶ cm⁻³ in atmosphere)
- Limited temperature ranges in the lab (mostly ~296K) vs. tropospheric 200–300K
- Possible co-generation of other oxidants (O(¹D)) in experiments
- **Neither can be confirmed against the real atmosphere**
- A new independent measurement with modern spectroscopic methods is urgently needed

---

## 4. Stratospheric Enrichment of ¹³C and D

### 4.1 Mechanism

In the stratosphere, CH₄ is destroyed primarily by:
1. **O(¹D)** — dominant above ~30 km
2. **Cl atoms** — important in the 20–40 km range
3. **OH** — extends from troposphere into lower stratosphere

Both O(¹D) and Cl have much larger KIEs than tropospheric OH, causing strong enrichment:

| Altitude Region | Dominant Sink | ε¹³C (‰) | εD (‰) |
|---|---|---|---|
| Lower stratosphere (15–25 km) | OH + Cl | −3.9 to −62 | −227 to −337 |
| Middle stratosphere (25–40 km) | Cl + O(¹D) | −62 to −13 | −337 to −64 |
| Upper stratosphere (>40 km) | O(¹D) + Lyman-α photolysis | −13 + photolysis | −64 + photolysis |

### 4.2 Observational Evidence

| Study | Data Type | Key Finding |
|---|---|---|
| Röckmann et al. (2011) | High-altitude balloon (up to ~35 km) | Effective stratospheric: ε¹³C = −12 to −17‰; εD = −122 to −160‰. Progressive enrichment with altitude. |
| Rice et al. (2003) | Balloon profiles over NH | δ¹³C increases from −47.3‰ (tropopause) to −30‰ at 35 km |
| McCarthy et al. (2003) | Whole-air samples, stratosphere | δD increases from −86‰ (tropopause) to +200‰ in upper stratosphere |
| Sugawara et al. (1997) | Balloon-borne cryosampler | First vertical profiles of δ¹³C in stratosphere |

### 4.3 Modeling Implications

- 3D CTMs must use **altitude-dependent (or pressure-level-dependent) effective KIE** for stratospheric loss
- Simple box models use an "effective stratospheric ε" that averages over the column — typically:
  - ε_strat(¹³C) ≈ −12‰ (weighted by Cl + O(¹D) destruction rates)
  - ε_strat(D) ≈ −150‰
- The return flux of isotopically enriched air from the stratosphere to the troposphere (via the Brewer-Dobson circulation) must be included, or it biases tropospheric δ¹³C and δD
- ECHAM/EMAC handles this explicitly via MESSy submodels; TM5 and LMDz prescribe stratospheric loss from offline chemistry

---

## 5. Isotope-Enabled Global Models Currently in Use

| # | Model | Type | Isotopes | KIE Implementation | Primary Reference(s) |
|---|---|---|---|---|---|
| 1 | **TM5-4DVar** (CTE-CH₄) | Eulerian CTM (ECMWF ERA5-driven) | ¹³CH₄ | KIE_OH = 1.004; KIE_Cl = 1.066; KIE_O(¹D) = 1.013. Stratospheric Cl/O(¹D) from ECHAM5/MESSy1 offline. | Bergamaschi et al. (2013); van der Velde et al. (2023) — [MDPI Atmosphere 14, 1121](https://doi.org/10.3390/atmos14071121) |
| 2 | **LMDz** (CIF framework) | GCM-derived offline CTM (IPSL-CM) | ¹³CH₄, CH₃D | Both Saueressig and Cantrell ε_OH tested. Full sink-specific fractionation. Forward & inverse modes. | Thanwerdas et al. (2024) — [10.5194/acp-24-2129-2024](https://doi.org/10.5194/acp-24-2129-2024); ESSD preprint 2025-668 |
| 3 | **GEOS-Chem** (isotope-enabled) | Eulerian CTM (GEOS-FP/MERRA-2) | ¹³CH₄ | Tagged source tracers. Fractionation applied per-sink per-gridbox. | Lan et al. (2021) — [10.1029/2021GB007000](https://doi.org/10.1029/2021GB007000) |
| 4 | **ECHAM/EMAC** (MESSy) | Chemistry-Climate Model | ¹³CH₄, CH₃D | Full interactive chemistry with online OH. Explicit stratospheric isotopic chemistry. | Frank et al. (2018, DLR thesis); Jöckel et al. (2010) |
| 5 | **UM-UKCA** | Unified Model + UKCA chemistry | ¹³CH₄, CH₃D | Multiple tracers tagged by source type and isotopic composition. | Fisher et al. (2017); EGUsphere (2026) preprint |
| 6 | **ACTM (JAMSTEC)** | AGCM-based CTM | ¹³CH₄ | Used in Patra et al. (2011, 2016) for global inversions. Prescribed KIE. | Patra et al. (2011) — [10.5194/acp-11-13287-2011](https://doi.org/10.5194/acp-11-13287-2011) |
| 7 | **MOZART-4 / CAM-chem** | Community CTM / CESM component | CH₄ (isotope pilot) | Base CH₄ chemistry; isotope-tagged variant under development (NCAR). | Emmons et al. (2010); CESM working groups |
| 8 | **p-TOMCAT** | Eulerian CTM (Cambridge) | ¹³CH₄ | Forward mode for evaluating source/sink scenarios. | Warwick et al. (2016); McNorton et al. (2016) |
| 9 | **Box models** (various) | 1-box or 2-box | ¹³CH₄, CH₃D, ¹⁴CH₄ | Analytic mass balance with bulk KIE. Fast parameter sweeps. | Fujita et al. (2020, 2024); Lassey et al. (2007); Rigby et al. (2017) |
| 10 | **MIROC4-ACTM** | AGCM-CTM | ¹³CH₄ | Optimized source/sink allocation using δ¹³C as constraint. | Ghosh et al. (2015); Patra et al. (2016) |

---

## 6. Recommended Papers — Direct References

### 6.1 Essential Data Evaluations

| Paper | What It Provides | Access |
|---|---|---|
| **Burkholder et al. (2020)** — JPL Publication 19-5 | Definitive k values for CH₄ + OH, Cl, O(¹D). Arrhenius parameters. Uncertainty factors. The "Bible" for rate constants. | [PDF (20MB)](https://jpldataeval.jpl.nasa.gov/pdf/NASA-JPL%20Evaluation%2019-5.pdf) |
| **IUPAC — Atkinson et al. (2006)** | Independent evaluation of same reactions; useful cross-check. | [IUPAC Task Group](http://iupac.pole-ether.fr/) |

### 6.2 Source Signature Inventories

| Paper | What It Provides | DOI |
|---|---|---|
| **Sherwood et al. (2017)** | Global inventory of δ¹³C and δ²H from fossil fuel, microbial, and burning sources. 10,706 samples. Essential model input. | [10.5194/essd-9-639-2017](https://doi.org/10.5194/essd-9-639-2017) |
| **Schwietzke et al. (2016)** | Upward revision of fossil fuel CH₄ emissions using weighted isotope database. | [10.1038/nature19797](https://doi.org/10.1038/nature19797) |
| **Lan et al. (2020)** — NOAA GML v2020 | Updated database with 9,477 measurements + new non-fossil data. | [NOAA GML ARC #135](https://gml.noaa.gov/ccgg/arc/?id=135) |

### 6.3 The "Methane Paradox" Papers

| Paper | DOI |
|---|---|
| **Turner et al. (2017)** — Ambiguity in the causes for decadal trends in atmospheric methane budget | [10.1073/pnas.1616020114](https://doi.org/10.1073/pnas.1616020114) |
| **Rigby et al. (2017)** — Role of atmospheric oxidation in recent methane growth | [10.1073/pnas.1616426114](https://doi.org/10.1073/pnas.1616426114) |
| **Nisbet et al. (2016)** — Rising atmospheric methane: 2007–2014 growth and isotopic shift | [10.1002/2016GB005406](https://doi.org/10.1002/2016GB005406) |

### 6.4 Stratospheric Enrichment

| Paper | DOI |
|---|---|
| **Röckmann et al. (2011)** | [10.5194/acp-11-13287-2011](https://doi.org/10.5194/acp-11-13287-2011) |
| **Rice et al. (2003)** — δ¹³C stratospheric profiles | [10.1029/2003JD003460](https://doi.org/10.1029/2003JD003460) |

---

## 7. Open Questions for CTM Development

1. **ε_OH resolution:** New laboratory measurements using cavity ring-down spectroscopy or similar at realistic [OH] and temperature ranges are needed.
2. **Tropospheric Cl magnitude:** If Cl contributes 2–3% of tropospheric CH₄ loss (vs. near-zero), its large KIE (~60‰) can compensate for ~1‰ of the OH KIE discrepancy.
3. **δD underutilization:** Only LMDz, EMAC, UM-UKCA, and box models currently assimilate both δ¹³C and δD. The 2025 EGUsphere dual-isotope inversion (δ¹³C + δD) shows significant improvements in source partitioning.
4. **Clumped isotope KIE for sinks:** No experimental measurements exist for ¹³CH₃D or ¹²CH₂D₂ destruction by OH/Cl/O(¹D). This is the next frontier for constraining the clumped isotope budget.
5. **Interannual OH variability:** Most CTMs use climatological OH; the impact of interannual variability on δ¹³C trends remains contentious.

---

## References

1. Burkholder, J. B., et al. (2020). Chemical Kinetics and Photochemical Data for Use in Atmospheric Studies. JPL Publication 19-5.
2. Saueressig, G., et al. (2001). J. Geophys. Res., 106, 23127–23138.
3. Cantrell, C. A., et al. (1990). J. Geophys. Res., 95, 22455–22462.
4. Saueressig, G., et al. (1995). Geophys. Res. Lett., 22, 1225–1228.
5. Crowley, J. N., et al. (1999). Chem. Phys. Lett., 303, 268–274.
6. Sherwood, O. A., et al. (2017). Earth Syst. Sci. Data, 9, 639–656.
7. Schwietzke, S., et al. (2016). Nature, 538, 88–91.
8. Turner, A. J., et al. (2017). Proc. Natl. Acad. Sci., 114, 5367–5372.
9. Rigby, M., et al. (2017). Proc. Natl. Acad. Sci., 114, 5373–5377.
10. Lan, X., et al. (2021). Global Biogeochem. Cycles, 35, e2021GB007000.
11. Thanwerdas, J., et al. (2024). Atmos. Chem. Phys., 24, 2129–2167.
12. Röckmann, T., et al. (2011). Atmos. Chem. Phys., 11, 13287–13304.
13. van der Velde, I. R., et al. (2023). Atmosphere, 14, 1121.
14. Frank, F. (2018). Atmospheric methane and its isotopic composition in a changing climate. DLR/LMU thesis.
15. Fisher, R. E., et al. (2017). Global Biogeochem. Cycles, 31, 1350–1363.
16. Patra, P. K., et al. (2011). Atmos. Chem. Phys., 11, 13287–13304.
17. Strode, S. A., et al. (2020). Atmos. Chem. Phys., 20, 8405–8419.
18. Fujita, R., et al. (2024). J. Geophys. Res. Atmos., 129, e2024JD041266.
19. Tyler, S. C., et al. (1994). J. Geophys. Res., 99, 1633–1640.
20. Snover, A. K. & Quay, P. D. (2000). Global Biogeochem. Cycles, 14, 25–39.
21. ESSD Preprint (2025). A global dataset of δ¹³C-CH₄ source signatures and associated uncertainties (1998–2022). doi:10.5194/essd-2025-668.
22. EGUsphere (2025). Global Methane Emission Estimates from a Dual-Isotope Inversion. doi:10.5194/egusphere-2025-5571.
23. Kirschke, S., et al. (2013). Three decades of global methane sources and sinks. Nature Geosci., 6, 813–823.
24. Nisbet, E. G., et al. (2016). Global Biogeochem. Cycles, 30, 1356–1370.

---

*Compiled for integration into 3D CTM frameworks. All α/ε values are as published; users should verify against the latest JPL/IUPAC evaluations before implementation.*
