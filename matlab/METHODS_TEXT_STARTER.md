# Methods Text Starter

## Data and operational reference standard

The DRP-258 Eagle Ford dataset was used as the image-scale digital rock input. Elemental maps were used as predictor variables, and SMART Mineral Mapper outputs were used as the operational mineralogical reference standard. The SMART maps were not treated as independent petrographic ground truth; instead, they served as the reproducible reference against which threshold and machine-learning predictions were evaluated.

## Base segmentation and validation

The base workflow constructs elemental and texture features from the available elemental maps. A threshold baseline and a supervised bagged-tree classifier are trained and evaluated using spatial block validation on EFS1. The final EFS1-trained model is then transferred to EFS2 to test external-sample generalization and domain shift.

Mineral-level validation is reported for quartz, calcite, and pyrite. Because the frackability objective depends primarily on brittle-mineral grouping, a second validation level groups quartz and calcite as brittle phases and evaluates brittle-zone precision, recall, F1 score, Dice score, and IoU.

## External Eagle Ford calibration

External Eagle Ford geochemistry, mineralogy, petrography, TOC, kerogen, and mechanical-property sources are parsed to estimate formation-scale clay, carbonate, quartz, pyrite, and organic-matter context. These data are used to calibrate the denominator of the brittleness proxy and reduce reliance on a K-only clay proxy.

## Calibrated brittleness proxy

The calibrated brittleness proxy is defined as:

```text
BIcal = (P_quartz + P_calcite) / (P_quartz + P_calcite + Clay_cal + OM_cal)
```

where `Clay_cal` is an externally calibrated clay penalty distributed spatially by normalized K intensity, and `OM_cal` is a conservative organic-matter penalty derived from external TOC context. This is a mineralogical screening proxy and should not be interpreted as a direct mechanical brittleness index.

## Brittle connectivity

Brittle fabric connectivity is computed from high-confidence brittle regions. The report includes brittle fraction, patch count, largest connected brittle component, connectivity index, mean patch size, perimeter density, and orientation anisotropy. Connectivity is included because connected brittle fabric is more relevant to potential fracture continuity than mineral fraction alone.

## Frackability Screening Score

The calibrated Frackability Screening Score is:

```text
FSScal = 100 * mean(BIcal) * brittle_connectivity_index * mean_confidence * toughness_factor
```

The toughness factor is a literature-constrained screening penalty based on clay, organic matter, and uncertainty. It is not a direct sample-specific fracture toughness measurement.

## Frackability zones

Each sample is classified into four zones:

- low/proxy-ductile,
- moderate,
- high-confidence favorable,
- uncertain.

Thresholds are sample-relative and confidence-aware, avoiding unsupported universal mechanical cutoffs.

## 3D visualization

ParaView VTK files are generated for BIcal surfaces, uncertainty surfaces, frackability-zone surfaces, brittle-connectivity surfaces, and stacked report volumes. These are 3D visualizations of 2D frackability indicators, not true 3D Eagle Ford rock-volume reconstructions.
