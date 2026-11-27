# Data quality and additional data
Supervisor meeting - Monday, 19 October 2026

All numerical illustrations are calculated from the supplied original workbooks. Article excerpts are verbatim; PDF page numbers count from the first page of the supplied PDF. Discussion points are recommendations, not observed data.

## 1. Survival follow-up and censoring

- 177 patients: 67 observed deaths and 110 censored observations. Overall-survival duration and death status are available for all patients.
- Censored observations remain usable in survival analysis. However, 29 patients are censored before 24 months; only 26 patients remain at risk at 60 months.
- Request: updated follow-up, last-contact dates and reasons for follow-up ending. Administrative censoring and loss to follow-up should be distinguished.

![Survival follow-up and censoring](figures/01_survival_followup.png)

## 2. Missing protein measurements

- Missing measurements account for 14.99% of the non-imputed matrix and 14.06% after removing F11, F86 and F132.
- Protein groups with more missing measurements generally have lower median observed abundance. This is consistent with detection-limit effects, but does not establish the cause of each missing value.
- Discussion: assess sensitivity to filtering and imputation. A missing measurement must not automatically be interpreted as biological absence.

![Missing protein measurements](figures/02_protein_missingness.png)

## 3. Published preprocessing needs reconciliation

- The workbook contains 6,536 non-imputed protein groups; the article reports discovery-cohort coverage of 6,522 proteins. Counting and annotation conventions need reconciliation.
- The published imputed matrix contains 5,207 groups, including 184 with more than 20% missing measurements in the supplied non-imputed matrix.
- Request: the exact filtering denominator, normalization and imputation code. These discrepancies require clarification; they do not by themselves establish an error.

![Published preprocessing needs reconciliation](figures/03_preprocessing.png)

## 4. Structural missingness and ambiguous units

- RFS is available for 124 of 125 patients achieving CR1 and for none of the 52 patients without CR1. The article defines RFS only among patients achieving complete remission.
- FLT3ITD VAF is available for 37 of 38 ITD patients; no values are recorded for WT or TKD patients. Most blanks therefore occur outside the ITD group.
- Five recorded values exceed 1, reaching 8.6. Confirm whether this variable represents a fraction, percentage or allelic ratio before using it. Request a data dictionary.

![Structural missingness and ambiguous units](figures/04_conditional_missingness.png)

## 5. Clinical information and sample quality

- The article describes blood counts and post-enrichment sample purity, but the clinical sheet does not contain WBC count, platelet count, haemoglobin or patient-level post-enrichment purity.
- Diagnostic marrow blast percentage is available, but it is not the same measurement as post-enrichment purity. The article reports a purity inclusion threshold above 75%.
- HSCT, CR1 and day-15 response are recorded, but HSCT dates are absent from this sheet. Post-treatment information is not available for prediction at diagnosis.
- Request: available baseline blood counts, sample-quality metadata and treatment dates. Mutation information already exists in the PanelSeq I and II sheets.

![Clinical information and sample quality](figures/05_information_gaps.png)

## 6. Event count and the modelling objective

- There are 6,536 non-imputed protein groups, 177 patients and 67 observed deaths. After the three provisional exclusions, 174 patients and 66 deaths remain.
- This high-dimensional setting makes model complexity, feature-selection stability and independent evaluation central issues. Adding variables alone does not add outcome information.
- The article classifier predicts Mito versus non-Mito status; the project question concerns survival prediction. These are different prediction targets.
- Request: patient-level subtype labels and the original classifier procedure if subtype reproduction is an objective; more independent patients with adequate follow-up for predictive validation.

![Event count and the modelling objective](figures/06_modelling_scope.png)

## 7. Validation cohort comparability

- Discovery: 177 patients, 67 deaths, median age 58.4 years. Validation: 75 patients, 31 deaths, median age 46 years.
- The validation cohort was deliberately restricted to selected genetic subtypes. Its ELN distribution differs strongly from the discovery cohort.
- Discovery samples were measured label-free; validation samples used Super-SILAC. The article reports treatment periods of 2012-2019 and 1997-2009, respectively. Direct pooling needs justification.
- Clarify two source discrepancies: validation minimum age is 17 in the workbook versus 18 in the article; one ELN value is missing in the workbook, while Table 1 reports one adverse-risk patient. Do not fill either value by assumption.

![Validation cohort comparability](figures/07_cohort_comparison.png)

## Source files

- Data S1 Discovery Cohort.xlsx: Clinical Characteristics, Unimputed Proteome, Imputed Proteome, PanelSeq I and II.
- Data S3 Validation Cohort.xlsx: Clinical Characteristics.
- Jayavelu et al., The proteogenomic subtypes of acute myeloid leukemia, Cancer Cell (2022), DOI: 10.1016/j.ccell.2022.02.006.

## Priorities for discussion

- Clarify the data dictionary and preprocessing code.
- Request updated follow-up and available clinical / sample-quality metadata.
- Agree whether the main objective is subtype reproduction, prognostic association or individual survival prediction.
- Preserve independent validation and establish compatibility before pooling cohorts.