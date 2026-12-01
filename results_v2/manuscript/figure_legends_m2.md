# Figure titles and legends (main analysis M2)

## Figure 2

**Title:** Effect of SIS-only affiliation on maternal and newborn care use among affiliated women, Peru

**Legend:** Average treatment effect on the treated (ATT) of SIS-only affiliation versus no health insurance among
women aged 15–49 years whose most recent child was 12 months old or younger (ENDES 2016–2019, n = 13,413; ENDES
2020–2022, n = 9,855). For each survey period, the first text column shows the estimated percentage of SIS-affiliated
women with the outcome had they been uninsured (left) and as observed with SIS (right). The second column shows the
risk difference (RD) in percentage points with its 95% confidence interval (CI), which is also plotted. The number of
antenatal care (ANC) visits is shown on its own scale (mean number of visits, and difference in visits). Estimates come
from inverse probability of treatment weighting with survey weights. The propensity score includes maternal, child,
socioeconomic and geographic covariates, including ENDES natural region. Standard errors come from stacked
M-estimation that accounts for the estimated propensity score and the complex survey design (clusters within strata).
Mother tongue and employment, not collected in the 2020–2021 telephone questionnaire, were multiply imputed (5
imputations, Rubin's rules). Open symbols and † mark outcomes whose effect was not robust to the specification of
the outcome model: doubly robust estimators with parsimonious or bias-reduced outcome models included the null
(see Fig. 3). ANC outcomes count visits with any provider. Postnatal outcomes refer to a check of the newborn by a
physician, nurse or obstetrician. Institutional delivery follows the INEI definition: a health facility and skilled
personnel. CI, confidence interval; RD, risk difference; SIS, Seguro Integral de Salud.

## Figure 3

**Title:** Robustness of SIS-only affiliation effects across weighting and doubly robust estimators

**Legend:** Risk differences in percentage points (difference in number of visits for ANC visits) with 95% confidence
intervals, by survey period, for the main analysis and alternative estimators:

- inverse probability weighting with the refined propensity score (main analysis, M2);
- the pre-specified propensity score without natural region (M1);
- augmented inverse probability weighting (AIPW) with a parsimonious outcome model (natural region and main
  covariates; about 20 parameters), with and without Firth bias reduction;
- AIPW with the full outcome model and Firth bias reduction;
- entropy balancing (exact balance of covariate means, and of the squares of age and wealth).

AIPW with the full outcome model fitted by maximum likelihood is shown in light grey. It is unstable because events
per parameter among uninsured women were below 2 in 2020–2022. All estimators use the same 5 multiple imputations and
the same sample. Variances come from M-estimation with the complex survey design, except for entropy balancing, whose
variance comes from M-estimation with clustering only (no strata). Asterisks mark Firth models that did not converge
in at least one imputation. AIPW, augmented inverse probability weighting; ANC, antenatal care; PS, propensity score.

## Additional file figure S (covariate balance)

**Title:** Covariate balance before and after propensity score weighting, by survey period

**Legend:** Absolute standardized mean differences between SIS-affiliated and uninsured women, before weighting (open
circles; survey weights) and after ATT weighting (filled circles; survey weights × propensity score odds for
uninsured women), for every covariate in the propensity score of the main analysis. Differences are standardized by
the standard deviation among SIS-affiliated women. The dashed line marks 0.1, the pre-specified balance threshold. For
2020–2022, values are from the first of five imputations of mother tongue and employment. Survey years appear only in
their own period.

## Additional file figure S (propensity score distribution)

**Title:** Propensity score distributions before and after weighting, by survey period

**Legend:** Survey-weighted kernel density of the estimated propensity score (probability of SIS-only affiliation)
among SIS-affiliated and uninsured women, before weighting (survey weights) and after ATT weighting. Weighted
uninsured women reproduce the propensity score distribution of SIS-affiliated women, and the two groups overlap over
the whole range. For 2020–2022, the propensity score was estimated in the first of five imputed datasets.

## Additional file figure S (cumulative distributions)

**Title:** Weighted cumulative distributions of maternal age and wealth before and after weighting

**Legend:** Survey-weighted empirical cumulative distribution functions of maternal age (years) and of the household
wealth index, expressed as the within-survey-year weighted percentile, by survey period. Lines show SIS-affiliated
women, uninsured women before weighting (dashed) and uninsured women after ATT weighting (solid). For 2020–2022,
weights are from the first of five imputed datasets.
