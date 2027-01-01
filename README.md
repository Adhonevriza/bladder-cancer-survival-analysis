# Survival Analysis of Bladder Cancer Recurrence (Cox PH vs. AFT Weibull)

A time-to-event statistical study analyzing factors affecting first recurrence in bladder cancer patients using the `bladder2` dataset from R's `survival` package. The project compares non-parametric (**Kaplan–Meier / Log-Rank**), semi-parametric (**Cox Proportional Hazards**), and parametric (**Weibull Accelerated Failure Time**) approaches.

Completed as a group final project for *Pengantar Analisis Survival* at Institut Teknologi Sepuluh Nopember (ITS) by **Evriza Ramadhan Maulana**, **Shah Brahma**, and **Stanislaus Wisnu Putra Yovianto**.

## Repository Contents

| Path | Description |
| :--- | :--- |
| `script/bladder_cancer_survival_analysis.R` | Reproducible R script covering data filtering, descriptive summaries, Kaplan–Meier curves, Log-Rank test, Cox PH modeling, PH assumption testing, and Weibull AFT comparison. |
| `slides/bladder-cancer-survival-analysis-slides.pdf` | 24-slide presentation deck detailing methodology, visualizations, assumption checks, model equations, and clinical recommendations. |

## Dataset & Cohort Overview

- **Source:** Built-in `bladder2` dataset from the R `survival` package, filtered to first recurrence (`enum == 1`) to satisfy independence assumptions for standard Cox modeling.
- **Sample Size:** `n = 85` patients (`47` Placebo / `55.3%`; `38` Thiotepa / `44.7%`).
- **Outcome:** `47` recurrence events (`55.3%`), `38` censored observations (`44.7%`).
- **Follow-up (`stop`):** Median `13` months (range: `1–59` months; mean: `18.29` months).
- **Predictors:** Treatment group (`rx`), initial tumor count (`number`, median `1`, range `1–8`), and initial tumor size (`size`, median `1 cm`, range `1–7 cm`).

## Key Results

### 1. Kaplan–Meier & Log-Rank Test
- Thiotepa showed a consistently higher survival curve than Placebo across most follow-up months, but the difference was **not statistically significant** at $\alpha = 0.05$ (`p = 0.22`).

### 2. Cox Proportional Hazards (`AIC = 366.36`, LRT `p = 0.02`)

| Variable | Hazard Ratio (HR) | 95% CI | p-value | Interpretation |
| :--- | ---: | :---: | ---: | :--- |
| Treatment (`rxThiotepa`) | 0.591 | 0.318 – 1.097 | 0.095 | Marginally significant (α = 10%); ~40.9% lower hazard |
| Tumor Count (`number`) | **1.269** | **1.093 – 1.472** | **0.001** | Significant; +26.9% hazard per additional tumor |
| Tumor Size (`size`) | 1.072 | 0.878 – 1.308 | 0.493 | Not statistically significant |

- **PH Assumption Check (Schoenfeld):** Satisfied globally ($\chi^2 = 0.8093$, `df = 3`, `p = 0.85`) and individually for `rx` (`p = 0.38`), `number` (`p = 0.90`), and `size` (`p = 0.79`).

### 3. Weibull AFT Model (`AIC = 413.80`)

| Variable | Coefficient | Acceleration Factor (AF) | p-value | Significance |
| :--- | ---: | ---: | ---: | :--- |
| Intercept | 4.086 | — | < 0.001 | Significant |
| Treatment (`rxThiotepa`) | 0.786 | 2.194 | 0.051 | Marginally significant |
| Tumor Count (`number`) | **-0.326** | **0.722** | **< 0.001** | Significant (−27.8% time per tumor) |
| Tumor Size (`size`) | -0.075 | 0.928 | 0.577 | Not significant |
| `Log(Scale)` | 0.250 | — | 0.042 | Significant ($\sigma = 1.284$) |

### Model Selection
**Cox Proportional Hazards** was selected as the final model because the proportional hazards assumption was satisfied (global Schoenfeld test, `p = 0.85`) and it does not require specifying a baseline hazard distribution. The Weibull AFT model led to the same main conclusion: tumor count was the only predictor significant at α = 5%.

*Note: The two AIC values are not directly comparable, because Cox PH uses a partial likelihood while Weibull AFT uses a full likelihood.*

## How to Run

1. Open `script/bladder_cancer_survival_analysis.R` in RStudio or R.
2. Install required packages if not already present:
   ```r
   install.packages(c("survival", "survminer", "dplyr"))
   ```
3. Run the script sequentially—the dataset loads directly from `survival::bladder2`.

## Data Availability

This project uses the publicly available built-in dataset `bladder2` distributed with the R `survival` package, so no external CSV download is required.

## Authors

- **Evriza Ramadhan Maulana** — Statistics Undergraduate, ITS · [GitHub](https://github.com/Adhonevriza) · [LinkedIn](https://www.linkedin.com/in/evriza-ramadhan-maulana)
- **Shah Brahma** — Statistics Undergraduate, ITS · [LinkedIn](https://www.linkedin.com/in/shahbrahma/)
- **Stanislaus Wisnu Putra Yovianto** — Statistics Undergraduate, ITS · [LinkedIn](https://www.linkedin.com/in/stanislaus-wisnu-putra-yovianto-8b3790325/)
