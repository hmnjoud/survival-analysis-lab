# Survival Analysis Lab

An R Shiny app for teaching survival analysis in biostatistics.

Created by Njoud Almutairi.

## Live app

[Open the Shiny app](https://tgvjnt-hmnjoud.shinyapps.io/survival-analysis-lab/)

## What the app does

The app allows users to:

- Upload a CSV file or use sample datasets.
- Select time, event, group, and Cox model variables.
- Create Kaplan-Meier survival curves.
- Run a log-rank test.
- Fit a simple Cox model.
- View median survival, confidence intervals, p-values, and simple interpretation.

## Included methods

- Kaplan-Meier survival curve
- Log-rank test
- Cox proportional hazards model with one selected variable

## Data format

The dataset should include:

- A time variable, such as follow-up time in months.
- An event variable coded as 1 for event and 0 for censored.
- An optional group variable, such as treatment group or risk group.
- An optional variable for the Cox model.

Example columns:

```text
patient_id, group, age, biomarker, time_months, status
```

## Files

```text
app.R
README.md
DEPLOYMENT.md
sample_survival_treatment.csv
sample_survival_risk_groups.csv
```

## Run locally

```r
install.packages(c("shiny", "survival"))
shiny::runApp()
```

## Deploy

```r
install.packages("rsconnect")
rsconnect::deployApp(appName = "survival-analysis-lab")
```

## Portfolio value

This project shows applied R Shiny skills for a common biostatistics topic: survival analysis. It also shows data upload, interactive variable selection, survival curves, statistical testing, model output, and plain-language interpretation.
