# Deployment Guide

## 1. Open the project

Open this project folder in Posit Cloud or RStudio.

## 2. Install packages

```r
install.packages(c("shiny", "survival", "rsconnect"))
```

## 3. Test the app

```r
shiny::runApp()
```

Check that the sample data loads, the result tables appear, and the survival curve is shown.

## 4. Deploy to shinyapps.io

```r
rsconnect::deployApp(appName = "survival-analysis-lab")
```

Expected live link:

```text
https://tgvjnt-hmnjoud.shinyapps.io/survival-analysis-lab/
```

## 5. GitHub repository name

```text
survival-analysis-lab
```

## 6. GitHub description

```text
An R Shiny app for teaching survival analysis in biostatistics with Kaplan-Meier curves, log-rank test, Cox model, sample data, and simple interpretation.
```

## 7. CV sentence

```text
Developed and deployed an R Shiny application for teaching survival analysis in biostatistics, including Kaplan-Meier curves, log-rank testing, Cox modeling, confidence intervals, sample datasets, and CSV upload.
```
