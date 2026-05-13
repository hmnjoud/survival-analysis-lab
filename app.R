library(shiny)
library(survival)

read_sample_file <- function(file_name, fallback_fun) {
  if (file.exists(file_name)) {
    read.csv(file_name, stringsAsFactors = FALSE)
  } else {
    fallback_fun()
  }
}

make_treatment_sample <- function() {
  set.seed(301)
  n <- 120
  group <- rep(c("Control", "Treatment"), each = n / 2)
  age <- round(rnorm(n, mean = 57, sd = 9))
  biomarker <- round(rnorm(n, mean = ifelse(group == "Treatment", 4.6, 5.2), sd = 1.0), 2)
  rate <- ifelse(group == "Treatment", 0.035, 0.055)
  event_time <- rexp(n, rate = rate)
  censor_time <- runif(n, min = 6, max = 36)
  status <- as.integer(event_time <= censor_time)
  time_months <- round(pmin(event_time, censor_time), 1)
  data.frame(
    patient_id = 1:n,
    group = group,
    age = age,
    biomarker = biomarker,
    time_months = time_months,
    status = status
  )
}

make_risk_sample <- function() {
  set.seed(302)
  n <- 150
  risk_group <- sample(c("Low", "Medium", "High"), n, replace = TRUE, prob = c(0.35, 0.40, 0.25))
  age <- round(rnorm(n, mean = 60, sd = 10))
  biomarker <- round(rnorm(n, mean = ifelse(risk_group == "High", 6.1, ifelse(risk_group == "Medium", 5.0, 4.1)), sd = 0.9), 2)
  rate <- ifelse(risk_group == "High", 0.080, ifelse(risk_group == "Medium", 0.045, 0.025))
  event_time <- rexp(n, rate = rate)
  censor_time <- runif(n, min = 6, max = 42)
  status <- as.integer(event_time <= censor_time)
  time_months <- round(pmin(event_time, censor_time), 1)
  data.frame(
    patient_id = 1:n,
    risk_group = risk_group,
    age = age,
    biomarker = biomarker,
    time_months = time_months,
    status = status
  )
}

format_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("< 0.001")
  sprintf("%.3f", p)
}

convert_event <- function(x) {
  if (is.logical(x)) {
    return(as.integer(x))
  }
  if (is.numeric(x)) {
    return(as.integer(x))
  }
  values <- trimws(tolower(as.character(x)))
  out <- rep(NA_integer_, length(values))
  out[values %in% c("1", "event", "yes", "y", "true", "dead", "death")] <- 1
  out[values %in% c("0", "censored", "no", "n", "false", "alive")] <- 0
  out
}

make_covariate <- function(x) {
  if (is.numeric(x)) {
    return(x)
  }
  numeric_version <- suppressWarnings(as.numeric(as.character(x)))
  if (sum(!is.na(numeric_version)) == length(numeric_version)) {
    return(numeric_version)
  }
  factor(x)
}

median_table <- function(fit) {
  tbl <- fit$table
  if (is.null(dim(tbl))) {
    out <- data.frame(
      Group = "Overall",
      Records = as.integer(tbl["records"]),
      Events = as.integer(tbl["events"]),
      Median_time = round(as.numeric(tbl["median"]), 2),
      Lower_95_CI = round(as.numeric(tbl["0.95LCL"]), 2),
      Upper_95_CI = round(as.numeric(tbl["0.95UCL"]), 2),
      check.names = FALSE
    )
  } else {
    out <- data.frame(
      Group = gsub("^group=", "", rownames(tbl)),
      Records = as.integer(tbl[, "records"]),
      Events = as.integer(tbl[, "events"]),
      Median_time = round(as.numeric(tbl[, "median"]), 2),
      Lower_95_CI = round(as.numeric(tbl[, "0.95LCL"]), 2),
      Upper_95_CI = round(as.numeric(tbl[, "0.95UCL"]), 2),
      check.names = FALSE
    )
  }
  out
}

ui <- fluidPage(
  titlePanel("Survival Analysis Lab"),
  tags$p(tags$strong("Created by:"), " Njoud Almutairi"),
  tags$p("Upload CSV data or use a sample dataset. Create Kaplan-Meier curves, run a log-rank test, and fit a simple Cox model."),
  sidebarLayout(
    sidebarPanel(
      h4("1. Data"),
      fileInput("csv_file", "Upload CSV file", accept = c(".csv")),
      selectInput(
        "sample_data",
        "Or use sample data",
        choices = c("Treatment survival sample", "Risk group survival sample"),
        selected = "Treatment survival sample"
      ),
      checkboxInput("header", "CSV has header row", value = TRUE),
      hr(),
      h4("2. Variables"),
      selectInput("time_col", "Time variable", choices = character(0)),
      selectInput("event_col", "Event variable", choices = character(0)),
      tags$small("Event variable must use 1 = event and 0 = censored."),
      br(), br(),
      selectInput("group_col", "Group variable", choices = character(0)),
      selectInput("cox_col", "Cox model variable", choices = character(0)),
      numericInput("alpha", "Alpha level", value = 0.05, min = 0.001, max = 0.20, step = 0.01),
      checkboxInput("show_ci", "Show confidence bands", value = TRUE),
      actionButton("run_btn", "Run analysis", class = "btn-primary"),
      hr(),
      h4("Quick guide"),
      tags$p("Time variable: follow-up time."),
      tags$p("Event variable: 1 means event happened, 0 means censored."),
      tags$p("Group variable: treatment group or risk group.")
    ),
    mainPanel(
      tabsetPanel(
        tabPanel(
          "Data preview",
          br(),
          tableOutput("data_preview"),
          verbatimTextOutput("data_info")
        ),
        tabPanel(
          "Summary",
          br(),
          h4("Study summary"),
          tableOutput("study_summary"),
          h4("Group summary"),
          tableOutput("group_summary"),
          h4("Median survival"),
          tableOutput("median_summary"),
          h4("Interpretation"),
          verbatimTextOutput("interpretation")
        ),
        tabPanel(
          "Survival curve",
          br(),
          plotOutput("survival_plot", height = "500px")
        ),
        tabPanel(
          "Model",
          br(),
          h4("Log-rank test"),
          tableOutput("logrank_table"),
          h4("Cox model"),
          tableOutput("cox_table")
        ),
        tabPanel(
          "About",
          br(),
          h3("About this app"),
          tags$p("This app is designed for teaching and quick exploration of survival analysis in biostatistics."),
          tags$ul(
            tags$li("Upload CSV data or use sample datasets."),
            tags$li("Create Kaplan-Meier survival curves."),
            tags$li("Run a log-rank test when a group variable is selected."),
            tags$li("Fit a Cox model with one selected variable."),
            tags$li("View summaries, p-values, confidence intervals, and simple interpretation.")
          ),
          tags$p(tags$strong("Created by:"), " Njoud Almutairi"),
          tags$p("Created as a portfolio project for R, Shiny, and biostatistics teaching.")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  raw_data <- reactive({
    if (!is.null(input$csv_file)) {
      read.csv(input$csv_file$datapath, header = input$header, stringsAsFactors = FALSE, check.names = FALSE)
    } else if (input$sample_data == "Treatment survival sample") {
      read_sample_file("sample_survival_treatment.csv", make_treatment_sample)
    } else {
      read_sample_file("sample_survival_risk_groups.csv", make_risk_sample)
    }
  })

  observeEvent(raw_data(), {
    d <- raw_data()
    cols <- names(d)
    numeric_cols <- cols[sapply(d, function(x) is.numeric(x) || all(!is.na(suppressWarnings(as.numeric(as.character(x))))))]

    default_time <- if ("time_months" %in% cols) "time_months" else if (length(numeric_cols) > 0) numeric_cols[1] else cols[1]
    default_event <- if ("status" %in% cols) "status" else if (length(numeric_cols) > 1) numeric_cols[2] else cols[1]
    default_group <- if ("group" %in% cols) "group" else if ("risk_group" %in% cols) "risk_group" else "None"
    default_cox <- default_group

    updateSelectInput(session, "time_col", choices = cols, selected = default_time)
    updateSelectInput(session, "event_col", choices = cols, selected = default_event)
    updateSelectInput(session, "group_col", choices = c("None", cols), selected = default_group)
    updateSelectInput(session, "cox_col", choices = c("None", cols), selected = default_cox)
  }, ignoreInit = FALSE)

  analysis_data <- eventReactive(input$run_btn, {
    d <- raw_data()
    req(input$time_col, input$event_col)
    validate(need(input$time_col %in% names(d), "Select a valid time variable."))
    validate(need(input$event_col %in% names(d), "Select a valid event variable."))

    time <- suppressWarnings(as.numeric(d[[input$time_col]]))
    event <- convert_event(d[[input$event_col]])

    validate(need(all(event[!is.na(event)] %in% c(0, 1)), "Event variable must use 1 = event and 0 = censored."))

    keep <- !is.na(time) & !is.na(event) & time > 0
    out <- data.frame(time = time[keep], event = event[keep])

    if (!is.null(input$group_col) && input$group_col != "None") {
      validate(need(input$group_col %in% names(d), "Select a valid group variable."))
      group_values <- as.character(d[[input$group_col]][keep])
      out$group <- factor(group_values)
      out <- out[!is.na(out$group) & out$group != "", ]
      out$group <- droplevels(out$group)
      validate(need(nlevels(out$group) >= 2, "Group variable must have at least two groups."))
    }

    if (!is.null(input$cox_col) && input$cox_col != "None") {
      validate(need(input$cox_col %in% names(d), "Select a valid Cox model variable."))
      cox_values <- make_covariate(d[[input$cox_col]][keep])
      if (length(cox_values) == nrow(out)) {
        out$covariate <- cox_values
      }
    }

    out <- out[complete.cases(out), ]
    validate(need(nrow(out) >= 5, "At least five complete rows are needed."))
    validate(need(sum(out$event == 1) >= 1, "At least one event is needed."))
    out
  }, ignoreNULL = FALSE)

  survfit_obj <- reactive({
    d <- analysis_data()
    if ("group" %in% names(d)) {
      survfit(Surv(time, event) ~ group, data = d)
    } else {
      survfit(Surv(time, event) ~ 1, data = d)
    }
  })

  logrank_result <- reactive({
    d <- analysis_data()
    if (!("group" %in% names(d))) return(NULL)
    test <- survdiff(Surv(time, event) ~ group, data = d)
    df <- length(test$n) - 1
    p_value <- 1 - pchisq(test$chisq, df = df)
    list(statistic = test$chisq, df = df, p_value = p_value)
  })

  cox_result <- reactive({
    d <- analysis_data()
    if (!("covariate" %in% names(d))) return(NULL)
    validate(need(length(unique(d$covariate)) > 1, "Cox model variable must have at least two values."))
    model <- coxph(Surv(time, event) ~ covariate, data = d)
    model_summary <- summary(model)
    coef_table <- model_summary$coefficients
    conf_table <- model_summary$conf.int
    data.frame(
      Term = rownames(coef_table),
      Hazard_ratio = round(conf_table[, "exp(coef)"], 3),
      Lower_95_CI = round(conf_table[, "lower .95"], 3),
      Upper_95_CI = round(conf_table[, "upper .95"], 3),
      P_value = sapply(coef_table[, "Pr(>|z|)"], format_p),
      check.names = FALSE
    )
  })

  output$data_preview <- renderTable({
    head(raw_data(), 10)
  })

  output$data_info <- renderPrint({
    d <- raw_data()
    cat("Rows:", nrow(d), "\n")
    cat("Columns:", ncol(d), "\n\n")
    cat("Column names:\n")
    print(names(d))
  })

  output$study_summary <- renderTable({
    d <- analysis_data()
    data.frame(
      Item = c("Rows used", "Events", "Censored", "Median follow-up time"),
      Value = c(nrow(d), sum(d$event == 1), sum(d$event == 0), round(median(d$time), 2))
    )
  })

  output$group_summary <- renderTable({
    d <- analysis_data()
    if (!("group" %in% names(d))) {
      return(data.frame(Message = "No group variable selected."))
    }
    group_levels <- levels(d$group)
    data.frame(
      Group = group_levels,
      Rows = as.integer(table(d$group)[group_levels]),
      Events = as.integer(tapply(d$event == 1, d$group, sum)[group_levels]),
      Censored = as.integer(tapply(d$event == 0, d$group, sum)[group_levels])
    )
  })

  output$median_summary <- renderTable({
    median_table(survfit_obj())
  })

  output$logrank_table <- renderTable({
    result <- logrank_result()
    if (is.null(result)) {
      return(data.frame(Message = "Select a group variable to run the log-rank test."))
    }
    data.frame(
      Test = "Log-rank test",
      Statistic = round(result$statistic, 3),
      df = result$df,
      P_value = format_p(result$p_value),
      check.names = FALSE
    )
  })

  output$cox_table <- renderTable({
    result <- tryCatch(cox_result(), error = function(e) data.frame(Message = e$message))
    if (is.null(result)) {
      return(data.frame(Message = "Select a Cox model variable."))
    }
    result
  })

  output$interpretation <- renderText({
    d <- analysis_data()
    lines <- c(
      paste("The analysis used", nrow(d), "complete rows."),
      paste("There were", sum(d$event == 1), "events and", sum(d$event == 0), "censored observations.")
    )

    result <- logrank_result()
    if (!is.null(result)) {
      if (result$p_value < input$alpha) {
        lines <- c(lines, paste("The log-rank p-value is", format_p(result$p_value), ", which is below the alpha level. The survival curves are different by the chosen rule.", sep = ""))
      } else {
        lines <- c(lines, paste("The log-rank p-value is", format_p(result$p_value), ", which is not below the alpha level. The app does not show enough evidence of a difference by the chosen rule.", sep = ""))
      }
    } else {
      lines <- c(lines, "No group variable was selected, so the log-rank test was not run.")
    }

    paste(lines, collapse = "\n")
  })

  output$survival_plot <- renderPlot({
    fit <- survfit_obj()
    d <- analysis_data()
    if ("group" %in% names(d)) {
      n_groups <- length(fit$strata)
      plot(
        fit,
        xlab = "Time",
        ylab = "Survival probability",
        mark.time = TRUE,
        conf.int = input$show_ci,
        col = seq_len(n_groups),
        lwd = 2
      )
      legend(
        "bottomleft",
        legend = gsub("^group=", "", names(fit$strata)),
        col = seq_len(n_groups),
        lwd = 2,
        bty = "n"
      )
    } else {
      plot(
        fit,
        xlab = "Time",
        ylab = "Survival probability",
        mark.time = TRUE,
        conf.int = input$show_ci,
        lwd = 2
      )
    }
  })
}

shinyApp(ui = ui, server = server)
