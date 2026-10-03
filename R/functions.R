#' Sample Size Calculation for Case-Control Studies
#' 
#' Plans an expected event-count target for case-control studies using an
#' events-per-predictor-parameter heuristic. Events are cases. The calculator
#' does not fit the logistic regression model.
#'
#' @param k Number of predictor coefficients, excluding the intercept
#' @param EPP Preferred events-per-predictor-parameter target. If omitted,
#'   uses EPV or the default of 20.
#' @param EPV Compatibility name for the same target. If both EPP and EPV
#'   are supplied, they must agree. Default is 20,
#'   an operational planning criterion, not a universal threshold
#' @param control_ratio Number of controls per case (typically 1, 2, 3 or 4)
#' @param scenarios Logical. If TRUE, calculates sample sizes for multiple 
#'   EPP values (10, 20, 30, 40, 50)
#' @param language Language for messages: 'en' (English) or 'es' (Spanish). Default is 'en'
#' @return List or data.frame with results. For single calculations,
#'   n_parameters is k; target_EPP is the selected target. n_variables and
#'   target_EPV are compatibility aliases. Scenario tables contain EPP and EPV.
#' @details
#' EPP means events per predictor parameter. Its denominator is the number
#' of predictor coefficients, excluding the intercept. EPV is retained as a
#' compatibility argument and result field; VerifyEPV() is an alias of
#' VerifyEPP(). A categorical
#' predictor with c levels contributes c-1 coefficients when indicator coded.
#' A single linear or prespecified transformed continuous term contributes one;
#' polynomial, spline basis and interaction terms contribute their respective
#' coefficients. Users specify k from the planned model matrix; the calculator
#' does not construct the matrix. Use the same counting convention in VerifyEPP().
#'
#' EPP=20 is the default planning choice, not a universal adequacy threshold.
#' The output satisfies an expected event-count criterion; no model is fitted
#' and stability, precision, confidence-interval coverage and model assumptions
#' are not assessed. The formulas do not adjust for overdispersion, clustering,
#' collinearity or uncertainty in outcome frequency.
#'
#' The output denotes the required analytical sample. If complete-case analysis
#' is planned, an anticipated exclusion proportion m may be allowed for using
#' ceiling(n/(1-m)), assuming the event proportion among analyzable participants
#' matches the planning input. Account jointly for missingness and other losses
#' without double counting. This inflation does not correct selection bias or
#' quantify the information retained by multiple imputation. VerifyEPP() uses
#' events in the analytical sample and its predictor-parameter count.
#'
#' Specify probabilities on a 0-1 scale, for example 0.75 for 75 percent.
#' Use comparable populations and outcome definitions; cumulative incidence
#' and observed survival event proportions must match the observation horizon.
#' Without reliable estimates, document plausible values and repeat calls across
#' that range. scenarios=TRUE varies EPP, not the outcome frequency.
#'
#' Model-specific assumptions still require separate assessment, including
#' proportional hazards and censoring assumptions for Cox analyses. Recruitment
#' feasibility should be evaluated separately from statistical adequacy.
#' @references
#' van Smeden M, et al. (2016). No rationale for 1 variable per 10 events
#' criterion for binary logistic regression analysis. BMC Medical Research
#' Methodology 16:163. doi:10.1186/s12874-016-0267-3.
#' @export
#' @examples
#' # Case-control study with 1:2 ratio (2 controls per case)
#' SampleCaseControl(k = 12, EPP = 20, control_ratio = 2)
#' 
#' # Spanish version
#' SampleCaseControl(k = 12, EPP = 20, control_ratio = 2, language = 'es')
#' 
#' # View multiple scenarios
#' SampleCaseControl(k = 12, control_ratio = 2, scenarios = TRUE)
#'
#' # Age, binary sex and four-level education require five coefficients.
#' SampleCaseControl(k = 5, EPP = 20, control_ratio = 2)
SampleCaseControl <- function(k, EPV = 20, control_ratio = 1, scenarios = FALSE, language = 'en', EPP = NULL) {
  
  if (!language %in% c('en', 'es')) {
    stop('language must be "en" or "es"')
  }
  
  if (!is.null(EPP)) {
    if (length(EPP) != 1L || !is.numeric(EPP) || !is.finite(EPP) || EPP <= 0) {
      stop(ifelse(language == 'es',
                  'EPP debe ser un numero finito positivo',
                  'EPP must be a finite positive number'))
    }
    if (!missing(EPV) && !isTRUE(all.equal(EPV, EPP))) {
      stop(ifelse(language == 'es',
                  'EPP y EPV deben coincidir si se especifican ambos',
                  'EPP and EPV must agree when both are supplied'))
    }
    EPV <- EPP
  }

  if (missing(k)) {
    stop(ifelse(language == 'es',
                'Debe especificar k (numero de parametros predictores sin intercepto)',
                'You must specify k (number of predictor parameters excluding the intercept)'))
  }
  if (k <= 0 || k != round(k)) {
    stop(ifelse(language == 'es',
                'k debe ser entero positivo',
                'k must be a positive integer'))
  }
  if (EPV <= 0) {
    stop(ifelse(language == 'es',
                'EPP debe ser positivo',
                'EPP must be positive'))
  }
  if (control_ratio <= 0) {
    stop(ifelse(language == 'es',
                'control_ratio debe ser positivo',
                'control_ratio must be positive'))
  }
  
  if (scenarios) {
    valores_EPV <- c(10, 20, 30, 40, 50)
    res <- data.frame(
      EPV = valores_EPV,
      casos_necesarios = valores_EPV * k,
      controles_necesarios = (valores_EPV * k) * control_ratio,
      n_total = (valores_EPV * k) * (1 + control_ratio)
    )
    
    if (language == 'es') {
      names(res) <- c('EPV', 'casos_necesarios', 'controles_necesarios', 'n_total')
      cat('\nESCENARIOS DE TAMA\u00d1O MUESTRAL - CASO-CONTROL\n')
      cat('Parametros predictores (k, sin intercepto):', k, '\n')
      cat('Ratio controles:casos:', control_ratio, ':1\n\n')
      res$EPP <- res$EPV
      print(res[c('EPP', names(res)[!names(res) %in% c('EPV', 'EPP')])], row.names = FALSE)
      cat('\nCriterio predeterminado: EPP = 20; no garantiza estabilidad\n')
      cat('Nota: EPP se calcula SOLO con los casos\n\n')
    } else {
      names(res) <- c('EPV', 'cases_needed', 'controls_needed', 'n_total')
      cat('\nSAMPLE SIZE SCENARIOS - CASE-CONTROL\n')
      cat('Predictor parameters (k, excluding intercept):', k, '\n')
      cat('Controls:cases ratio:', control_ratio, ':1\n\n')
      res$EPP <- res$EPV
      print(res[c('EPP', names(res)[!names(res) %in% c('EPV', 'EPP')])], row.names = FALSE)
      cat('\nDefault planning criterion: EPP = 20; no guarantee of stability\n')
      cat('Note: EPP is calculated ONLY with cases\n\n')
    }
    return(invisible(res))
  }
  
  if (EPV < 10) {
    warning(ifelse(language == 'es',
                   'EPP elegido < 10; evaluar precision y supuestos por separado',
                   'Chosen EPP < 10; assess precision and assumptions separately'))
  }
  
  # Calculations based ONLY on cases
  n_cases <- k * EPV
  n_controls <- n_cases * control_ratio
  n_total <- n_cases + n_controls
  
  resultados <- list(
    design = ifelse(language == 'es', 'Caso-control', 'Case-control'),
    model = ifelse(language == 'es', 'Regresion logistica', 'Logistic regression'),
    association_measure = 'Odds Ratio (OR)',
    n_variables = k,
    target_EPV = EPV,
    control_case_ratio = control_ratio,
    cases_needed = n_cases,
    controls_needed = n_controls,
    n_total = n_total,
    language = language,
    n_parameters = k,
    target_EPP = EPV
  )
  class(resultados) <- c('SampleCaseControl', 'list')
  
  if (language == 'es') {
    cat('\n=== TAMA\u00d1O MUESTRAL - CASO-CONTROL ===\n')
    cat('Modelo: Regresion logistica (OR)\n')
    cat('Parametros predictores (k, sin intercepto):', k, '\n')
    cat('EPP:', EPV, '\n')
    cat('Ratio controles:casos:', control_ratio, ':1\n')
    cat('\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\n')
    cat('Casos necesarios:', n_cases, '\n')
    cat('Controles necesarios:', n_controls, '\n')
    cat('\n>>> TAMA\u00d1O TOTAL:', n_total, '<<<\n\n')
    
    cat('EPP es un criterio de conteo de eventos; no garantiza precision ni estabilidad del modelo.\n\n')
    
    if (control_ratio == 1) {
      cat('\u2139\ufe0f  Nota: Ratio 1:1 es eficiente. Considere 1:2 o 1:3 para\n')
      cat('   mayor potencia con costo marginal moderado\n\n')
    } else if (control_ratio > 4) {
      cat('\u2139\ufe0f  Nota: Ratios >4:1 tienen retornos decrecientes en potencia\n\n')
    }
  } else {
    cat('\n=== SAMPLE SIZE - CASE-CONTROL ===\n')
    cat('Model: Logistic regression (OR)\n')
    cat('Predictor parameters (k, excluding intercept):', k, '\n')
    cat('EPP:', EPV, '\n')
    cat('Controls:cases ratio:', control_ratio, ':1\n')
    cat('\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\n')
    cat('Cases needed:', n_cases, '\n')
    cat('Controls needed:', n_controls, '\n')
    cat('\n>>> TOTAL SIZE:', n_total, '<<<\n\n')
    
    cat('EPP is an event-count planning criterion; it does not guarantee precision or model stability.\n\n')
    
    if (control_ratio == 1) {
      cat('\u2139\ufe0f  Note: 1:1 ratio is efficient. Consider 1:2 or 1:3 for\n')
      cat('   greater power with moderate marginal cost\n\n')
    } else if (control_ratio > 4) {
      cat('\u2139\ufe0f  Note: Ratios >4:1 have diminishing returns in power\n\n')
    }
  }
  
  return(invisible(resultados))
}

#' Sample Size Calculation for Closed Cohort Studies
#' 
#' Plans an expected event-count target for closed cohorts with a binary
#' outcome using an events-per-predictor-parameter heuristic. The calculator
#' does not fit a regression model.
#'
#' @param k Number of predictor coefficients, excluding the intercept
#' @param incidence Expected cumulative incidence of the outcome (proportion between 0 and 1)
#' @param EPP Preferred events-per-predictor-parameter target. If omitted,
#'   uses EPV or the default of 20.
#' @param EPV Compatibility name for the same target. If both EPP and EPV
#'   are supplied, they must agree. Default is 20,
#'   an operational planning criterion, not a universal threshold
#' @param scenarios Logical, shows multiple EPP scenarios
#' @param language Language for messages: 'en' (English) or 'es' (Spanish). Default is 'en'
#' @return List or data.frame with results. For single calculations,
#'   n_parameters is k; target_EPP is the selected target. n_variables and
#'   target_EPV are compatibility aliases. Scenario tables contain EPP and EPV.
#' @details
#' EPP means events per predictor parameter. Its denominator is the number
#' of predictor coefficients, excluding the intercept. EPV is retained as a
#' compatibility argument and result field; VerifyEPV() is an alias of
#' VerifyEPP(). A categorical
#' predictor with c levels contributes c-1 coefficients when indicator coded.
#' A single linear or prespecified transformed continuous term contributes one;
#' polynomial, spline basis and interaction terms contribute their respective
#' coefficients. Users specify k from the planned model matrix; the calculator
#' does not construct the matrix. Use the same counting convention in VerifyEPP().
#'
#' EPP=20 is the default planning choice, not a universal adequacy threshold.
#' The output satisfies an expected event-count criterion; no model is fitted
#' and stability, precision, confidence-interval coverage and model assumptions
#' are not assessed. The formulas do not adjust for overdispersion, clustering,
#' collinearity or uncertainty in outcome frequency.
#'
#' The output denotes the required analytical sample. If complete-case analysis
#' is planned, an anticipated exclusion proportion m may be allowed for using
#' ceiling(n/(1-m)), assuming the event proportion among analyzable participants
#' matches the planning input. Account jointly for missingness and other losses
#' without double counting. This inflation does not correct selection bias or
#' quantify the information retained by multiple imputation. VerifyEPP() uses
#' events in the analytical sample and its predictor-parameter count.
#'
#' Specify probabilities on a 0-1 scale, for example 0.75 for 75 percent.
#' Use comparable populations and outcome definitions; cumulative incidence
#' and observed survival event proportions must match the observation horizon.
#' Without reliable estimates, document plausible values and repeat calls across
#' that range. scenarios=TRUE varies EPP, not the outcome frequency.
#'
#' Model-specific assumptions still require separate assessment, including
#' proportional hazards and censoring assumptions for Cox analyses. Recruitment
#' feasibility should be evaluated separately from statistical adequacy.
#' @references
#' van Smeden M, et al. (2016). No rationale for 1 variable per 10 events
#' criterion for binary logistic regression analysis. BMC Medical Research
#' Methodology 16:163. doi:10.1186/s12874-016-0267-3.
#' @export
#' @examples
#' # Cohort with 5% myocardial infarction incidence
#' SampleCohort(k = 10, incidence = 0.05, EPP = 20)
#'
#' # Age, binary sex and four-level education require five coefficients.
#' SampleCohort(k = 5, incidence = 0.08, EPP = 20)
SampleCohort <- function(k, incidence, EPV = 20, scenarios = FALSE, language = 'en', EPP = NULL) {
  
  if (!language %in% c('en', 'es')) {
    stop('language must be "en" or "es"')
  }
  
  if (!is.null(EPP)) {
    if (length(EPP) != 1L || !is.numeric(EPP) || !is.finite(EPP) || EPP <= 0) {
      stop(ifelse(language == 'es',
                  'EPP debe ser un numero finito positivo',
                  'EPP must be a finite positive number'))
    }
    if (!missing(EPV) && !isTRUE(all.equal(EPV, EPP))) {
      stop(ifelse(language == 'es',
                  'EPP y EPV deben coincidir si se especifican ambos',
                  'EPP and EPV must agree when both are supplied'))
    }
    EPV <- EPP
  }

  if (missing(k)) {
    stop(ifelse(language == 'es',
                'Debe especificar k',
                'You must specify k'))
  }
  if (missing(incidence)) {
    stop(ifelse(language == 'es',
                'Debe especificar incidencia esperada',
                'You must specify expected incidence'))
  }
  if (k <= 0 || k != round(k)) {
    stop(ifelse(language == 'es',
                'k debe ser entero positivo',
                'k must be a positive integer'))
  }
  if (incidence <= 0 || incidence >= 1) {
    stop(ifelse(language == 'es',
                'Incidencia entre 0 y 1',
                'Incidence between 0 and 1'))
  }
  if (EPV <= 0) {
    stop(ifelse(language == 'es',
                'EPP debe ser positivo',
                'EPP must be positive'))
  }
  
  if (scenarios) {
    valores_EPV <- c(10, 20, 30, 40, 50)
    res <- data.frame(
      EPV = valores_EPV,
      eventos_necesarios = valores_EPV * k,
      n_total = ceiling((valores_EPV * k) / incidence)
    )
    
    if (language == 'es') {
      names(res) <- c('EPV', 'eventos_necesarios', 'n_total')
      cat('\nESCENARIOS DE TAMA\u00d1O MUESTRAL - COHORTE\n')
      cat('Parametros predictores (k, sin intercepto):', k, '\n')
      cat('Incidencia esperada:', incidence*100, '%\n\n')
      res$EPP <- res$EPV
      print(res[c('EPP', names(res)[!names(res) %in% c('EPV', 'EPP')])], row.names = FALSE)
      cat('\nCriterio predeterminado: EPP = 20; no garantiza estabilidad\n\n')
    } else {
      names(res) <- c('EPV', 'events_needed', 'n_total')
      cat('\nSAMPLE SIZE SCENARIOS - COHORT\n')
      cat('Predictor parameters (k, excluding intercept):', k, '\n')
      cat('Expected incidence:', incidence*100, '%\n\n')
      res$EPP <- res$EPV
      print(res[c('EPP', names(res)[!names(res) %in% c('EPV', 'EPP')])], row.names = FALSE)
      cat('\nDefault planning criterion: EPP = 20; no guarantee of stability\n\n')
    }
    return(invisible(res))
  }
  
  if (EPV < 10) {
    warning(ifelse(language == 'es',
                   'EPP elegido < 10; evaluar precision y supuestos por separado',
                   'Chosen EPP < 10; assess precision and assumptions separately'))
  }
  
  events_needed <- k * EPV
  n_total <- ceiling(events_needed / incidence)
  n_with_event <- events_needed
  n_without_event <- n_total - n_with_event
  
  resultados <- list(
    design = ifelse(language == 'es', 'Cohorte cerrada', 'Closed cohort'),
    model = ifelse(language == 'es', 
                   'Regresion logistica o Poisson robusta',
                   'Logistic or robust Poisson regression'),
    association_measure = ifelse(language == 'es',
                                 'Riesgo Relativo (RR) o Risk Ratio',
                                 'Risk Ratio (RR)'),
    n_variables = k,
    target_EPV = EPV,
    expected_incidence = incidence,
    events_needed = events_needed,
    n_with_event = n_with_event,
    n_without_event = n_without_event,
    n_total = n_total,
    language = language,
    n_parameters = k,
    target_EPP = EPV
  )
  class(resultados) <- c('SampleCohort', 'list')
  
  if (language == 'es') {
    cat('\n=== TAMA\u00d1O MUESTRAL - COHORTE CERRADA ===\n')
    cat('Modelo: Poisson robusta (RR) o Logistica (RR aproximado)\n')
    cat('Parametros predictores (k, sin intercepto):', k, '\n')
    cat('EPP:', EPV, '\n')
    cat('Incidencia esperada:', incidence*100, '%\n')
    cat('Eventos necesarios:', events_needed, '\n')
    cat('\n>>> TAMA\u00d1O TOTAL:', n_total, '<<<\n\n')
    
    cat('EPP es un criterio de planificacion; no garantiza estabilidad del modelo.\n\n')
    if (incidence < 0.05) {
      cat('\u2139\ufe0f  Nota: Incidencia baja (<5%). Considere dise\u00f1o caso-control\n')
      cat('   para mayor eficiencia\n\n')
    }
  } else {
    cat('\n=== SAMPLE SIZE - CLOSED COHORT ===\n')
    cat('Model: Robust Poisson (RR) or Logistic (approximate RR)\n')
    cat('Predictor parameters (k, excluding intercept):', k, '\n')
    cat('EPP:', EPV, '\n')
    cat('Expected incidence:', incidence*100, '%\n')
    cat('Events needed:', events_needed, '\n')
    cat('\n>>> TOTAL SIZE:', n_total, '<<<\n\n')
    
    cat('EPP is a planning criterion; it does not guarantee model stability.\n\n')
    if (incidence < 0.05) {
      cat('\u2139\ufe0f  Note: Low incidence (<5%). Consider case-control design\n')
      cat('   for greater efficiency\n\n')
    }
  }
  
  return(invisible(resultados))
}

#' Logistical Planning for Case-Control Studies
#' 
#' @param n_cases_final Number of cases required
#' @param n_controls_final Number of controls required
#' @param case_rejection_rate Proportion of cases who will reject
#' @param control_rejection_rate Proportion of controls who will reject
#' @param case_eligibility_rate Proportion of eligible cases
#' @param control_eligibility_rate Proportion of eligible controls
#' @param cases_per_month New cases available per month
#' @param controls_per_month Controls available per month (optional)
#' @param language Language for messages: 'en' (English) or 'es' (Spanish). Default is 'en'
#' @return List with logistics
#' @details
#' Enter proportions on a 0-1 scale: 75 percent eligibility is 0.75 and
#' 12 percent refusal or loss is 0.12. Required final counts denote the
#' analytical target. Account jointly for anticipated incomplete-case
#' exclusions and other losses without double counting. These logistical
#' calculations assess resource requirements, not model adequacy.
#' @export
CaseControlLogistics <- function(n_cases_final, 
                                n_controls_final,
                                case_rejection_rate,
                                control_rejection_rate,
                                case_eligibility_rate,
                                control_eligibility_rate,
                                cases_per_month,
                                controls_per_month = NULL,
                                language = 'en') {
  
  if (!language %in% c('en', 'es')) {
    stop('language must be "en" or "es"')
  }
  
  if (missing(n_cases_final)) {
    stop(ifelse(language == 'es',
                'Especifique n_cases_final',
                'Specify n_cases_final'))
  }
  if (missing(n_controls_final)) {
    stop(ifelse(language == 'es',
                'Especifique n_controls_final',
                'Specify n_controls_final'))
  }
  if (missing(case_rejection_rate)) {
    stop(ifelse(language == 'es',
                'Especifique case_rejection_rate',
                'Specify case_rejection_rate'))
  }
  if (missing(control_rejection_rate)) {
    stop(ifelse(language == 'es',
                'Especifique control_rejection_rate',
                'Specify control_rejection_rate'))
  }
  if (missing(case_eligibility_rate)) {
    stop(ifelse(language == 'es',
                'Especifique case_eligibility_rate',
                'Specify case_eligibility_rate'))
  }
  if (missing(control_eligibility_rate)) {
    stop(ifelse(language == 'es',
                'Especifique control_eligibility_rate',
                'Specify control_eligibility_rate'))
  }
  if (missing(cases_per_month)) {
    stop(ifelse(language == 'es',
                'Especifique cases_per_month',
                'Specify cases_per_month'))
  }
  
  # Calculations for cases
  cases_to_evaluate <- n_cases_final / (1 - case_rejection_rate)
  cases_to_invite <- cases_to_evaluate / case_eligibility_rate
  months_cases <- ceiling(cases_to_invite / cases_per_month)
  
  # Calculations for controls
  controls_to_evaluate <- n_controls_final / (1 - control_rejection_rate)
  controls_to_invite <- controls_to_evaluate / control_eligibility_rate
  
  if (!is.null(controls_per_month)) {
    months_controls <- ceiling(controls_to_invite / controls_per_month)
  } else {
    months_controls <- NA
  }
  
  total_duration <- max(months_cases, months_controls, na.rm = TRUE)
  
  resultados <- list(
    cases_final = n_cases_final,
    cases_to_evaluate = ceiling(cases_to_evaluate),
    cases_to_invite = ceiling(cases_to_invite),
    months_cases = months_cases,
    controls_final = n_controls_final,
    controls_to_evaluate = ceiling(controls_to_evaluate),
    controls_to_invite = ceiling(controls_to_invite),
    months_controls = months_controls,
    total_duration_months = total_duration,
    language = language
  )
  class(resultados) <- c('CaseControlLogistics', 'list')
  
  if (language == 'es') {
    cat('\n=== LOGISTICA - CASO-CONTROL ===\n')
    cat('\nCASOS:\n')
    cat('  Final requerido:', n_cases_final, '\n')
    cat('  A evaluar:', ceiling(cases_to_evaluate), '(', case_rejection_rate*100, '% rechazo)\n')
    cat('  A invitar:', ceiling(cases_to_invite), '(', case_eligibility_rate*100, '% elegibles)\n')
    cat('  Disponibles:', cases_per_month, 'casos/mes\n')
    cat('  Tiempo:', months_cases, 'meses\n')
    
    cat('\nCONTROLES:\n')
    cat('  Final requerido:', n_controls_final, '\n')
    cat('  A evaluar:', ceiling(controls_to_evaluate), '(', control_rejection_rate*100, '% rechazo)\n')
    cat('  A invitar:', ceiling(controls_to_invite), '(', control_eligibility_rate*100, '% elegibles)\n')
    if (!is.null(controls_per_month)) {
      cat('  Disponibles:', controls_per_month, 'controles/mes\n')
      cat('  Tiempo:', months_controls, 'meses\n')
    }
    
    cat('\n>>> DURACION TOTAL:', total_duration, 'meses <<<\n\n')
    
    if (total_duration > 24) cat('\u26a0\ufe0f  ADVERTENCIA: Reclutamiento > 2 a\u00f1os\n\n')
  } else {
    cat('\n=== LOGISTICS - CASE-CONTROL ===\n')
    cat('\nCASES:\n')
    cat('  Final required:', n_cases_final, '\n')
    cat('  To evaluate:', ceiling(cases_to_evaluate), '(', case_rejection_rate*100, '% rejection)\n')
    cat('  To invite:', ceiling(cases_to_invite), '(', case_eligibility_rate*100, '% eligible)\n')
    cat('  Available:', cases_per_month, 'cases/month\n')
    cat('  Time:', months_cases, 'months\n')
    
    cat('\nCONTROLS:\n')
    cat('  Final required:', n_controls_final, '\n')
    cat('  To evaluate:', ceiling(controls_to_evaluate), '(', control_rejection_rate*100, '% rejection)\n')
    cat('  To invite:', ceiling(controls_to_invite), '(', control_eligibility_rate*100, '% eligible)\n')
    if (!is.null(controls_per_month)) {
      cat('  Available:', controls_per_month, 'controls/month\n')
      cat('  Time:', months_controls, 'months\n')
    }
    
    cat('\n>>> TOTAL DURATION:', total_duration, 'months <<<\n\n')
    
    if (total_duration > 24) cat('\u26a0\ufe0f  WARNING: Recruitment > 2 years\n\n')
  }
  
  return(invisible(resultados))
}

#' Post-Study EPP Verification
#' 
#' @param n_final Final sample obtained
#' @param n_events Events observed (cases in case-control)
#' @param k Number of predictor coefficients, excluding the intercept
#' @param language Language for messages: 'en' (English) or 'es' (Spanish). Default is 'en'
#' @return List with observed EPP; EPV is retained as a compatibility alias
#' @details
#' k is the number of predictor coefficients excluding the intercept, using the
#' same convention as the initial sample-size calculation. Count c-1 indicator
#' coefficients for a categorical predictor with c levels and count all
#' polynomial, spline and interaction coefficients included in the model.
#' Use events from the analytical sample after the planned missing-data handling.
#' This function reports the observed event-per-parameter ratio. It does not fit
#' a regression model or assess stability, precision or model assumptions, and
#' it does not certify adequacy from a fixed EPP threshold.
#' @export
VerifyEPP <- function(n_final, n_events, k, language = 'en') {
  
  if (!language %in% c('en', 'es')) {
    stop('language must be "en" or "es"')
  }
  
  if (missing(n_final)) {
    stop(ifelse(language == 'es',
                'Especifique n_final',
                'Specify n_final'))
  }
  if (missing(n_events)) {
    stop(ifelse(language == 'es',
                'Especifique n_events',
                'Specify n_events'))
  }
  if (missing(k)) {
    stop(ifelse(language == 'es',
                'Especifique k',
                'Specify k'))
  }
  
  if (k <= 0 || k != round(k)) {
    stop(ifelse(language == 'es',
                'k debe ser entero positivo (parametros predictores sin intercepto)',
                'k must be a positive integer (predictor parameters excluding intercept)'))
  }

  EPV_observed <- n_events / k
  proportion_events <- n_events / n_final
  
  if (language == 'es') {
    cat('\n=== VERIFICACI\u00d3N EPP POST-ESTUDIO ===\n')
    cat('Muestra final:', n_final, '\n')
    cat('Eventos observados:', n_events, '\n')
    cat('Parametros predictores en modelo (sin intercepto):', k, '\n')
    cat('Proporcion de eventos:', round(proportion_events*100, 2), '%\n')
    cat('\n>>> EPP OBSERVADO:', round(EPV_observed, 2), '<<<\n\n')
    
    cat('El EPP observado resume eventos por parametro; no evalua estabilidad, precision ni adecuacion del modelo.\n\n')
  } else {
    cat('\n=== POST-STUDY EPP VERIFICATION ===\n')
    cat('Final sample:', n_final, '\n')
    cat('Events observed:', n_events, '\n')
    cat('Predictor parameters in model (excluding intercept):', k, '\n')
    cat('Proportion of events:', round(proportion_events*100, 2), '%\n')
    cat('\n>>> OBSERVED EPP:', round(EPV_observed, 2), '<<<\n\n')
    
    cat('Observed EPP summarizes events per parameter; it does not assess stability, precision or model adequacy.\n\n')
  }
  
  return(invisible(list(
    n_final = n_final,
    events = n_events,
    k = k,
    EPV = EPV_observed,
    proportion = proportion_events,
    language = language,
    EPP = EPV_observed
  )))
}

#' @export
print.SampleCaseControl <- function(x, ...) {
  if (x$language == 'es') {
    cat('\nTAMA\u00d1O MUESTRAL TOTAL:', x$n_total, '\n')
    cat('  Casos:', x$cases_needed, '\n')
    cat('  Controles:', x$controls_needed, '\n')
  } else {
    cat('\nTOTAL SAMPLE SIZE:', x$n_total, '\n')
    cat('  Cases:', x$cases_needed, '\n')
    cat('  Controls:', x$controls_needed, '\n')
  }
  invisible(x)
}

#' @export
print.SampleCohort <- function(x, ...) {
  if (x$language == 'es') {
    cat('\nTAMA\u00d1O MUESTRAL TOTAL:', x$n_total, '\n')
    cat('  Con evento:', x$n_with_event, '\n')
    cat('  Sin evento:', x$n_without_event, '\n')
  } else {
    cat('\nTOTAL SAMPLE SIZE:', x$n_total, '\n')
    cat('  With event:', x$n_with_event, '\n')
    cat('  Without event:', x$n_without_event, '\n')
  }
  invisible(x)
}

#' @export
print.CaseControlLogistics <- function(x, ...) {
  if (x$language == 'es') {
    cat('\nCasos:', x$cases_final, '| Controles:', x$controls_final, '\n')
    cat('Duracion:', x$total_duration_months, 'meses\n')
  } else {
    cat('\nCases:', x$cases_final, '| Controls:', x$controls_final, '\n')
    cat('Duration:', x$total_duration_months, 'months\n')
  }
  invisible(x)
}


#' @rdname VerifyEPP
#' @export
VerifyEPV <- VerifyEPP
