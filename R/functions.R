#' Sample Size Calculation for Case-Control Studies
#' 
#' Calculates the required sample size for multivariable analysis of associated
#' factors in case-control studies. Uses the events per variable (EPV) method
#' appropriate for logistic regression estimating odds ratios (OR).
#' 
#' @param k Number of independent variables to include in the multivariable model
#' @param EPV Events per variable (recommended 20-50). Events are CASES
#' @param control_ratio Number of controls per case (typically 1, 2, 3 or 4)
#' @param scenarios Logical. If TRUE, calculates sample sizes for multiple 
#'   EPV values (10, 20, 30, 40, 50)
#' @param language Language for messages: 'en' (English) or 'es' (Spanish). Default is 'en'
#' @return List or data.frame with results
#' @export
#' @examples
#' # Case-control study with 1:2 ratio (2 controls per case)
#' SampleCaseControl(k = 12, EPV = 20, control_ratio = 2)
#' 
#' # Spanish version
#' SampleCaseControl(k = 12, EPV = 20, control_ratio = 2, language = 'es')
#' 
#' # View multiple scenarios
#' SampleCaseControl(k = 12, control_ratio = 2, scenarios = TRUE)
SampleCaseControl <- function(k, EPV = 20, control_ratio = 1, scenarios = FALSE, language = 'en') {
  
  if (!language %in% c('en', 'es')) {
    stop('language must be "en" or "es"')
  }
  
  if (missing(k)) {
    stop(ifelse(language == 'es',
                'Debe especificar k (numero de variables)',
                'You must specify k (number of variables)'))
  }
  if (k <= 0 || k != round(k)) {
    stop(ifelse(language == 'es',
                'k debe ser entero positivo',
                'k must be a positive integer'))
  }
  if (EPV <= 0) {
    stop(ifelse(language == 'es',
                'EPV debe ser positivo',
                'EPV must be positive'))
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
      cat('\nESCENARIOS DE TAMAÑO MUESTRAL - CASO-CONTROL\n')
      cat('Variables (k):', k, '\n')
      cat('Ratio controles:casos:', control_ratio, ':1\n\n')
      print(res, row.names = FALSE)
      cat('\nRecomendacion: EPV >= 20\n')
      cat('Nota: EPV se calcula SOLO con los casos\n\n')
    } else {
      names(res) <- c('EPV', 'cases_needed', 'controls_needed', 'n_total')
      cat('\nSAMPLE SIZE SCENARIOS - CASE-CONTROL\n')
      cat('Variables (k):', k, '\n')
      cat('Controls:cases ratio:', control_ratio, ':1\n\n')
      print(res, row.names = FALSE)
      cat('\nRecommendation: EPV >= 20\n')
      cat('Note: EPV is calculated ONLY with cases\n\n')
    }
    return(invisible(res))
  }
  
  if (EPV < 10) {
    warning(ifelse(language == 'es',
                   'EPV < 10 muy bajo. Se recomienda EPV >= 20',
                   'EPV < 10 very low. EPV >= 20 is recommended'))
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
    language = language
  )
  class(resultados) <- c('SampleCaseControl', 'list')
  
  if (language == 'es') {
    cat('\n=== TAMAÑO MUESTRAL - CASO-CONTROL ===\n')
    cat('Modelo: Regresion logistica (OR)\n')
    cat('Variables (k):', k, '\n')
    cat('EPV:', EPV, '\n')
    cat('Ratio controles:casos:', control_ratio, ':1\n')
    cat('───────────────────────────────────────\n')
    cat('Casos necesarios:', n_cases, '\n')
    cat('Controles necesarios:', n_controls, '\n')
    cat('\n>>> TAMAÑO TOTAL:', n_total, '<<<\n\n')
    
    if (EPV < 20) {
      cat('⚠️  ADVERTENCIA: EPV < 20 puede comprometer validez\n\n')
    } else if (EPV >= 50) {
      cat('✓ Excelente: EPV >= 50 proporciona estimaciones muy robustas\n\n')
    }
    
    if (control_ratio == 1) {
      cat('ℹ️  Nota: Ratio 1:1 es eficiente. Considere 1:2 o 1:3 para\n')
      cat('   mayor potencia con costo marginal moderado\n\n')
    } else if (control_ratio > 4) {
      cat('ℹ️  Nota: Ratios >4:1 tienen retornos decrecientes en potencia\n\n')
    }
  } else {
    cat('\n=== SAMPLE SIZE - CASE-CONTROL ===\n')
    cat('Model: Logistic regression (OR)\n')
    cat('Variables (k):', k, '\n')
    cat('EPV:', EPV, '\n')
    cat('Controls:cases ratio:', control_ratio, ':1\n')
    cat('───────────────────────────────────────\n')
    cat('Cases needed:', n_cases, '\n')
    cat('Controls needed:', n_controls, '\n')
    cat('\n>>> TOTAL SIZE:', n_total, '<<<\n\n')
    
    if (EPV < 20) {
      cat('⚠️  WARNING: EPV < 20 may compromise validity\n\n')
    } else if (EPV >= 50) {
      cat('✓ Excellent: EPV >= 50 provides very robust estimates\n\n')
    }
    
    if (control_ratio == 1) {
      cat('ℹ️  Note: 1:1 ratio is efficient. Consider 1:2 or 1:3 for\n')
      cat('   greater power with moderate marginal cost\n\n')
    } else if (control_ratio > 4) {
      cat('ℹ️  Note: Ratios >4:1 have diminishing returns in power\n\n')
    }
  }
  
  return(invisible(resultados))
}

#' Sample Size Calculation for Closed Cohort Studies
#' 
#' Calculates the required sample size for multivariable analysis of associated
#' factors in closed cohort studies with binary outcome. Uses the EPV method.
#' 
#' @param k Number of independent variables
#' @param incidence Expected cumulative incidence of the outcome (proportion between 0 and 1)
#' @param EPV Events per variable (recommended 20-50)
#' @param scenarios Logical, shows multiple EPV scenarios
#' @param language Language for messages: 'en' (English) or 'es' (Spanish). Default is 'en'
#' @return List or data.frame with results
#' @export
#' @examples
#' # Cohort with 5% myocardial infarction incidence
#' SampleCohort(k = 10, incidence = 0.05, EPV = 20)
SampleCohort <- function(k, incidence, EPV = 20, scenarios = FALSE, language = 'en') {
  
  if (!language %in% c('en', 'es')) {
    stop('language must be "en" or "es"')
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
                'EPV debe ser positivo',
                'EPV must be positive'))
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
      cat('\nESCENARIOS DE TAMAÑO MUESTRAL - COHORTE\n')
      cat('Variables (k):', k, '\n')
      cat('Incidencia esperada:', incidence*100, '%\n\n')
      print(res, row.names = FALSE)
      cat('\nRecomendacion: EPV >= 20\n\n')
    } else {
      names(res) <- c('EPV', 'events_needed', 'n_total')
      cat('\nSAMPLE SIZE SCENARIOS - COHORT\n')
      cat('Variables (k):', k, '\n')
      cat('Expected incidence:', incidence*100, '%\n\n')
      print(res, row.names = FALSE)
      cat('\nRecommendation: EPV >= 20\n\n')
    }
    return(invisible(res))
  }
  
  if (EPV < 10) {
    warning(ifelse(language == 'es',
                   'EPV < 10 muy bajo',
                   'EPV < 10 very low'))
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
    language = language
  )
  class(resultados) <- c('SampleCohort', 'list')
  
  if (language == 'es') {
    cat('\n=== TAMAÑO MUESTRAL - COHORTE CERRADA ===\n')
    cat('Modelo: Poisson robusta (RR) o Logistica (RR aproximado)\n')
    cat('Variables (k):', k, '\n')
    cat('EPV:', EPV, '\n')
    cat('Incidencia esperada:', incidence*100, '%\n')
    cat('Eventos necesarios:', events_needed, '\n')
    cat('\n>>> TAMAÑO TOTAL:', n_total, '<<<\n\n')
    
    if (EPV < 20) cat('ADVERTENCIA: EPV < 20\n\n')
    if (incidence < 0.05) {
      cat('ℹ️  Nota: Incidencia baja (<5%). Considere diseño caso-control\n')
      cat('   para mayor eficiencia\n\n')
    }
  } else {
    cat('\n=== SAMPLE SIZE - CLOSED COHORT ===\n')
    cat('Model: Robust Poisson (RR) or Logistic (approximate RR)\n')
    cat('Variables (k):', k, '\n')
    cat('EPV:', EPV, '\n')
    cat('Expected incidence:', incidence*100, '%\n')
    cat('Events needed:', events_needed, '\n')
    cat('\n>>> TOTAL SIZE:', n_total, '<<<\n\n')
    
    if (EPV < 20) cat('WARNING: EPV < 20\n\n')
    if (incidence < 0.05) {
      cat('ℹ️  Note: Low incidence (<5%). Consider case-control design\n')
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
    
    if (total_duration > 24) cat('⚠️  ADVERTENCIA: Reclutamiento > 2 años\n\n')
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
    
    if (total_duration > 24) cat('⚠️  WARNING: Recruitment > 2 years\n\n')
  }
  
  return(invisible(resultados))
}

#' Post-Study EPV Verification
#' 
#' @param n_final Final sample obtained
#' @param n_events Events observed (cases in case-control)
#' @param k Number of variables in the model
#' @param language Language for messages: 'en' (English) or 'es' (Spanish). Default is 'en'
#' @return List with observed EPV
#' @export
VerifyEPV <- function(n_final, n_events, k, language = 'en') {
  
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
  
  EPV_observed <- n_events / k
  proportion_events <- n_events / n_final
  
  if (language == 'es') {
    cat('\n=== VERIFICACIÓN EPV POST-ESTUDIO ===\n')
    cat('Muestra final:', n_final, '\n')
    cat('Eventos observados:', n_events, '\n')
    cat('Variables en modelo:', k, '\n')
    cat('Proporcion de eventos:', round(proportion_events*100, 2), '%\n')
    cat('\n>>> EPV OBSERVADO:', round(EPV_observed, 2), '<<<\n\n')
    
    if (EPV_observed < 10) {
      cat('❌ CRÍTICO: EPV < 10. Resultados muy inestables\n')
      cat('   Recomendacion: Reducir variables o reportar limitacion\n\n')
    } else if (EPV_observed < 20) {
      cat('⚠️  ADVERTENCIA: EPV < 20. Interpretacion cautelosa\n')
      cat('   Recomendacion: Analisis de sensibilidad\n\n')
    } else if (EPV_observed >= 20 && EPV_observed < 30) {
      cat('✓ Aceptable: EPV >= 20\n\n')
    } else {
      cat('✓✓ Excelente: EPV >= 30\n\n')
    }
  } else {
    cat('\n=== POST-STUDY EPV VERIFICATION ===\n')
    cat('Final sample:', n_final, '\n')
    cat('Events observed:', n_events, '\n')
    cat('Variables in model:', k, '\n')
    cat('Proportion of events:', round(proportion_events*100, 2), '%\n')
    cat('\n>>> OBSERVED EPV:', round(EPV_observed, 2), '<<<\n\n')
    
    if (EPV_observed < 10) {
      cat('❌ CRITICAL: EPV < 10. Very unstable results\n')
      cat('   Recommendation: Reduce variables or report limitation\n\n')
    } else if (EPV_observed < 20) {
      cat('⚠️  WARNING: EPV < 20. Cautious interpretation\n')
      cat('   Recommendation: Sensitivity analysis\n\n')
    } else if (EPV_observed >= 20 && EPV_observed < 30) {
      cat('✓ Acceptable: EPV >= 20\n\n')
    } else {
      cat('✓✓ Excellent: EPV >= 30\n\n')
    }
  }
  
  return(invisible(list(
    n_final = n_final,
    events = n_events,
    k = k,
    EPV = EPV_observed,
    proportion = proportion_events,
    language = language
  )))
}

#' @export
print.SampleCaseControl <- function(x, ...) {
  if (x$language == 'es') {
    cat('\nTAMAÑO MUESTRAL TOTAL:', x$n_total, '\n')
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
    cat('\nTAMAÑO MUESTRAL TOTAL:', x$n_total, '\n')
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

