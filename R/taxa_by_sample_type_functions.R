# mctoolsr

#######################
# TAXA BY SAMPLE TYPE #
#######################

# This code will: (1) Filter the taxa summary to remove taxa that do not meet
# an abundance threshold in any factor level. This is based on mean abundance.
# (2) Calculate which taxa have differences in relative abundance among factor
# levels. This is based on either Mann-Whitney tests or Kruskal-Wallis (both
# non-parametric tests), although custom models can be used. Use Mann-Whitney 
# for 2 factor levels and K-W for more than 2. (3) Output results including 
# adjusted (Bonferroni and FDR) p-values and means.

#' @keywords internal
# get metadata values for a specific variable in the same order as the samples
# in the taxa table
.get_metadata = function(t_table, map_file, variable){
  map_file[match(names(t_table), row.names(map_file)), variable]
}

#' @keywords internal
# function to filter taxa
.filter_taxa_dit = function(t_table, map_file, f_level, f_factor, smry_fun){
  # Check if the t_table only has one sample
  if(is.numeric(t_table)){
    "skip"
  } else {
    factorMeta = .get_metadata(t_table, map_file, f_factor)
    rowsToKeep = c()
    for(i in 1:nrow(t_table)){
      #   in the row, calculate means for each factor level and keep if one is 
      #   greater than filter
      meanAbunds <- NULL
      meanAbunds <- aggregate(as.numeric(t(t_table[i, ])), list(factorMeta), 
                              smry_fun)
      if(max(meanAbunds$x) >= f_level){
        rowsToKeep <- c(rowsToKeep, i)
      }
    }
    t_table[rowsToKeep, ]
  }
}

#' @keywords internal
# Run Wilcoxon Rank-Sum test (Mann-Whitney U test) and return p-value
.run_MW_test = function(dependent, factor){
  # check for only two factor levels
  if(length(unique(factor)) != 2) print('Mann-Whitney test requires exacly two 
                                      factor levels.')
  wilcox.test(formula = dependent ~ factor)$p.value
}

#' @keywords internal
# Run Kruskal-Wallis test
.run_KW_test = function(dependent, factor){
  kruskal.test(formula = dependent ~ factor)$p.value
}

#' @keywords internal
# Run 2-way NP test
# uses a rank transformation then lme model
.run_2WNP_test = function(dependent, factor, g_factor){
  dep.ranked = rank(dependent, ties.method = 'average')
  model = nlme::lme(fixed = dep.ranked ~ factor, random =~ 1|g_factor)
  anova(model)[["p-value"]][2]
}

#' @keywords internal
# Run custom test
# custom function should take a vector of values for an individual taxon
# and return a p-value corresponding to the test performed
.run_custom_test = function(dependent, cust_func_name){
  cust_func_name(dependent)
}

#' @keywords internal
# Run Spearman or Pearson correlation and return rho/r and p-value
.run_correlation_test = function(dependent, continuous_var, method){
  ct = cor.test(dependent, continuous_var, method = method,
                use = 'pairwise.complete.obs')
  c(estimate = unname(ct$estimate), p.value = ct$p.value)
}

#' @keywords internal
# run statistical test (Mann-whitney, Kruskal-Wallis, 2-way NP, or correlation)
# on each taxon in a provided taxa table
.run_test = function(t_table, map_file, fctr, type, g_fctr, cust_test, smry_fun){
  is_corr = type %in% c('spearman', 'pearson')
  if(is_corr){
    contMeta = as.numeric(as.vector(.get_metadata(t_table, map_file, fctr)))
    if(all(is.na(contMeta)))
      stop(paste0('All values in "', fctr, '" are NA. ',
                  'Check that this column contains numeric data.'))
    pvals = c()
    estimates = c()
    for(i in 1:nrow(t_table)){
      res = .run_correlation_test(as.vector(t(t_table[i, ])), contMeta,
                                  method = type)
      estimates = c(estimates, res['estimate'])
      pvals    = c(pvals,    res['p.value'])
    }
    # multiple comparison corrections
    pvalsBon = pmin(pvals * length(pvals), 1)
    pvalsFDR = p.adjust(pvals, method = 'fdr')
    stat_name = if(type == 'spearman') 'rho' else 'r'
    result = data.frame(pvals, pvalsBon, pvalsFDR, estimates,
                        row.names = row.names(t_table))
    colnames(result) = c('pvals', 'pvalsBon', 'pvalsFDR', stat_name)
    return(result)
  }
  fctrMeta = as.factor(as.vector(.get_metadata(t_table, map_file, fctr)))
  if(!missing(g_fctr)) gfctrMeta = as.factor(as.vector(.get_metadata(t_table,
                                                                     map_file,
                                                                     g_fctr)))
  pvals = c()
  for(i in 1:nrow(t_table)){
    if(type == 'MW') pvals = c(pvals, .run_MW_test(as.vector(t(t_table[i, ])),
                                                   fctrMeta))
    else if(type == 'KW') pvals = c(pvals, .run_KW_test(as.vector(t(
      t_table[i, ])), fctrMeta))
    else if(type == '2WNP') pvals = c(pvals, .run_2WNP_test(as.vector(t(
      t_table[i, ])), fctrMeta, gfctrMeta))
    else if(type == 'custom') pvals = c(pvals, .run_custom_test(as.vector(t(
      t_table[i, ])), cust_test))
    else print('Invalid test type specified')
    if(i == 1){
      meanAbunds = aggregate(as.numeric(t(t_table[i, ])), list(fctrMeta), smry_fun)
    } else{
      means = aggregate(as.numeric(t(t_table[i, ])), list(fctrMeta), smry_fun)[, 2]
      meanAbunds = cbind(meanAbunds, means)
    }
  }
  # generate bonferroni corrected pvals
  pvalsBon = pmin(pvals * length(pvals), 1)
  # generate FDR (Benjamini-Hochberg) corrected pvals
  pvalsFDR = p.adjust(pvals, method = 'fdr')
  # prep means to be added
  factorLevels = as.character(meanAbunds[, 1])
  meanAbunds[, 1] = NULL
  # make result df
  result = as.data.frame(cbind(pvals, pvalsBon, pvalsFDR, t(meanAbunds)))
  row.names(result) = row.names(t_table)
  colnames(result) = c("pvals", "pvalsBon", "pvalsFDR", factorLevels)
  result
}

#' @keywords internal
# Identify the units of a taxa summary table from its sample sums. Fractions can
# sum to less than 1 if taxa have been filtered out. Small differences from 1 or
# 100 are allowed since values may have been rounded
.get_table_units = function(t_table) {
  sums = colSums(t_table, na.rm = TRUE)
  whole_numbers = all(t_table == round(t_table), na.rm = TRUE)
  if (any(t_table < 0, na.rm = TRUE)) 'other'
  else if (all(sums <= 1.01)) 'fraction'
  else if (all(abs(sums - 100) <= 1) && !whole_numbers) 'percent'
  else if (whole_numbers) 'counts'
  else 'other'
}

#' @keywords internal
# Fit a mixed effects model to one taxon with a continuous fixed effect and a
# random intercept. x should be standardized. Returns the slope, its standard
# error, the p value, and a note if there was a problem
.run_mixed_model = function(y, x, group, family, ZI) {
  fail = function(note) list(estimate = NA_real_, std_error = NA_real_,
                             pval = NA_real_, note = note)
  if (length(unique(y)) == 1) return(fail('no variation among samples'))
  dat = data.frame(y = y, x = x, group = group)
  if (family == 'beta') {
    if (any(y >= 1)) return(fail('contains values of 1'))
    has_zeros = any(y == 0)
    if (has_zeros && !ZI) return(fail('contains zeros'))
    fit_model = function() glmmTMB::glmmTMB(
      y ~ x + (1 | group), data = dat, family = glmmTMB::beta_family(),
      # without zeros, the zero-inflated and regular models are the same
      ziformula = if (has_zeros) ~ 1 else ~ 0
    )
  } else {
    # relative abundances can be tiny, so scale to avoid numerical problems
    y_sd = stats::sd(y)
    dat$y = dat$y / y_sd
    fit_model = function() lmerTest::lmer(y ~ x + (1 | group), data = dat)
  }
  # problems are checked for and reported in the note column
  fit = tryCatch(suppressWarnings(suppressMessages(fit_model())),
                 error = function(e) e)
  if (inherits(fit, 'error')) {
    return(fail(paste('model failed:', conditionMessage(fit))))
  }
  if (family == 'beta') {
    if (fit$fit$convergence != 0 || !isTRUE(fit$sdr$pdHess)) {
      return(fail('model did not converge'))
    }
    coefs = summary(fit)$coefficients$cond['x', ]
    note = ''
  } else {
    if (fit@optinfo$conv$opt != 0) return(fail('model did not converge'))
    coefs = suppressMessages(summary(fit))$coefficients['x', ]
    coefs[c('Estimate', 'Std. Error')] =
      coefs[c('Estimate', 'Std. Error')] * y_sd
    note = if (lme4::isSingular(fit)) 'singular fit' else ''
  }
  list(estimate = coefs[['Estimate']], std_error = coefs[['Std. Error']],
       pval = coefs[[length(coefs)]], note = note)
}

#' @keywords internal
# run a mixed effects model on each taxon in a provided taxa table
.run_mixed_models = function(t_table, map_file, variable, g_fctr, family, ZI) {
  pkg = if (family == 'beta') 'glmmTMB' else 'lmerTest'
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(paste0("'", pkg, "' package needed for this test. Please install it."),
         call. = FALSE)
  }
  x = .get_metadata(t_table, map_file, variable)
  group = .get_metadata(t_table, map_file, g_fctr)
  if (!is.numeric(x)) {
    stop(paste0('"', variable, '" must be numeric to use test_type = "lmer".'))
  }
  keep = !is.na(x) & !is.na(group)
  if (!all(keep)) {
    message(paste0(sum(!keep), ' sample(s) left out because "', variable,
                   '" or "', g_fctr, '" is missing'))
  }
  x = x[keep]
  group = droplevels(as.factor(group[keep]))
  if (length(unique(x)) < 2) {
    stop(paste0('"', variable, '" must have at least 2 different values.'))
  }
  if (nlevels(group) < 2 || nlevels(group) >= length(group)) {
    stop(paste0('"', g_fctr, '" must have at least 2 groups, and at least one ',
                'group must have more than 1 sample.'))
  }
  # standardize so that models converge regardless of the variable's units
  x_sd = stats::sd(x)
  x_std = (x - mean(x)) / x_sd
  fits = lapply(seq_len(nrow(t_table)), function(i) {
    .run_mixed_model(as.numeric(t_table[i, keep]), x_std, group, family, ZI)
  })
  get_vals = function(name) sapply(fits, function(fit) fit[[name]])
  pvals = get_vals('pval')
  result = data.frame(
    pvals = pvals,
    # taxa that could not be tested do not count toward the corrections
    pvalsBon = p.adjust(pvals, method = 'bonferroni'),
    pvalsFDR = p.adjust(pvals, method = 'fdr'),
    # convert back to the original units of the variable
    estimate = get_vals('estimate') / x_sd,
    std_error = get_vals('std_error') / x_sd,
    note = get_vals('note'),
    row.names = row.names(t_table), stringsAsFactors = FALSE
  )
  n_zeros = sum(result$note == 'contains zeros')
  n_failed = sum(is.na(pvals))
  if (n_failed > 0) {
    warning(paste0(
      n_failed, ' of ', length(pvals), ' taxa could not be tested. See the ',
      '"note" column.',
      if (n_zeros > 0) paste0(' Beta regression cannot use values of 0, which ',
                              n_zeros, ' taxa have. Use ZI = TRUE to include ',
                              'them.')
    ), call. = FALSE)
  }
  result
}

#' @title Further summarize output from summarize_taxonomy by sample type or
#'   continuous variable
#' @description Function to show contributions of specific taxa to variation
#'   among communities. Supports categorical tests (Mann-Whitney for 2 factor
#'   levels, Kruskal-Wallis for more than 2, or more complex models), and
#'   correlation tests (Spearman or Pearson) or mixed effects models (linear or
#'   beta regression) against a continuous metadata variable. All tests correct for multiple comparisons using Bonferroni and
#'   FDR corrections.
#' @param taxa_smry_df Taxa summary data frame (output of
#'   \code{\link{summarize_taxonomy}}).
#' @param metadata_map The metadata mapping data frame.
#' @param out_fp [OPTIONAL] Test results output filepath. Written as a csv file.
#' @param type_header Mapping file header (in quotation marks) of the variable
#'   to test against. For categorical tests ('MW', 'KW', '2WNP', 'custom') this
#'   should be a factor column. For correlation tests ('spearman', 'pearson')
#'   and mixed effects models ('lmer') this should be a numeric column.
#' @param filter_level [OPTIONAL] The minimum mean value needed in at least one
#'   of the factor levels for a taxon to be retained in the analysis.
#'   For correlation tests and 'lmer', each distinct value of the continuous variable is
#'   treated as a level, so a taxon is retained if it reaches this value in any
#'   one sample (or in the mean of samples sharing the same value).
#' @param test_type [OPTIONAL] The statistical test to run. If omitted, no test
#'   is performed and means per group are returned. Options:
#'   \itemize{
#'     \item \code{'MW'} — Wilcoxon/Mann-Whitney U test (2 factor levels only).
#'     \item \code{'KW'} — Kruskal-Wallis test (2 or more factor levels).
#'     \item \code{'2WNP'} — 2-way non-parametric test via rank-transformed LME
#'       model. Requires \code{grouping_factor}.
#'     \item \code{'spearman'} — Spearman rank correlation against a continuous
#'       variable. Returns rho, p-value, Bonferroni and FDR corrections.
#'     \item \code{'pearson'} — Pearson correlation against a continuous
#'       variable. Returns r, p-value, Bonferroni and FDR corrections.
#'     \item \code{'lmer'} — mixed effects model with a continuous variable as
#'       the fixed effect and \code{grouping_factor} as a random intercept. Use
#'       \code{family} and \code{ZI} to choose the type of model. See details.
#'     \item \code{'custom'} — custom user-supplied test function.
#'   }
#' @param grouping_factor [OPTIONAL] Used with \code{'2WNP'} and \code{'lmer'}
#'   test types, and required for both. Mapping file header of the random effect,
#'   such as site or subject.
#' @param custom_test_function [OPTIONAL] Name of custom test function. The
#'   function must accept a numeric vector of taxon values and return a p-value.
#' @param smry_fun [OPTIONAL] The function to summarize values by for
#'   categorical tests (default: \code{mean}).
#' @param family [OPTIONAL] The type of model to use with
#'   \code{test_type = 'lmer'}. Either \code{'gaussian'} (default) for a linear
#'   mixed effects model, or \code{'beta'} for a mixed effects beta regression,
#'   which is designed for proportions.
#' @param ZI [OPTIONAL] Whether to use a zero-inflated model (default:
#'   \code{FALSE}). Only used with \code{family = 'beta'}.
#' @param min_reads [OPTIONAL] Keep only taxa with at least this many total
#'   reads. This requires a taxa summary of read counts, made using
#'   \code{summarize_taxonomy(relative = FALSE)}.
#' @param min_percent_rel_abund [OPTIONAL] Keep only taxa whose mean relative
#'   abundance across samples is at least this value, as a percentage (0-100).
#' @param min_samples [OPTIONAL] Keep only taxa that are present in at least this
#'   many samples.
#' @param min_percent_samples [OPTIONAL] Keep only taxa that are present in at
#'   least this percentage of samples (0-100).
#' @details Taxa must pass all of the filters that are provided. Filtering is
#'   done before testing, so removed taxa do not count toward the multiple
#'   comparison corrections.
#'
#'   With \code{test_type = 'lmer'}, the model for each taxon is
#'   \code{abundance ~ type_header + (1 | grouping_factor)}. The linear model is
#'   fit using the lmerTest package, with p values based on Satterthwaite's
#'   method. Beta regression is fit using the glmmTMB package with a logit link,
#'   with p values based on Wald tests. The results include:
#'   \itemize{
#'     \item \code{estimate} — the slope: the change in abundance (gaussian) or
#'       in the log odds of abundance (beta) per one unit of the variable.
#'     \item \code{std_error} — the standard error of the slope.
#'     \item \code{note} — any problem with the model for that taxon. A 'singular
#'       fit' means that the random effect explained little or no variation. Taxa
#'       that could not be tested have NA values and do not count toward the
#'       multiple comparison corrections.
#'   }
#'   Beta regression requires relative abundances, as made by default by
#'   \code{\link{summarize_taxonomy}}. Before running it, the sum of each sample
#'   is checked. Fractions (sums of 1, or less if taxa were filtered out) are
#'   used as is, percentages (sums of 100) are converted to fractions, and
#'   anything else, such as read counts, gives an error.
#'
#'   Beta regression cannot use values of exactly 0, so taxa with any zeros are
#'   only tested if \code{ZI = TRUE}. The zero-inflated model estimates one
#'   overall probability of a taxon being absent. The slope and p value describe
#'   how abundance changes where the taxon is present, not whether it is present.
#'
#'   Be careful with zero-inflated models of taxa that are absent from many
#'   samples. The slope is estimated from only the samples where the taxon is
#'   present, and with few samples the p values tend to be too small. Filtering
#'   out these taxa is recommended, for example \code{min_percent_samples = 75}
#'   for datasets with around 30 samples.
#' @concept Taxonomy-based analyses
#' @examples
#' ts = summarize_taxonomy(fruits_veggies, level = 2)
#' # differences in relative abundances of phyla across fruits/veggies
#' taxa_summary_by_sample_type(
#'   ts, metadata_map = fruits_veggies$map_loaded,
#'   type_header = 'Sample_type', filter_level = 0.03,
#'   test_type = 'KW'
#' )
#' # differences in relative abundances of phyla between farm types
#' taxa_summary_by_sample_type(
#'   ts, metadata_map = fruits_veggies$map_loaded,
#'   type_header = 'Farm_type', filter_level = 0.03,
#'   test_type = '2WNP', grouping_factor = 'Sample_type'
#' )
#' # Spearman correlation of phylum relative abundances with a numeric variable
#' \dontrun{
#' fruits_veggies$map_loaded$pH = rnorm(nrow(fruits_veggies$map_loaded))
#' taxa_summary_by_sample_type(
#'   ts, metadata_map = fruits_veggies$map_loaded,
#'   type_header = 'pH', test_type = 'spearman'
#' )
#' # linear mixed effects model with sample type as a random effect
#' taxa_summary_by_sample_type(
#'   ts, metadata_map = fruits_veggies$map_loaded,
#'   type_header = 'pH', test_type = 'lmer', grouping_factor = 'Sample_type',
#'   min_percent_samples = 75
#' )
#' # zero-inflated beta regression
#' taxa_summary_by_sample_type(
#'   ts, metadata_map = fruits_veggies$map_loaded,
#'   type_header = 'pH', test_type = 'lmer', grouping_factor = 'Sample_type',
#'   family = 'beta', ZI = TRUE, min_percent_samples = 75
#' )
#' }
taxa_summary_by_sample_type = function(taxa_smry_df, metadata_map, type_header, 
                                       filter_level, test_type, grouping_factor, 
                                       custom_test_function, smry_fun = mean, 
                                       out_fp, family = 'gaussian', ZI = FALSE,
                                       min_reads, min_percent_rel_abund,
                                       min_samples, min_percent_samples){
  if(!family %in% c('gaussian', 'beta')){
    stop('"family" must be either "gaussian" or "beta".')
  }
  if(ZI && family != 'beta'){
    stop('ZI = TRUE can only be used with family = "beta".')
  }
  is_lmer = !missing(test_type) && test_type == 'lmer'
  if(!is_lmer && family == 'beta'){
    stop('family = "beta" can only be used with test_type = "lmer".')
  }
  if(is_lmer && missing(grouping_factor)){
    stop(paste0('test_type = "lmer" requires a random effect. Provide its ',
                'mapping file header using "grouping_factor".'))
  }
  # filter taxa by reads, relative abundance, and prevalence
  units = .get_table_units(taxa_smry_df)
  is_relative = units %in% c('fraction', 'percent')
  if(family == 'beta'){
    # beta regression needs values between 0 and 1
    if(units == 'percent'){
      message('Samples sum to 100, so converting percentages to fractions.')
      taxa_smry_df = taxa_smry_df / 100
      units = 'fraction'
    } else if(units != 'fraction'){
      sums = range(colSums(taxa_smry_df, na.rm = TRUE))
      stop(paste0('Beta regression requires relative abundances, but the ',
                  'samples in the taxa summary do not sum to 1 or 100 (sums ',
                  'range from ', signif(sums[1], 4), ' to ', signif(sums[2], 4),
                  '). Use relative = TRUE in summarize_taxonomy(). If you have ',
                  'percentages and filtered out taxa, divide by 100 first.'))
    }
  }
  rows_keep = rep(TRUE, nrow(taxa_smry_df))
  if(!missing(min_reads)){
    if(is_relative){
      stop(paste0('min_reads requires read counts, but the taxa summary ',
                  'contains relative abundances. Use relative = FALSE in ',
                  'summarize_taxonomy(), or use min_percent_rel_abund.'))
    }
    rows_keep = rows_keep & rowSums(taxa_smry_df, na.rm = TRUE) >= min_reads
  }
  if(!missing(min_percent_rel_abund)){
    rel_abund = if(units == 'fraction') taxa_smry_df else
      sweep(taxa_smry_df, 2, colSums(taxa_smry_df), '/')
    rows_keep = rows_keep & rowMeans(rel_abund, na.rm = TRUE) * 100 >= min_percent_rel_abund
  }
  n_present = rowSums(taxa_smry_df > 0, na.rm = TRUE)
  if(!missing(min_samples)){
    rows_keep = rows_keep & n_present >= min_samples
  }
  if(!missing(min_percent_samples)){
    rows_keep = rows_keep &
      n_present / ncol(taxa_smry_df) * 100 >= min_percent_samples
  }
  if(!any(rows_keep)) stop('No taxa passed the filters.')
  taxa_smry_df = taxa_smry_df[rows_keep, , drop = FALSE]
  if(!missing(filter_level)){
    # filter taxa summary table by abundance in any/either factor level
    taxa_smry_df = .filter_taxa_dit(taxa_smry_df, metadata_map, filter_level, 
                                    type_header, smry_fun = smry_fun)
  }
  # if no tests, just summarize by factor
  if(missing(test_type)){
    results = t(apply(taxa_smry_df, 1, function(x) {
      tapply(as.numeric(x), metadata_map[, type_header], mean)
    }))
  }
  # else run test
  else{
    if(is_lmer){
      results = .run_mixed_models(taxa_smry_df, metadata_map, type_header,
                                  grouping_factor, family, ZI)
    }
    else if(!missing(grouping_factor)){
      results = .run_test(taxa_smry_df, metadata_map, type_header, test_type, 
                               grouping_factor, smry_fun = smry_fun)
    }
    else if(!missing(custom_test_function)){
      results = .run_test(taxa_smry_df, metadata_map, type_header, test_type,
                               cust_test = custom_test_function, 
                               smry_fun = smry_fun)
    } 
    else{
      results = .run_test(taxa_smry_df, metadata_map, type_header, test_type,
                               smry_fun = smry_fun)
    }
    # Sort by pvalues 
    results = results[with(results, order(pvals)), ]
  }
  # output data
  if(!missing(out_fp)){
    write.table(results, file = out_fp, sep = ",", row.names = TRUE, 
                col.names = NA)  
  } else results
}