# mctoolsr

#############
# UTILITIES #
#############

#' @keywords internal
.filt_map = function(map, filter_cat, filter_vals, keep_vals){
  if(!missing(filter_vals) & !missing(keep_vals)){
    stop('Can only handle filter_vals or keep_vals, not both.')
  }
  if(!filter_cat %in% names(map)){
    stop('filter_cat not found in mapping file headers. Check spelling.')
  }
  # filter out values within mapping category
  else if(!missing(filter_cat) & !missing(filter_vals)){
    map_f = map[!map[, filter_cat] %in% filter_vals, , drop = FALSE]
    map_f = droplevels(map_f)
    if(nrow(map_f) == 0){
      stop('All rows filtered out. Check spelling of filter parameters.')
    }
  }
  # keep certain values with mapping category
  else if(!missing(filter_cat) & !missing(keep_vals)){
    map_f = map[map[,filter_cat] %in% keep_vals, , drop = FALSE]
    map_f = droplevels(map_f)
    if(nrow(map_f) == 0){
      stop('All rows filtered out. Check spelling of filter parameters.')
    }
  }
  map_f
}

#' @keywords internal
.summarize_map = function(metadata_map, summarize_by_factor) {
  .smry_fun = function(x) {
    if (is.numeric(x)) {
      mean(x, na.rm = TRUE)
    } else {
      if (length(unique(x)) == 1) {
        unique(x)
      } else
        NA
    }
  }
  # change row names for NA values in summarize_by_factor with warning
  na_idxs = is.na(metadata_map[, summarize_by_factor])
  if (sum(na_idxs) > 0) {
    warning(
      paste0(
        'NA values present in "summarize_by_factor". NAs will be ',
        'referred to as "NO_VALUE".'
      )
    )
    vec = as.character(metadata_map[, summarize_by_factor])
    vec[na_idxs] = 'NO_VALUE'
    metadata_map[, summarize_by_factor] = factor(vec)
  }
  for (i in seq_along(metadata_map)) {
    name = colnames(metadata_map)[i]
    if (is.factor(unlist(metadata_map[i]))) {
      x = as.character(unlist(metadata_map[i]))
    } else {
      x = unlist(metadata_map[i])
    }
    result = tapply(x, metadata_map[, summarize_by_factor], .smry_fun)
    if(i == 1){
      mean_map = data.frame(result)
      colnames(mean_map) = name
    } else {
      newnames = c(colnames(mean_map), name)
      mean_map = cbind(mean_map, result)
      colnames(mean_map) = newnames
    }
  }
  mean_map
}

#' @keywords internal
.match_data_components = function(tax_table, metadata_map, taxonomy){
  samplesToUse = intersect(names(tax_table), row.names(metadata_map))
  tax_table.use = tax_table[, match(samplesToUse, names(tax_table)),
                            drop = FALSE]
  tax_table.use = tax_table.use[rowSums(tax_table.use) != 0, , drop = FALSE]
  map.use = metadata_map[match(samplesToUse, row.names(metadata_map)), ,
                         drop = FALSE]
  map.use = droplevels(map.use)
  if(!missing('taxonomy') & !is.null(taxonomy)) {
    taxonomy.use = taxonomy[match(row.names(tax_table.use),
                                  row.names(taxonomy)), ]
    taxonomy.use = droplevels(taxonomy.use)
    list(data_loaded = tax_table.use, map_loaded = map.use,
         taxonomy_loaded = taxonomy.use)
  } else {
    list(data_loaded = tax_table.use, map_loaded = map.use)
  }
}

#' @title Rename samples in an mctoolsr dataset
#' @description Rename the samples by substituting column names in the taxa 
#'  table and row names in the metadata map with values from a metadata map
#'  column that you specify. Note that all values in the metadata map column 
#'  must be unique.
#' @param input The input dataset as loaded by \code{\link{load_taxa_table}}.
#' @param name_header The header value in the metadata map that will be used
#'  to rename the samples.
#' @concept Taxa table manipulation
#' @examples 
#' fruits_veggies$map_loaded$alt_id =
#' paste0('alt', 1:nrow(fruits_veggies$map_loaded))
#' rename_samples(fruits_veggies, 'alt_id')
rename_samples = function(input, name_header) {
  colnames(input$data_loaded) = input$map_loaded[, name_header]
  row.names(input$map_loaded) = input$map_loaded[, name_header]
  input
}

#' @title Pool (merge) samples in an mctoolsr dataset
#' @description Combine technical replicates or duplicate samples into single
#'   pooled samples. Read counts are combined across pooled samples using
#'   \code{pool_fun} (default: \code{sum}). Numeric metadata columns are
#'   averaged within each pool. Other metadata values are kept if identical
#'   across all samples in a pool and set to \code{NA} if they differ. The
#'   resulting dataset has one row/column per unique pool group.
#' @param input The input dataset as loaded by \code{\link{load_taxa_table}}.
#' @param pool_header The metadata map column whose values define the pool
#'   groups. Samples sharing the same value will be merged into one. For
#'   example, if \code{sampleA} and \code{sampleA_duplicate} both have the
#'   value \code{"sampleA"} in this column, they will be pooled.
#' @param pool_fun How to combine read counts across pooled samples. Either
#'   \code{'sum'} (default) or \code{'mean'}. \code{'sum'} is appropriate for
#'   true technical replicates — it is equivalent to having sequenced them in
#'   the same well. \code{'mean'} is appropriate when you want to average counts
#'   across replicates rather than treat them as a single deeper sample.
#' @return A dataset list in the same format as \code{\link{load_taxa_table}}:
#'   \code{data_loaded}, \code{map_loaded}, and (if present)
#'   \code{taxonomy_loaded}. The pooled sample IDs are taken from the unique
#'   values of \code{pool_header}.
#' @concept Taxa table manipulation
#' @examples
#' # Suppose ProA12 and ProA13 are technical duplicates and you want to pool them.
#' # First add a pooling column to the mapping file:
#' fv = fruits_veggies
#' fv$map_loaded$pool_id = row.names(fv$map_loaded)
#' fv$map_loaded['ProA13', 'pool_id'] = 'ProA12'  # merge ProA13 into ProA12
#' pool_samples(fv, 'pool_id')
#' pool_samples(fv, 'pool_id', pool_fun = 'mean')
pool_samples = function(input, pool_header, pool_fun = 'sum') {
  if (!pool_header %in% names(input$map_loaded)) {
    stop(paste0('"', pool_header, '" not found in mapping file headers.'))
  }
  pool_ids = input$map_loaded[, pool_header]
  if (anyNA(pool_ids)) {
    stop(paste0('NA values found in "', pool_header, '". ',
                'Every sample must belong to a pool group.'))
  }
  if (!pool_fun %in% c('sum', 'mean')) {
    stop('"pool_fun" must be either "sum" or "mean".')
  }
  pool_ids = as.character(pool_ids)
  # --- pool taxa table: combine reads within each group ---
  # rowsum() sums rows by group, so transpose to put samples in rows
  pooled_tt = rowsum(t(input$data_loaded), group = pool_ids)
  if (pool_fun == 'mean') {
    pooled_tt = pooled_tt / as.vector(table(pool_ids)[row.names(pooled_tt)])
  }
  # transpose back to taxa x samples
  pooled_data = as.data.frame(t(pooled_tt))
  # --- pool metadata: keep identical values, NA for differing ---
  pooled_map = .summarize_map(input$map_loaded, pool_header)
  # ensure column order matches original map (minus the pool_header column itself
  # if it was a derived column not in the original map — keep it either way)
  pooled_map = pooled_map[colnames(pooled_data), , drop = FALSE]
  n_pooled = nrow(input$map_loaded) - nrow(pooled_map)
  message(paste0(nrow(pooled_map), ' samples after pooling (',
                 n_pooled, ' sample(s) merged into existing pools)'))
  # --- build output ---
  if (!is.null(input$taxonomy_loaded)) {
    list(data_loaded     = pooled_data,
         map_loaded      = pooled_map,
         taxonomy_loaded = input$taxonomy_loaded)
  } else {
    list(data_loaded = pooled_data,
         map_loaded  = pooled_map)
  }
}
