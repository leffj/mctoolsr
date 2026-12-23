# mctoolsr

######################
# TAXONOMY FUNCTIONS #
######################

#' @keywords internal
# generates a data frame with all levels of taxanomic info as columns
.compile_taxonomy = function(biom_dat) {
  # get only taxonomy observation metadata from a biom file
  obs_md = biomformat::observation_metadata(biom_dat)
  if (is.list(obs_md) && !is.data.frame(obs_md)) {
    # replace label for otus with only 1 taxonomy level
    obs_md = sapply(obs_md, function(x) {
      names(x) = gsub('taxonomy$', 'taxonomy1', names(x))
      list(x)
    })
    # get the taxonomy levels
    otu_full_md = names(which.max(sapply(obs_md, length))) # need to get the otu with all metadata levels
    taxa_levels = names(obs_md[otu_full_md][[1]])[grepl('taxonomy', names(obs_md[[1]]), ignore.case = TRUE)]
    # compile taxonomy for each level
    tax_comp = data.frame(row.names = names(obs_md))
    for (l in 1:length(taxa_levels)) {
      level_tax_tmp = sapply(obs_md, function(x)
        x[taxa_levels[l]])
      names(level_tax_tmp) = names(obs_md)
      tax_comp[, taxa_levels[l]] = level_tax_tmp
    }
    tax_comp[is.na(tax_comp)] = 'unclassified'
    tax_comp
  } else if (is.data.frame(obs_md)) {
    if (ncol(obs_md) < 2) {
      #can happen if taxonomy loaded as another type of metadata in biom
      warning(
        paste0(
          'Error compiling taxonomy. Check that taxonomy is ',
          'formatted correctly in biom file. Proceeding without ',
          'taxonomy.'
        )
      )
      NULL
    } else
      obs_md
  } else {
    warning(
      paste0(
        'Error compiling taxonomy. Check that taxonomy is ',
        'formatted correctly in biom file. Proceeding without ',
        'taxonomy.'
      )
    )
    NULL
  }
}

#' @keywords internal
# Convert a taxonomy character vector pulled from a text OTU
# table to a data frame
.parse_taxonomy = function(taxonomy_vec) {
  tmp = sapply(taxonomy_vec, function(x)
    strsplit(as.character(x),
             split = '; *')[[1]])
  # check for long taxonomy rows, which may indicate a problem
  lengths = sapply(tmp, length)
  if (max(lengths) > 25) {
    prob_line = which(lengths == max(lengths))
    warning(
      paste0(
        'Issue with provided taxonomy. Check for quotes near line ',
        prob_line, '. Proceeding without taxonomy.'
      )
    )
    return(NULL)
  }
  # if not all taxonomic levels present for each OTU, this is necessary to
  # convert to data frame
  if (is.list(tmp) && !is.data.frame(tmp)) {
    n_obs = sapply(tmp, length)
    seq_max = seq_len(max(n_obs))
    tmp = (sapply(tmp, "[", i = seq_max))
  }
  # store missing levels as text, since true NAs would be dropped when
  # summarizing taxonomy
  tmp[is.na(tmp)] = 'NA'
  tmp = as.data.frame(t(tmp))
  potential_names = c(
    'taxonomy1', 'taxonomy2', 'taxonomy3', 'taxonomy4',
    'taxonomy5', 'taxonomy6', 'taxonomy7', 'taxonomy8',
    'taxonomy9', 'taxonomy10', 'taxonomy11', 'taxonomy12'
  )
  names(tmp) = potential_names[1:ncol(tmp)]
  tmp
}

#' @title Calculate values for coarser taxonomic groupings
#' @description Given input as generated from \code{\link{load_taxa_table}},
#'   calculate relative abundances (or absolute abundances) of taxa at a coarser
#'   taxonomic threshold. Taxonomy must have been loaded for this function to
#'   work.
#' @param input The input dataset.
#' @param level The taxonomy level to summarize by [integer].
#' @param relative Return relative abundances or not (default = TRUE).
#' @param report_higher_tax Whether or not to return taxonomic strings higher
#'   than the indecated level (default = TRUE).
#' @concept Taxonomy-based analyses
#' @examples
#' # Return relative abundances of phyla for each sample
#' summarize_taxonomy(fruits_veggies, level = 2)
summarize_taxonomy = function(input, level, relative = TRUE,
                              report_higher_tax = TRUE) {
  if (report_higher_tax)
    taxa_strings = apply(input$taxonomy_loaded[1:level], 1,
                         paste0, collapse = '; ')
  else
    taxa_strings = input$taxonomy_loaded[, level]
  no_taxa = length(unique(taxa_strings))
  tax_sum = apply(input$data_loaded, 2, function(x)
    by(x, taxa_strings, sum))
  if (no_taxa == 1)
    tax_sum = data.frame(t(tax_sum),
                         row.names = unique(taxa_strings))
  else
    tax_sum = as.data.frame(tax_sum)
  if (relative) {
    output = convert_to_relative_abundances(tax_sum)
    # warn if NAs produced from trying to divide by 0
    na_samples = names(output)[colSums(is.na(output)) > 0]
    if (length(na_samples) > 0) {
      warning(
        paste(
          'The following samples produced NAs:',
          paste(na_samples, collapse = ', '),
          '\nThis might be because they had no observation data.'
        )
      )
    }
    output
  } else
    tax_sum
}

#' @keywords internal
# Identify taxa strings that are unassigned at their finest taxonomic level,
# e.g. NA, 'NA', 'k__Bacteria; NA', 'unclassified', 'Unassigned', or 'f__'
.is_unassigned_taxon = function(taxa) {
  finest = trimws(sub('.*;', '', taxa))
  is.na(taxa) | grepl('^(NA|unclassified|unassigned|[a-z]__|)$', finest,
                      ignore.case = TRUE)
}

#' @title Plot stacked bar plots to represent taxa compompositions
#' @description Stacked bar plots will be generated for each factor level
#'   indicated by \code{type_header} to display their taxonomic compositions.
#'   Only the top few taxa will be displayed as indicated by \code{num_taxa}.
#'   Mean values are calculated within the factor levels.
#' @param tax_table A taxa table dataframe. The output of
#'   \code{\link{summarize_taxonomy}}.
#' @param metadata_map The mapping file dataframe.
#' @param type_header The factor (metadata header label) used to create the
#'   bars. Means will be taken for each factor level.
#' @param num_taxa The number of top most abundant taxa to display. Additional
#'   will be grouped into "Other".
#' @param data_only [OPTIONAL] Set to \code{TRUE} if you want the plotting data
#'   returned instead of the plot.
#' @param abundance_order [OPTIONAL] If \code{TRUE} (default), taxa in the bars
#'   and legend are ordered from most abundant (bottom) to least abundant (top)
#'   based on their mean across all bars. The same order is used in every bar.
#'   Taxa that are unassigned at the plotted level (NA, "unclassified",
#'   "unassigned", or an empty name such as "f__") are placed above all assigned
#'   taxa, and "Other" is placed at the very top, regardless of their abundance.
#'   If \code{FALSE}, taxa are ordered alphabetically with "Other" at the bottom.
#' @concept Plots
#' @examples
#' ts = summarize_taxonomy(fruits_veggies, level = 2, report_higher_tax = FALSE)
#' plot_taxa_bars(ts, fruits_veggies$map_loaded, 'Sample_type', num_taxa = 6)
plot_taxa_bars = function(tax_table, metadata_map, type_header, num_taxa,
                          data_only = FALSE, abundance_order = TRUE) {
  tax_table$taxon = row.names(tax_table)
  tax_table_melted = tidyr::pivot_longer(tax_table, cols = -taxon,
                                         names_to = 'Sample_ID',
                                         values_to = 'value')
  tax_table_melted = as.data.frame(tax_table_melted)
  group_by_levels = metadata_map[match(tax_table_melted$Sample_ID,
                                       row.names(metadata_map)), type_header]
  tax_table_melted$group_by = group_by_levels
  mean_tax_vals = dplyr::summarise(
    dplyr::group_by(tax_table_melted, group_by, taxon),
    mean_value = mean(value),
    .groups = 'drop'
  )
  mean_tax_vals = as.data.frame(mean_tax_vals)
  # get top taxa and convert other to 'other'
  mean_tax_vals_sorted = mean_tax_vals[order(mean_tax_vals$mean_value,
                                             decreasing = TRUE),]
  top_taxa = unique(mean_tax_vals_sorted$taxon)[1:num_taxa]
  mean_tax_vals_sorted$taxon[!mean_tax_vals_sorted$taxon %in% top_taxa] = 'Other'
  to_plot = dplyr::summarise(
    dplyr::group_by(mean_tax_vals_sorted, group_by, taxon),
    mean_value = sum(mean_value),
    .groups = 'drop'
  )
  to_plot = as.data.frame(to_plot)
  # set order of taxa. The first level is at the top of the bars and legend
  if (abundance_order) {
    # sum across bars, so a taxon missing from a bar counts as 0
    totals = tapply(to_plot$mean_value, to_plot$taxon, sum, na.rm = TRUE)
    taxa = names(totals)[order(totals)]
    is_other = taxa == 'Other'
    unassigned = .is_unassigned_taxon(taxa)
    o = c(taxa[is_other], taxa[unassigned], taxa[!is_other & !unassigned])
  } else {
    # make it so 'Other' appears at bottom of key
    o = c(unique(to_plot$taxon)[unique(to_plot$taxon) != 'Other'], 'Other')
  }
  to_plot$taxon = factor(x = to_plot$taxon, levels = o)
  to_plot = to_plot[order(to_plot$group_by, as.numeric(to_plot$taxon), 
                          decreasing = T), ]
  if (data_only)
    to_plot
  else {
    ggplot2::ggplot(to_plot, ggplot2::aes(x = group_by, y = mean_value,
                                          fill = taxon)) +
      ggplot2::geom_bar(stat = 'identity') +
      ggplot2::ylab('') + ggplot2::xlab('') +
      ggplot2::theme(legend.title = ggplot2::element_blank())
  }
  # plot
}

#' @title Quickly create a formatted stacked bar plot of the top taxa
#' @description Summarize a dataset at a taxonomic level and plot the 12 most
#'   abundant taxa in one step. This is a special case of
#'   \code{\link{plot_taxa_bars}} that uses \code{abundance_order = TRUE}, the
#'   ColorBrewer "Paired" palette, and the classic ggplot2 theme.
#' @param input The input dataset as loaded by \code{\link{load_taxa_table}}.
#'   Taxonomy must be included.
#' @param level The taxonomy level to plot (integer). The legend title is set
#'   from the level: 1 = Domain, 2 = Phylum, 3 = Class, 4 = Order, 5 = Family,
#'   6 = Genus, 7 = Species, 8 = ASV, 9 = Guild.
#' @param variable The metadata map header (in quotation marks) used to create
#'   the bars. Means are taken for each level of the variable. Also used as the
#'   x-axis label.
#' @details All taxa that are unassigned at the given level (NA, "unclassified",
#'   "unassigned", or an empty name such as "f__") are combined into a single
#'   "Unclassified" group. If it is one of the top 12 taxa, it is shown in dark
#'   grey, leaving 11 colored taxa. Otherwise, it is included in "Other". All
#'   taxa outside of the top 12 are grouped into "Other", shown in light grey.
#'   Taxa are chosen by their highest mean in any one bar, as in
#'   \code{\link{plot_taxa_bars}}.
#' @return A ggplot object, which can be modified further.
#' @seealso \code{\link{plot_taxa_bars}}
#' @concept Plots
#' @examples
#' cliffplot_taxa_bars(fruits_veggies, level = 2, variable = 'Sample_type')
#' # modify the plot
#' cliffplot_taxa_bars(fruits_veggies, level = 5, variable = 'Sample_type') +
#'   ggplot2::labs(x = 'Produce type')
cliffplot_taxa_bars = function(input, level, variable) {
  if (is.null(input$taxonomy_loaded)) {
    stop('Taxonomy must be loaded to use this function.')
  }
  if (!is.numeric(level) || length(level) != 1 ||
      !level %in% seq_len(ncol(input$taxonomy_loaded))) {
    stop(paste0('level must be a single number from 1 to ',
                ncol(input$taxonomy_loaded), ' for this dataset.'))
  }
  if (!variable %in% names(input$map_loaded)) {
    stop(paste0('"', variable, '" not found in mapping file headers.'))
  }
  level_names = c('Domain', 'Phylum', 'Class', 'Order', 'Family', 'Genus',
                  'Species', 'ASV', 'Guild')
  legend_title = if (level <= length(level_names)) level_names[level] else 'Taxon'
  tax_sum = summarize_taxonomy(input, level = level, report_higher_tax = FALSE)
  # combine all unassigned taxa into one group
  unassigned = .is_unassigned_taxon(row.names(tax_sum))
  if (any(unassigned)) {
    tax_sum = rbind(tax_sum[!unassigned, , drop = FALSE],
                    Unclassified = colSums(tax_sum[unassigned, , drop = FALSE]))
  }
  bars = plot_taxa_bars(tax_sum, input$map_loaded, variable, num_taxa = 12,
                        data_only = TRUE, abundance_order = TRUE)
  bars$taxon = droplevels(bars$taxon)
  bars$group_by = as.factor(bars$group_by)
  # assign colors by name. Greys are only used if those groups are present
  greys = c(Other = 'grey90', Unclassified = 'grey75')
  greys = greys[names(greys) %in% levels(bars$taxon)]
  # most abundant taxon first
  assigned = rev(setdiff(levels(bars$taxon), names(greys)))
  paired = scales::brewer_pal(palette = 'Paired')(12)[seq_along(assigned)]
  names(paired) = assigned
  ggplot2::ggplot(bars, ggplot2::aes(x = group_by, y = mean_value,
                                     fill = taxon)) +
    ggplot2::geom_bar(stat = 'identity') +
    ggplot2::labs(x = variable, y = 'Relative abundance',
                  fill = legend_title) +
    ggplot2::scale_fill_manual(values = c(greys, paired)) +
    ggplot2::scale_y_continuous(expand = c(0.01, 0.01)) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      axis.title = ggplot2::element_text(face = 'bold', size = 12),
      axis.text.y = ggplot2::element_text(size = 10),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 10)
    )
}

#' @keywords internal
# @param x rows to keep or remove
.warn_missing_taxa_in_list = function(x) {
  if (is.list(x) && !is.data.frame(x)) {
    for (i in 1:length(x)) {
      if (length(x[[i]]) == 0) {
        warning(paste0(labels(x)[i]), " not found.")
      }
    }
  }
}

#' @title Filter taxa from an individual taxa summary table
#' @description Can use one or more of the parameters to do filtering. All
#'   numeric thresholds are applied as an intersection (AND logic) — a taxon
#'   must pass every supplied threshold to be retained. Threshold filtering
#'   takes precedence over taxa name filtering. If taxa to keep and taxa to
#'   remove are both included, taxa to remove will be removed if the parameter
#'   entries conflict. Note that taxa string matching uses grep, so you can
#'   provide partial taxa strings. However, if there are multiple matches, all
#'   matching taxa will be removed or kept.
#' @param tax_table Input taxa summary table from
#'   \code{\link{summarize_taxonomy}} (dataframe). Values are assumed to be
#'   relative abundances (proportions between 0 and 1).
#' @param filter_thresh Filter taxa whose mean value across samples is less than
#'   this threshold (same units as the table, typically proportions 0–1).
#' @param taxa_to_keep Keep only taxa that contain these names. Vector or
#'   string.
#' @param taxa_to_remove Remove taxa that contain these names. Vector or string.
#' @param min_percent_rel_abund Keep only taxa whose mean relative abundance
#'   across samples is at least this value, expressed as a percentage (0–100).
#'   For example, \code{0.1} keeps taxa present at >= 0.1\% mean relative
#'   abundance. Applied after \code{filter_thresh} if both are supplied.
#' @param min_samples Keep only taxa that are present (value > 0) in at least
#'   this many samples. For example, \code{min_samples = 3} removes taxa seen
#'   in fewer than 3 samples.
#' @param min_percent_samples Keep only taxa that are present (value > 0) in at
#'   least this percentage of samples (0–100). For example, \code{50} keeps
#'   taxa observed in at least half of all samples.
#' @concept Taxonomy-based analyses
#' @examples
#' ts = summarize_taxonomy(fruits_veggies, level = 2)
#' # keep taxa with >= 1% mean relative abundance
#' filter_taxa_from_table(ts, min_percent_rel_abund = 1)
#' # keep taxa present in at least 50% of samples
#' filter_taxa_from_table(ts, min_percent_samples = 50)
#' # keep taxa present in at least 5 samples
#' filter_taxa_from_table(ts, min_samples = 5)
filter_taxa_from_table = function(tax_table, filter_thresh, taxa_to_keep,
                                  taxa_to_remove, min_percent_rel_abund,
                                  min_samples, min_percent_samples) {
  rows_keep = seq(1, nrow(tax_table))
  if (!missing(filter_thresh)) {
    means = apply(tax_table[, 1:ncol(tax_table)], 1,
                  function(x) {
                    mean(x, na.rm = TRUE)
                  })
    number_retained = sum((means >= filter_thresh) * 1)
    rows_keep = rows_keep[means >= filter_thresh]
  }
  if (!missing(min_percent_rel_abund)) {
    means = rowMeans(tax_table, na.rm = TRUE)
    rows_keep = intersect(rows_keep, which(means * 100 >= min_percent_rel_abund))
  }
  if (!missing(min_samples)) {
    n_present = apply(tax_table, 1, function(x) sum(x > 0, na.rm = TRUE))
    rows_keep = intersect(rows_keep, which(n_present >= min_samples))
  }
  if (!missing(min_percent_samples)) {
    n_samples = ncol(tax_table)
    n_present = apply(tax_table, 1, function(x) sum(x > 0, na.rm = TRUE))
    rows_keep = intersect(rows_keep,
                          which((n_present / n_samples) * 100 >= min_percent_samples))
  }
  # if particular taxa specified to keep, identify those rows.
  if (!missing(taxa_to_keep)) {
    rows_keep_tmp = sapply(
      taxa_to_keep, FUN = function(x) {
        grep(x, row.names(tax_table))
      }
    )
    if (length(rows_keep_tmp) == 0)
      stop('Taxa not found.')
    .warn_missing_taxa_in_list(rows_keep_tmp)
    rows_keep = intersect(rows_keep, unlist(rows_keep_tmp))
  }
  # if particular taxa to remove, identify those rows
  if (!missing(taxa_to_remove)) {
    rows_remove = sapply(
      taxa_to_remove, FUN = function(x) {
        grep(x, row.names(tax_table))
      }
    )
    if (length(rows_remove) == 0) {
      stop('Taxa not found.')
    }
    .warn_missing_taxa_in_list(rows_remove)
    rows_keep = rows_keep[!rows_keep %in% unlist(rows_remove)]
  }
  tax_table[rows_keep, , drop = FALSE]
}

#' @title Filter taxa from a loaded dataset
#' @description Can use one or more of the parameters to do filtering. All
#'   numeric thresholds are applied as an intersection (AND logic) — a taxon
#'   must pass every supplied threshold to be retained. Threshold filtering
#'   takes precedence over taxa name filtering. If taxa to keep and taxa to
#'   remove are both included, taxa to remove will be removed if the parameter
#'   entries conflict. Taxa are found using grep, so it is not necessary to use
#'   the entire names of taxa as long as they are not ambiguous. Can filter
#'   using taxa IDs (i.e. row names in taxa table).
#' @param input Input data (a list variable) from \code{load_taxa_table()}.
#' @param filter_thresh Filter OTUs whose mean read count across samples is less
#'   than this number. Uses raw counts (same units as the taxa table).
#' @param taxa_to_keep Keep only taxa that contain these names. Vector or string.
#' @param taxa_to_remove Remove taxa that contain these names. Vector or string.
#' @param at_spec_level If included, only keep/remove matches at this specific
#'        taxonomy level(s) (a number/numbers referring to the taxonomy
#'        column(s)).
#' @param taxa_IDs_to_keep Keep only taxa with these IDs (row names).
#' @param taxa_IDs_to_remove Remove taxa with these IDs (row names).
#' @param min_reads Keep only taxa whose total read count summed across all
#'   samples is at least this value. For example, \code{min_reads = 10} removes
#'   any taxon with fewer than 10 total reads in the dataset.
#' @param min_percent_rel_abund Keep only taxa whose mean relative abundance
#'   across samples is at least this value, expressed as a percentage (0–100).
#'   For example, \code{0.1} keeps taxa at >= 0.1\% mean relative abundance.
#'   Relative abundances are computed within this function from the raw counts.
#' @param min_samples Keep only taxa that are present (count > 0) in at least
#'   this many samples. For example, \code{min_samples = 3} removes singletons
#'   and taxa seen in only 1 or 2 samples.
#' @param min_percent_samples Keep only taxa that are present (count > 0) in at
#'   least this percentage of samples (0–100). For example, \code{50} keeps
#'   taxa observed in at least half of all samples.
#' @concept Taxonomy-based analyses
#' @examples
#' # keep taxa with at least 10 total reads
#' filter_taxa_from_input(fruits_veggies, min_reads = 10)
#' # keep taxa present in at least 25% of samples with >= 0.1% mean rel abund
#' filter_taxa_from_input(fruits_veggies, min_percent_samples = 25,
#'                        min_percent_rel_abund = 0.1)
filter_taxa_from_input = function(input, filter_thresh, taxa_to_keep,
                                  taxa_to_remove, at_spec_level,
                                  taxa_IDs_to_keep, taxa_IDs_to_remove,
                                  min_reads, min_percent_rel_abund,
                                  min_samples, min_percent_samples) {
  rows_keep = seq(1, nrow(input$data_loaded))
  if (!missing(filter_thresh)) {
    means = apply(input$data_loaded[, 1:ncol(input$data_loaded)], 1,
                  function(x) {
                    mean(x, na.rm = TRUE)
                  })
    number_retained = sum((means >= filter_thresh) * 1)
    rows_keep = rows_keep[means >= filter_thresh]
  }
  if (!missing(min_reads)) {
    total_reads = rowSums(input$data_loaded, na.rm = TRUE)
    rows_keep = intersect(rows_keep, which(total_reads >= min_reads))
  }
  if (!missing(min_percent_rel_abund)) {
    # compute per-sample relative abundances, then take per-taxon mean
    col_sums = colSums(input$data_loaded, na.rm = TRUE)
    rel_abund = sweep(input$data_loaded, 2, col_sums, '/')
    mean_rel_abund = rowMeans(rel_abund, na.rm = TRUE)
    rows_keep = intersect(rows_keep,
                          which(mean_rel_abund * 100 >= min_percent_rel_abund))
  }
  if (!missing(min_samples)) {
    n_present = apply(input$data_loaded, 1,
                      function(x) sum(x > 0, na.rm = TRUE))
    rows_keep = intersect(rows_keep, which(n_present >= min_samples))
  }
  if (!missing(min_percent_samples)) {
    n_samples = ncol(input$data_loaded)
    n_present = apply(input$data_loaded, 1,
                      function(x) sum(x > 0, na.rm = TRUE))
    rows_keep = intersect(rows_keep,
                          which((n_present / n_samples) * 100 >= min_percent_samples))
  }
  # specify taxa levels to search
  if (missing(at_spec_level)) {
    if (!is.null(input$taxonomy_loaded)) {
      tax_levels = 1:ncol(input$taxonomy_loaded)
    } else
      tax_levels = NULL    #if no taxonomy in input
  } else
    tax_levels = at_spec_level
  # if particular taxa specified to keep, identify those rows.
  if (!missing(taxa_to_keep)) {
    rows_keep_tmp = sapply(
      taxa_to_keep, FUN = function(x) {
        grep(x, apply(
          as.data.frame(input$taxonomy_loaded[, tax_levels]), 1,
          paste0, collapse = ''
        ))
      }
    )
    if (length(rows_keep_tmp[[1]]) == 0) {
      stop('Taxa not found.')
    }
    .warn_missing_taxa_in_list(rows_keep_tmp)
    rows_keep = intersect(rows_keep, unlist(rows_keep_tmp))
  }
  # if particular taxa IDs specified to keep, identify those rows.
  if (!missing(taxa_IDs_to_keep)) {
    rows_keep_tmp = match(taxa_IDs_to_keep, row.names(input$data_loaded))
    if (length(rows_keep_tmp[[1]]) == 0) {
      stop('Taxa IDs not found.')
    }
    rows_keep = intersect(rows_keep, rows_keep_tmp)
  }
  # if particular taxa to remove, identify those rows
  if (!missing(taxa_to_remove)) {
    rows_remove = sapply(
      taxa_to_remove, FUN = function(x) {
        grep(x, apply(
          as.data.frame(input$taxonomy_loaded[, tax_levels]), 1,
          paste0, collapse = ''
        ))
      }
    )
    if (length(rows_remove[[1]]) == 0) {
      stop('Taxa not found.')
    }
    .warn_missing_taxa_in_list(rows_remove)
    rows_keep = rows_keep[!rows_keep %in% unlist(rows_remove)]
  }
  # if particular taxa IDs to remove, identify those rows
  if (!missing(taxa_IDs_to_remove)) {
    rows_remove = match(taxa_IDs_to_remove, row.names(input$data_loaded))
    if (length(rows_remove[[1]]) == 0) {
      stop('Taxa IDs not found.')
    }
    rows_keep = rows_keep[!rows_keep %in% unlist(rows_remove)]
  }
  if (!is.null(input$taxonomy_loaded)) {
    output = list(
      data_loaded = input$data_loaded[rows_keep,],
      map_loaded = input$map_loaded,
      taxonomy_loaded = droplevels(input$taxonomy_loaded[rows_keep,])
    )
  } else {
    output = list(data_loaded = input$data_loaded[rows_keep,],
                  map_loaded = input$map_loaded)
  }
  removed = nrow(input$data_loaded) - nrow(output$data_loaded)
  message(paste0(removed, ' taxa removed'))
  output
}


#' @title Plot taxa summary heatmap
#' @description A quick way to create a heatmap from a taxa summary dataframe. 
#'   Samples are grouped by a category that is specified in \code{type_header}.
#' @param tax_table A taxa table dataframe. The output of 
#'   \code{\link{summarize_taxonomy}}.
#' @param metadata_map A metadata mapping dataframe. Usually, 
#'   \code{input$map_loaded}
#' @param min_rel_abund The minimum mean relative abundance for a taxon to not 
#'   be grouped into 'Other'. Between 0 and 1.
#' @param type_header The metadata_map header label used to group samples.
#' @param scale_by [OPTIONAL] Whether to scale colors by (a) 'sample_types', (b)
#'   'taxa', or (c) 'all'. Default = 'all'.
#' @param custom_sample_order [OPTIONAL] A vector with the order of the sample 
#'   names (top to bottom).
#' @param rev_taxa [OPTIONAL] Set to \code{TRUE} if you want to reverse the 
#'   order of the taxon strings. Useful if using with
#'   \code{[ggplot2]{coord_flip}} in ggplot2 to rotate the plot 90 degrees.
#' @param custom_taxa_order [OPTIONAL] A vector with the order of the taxa names
#'   (top to bottom). Note that these are the names after grouping low abundance
#'   taxa into either 'Other' or your custom \code{other_label}.
#' @param other_label [OPTIONAL] A string to relabel the 'Other' taxa category 
#'   which contain all taxa less than \code{min_rel_abund}.
#' @param remove_other [OPTIONAL] Set to \code{TRUE} if you want to remove the
#'   line representing the 'Other' taxa category.
#' @param colors [OPTIONAL] A vector with custom fill colors (low, mid, high).
#' @concept Plots
#' @examples 
#' ts = summarize_taxonomy(fruits_veggies, 2)
#' plot_ts_heatmap(ts, fruits_veggies$map_loaded, 0.03, 'Sample_type')
plot_ts_heatmap = function(tax_table, metadata_map, min_rel_abund, type_header,
                           scale_by = 'all', custom_sample_order,
                           rev_taxa = FALSE, custom_taxa_order, other_label,
                           remove_other = FALSE,
                           colors = c('blue', 'white', 'red')) {
  # group all taxa lower than threshold into other
  lt_thresh = tax_table[rowMeans(tax_table) < min_rel_abund,]
  gt_thresh = tax_table[rowMeans(tax_table) >= min_rel_abund,]
  Other = colSums(lt_thresh)
  sumtax_mod = rbind(gt_thresh, Other = Other)
  # remove other
  if (remove_other) {
    sumtax_mod = sumtax_mod[row.names(sumtax_mod) != 'Other',]
  }
  if (!missing(other_label)) {
    row.names(sumtax_mod)[row.names(sumtax_mod) == 'Other'] = other_label
  }
  # get means
  sumtax_smry = taxa_summary_by_sample_type(sumtax_mod, metadata_map,
                                            type_header, smry_fun = mean)
  sumtax_smry = round(sumtax_smry * 100, 1)
  sumtax_smry_df = as.data.frame(sumtax_smry)
  sumtax_smry_df$Var1 = factor(row.names(sumtax_smry_df), levels = row.names(sumtax_smry_df))
  melted = as.data.frame(
    tidyr::pivot_longer(
      sumtax_smry_df,
      cols = -Var1,
      names_to = 'Var2',
      values_to = 'value'
    )
  )
  melted$Var1 = factor(melted$Var1, levels = row.names(sumtax_smry))
  melted$Var2 = factor(melted$Var2, levels = colnames(sumtax_smry))
  melted$value = as.numeric(melted$value)
  if (scale_by == 'sample_types') {
    to_plot = dplyr::mutate(dplyr::group_by(melted, Var2),
                            scaled = scales::rescale(value))
    to_plot = dplyr::ungroup(to_plot)
  } else if (scale_by == 'taxa') {
    to_plot = dplyr::mutate(dplyr::group_by(melted, Var1),
                            scaled = scales::rescale(value))
    to_plot = dplyr::ungroup(to_plot)
  } else if (scale_by == 'all') {
    to_plot = dplyr::mutate(melted, scaled = scales::rescale(value))
  } else
    stop("scale_by must be one of: 'sample_types', 'taxa' or 'all'.")
  if (!missing(custom_sample_order)) {
    to_plot$Var2 = factor(to_plot$Var2, levels = rev(custom_sample_order))
  }
  if (!missing(custom_taxa_order)) {
    to_plot$Var1 = factor(to_plot$Var1, levels = custom_taxa_order)
  }
  # reverse order of taxa
  if (rev_taxa) {
    to_plot$Var1 = factor(to_plot$Var1, levels = rev(unique(to_plot$Var1)))
  }
  # plot
  # https://learnr.wordpress.com/2010/01/26/ggplot2-quick-heatmap-plotting/
  p = ggplot2::ggplot(to_plot, ggplot2::aes(x = Var1, y = Var2, 
                                            fill = scaled)) +
    ggplot2::geom_tile(color = 'black', linewidth = 0.25) +
    ggplot2::scale_fill_gradientn(colours = colors,
                                  values = c(
                                    min(to_plot$scaled),
                                    mean(to_plot$scaled),
                                    max(to_plot$scaled)
                                  )) +
    ggplot2::xlab('') + ggplot2::ylab('') +
    ggplot2::theme(
      legend.position = 'none',
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(
        angle = 90,
        hjust = 1, vjust = 0.25
      ),
      axis.text = ggplot2::element_text(color = 'gray20')
    ) +
    ggplot2::geom_text(data = to_plot, ggplot2::aes(label = value), 
                       size = 3) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0))
  p
}

#' @title Collapse taxonomy dataframe to character vector
#' @description A quick way to get taxonomy strings for each taxon
#' @param taxonomy_df The dataframe containing taxonomy as loaded by
#'   \code{\link{load_taxa_table}}.
#' @concept Taxonomy-based analyses
#' @examples 
#' collapse_taxonomy(fruits_veggies$taxonomy_loaded)
collapse_taxonomy = function(taxonomy_df) {
  apply(taxonomy_df, 1, function(x)
    paste0(x, collapse = '; '))
}