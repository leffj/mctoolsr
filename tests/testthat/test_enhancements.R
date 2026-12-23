library(mctoolsr)
context("Enhancements")

# small dataset with values that can be checked by hand
small_input = function() {
  list(
    data_loaded = data.frame(
      sampleA = c(10, 0, 5, 85), sampleA_duplicate = c(6, 2, 0, 92),
      sampleB = c(1, 1, 0, 98), sampleC = c(0, 0, 0, 100),
      row.names = paste0('OTU_', 1:4)
    ),
    map_loaded = data.frame(
      Fruit = c('Pear', 'Pear', 'Apple', 'Pear'),
      Root = c('Carrot', 'Carrot', 'Carrot', 'Potato'),
      Well = c('A1', 'B7', 'C3', 'D4'), pH = c(6, 7, 5, 8),
      pool_id = c('sampleA', 'sampleA', 'sampleB', 'sampleC'),
      row.names = c('sampleA', 'sampleA_duplicate', 'sampleB', 'sampleC')
    ),
    taxonomy_loaded = data.frame(
      taxonomy1 = 'k__Bacteria', taxonomy2 = c('p__X', 'p__Y', 'p__X', 'p__Z'),
      row.names = paste0('OTU_', 1:4)
    )
  )
}
taxa_kept = function(...) {
  row.names(suppressMessages(filter_taxa_from_input(...))$data_loaded)
}

test_that("filter_data filters on multiple categories.", {
  filt = function(...) row.names(suppressMessages(
    filter_data(small_input(), ...))$map_loaded)
  expect_equal(filt(multi_filter = list(Fruit = 'Pear', Root = 'Carrot')),
               c('sampleA', 'sampleA_duplicate'))
  expect_equal(filt(multi_filter = list(Fruit = c('Pear', 'Apple'),
                                        Root = 'Carrot')),
               c('sampleA', 'sampleA_duplicate', 'sampleB'))
  # combined with the single category filter
  expect_equal(filt('Well', filter_vals = 'A1',
                    multi_filter = list(Fruit = 'Pear', Root = 'Carrot')),
               'sampleA_duplicate')
  expect_error(filt(multi_filter = list(Nope = 'x')), 'Nope')
  expect_error(filt(multi_filter = c(Fruit = 'Pear')), 'named list')
  expect_error(filt(multi_filter = list(Fruit = 'Apple', Root = 'Potato')),
               'All rows filtered out')
})

test_that("Ordination ellipses are drawn at the requested level.", {
  set.seed(1)
  ord = data.frame(MDS1 = rnorm(32), MDS2 = rnorm(32))
  geoms = function(p) sapply(p$layers, function(l) class(l$stat)[1])
  p = plot_ordination(fruits_veggies, ord, 'Sample_type')
  expect_false('StatEllipse' %in% geoms(p))
  p = plot_ordination(fruits_veggies, ord, 'Sample_type', ellipses = TRUE)
  idx = which(geoms(p) == 'StatEllipse')
  expect_length(idx, 1)
  expect_equal(p$layers[[idx]]$stat_params$level, 0.95)
  # one ellipse per sample type
  expect_equal(length(unique(ggplot2::layer_data(p, idx)$group)), 4)
  p = plot_ordination(fruits_veggies, ord, 'Sample_type', 'Farm_type',
                      hulls = TRUE, ellipses = TRUE, ellipse_conf = 0.9)
  expect_length(p$layers, 3)
  expect_equal(p$layers[[3]]$stat_params$level, 0.9)
  expect_error(ggplot2::ggplot_build(p), NA)
})

test_that("Read and prevalence filters keep the correct taxa.", {
  x = small_input()
  # total reads: 17, 3, 5, 375; samples present: 3, 2, 1, 4
  expect_equal(taxa_kept(x, min_reads = 5), c('OTU_1', 'OTU_3', 'OTU_4'))
  expect_equal(taxa_kept(x, min_samples = 2), c('OTU_1', 'OTU_2', 'OTU_4'))
  expect_equal(taxa_kept(x, min_percent_samples = 75), c('OTU_1', 'OTU_4'))
  # mean relative abundances: 4.25%, 0.75%, 1.25%, 93.75%
  expect_equal(taxa_kept(x, min_percent_rel_abund = 1.25),
               c('OTU_1', 'OTU_3', 'OTU_4'))
  # must pass every threshold
  expect_equal(taxa_kept(x, min_reads = 5, min_samples = 2),
               c('OTU_1', 'OTU_4'))
  # abundance is relative to each sample's depth
  x$data_loaded$sampleA = x$data_loaded$sampleA * 100
  expect_equal(taxa_kept(x, min_percent_rel_abund = 1.25),
               c('OTU_1', 'OTU_3', 'OTU_4'))
})

test_that("Prevalence filters work on taxa summary tables.", {
  x = small_input()$data_loaded / 100
  kept = function(...) row.names(filter_taxa_from_table(x, ...))
  expect_equal(kept(min_samples = 2), c('OTU_1', 'OTU_2', 'OTU_4'))
  expect_equal(kept(min_percent_samples = 75), c('OTU_1', 'OTU_4'))
  expect_equal(kept(min_percent_rel_abund = 1), c('OTU_1', 'OTU_3', 'OTU_4'))
})

test_that("Original positional arguments of taxa filters still work.", {
  x = small_input()
  expect_equal(taxa_kept(x, 0, 'p__X'), c('OTU_1', 'OTU_3'))
  expect_equal(row.names(filter_taxa_from_table(x$data_loaded, 0, 'OTU_1')),
               'OTU_1')
})

test_that("Correlations match cor.test, including missing values.", {
  ts = summarize_taxonomy(fruits_veggies, 2)
  map = fruits_veggies$map_loaded
  map$pH = seq(5, 8, length.out = nrow(map))
  map$pH[3] = NA
  map = map[rev(seq_len(nrow(map))), ]  # sample order should not matter
  for (type in c('spearman', 'pearson')) {
    res = suppressWarnings(
      taxa_summary_by_sample_type(ts, map, 'pH', test_type = type))
    stat = if (type == 'spearman') 'rho' else 'r'
    expect_equal(names(res), c('pvals', 'pvalsBon', 'pvalsFDR', stat))
    expect_false(is.unsorted(res$pvals))
    expect_equal(res$pvalsBon, p.adjust(res$pvals, 'bonferroni'))
    expect_equal(res$pvalsFDR, p.adjust(res$pvals, 'fdr'))
    taxon = 'k__Bacteria; p__Proteobacteria'
    ref = suppressWarnings(cor.test(as.numeric(ts[taxon, ]),
                                    map[names(ts), 'pH'], method = type))
    expect_equal(res[taxon, stat], unname(ref$estimate))
    expect_equal(res[taxon, 'pvals'], ref$p.value)
  }
})

test_that("Taxa tables load with any number of comment lines.", {
  map_fp = tempfile(fileext = '.txt')
  tab_fp = tempfile(fileext = '.txt')
  on.exit(unlink(c(map_fp, tab_fp)))
  writeLines(c('#SampleID\tType\tpH', 's1\ta\t5', 's2\tb\t6'), map_fp)
  body = c('OTU_1\t3\t4\tk__A; p__B', 'OTU_2\t5\t6\tk__A; p__C')
  expected = data.frame(s1 = c(3, 5), s2 = c(4, 6),
                        row.names = c('OTU_1', 'OTU_2'))
  load = function(...) suppressMessages(load_taxa_table(tab_fp, map_fp, ...))
  for (header in c('#OTU ID\ts1\ts2\ttaxonomy', 'OTU_ID\ts1\ts2\ttaxonomy')) {
    for (n in 0:3) {
      writeLines(c(rep('# a comment', n), header, body), tab_fp)
      expect_equal(load()$data_loaded, expected)
      expect_equal(load(n_comment_lines = n)$data_loaded, expected)
      expect_equal(load()$taxonomy_loaded$taxonomy2, c('p__B', 'p__C'))
    }
  }
  # comment lines that do not start with '#'
  writeLines(c('exported table', '#OTU ID\ts1\ts2\ttaxonomy', body), tab_fp)
  expect_equal(load(n_comment_lines = 1)$data_loaded, expected)
})

test_that("Samples are pooled correctly.", {
  x = small_input()
  expect_message(pool_samples(x, 'pool_id'), '3 samples after pooling')
  pool = function(...) suppressMessages(pool_samples(x, ...))
  summed = pool('pool_id')
  expect_equal(names(summed$data_loaded), c('sampleA', 'sampleB', 'sampleC'))
  expect_equal(row.names(summed$map_loaded), names(summed$data_loaded))
  expect_equal(summed$data_loaded$sampleA, c(16, 2, 5, 177))
  expect_equal(summed$data_loaded$sampleB, x$data_loaded$sampleB)
  expect_equal(pool('pool_id', 'mean')$data_loaded$sampleA, c(8, 1, 2.5, 88.5))
  expect_equal(summed$taxonomy_loaded, x$taxonomy_loaded)
  # metadata: matching kept, differing NA, numeric averaged
  expect_equal(as.character(summed$map_loaded['sampleA', 'Fruit']), 'Pear')
  expect_true(is.na(summed$map_loaded['sampleA', 'Well']))
  expect_equal(as.numeric(summed$map_loaded['sampleA', 'pH']), 6.5)
  expect_error(pool('nope'), 'not found')
  expect_error(pool('pool_id', 'median'), 'sum')
  x$map_loaded$pool_id[1] = NA
  expect_error(pool('pool_id'), 'NA values')
})

test_that("FDR correction matches p.adjust.", {
  ts = summarize_taxonomy(fruits_veggies, 2)
  res = taxa_summary_by_sample_type(ts, fruits_veggies$map_loaded,
                                    'Sample_type', test_type = 'KW')
  expect_equal(res$pvalsFDR, p.adjust(res$pvals, 'fdr'))
  set.seed(1)
  res = calc_pairwise_permanovas(calc_dm(fruits_veggies$data_loaded),
                                 fruits_veggies$map_loaded, 'Sample_type', 99)
  expect_equal(res$pvalFDR, round(p.adjust(res$pval, 'fdr'), 3))
})

test_that("Mean dissimilarities work when a category has only one sample.", {
  ids = paste0('s', 1:4)
  dm = as.dist(matrix(c(0, 1, 3, 6, 1, 0, 9, 2, 3, 9, 0, 4, 6, 2, 4, 0), 4,
                      dimnames = list(ids, ids)))
  # the single sample is listed first, so it is never in the second column
  type = c('single', 'b', 'b', 'c')
  for (col in list(type, factor(type))) {
    map = data.frame(type = col, row.names = ids, stringsAsFactors = FALSE)
    res = as.matrix(calc_mean_dissimilarities(dm, map, 'type'))
    expect_equal(res['single', 'b'], 2)  # mean(1, 3)
    expect_equal(res['single', 'c'], 6)
    expect_equal(res['b', 'c'], 3)       # mean(2, 4)
  }
})

test_that("Taxa bars are ordered by abundance with unassigned taxa on top.", {
  ts = data.frame(s1 = c(.05, .30, .15, .25, .01, .24),
                  s2 = c(.15, .10, .15, .25, .01, .34),
                  row.names = c('p__A', 'p__B', 'p__C', 'NA', 'p__Rare',
                                'k__X; p__'))
  map = data.frame(type = c('one', 'two'), row.names = c('s1', 's2'))
  bars = function(...) plot_taxa_bars(ts, map, 'type', 5, ...)
  # means: B .20, C .15, A .10; unassigned: p__ .29, NA .25
  top_to_bottom = c('Other', 'NA', 'k__X; p__', 'p__A', 'p__C', 'p__B')
  d = bars(data_only = TRUE)
  expect_equal(levels(d$taxon), top_to_bottom)
  expect_equal(as.numeric(tapply(d$mean_value, d$group_by, sum)), c(1, 1))
  # check positions as drawn: higher in the bar = earlier in the levels
  p = bars()
  drawn = ggplot2::layer_data(p)
  for (x in 1:2) {
    b = drawn[drawn$x == x, ]
    heights = with(b[order(b$ymax, decreasing = TRUE), ], ymax - ymin)
    bar = d[d$group_by == c('one', 'two')[x], ]
    expect_equal(heights, bar$mean_value[match(top_to_bottom, bar$taxon)])
  }
  # previous ordering
  expect_equal(levels(bars(data_only = TRUE, abundance_order = FALSE)$taxon),
               c('NA', 'k__X; p__', 'p__A', 'p__B', 'p__C', 'Other'))
})

test_that("Unassigned taxa are recognized.", {
  expect_true(all(.is_unassigned_taxon(
    c(NA, 'NA', 'k__Bacteria; NA', 'unclassified', 'Unassigned', 'f__',
      'k__Bacteria; p__'))))
  expect_false(any(.is_unassigned_taxon(
    c('f__Nannocystaceae', 'k__Bacteria; p__NA1', 'NA; f__Bacillaceae',
      'Other'))))
})

test_that("Missing taxonomy levels are loaded as text and keep their reads.", {
  map_fp = tempfile(fileext = '.txt')
  tab_fp = tempfile(fileext = '.txt')
  on.exit(unlink(c(map_fp, tab_fp)))
  writeLines(c('#SampleID\tType\tpH', 's1\ta\t5', 's2\tb\t6'), map_fp)
  writeLines(c('#OTU ID\ts1\ts2\ttaxonomy', 'O1\t10\t5\tk__B; p__X; c__Y',
               'O2\t20\t5\tk__B; p__X', 'O3\t70\t90\tNA'), tab_fp)
  x = suppressMessages(load_taxa_table(tab_fp, map_fp))
  expect_false(anyNA(x$taxonomy_loaded))
  expect_equal(as.character(x$taxonomy_loaded$taxonomy3), c('c__Y', 'NA', 'NA'))
  ts = summarize_taxonomy(x, 3, relative = FALSE, report_higher_tax = FALSE)
  expect_equal(ts['NA', 's1'], 90)
  expect_equal(colSums(ts), colSums(x$data_loaded))
})

test_that("cliffplot_taxa_bars colors and labels the plot correctly.", {
  # n_named assigned taxa with decreasing abundance, plus optional unassigned
  make_input = function(n_named, unassigned = NULL, unassigned_n = 1000) {
    n = n_named + length(unassigned)
    cts = c(100 * (n_named:1), rep(unassigned_n, length(unassigned)))
    ids = paste0('OTU_', seq_len(n))
    list(data_loaded = data.frame(s1 = cts, s2 = cts, row.names = ids),
         map_loaded = data.frame(Site = c('x', 'y'), year = c(2020, 2021),
                                 row.names = c('s1', 's2')),
         taxonomy_loaded = data.frame(
           taxonomy1 = rep('k__B', n),
           taxonomy2 = c(sprintf('p__%02d', seq_len(n_named)), unassigned),
           row.names = ids))
  }
  # named vector of the colors drawn, from top to bottom of the legend
  cols = function(p) {
    b = ggplot2::ggplot_build(p)
    sc = b$plot$scales$get_scales('fill')
    stats::setNames(sc$map(sc$get_limits()), sc$get_limits())
  }
  paired = scales::brewer_pal(palette = 'Paired')(12)
  plt = function(...) cliffplot_taxa_bars(make_input(...), 2, 'Site')
  # neither Other nor NA: no greys
  x = cols(plt(5))
  expect_equal(unname(x), rev(paired[1:5]))
  expect_equal(names(x), sprintf('p__%02d', 5:1))
  expect_length(cols(plt(12)), 12)
  # Other only
  x = cols(plt(15))
  expect_equal(unname(x), c('grey90', rev(paired)))
  expect_equal(names(x)[1], 'Other')
  # NA only, with different unassigned labels combined
  x = cols(plt(5, c('NA', 'unclassified', 'p__')))
  expect_equal(unname(x), c('grey75', rev(paired[1:5])))
  expect_equal(names(x)[1], 'Unclassified')
  # both: 12 taxa including NA, plus Other
  x = cols(plt(15, 'NA'))
  expect_equal(unname(x), c('grey90', 'grey75', rev(paired[1:11])))
  expect_equal(names(x)[1:2], c('Other', 'Unclassified'))
  # NA too rare for the top 12 is part of Other
  expect_equal(names(cols(plt(15, 'NA', 1)))[1:2], c('Other', 'p__12'))
  # labels
  p = plt(5)
  expect_equal(p$labels$x, 'Site')
  expect_equal(p$labels$fill, 'Phylum')
  # bars add up to 1
  d = ggplot2::layer_data(plt(15, 'NA'))
  expect_equal(max(d$ymax), 1)
  # numeric variables are treated as categories
  p = cliffplot_taxa_bars(make_input(5), 2, 'year')
  expect_true(is.factor(p$data$group_by))
  # errors
  expect_error(cliffplot_taxa_bars(make_input(5), 3, 'Site'), 'from 1 to 2')
  expect_error(cliffplot_taxa_bars(make_input(5), 2, 'Nope'), 'Nope')
  expect_error(cliffplot_taxa_bars(make_input(5)[1:2], 2, 'Site'), 'Taxonomy')
})

test_that("Pairwise PERMANOVAs work when the category is text.", {
  dm = calc_dm(fruits_veggies$data_loaded)
  map = fruits_veggies$map_loaded
  map_text = map
  map_text$Sample_type = as.character(map$Sample_type)
  run = function(m) {
    set.seed(1)
    calc_pairwise_permanovas(dm, m, 'Sample_type', 99)
  }
  expect_equal(run(map_text), run(map))
  expect_equal(nrow(run(map_text)), 6)
})

test_that("UniFrac is calculated correctly.", {
  skip_if_not_installed('ape')
  tree = ape::read.tree(text = '((A:1,B:2):1,(C:3,D:1):2);')
  x = data.frame(s1 = c(1, 1, 0, 0), s2 = c(0, 2, 2, 0), s3 = c(0, 0, 0, 5),
                 row.names = c('A', 'B', 'C', 'D'))
  # s1 has A, B; s2 has B, C. Shared: B and the branch above A and B (3).
  # Total: A, B, C and both internal branches (9). s3 shares only D's parent
  # branch with s2 (2 of 9)
  res = as.matrix(calc_dm(x, 'unifrac', tree))
  expect_equal(res['s1', 's2'], 1 - 3 / 9)
  expect_equal(res['s1', 's3'], 1)
  expect_equal(res['s2', 's3'], 1 - 2 / 9)
  # s1 vs s2: A .5*1 + C .5*3 + .5*1 + .5*2 = 3.5
  # root to tip: s1 .5*2 + .5*3 = 2.5; s2 .5*3 + .5*5 = 4
  res = as.matrix(calc_dm(x, 'weighted_unifrac', tree))
  expect_equal(res['s1', 's2'], 3.5 / 6.5)
  expect_equal(res['s1', 's3'], 1)
  # order of taxa does not matter, and extra tips are ignored
  expect_equal(calc_dm(x[4:1, ], 'weighted_unifrac', tree),
               calc_dm(x, 'weighted_unifrac', tree))
  tree_extra = ape::read.tree(
    text = '((A:1,B:2):1,((C:2,E:9):1,D:1):2);')
  expect_equal(calc_dm(x, 'unifrac', tree_extra), calc_dm(x, 'unifrac', tree))
  # nodes with more than two branches
  star = ape::read.tree(text = '((A:1,B:1,C:1):1,D:2);')
  expect_equal(as.matrix(calc_dm(x, 'unifrac', star))['s1', 's2'], 1 - 2 / 4)
})

test_that("UniFrac roots trees at the midpoint and checks its input.", {
  skip_if_not_installed('ape')
  # longest path is A to D (1.1 + 0.3 + 4.2), so the root is 2.8 from each
  tree = ape::read.tree(text = '(A:1.1,B:0.7,(C:0.4,D:4.2):0.3);')
  rooted = .root_midpoint(tree)
  expect_true(ape::is.rooted(rooted))
  depths = ape::node.depth.edgelength(rooted)[1:4]
  names(depths) = rooted$tip.label
  expect_equal(depths[c('A', 'B', 'C', 'D')], c(A = 2.8, B = 2.4, C = 1.8, D = 2.8))
  ids = c('A', 'B', 'C', 'D')
  expect_equal(ape::cophenetic.phylo(rooted)[ids, ids],
               ape::cophenetic.phylo(tree)[ids, ids])
  x = data.frame(s1 = c(1, 1, 0, 0), s2 = c(0, 2, 2, 0), row.names = ids)
  expect_message(calc_dm(x, 'unifrac', tree), 'midpoint')
  expect_equal(suppressMessages(calc_dm(x, 'unifrac', tree)),
               calc_dm(x, 'unifrac', rooted))
  expect_error(calc_dm(x, 'unifrac'), 'tree is required')
  expect_error(calc_dm(x, 'unifrac', 'tree.tre'), 'load_tree')
  no_len = rooted
  no_len$edge.length = NULL
  expect_error(calc_dm(x, 'unifrac', no_len), 'length')
  expect_warning(calc_dm(rbind(x, Z = c(1, 1)), 'unifrac', rooted),
                 '1 of 5 taxa')
  row.names(x) = paste0('OTU', 1:4)
  expect_error(calc_dm(x, 'unifrac', rooted), 'match the tip labels')
})

# taxa with known relationships to pH, in 8 sites with 6 samples each
model_data = function() {
  set.seed(10)
  site = rep(letters[1:8], each = 6)
  pH = runif(48, 4, 8)
  prop = function(slope) {
    mu = plogis(-3 + slope * (pH - 6) + rep(rnorm(8, 0, 0.4), each = 6))
    rbeta(48, mu * 60, (1 - mu) * 60)
  }
  ts = as.data.frame(rbind(up = prop(0.6), flat = prop(0), down = prop(-0.6),
                           zeros = prop(0.6)))
  ts['zeros', seq(1, 48, 5)] = 0
  names(ts) = paste0('s', 1:48)
  list(ts = ts, map = data.frame(pH, site, row.names = names(ts),
                                 stringsAsFactors = FALSE))
}

test_that("Linear mixed effects models match lmerTest.", {
  skip_if_not_installed('lmerTest')
  x = model_data()
  res = taxa_summary_by_sample_type(x$ts, x$map[48:1, ], 'pH',
                                    test_type = 'lmer', grouping_factor = 'site')
  expect_equal(names(res), c('pvals', 'pvalsBon', 'pvalsFDR', 'estimate',
                             'std_error', 'note'))
  for (taxon in row.names(x$ts)) {
    dat = cbind(x$map, y = as.numeric(x$ts[taxon, ]))
    ref = summary(lmerTest::lmer(y ~ pH + (1 | site), dat))$coefficients['pH', ]
    expect_equal(res[taxon, 'estimate'], ref[['Estimate']], tolerance = 1e-4)
    expect_equal(res[taxon, 'std_error'], ref[['Std. Error']], tolerance = 1e-4)
    expect_equal(res[taxon, 'pvals'], ref[['Pr(>|t|)']], tolerance = 1e-3)
  }
  expect_equal(res$pvalsFDR, p.adjust(res$pvals, 'fdr'))
  expect_true(res['up', 'estimate'] > 0 && res['down', 'estimate'] < 0)
  # missing metadata
  x$map$pH[1:2] = NA
  expect_message(taxa_summary_by_sample_type(
    x$ts, x$map, 'pH', test_type = 'lmer', grouping_factor = 'site'),
    '2 sample')
})

test_that("Beta regressions match glmmTMB.", {
  skip_if_not_installed('glmmTMB')
  x = model_data()
  run = function(...) taxa_summary_by_sample_type(
    x$ts, x$map, 'pH', test_type = 'lmer', grouping_factor = 'site',
    family = 'beta', ...)
  ref = function(taxon, zi) {
    dat = cbind(x$map, y = as.numeric(x$ts[taxon, ]))
    summary(glmmTMB::glmmTMB(y ~ pH + (1 | site), dat, ziformula = zi,
                             family = glmmTMB::beta_family())
            )$coefficients$cond['pH', ]
  }
  expect_warning(run(), 'ZI = TRUE')
  res = suppressWarnings(run())
  zi_res = run(ZI = TRUE)
  for (taxon in c('up', 'flat', 'down')) {
    r = ref(taxon, ~ 0)
    for (tab in list(res, zi_res)) {
      expect_equal(tab[taxon, 'estimate'], r[['Estimate']], tolerance = 1e-3)
      expect_equal(tab[taxon, 'std_error'], r[['Std. Error']], tolerance = 1e-3)
    }
  }
  # taxon with zeros is only tested with the zero-inflated model
  expect_true(is.na(res['zeros', 'pvals']))
  expect_equal(res['zeros', 'note'], 'contains zeros')
  expect_equal(res['up', 'pvalsBon'], min(res['up', 'pvals'] * 3, 1))
  r = ref('zeros', ~ 1)
  expect_equal(zi_res['zeros', 'estimate'], r[['Estimate']], tolerance = 1e-3)
  expect_equal(zi_res['zeros', 'pvals'], r[['Pr(>|z|)']], tolerance = 1e-2)
  # slopes are close to the simulated values
  expect_true(abs(zi_res['up', 'estimate'] - 0.6) < 0.15)
  expect_true(abs(zi_res['down', 'estimate'] + 0.6) < 0.15)
})

test_that("Mixed model options are checked.", {
  x = model_data()
  run = function(...) taxa_summary_by_sample_type(x$ts, x$map, ...)
  expect_error(run('pH', test_type = 'lmer'), 'grouping_factor')
  expect_error(run('pH', test_type = 'lmer', grouping_factor = 'site',
                   family = 'poisson'), 'gaussian')
  expect_error(run('pH', test_type = 'lmer', grouping_factor = 'site',
                   ZI = TRUE), 'beta')
  expect_error(run('pH', test_type = 'spearman', family = 'beta'), 'lmer')
  skip_if_not_installed('lmerTest')
  expect_error(run('site', test_type = 'lmer', grouping_factor = 'site'),
               'numeric')
})

test_that("taxa_summary_by_sample_type filters taxa.", {
  counts = small_input()$data_loaded
  rel = sweep(counts, 2, colSums(counts), '/')
  map = small_input()$map_loaded
  kept = function(ts, ...) row.names(
    taxa_summary_by_sample_type(ts, map, 'Fruit', ...))
  expect_equal(kept(counts, min_reads = 5), c('OTU_1', 'OTU_3', 'OTU_4'))
  expect_error(kept(rel, min_reads = 5), 'read counts')
  for (ts in list(counts, rel)) {
    expect_equal(kept(ts, min_samples = 2), c('OTU_1', 'OTU_2', 'OTU_4'))
    expect_equal(kept(ts, min_percent_samples = 75), c('OTU_1', 'OTU_4'))
    # mean relative abundances: 4.25%, 0.75%, 1.25%, 93.75%
    expect_equal(kept(ts, min_percent_rel_abund = 1), c('OTU_1', 'OTU_3', 'OTU_4'))
    expect_equal(kept(ts, min_percent_rel_abund = 1, min_samples = 2),
                 c('OTU_1', 'OTU_4'))
  }
  expect_error(kept(counts, min_samples = 5), 'No taxa')
  # corrections only count the taxa that were kept
  ts = summarize_taxonomy(fruits_veggies, 2)
  res = taxa_summary_by_sample_type(ts, fruits_veggies$map_loaded, 'Sample_type',
                                    test_type = 'KW', min_percent_samples = 50)
  expect_equal(res$pvalsBon, pmin(res$pvals * nrow(res), 1))
  expect_true(nrow(res) < nrow(ts))
})

test_that("Beta regression checks the units of the taxa summary.", {
  frac = data.frame(s1 = c(.2, .8), s2 = c(.355, .645))
  expect_equal(.get_table_units(frac), 'fraction')
  expect_equal(.get_table_units(frac[1, ]), 'fraction')
  expect_equal(.get_table_units(frac * 100), 'percent')
  expect_equal(.get_table_units(frac * 1000), 'counts')
  # rarefied to 100 reads
  expect_equal(.get_table_units(data.frame(s1 = c(20, 80))), 'counts')
  # percentages with taxa filtered out are ambiguous
  expect_equal(.get_table_units(frac[2, ] * 100), 'other')
  x = model_data()
  x$ts = x$ts[1:3, ]
  x$ts['rest', ] = 1 - colSums(x$ts)
  run = function(ts, ...) taxa_summary_by_sample_type(
    ts, x$map, 'pH', test_type = 'lmer', grouping_factor = 'site',
    family = 'beta', ...)
  expect_error(run(round(x$ts * 1000)), 'sum to 1 or 100')
  expect_error(run(x$ts[1:3, ] * 100), 'sum to 1 or 100')
  # filters on percentages are the same as on fractions
  filt = function(ts) row.names(taxa_summary_by_sample_type(
    ts, x$map, 'site', min_percent_rel_abund = 6))
  expect_equal(filt(x$ts * 100), filt(x$ts))
  skip_if_not_installed('glmmTMB')
  expect_message(run(x$ts * 100), 'converting percentages')
  expect_equal(suppressMessages(run(x$ts * 100)), run(x$ts), tolerance = 1e-6)
})
