# Getting Started with mctoolsr
Jonathan W. Leff, Clifton P. Bueno de Mesquita  
2026-12-23  

**mctoolsr** (pronounced M-C-tools-R) is an **R** package developed to facilitate microbial community analyses. The current functions are meant to handle an input taxa (OTU) table in either biom or tab-delimited format and help streamline common (and more specialized) downstream analyses. It is under active development, so please submit bug reports and feature requests as indicated below.

This document serves as a brief introduction to using **mctoolsr**. This document will go through getting the package working and a few examples using the most popular functions.

**See here for a list of current functions**: https://github.com/leffj/mctoolsr/blob/master/function_list.md

### Other tutorials
* [Modifying plot appearance](https://github.com/leffj/mctoolsr/blob/master/tutorials/modifying_plots.md)

### Getting and using **mctoolsr**

**mctoolsr** is available on Github at: https://github.com/leffj/mctoolsr

To install:


```r
install.packages("devtools")
devtools::install_github("leffj/mctoolsr")
```

This also installs the other packages that **mctoolsr** needs, so the first installation can take several minutes.

To use in a script, load and attach the package using:

```r
library(mctoolsr)
```


### Updating **mctoolsr**

**mctoolsr** is under active development. Update regularly to use the latest features and for bug fixes. You will have to load and attach as above after updating.


```r
devtools::install_github("leffj/mctoolsr")
```

### To report bugs or request features, go to:
https://github.com/leffj/mctoolsr/issues


### Citing
Please simply cite the Github URL https://github.com/leffj/mctoolsr/ or check `citation("mctoolsr")` in R for more information.


### Examples

Note that the following examples use an example dataset taken from a study examining the bacterial communities associated with fruits and vegetables ([Leff et al. 2013][ref1]). The example files are in the package's inst/extdata directory, and the dataset is also available in R as `fruits_veggies` once the package is loaded.    


#### Loading taxa tables and metadata

You can load a taxa (i.e. OTU) table in biom format using the following approach. Note that you don't need to use `system.file()` when using your own filepaths -- just use the filepath directly. This function just helps your system find the example files.

One of the nice things about loading your data this way is that all the sample IDs will be matched between your taxon table and metadata so that they will be in the same order and any sample IDs not present in one or the other will be dropped.

You can optionally filter out samples of a specific type during this step, but this can also be done separately as shown here.


```r
tax_table_fp = system.file('extdata', 'fruits_veggies_taxa_table_wTax.biom', 
                     package = 'mctoolsr')
map_fp = system.file('extdata', 'fruits_veggies_metadata.txt', 
                     package = 'mctoolsr')
input = load_taxa_table(tax_table_fp, map_fp)
```

```
## 32 samples loaded
```

The loaded data will consist of three parts:

1. The taxon table itself: "data_loaded"
2. The metadata: "map_loaded"
3. The taxonomic classifiers (if provided): "taxonomy_loaded"

Any of these components can be quickly accessed using the '$' sign notation as shown in the next example.

You can load a tab-delimited (.txt) taxa table in the same way. Comment lines above the header row are detected automatically. If they are not detected correctly, use the `n_comment_lines` argument to specify how many there are.


#### Returning numbers of sequences per sample

This can be achieved simply by calculating column sums on the taxon table:


```r
sort(colSums(input$data_loaded))
```

```
## ProA37 ProB70 ProC66 ProB39 ProC40 ProB57 ProA12 ProA58 ProB34 ProC36 ProA65 
##   1009   1011   1068   1152   1179   1192   1199   1216   1265   1313   1367 
##  ProB9 ProB60 ProC65 ProB35 ProB10 ProB67 ProA66 ProB36 ProB71 ProB40 ProA36 
##   1371   1395   1409   1492   1599   1611   1614   1642   1745   1771   1802 
## ProB58 ProB33 ProA16 ProA35 ProA33 ProB12 ProA13 ProA34 ProA15 ProA14 
##   1860   2257   2312   2530   2585   2642   2819   2982   3291   3390
```


#### Pooling samples

If you sequenced the same sample more than once (e.g. sampleA and sampleA_duplicate in two different wells), you can combine them into one sample with `pool_samples()`. Add a metadata column where the samples to combine have the same value. For demonstration, this example treats ProA14 as a duplicate of ProA13.


```r
input_dups = input
input_dups$map_loaded$pool_id = row.names(input_dups$map_loaded)
input_dups$map_loaded['ProA14', 'pool_id'] = 'ProA13'
input_pooled = pool_samples(input_dups, 'pool_id')
```

```
## 31 samples after pooling (1 sample(s) merged into existing pools)
```

By default, the counts of each taxon are summed. Use `pool_fun = 'mean'` to average them instead. It is best to pool samples before rarefying.


#### Rarefying

As you can see from the numbers of sequences per sample above, we can rarefy (i.e. normalize for variable sequence depths) to 1000 sequences per sample without losing any samples. This can be done using the following command. Rarefying selects sequences at random, so use `set.seed()` if you want to get the same result each time.


```r
set.seed(1)
input_rar = single_rarefy(input, 1000)
```

```
## 32 samples remaining
```

```r
colSums(input_rar$data_loaded)
```

```
## ProA12 ProA13 ProA14 ProA15 ProA16 ProA33 ProA34 ProA35 ProA36 ProA37 ProA58 
##   1000   1000   1000   1000   1000   1000   1000   1000   1000   1000   1000 
## ProA65 ProA66 ProB10 ProB12 ProB33 ProB34 ProB35 ProB36 ProB39 ProB40 ProB57 
##   1000   1000   1000   1000   1000   1000   1000   1000   1000   1000   1000 
## ProB58 ProB60 ProB67 ProB70 ProB71  ProB9 ProC36 ProC40 ProC65 ProC66 
##   1000   1000   1000   1000   1000   1000   1000   1000   1000   1000
```


#### Summarize taxonomic relative abundances at a higher taxonomic level

It is useful to get a feel for the taxonomic composition of your samples early on in the exploratory data analysis process. This can quickly be done by calculating taxonomic summaries at higher taxonomic levels - in this case at the phylum level. The values represent the sum of all the relative abundances for OTUs classified as belonging to the indicated phylum. In this example just the first few phyla and samples are shown.


```r
tax_sum_phyla = summarize_taxonomy(input_rar, level = 2, report_higher_tax = FALSE)
tax_sum_phyla[1:5, 1:8]
```

```
##                    ProA12 ProA13 ProA14 ProA15 ProA16 ProA33 ProA34 ProA35
## p__                 0.001  0.000  0.000  0.000  0.000   0.00  0.000  0.000
## p__[Thermi]         0.000  0.000  0.000  0.000  0.000   0.00  0.002  0.000
## p__Acidobacteria    0.002  0.000  0.000  0.000  0.000   0.00  0.000  0.000
## p__Actinobacteria   0.392  0.011  0.003  0.026  0.004   0.05  0.075  0.087
## p__Armatimonadetes  0.000  0.001  0.000  0.001  0.000   0.00  0.000  0.000
```

The quickest way to plot the taxonomic composition of your samples is `cliffplot_taxa_bars()`. It summarizes the data at the level you choose and plots the 12 most abundant taxa. The most abundant taxa are at the bottom. Unclassified taxa and all remaining taxa ("Other") are shown in grey at the top.


```r
cliffplot_taxa_bars(input_rar, level = 5, variable = 'Sample_type')
```

![](README_files/figure-html/unnamed-chunk-10-1.png)

For more control, such as the number of taxa shown, use `plot_taxa_bars()` with the output of `summarize_taxonomy()`.

You can also quickly show differences in the relative abundances of taxonomic groups using a heatmap as shown below. We can easily see that mushrooms have a much lower relative abundance of Enterobacteriaceae than the other sample types.


```r
tax_sum_families = summarize_taxonomy(input_rar, level = 5, report_higher_tax = FALSE)
plot_ts_heatmap(tax_sum_families, input_rar$map_loaded, 0.01, 'Sample_type', custom_sample_order = c('Lettuce', 'Spinach', 'Strawberries', 'Mushrooms'))
```

![](README_files/figure-html/unnamed-chunk-11-1.png)


#### Calculating a dissimilarity matrix

For dissimilarity-based analyses such as ordinations and PERMANOVA, it is necessary to calculate a dissimilarity matrix. By default, `calc_dm()` calculates Bray-Curtis dissimilarities based on square-root transformed data, which is widely used for these analyses. Use the `method` argument to choose another metric: `'bray'` (no transformation), `'jaccard'`, or `'sorensen'`. Jaccard and Sorensen are based on presence/absence. UniFrac is also available if you have a phylogenetic tree (see below).


```r
dm = calc_dm(input_rar$data_loaded)
```

For UniFrac, use `method = 'unifrac'` (unweighted) or `method = 'weighted_unifrac'` and provide a tree. The tip labels of the tree must match the taxa IDs in your taxa table. If the tree is unrooted, it is rooted at its midpoint.


```r
tree_fp = system.file('extdata', 'fruits_veggies_taxa.tre', package = 'mctoolsr')
tree = load_tree(tree_fp)
dm_unifrac = calc_dm(input_rar$data_loaded, method = 'weighted_unifrac', tree = tree)
```

```
## Warning: 99 of 2748 taxa (0.52% of reads) are not in the tree and were left out
## of the UniFrac calculation.
```

```
## The tree is unrooted. Rooting it at its midpoint.
```


#### Plotting an ordination

There are two ways to plot ordinations in **mctoolsr**. The multistep way is shown here, but there is also a shortcut using the `plot_nmds()` function.


```r
ord = calc_ordination(dm, 'nmds')
plot_ordination(input_rar, ord, 'Sample_type', 'Farm_type', hulls = TRUE)
```

![](README_files/figure-html/unnamed-chunk-14-1.png)

You can also show 95% confidence ellipses instead of (or in addition to) hulls. Use `ellipse_conf` to change the confidence level.


```r
plot_ordination(input_rar, ord, 'Sample_type', ellipses = TRUE)
```

![](README_files/figure-html/unnamed-chunk-15-1.png)


#### Testing for differences between sample types

Use `calc_pairwise_permanovas()` to test whether community composition differs between each pair of sample types. This runs a PERMANOVA for each pair and corrects the p values for multiple comparisons.


```r
calc_pairwise_permanovas(dm, input_rar$map_loaded, 'Sample_type')
```

```
##          X1           X2        R2  pval pvalBon pvalFDR
## 1   Lettuce    Mushrooms 0.2966624 0.004   0.024   0.004
## 2   Lettuce      Spinach 0.3341975 0.003   0.018   0.004
## 3   Lettuce Strawberries 0.2279624 0.001   0.006   0.002
## 4 Mushrooms      Spinach 0.2911373 0.001   0.006   0.002
## 5 Mushrooms Strawberries 0.2211755 0.001   0.006   0.002
## 6   Spinach Strawberries 0.2046166 0.001   0.006   0.002
```


#### Filtering samples

It is easy to filter samples from your dataset in **mctoolsr**. You can specify to remove samples meeting a specified condition in the metadata or keep those samples. In the example below, lettuce samples are removed, and the ordination is plotted again.


```r
input_rar_filt = filter_data(input_rar, 'Sample_type', filter_vals = 'Lettuce')
```

```
## 28 samples remaining
```

```r
dm = calc_dm(input_rar_filt$data_loaded)
ord = calc_ordination(dm, 'nmds')
plot_ordination(input_rar_filt, ord, 'Sample_type', 'Farm_type', hulls = TRUE)
```

![](README_files/figure-html/unnamed-chunk-17-1.png)

To filter on more than one metadata category at once, use `multi_filter` and list the values to keep in each category. Samples must match all of the categories.


```r
input_org = filter_data(input_rar, multi_filter = list(
  Sample_type = c('Spinach', 'Strawberries'), Farm_type = 'Organic'
))
```

```
## 6 samples remaining
```

```r
input_org$map_loaded
```

```
##         Sample_type Farm_type       Sample_Farming
## ProA37 Strawberries   Organic Strawberries_Organic
## ProB39 Strawberries   Organic Strawberries_Organic
## ProB40 Strawberries   Organic Strawberries_Organic
## ProB70      Spinach   Organic      Spinach_Organic
## ProB71      Spinach   Organic      Spinach_Organic
## ProC40 Strawberries   Organic Strawberries_Organic
```


#### Filtering taxa

There are multiple taxa filtering options in **mctoolsr**. This example shows how to explore the proteobacteria sequences across the samples.


```r
input_proteobact = filter_taxa_from_input(input, taxa_to_keep = 'p__Proteobacteria')
```

```
## 2265 taxa removed
```

```r
sort(colSums(input_proteobact$data_loaded))
```

```
## ProC40 ProA14 ProA12 ProA58 ProA16 ProB70 ProB10  ProB9 ProA37 ProB12 ProC66 
##    231    435    459    614    780    843    889    940    980   1019   1032 
## ProC36 ProB57 ProA13 ProA36 ProB39 ProB34 ProB60 ProA65 ProA35 ProC65 ProB71 
##   1051   1063   1080   1082   1082   1196   1196   1261   1336   1369   1376 
## ProA34 ProB67 ProA66 ProB35 ProB58 ProB36 ProA15 ProB40 ProA33 ProB33 
##   1406   1422   1436   1472   1544   1594   1601   1748   1768   2126
```

```r
input_proteobact_rar = single_rarefy(input_proteobact, 219)
```

```
## 32 samples remaining
```


```r
plot_nmds(calc_dm(input_proteobact_rar$data_loaded), metadata_map = input_proteobact_rar$map_loaded, 
          color_cat = 'Sample_type')
```

![](README_files/figure-html/unnamed-chunk-20-1.png)

You can also remove rare taxa. Taxa must pass all of the thresholds you provide:

* `min_reads`: total number of reads across all samples
* `min_samples`: number of samples the taxon is found in
* `min_percent_samples`: percentage of samples the taxon is found in
* `min_percent_rel_abund`: mean percent relative abundance


```r
input_common = filter_taxa_from_input(input, min_reads = 10, min_percent_samples = 25)
```

```
## 3962 taxa removed
```

```r
nrow(input_common$data_loaded)
```

```
## [1] 90
```


#### Taxa based exploration

It is often useful to determine the taxa driving differences between the community compositions of different sample types. This example shows one way to do this to determine taxa driving differences between sample types.


```r
tax_sum_families = summarize_taxonomy(input_rar_filt, level = 5, report_higher_tax = FALSE)
taxa_summary_by_sample_type(tax_sum_families, input_rar_filt$map_loaded, 
                            type_header = 'Sample_type', filter_level = 0.05, test_type = 'KW')
```

```
##                               pvals     pvalsBon     pvalsFDR Mushrooms
## f__Pseudomonadaceae    1.462593e-05 0.0001023815 0.0001023815  0.143875
## f__Sphingobacteriaceae 1.207781e-04 0.0008454469 0.0004227234  0.288250
## f__[Weeksellaceae]     1.877844e-04 0.0013144908 0.0004381636  0.105000
## f__Enterobacteriaceae  3.120009e-04 0.0021840065 0.0005460016  0.030125
## unclassified           1.573095e-03 0.0110116675 0.0022023335  0.075750
## f__Sphingomonadaceae   3.023656e-02 0.2116559347 0.0317650687  0.008500
## f__Bacillaceae         3.176507e-02 0.2223554808 0.0317650687  0.002750
##                             Spinach Strawberries
## f__Pseudomonadaceae    0.0607142857 0.0013076923
## f__Sphingobacteriaceae 0.0028571429 0.0007692308
## f__[Weeksellaceae]     0.0025714286 0.0016153846
## f__Enterobacteriaceae  0.7350000000 0.6161538462
## unclassified           0.0288571429 0.0213076923
## f__Sphingomonadaceae   0.0008571429 0.0596153846
## f__Bacillaceae         0.0052857143 0.1621538462
```

This analysis demonstrates that Pseudomonadaceae and Sphingobacteriaceae tend to have higher relative abundances on mushrooms than spinach and strawberries. The p values are based on Kruskal-Wallis tests and two different corrections are reported to deal with the multiple comparisons (Bonferroni and FDR). Rare taxa are filtered out using the `filter_level` parameter. The values indicated under the sample types are mean relative abundances.    


You can also test whether taxa are correlated with a continuous variable using `test_type = 'spearman'` or `'pearson'`. Usually this would be a measured variable in your metadata, such as pH. The example dataset does not have one, so here we use the Shannon diversity of each sample.


```r
input_rar$map_loaded$shannon = calc_diversity(input_rar$data_loaded, 'shannon')
tax_sum_phyla_common = filter_taxa_from_table(tax_sum_phyla, min_percent_rel_abund = 1)
taxa_summary_by_sample_type(tax_sum_phyla_common, input_rar$map_loaded,
                            type_header = 'shannon', test_type = 'spearman')
```

```
##                          pvals     pvalsBon     pvalsFDR        rho
## p__Bacteroidetes  9.585350e-06 4.792675e-05 4.792675e-05  0.6963620
## p__Proteobacteria 2.658352e-04 1.329176e-03 6.645880e-04 -0.6021821
## unclassified      4.696578e-04 2.348289e-03 7.827630e-04  0.5824392
## p__Actinobacteria 2.303087e-02 1.151544e-01 2.878859e-02  0.4007370
## p__Firmicutes     5.828585e-01 1.000000e+00 5.828585e-01  0.1008527
```

The `rho` column shows the direction and strength of each correlation (this column is called `r` when using Pearson). With Spearman, R may warn that it "cannot compute exact p-value with ties". This is common with taxa data because many samples have a value of 0, and it means that approximate p values are reported.

If your samples are grouped, such as multiple samples from each site or subject, use a mixed effects model instead with `test_type = 'lmer'`. Provide the metadata category for the random effect with `grouping_factor`. By default, this is a linear mixed effects model. Because relative abundances are proportions, you can also use beta regression with `family = 'beta'`. Beta regression needs relative abundances, so use the default `relative = TRUE` in `summarize_taxonomy()`. It cannot use zeros, so set `ZI = TRUE` to use a zero-inflated model if some taxa are absent from some samples.

You can also filter out rare taxa here, using the same arguments as `filter_taxa_from_input()`. This example only tests phyla found in at least 75% of the samples.


```r
taxa_summary_by_sample_type(tax_sum_phyla, input_rar$map_loaded,
                            type_header = 'shannon', test_type = 'lmer',
                            grouping_factor = 'Sample_type', family = 'beta',
                            ZI = TRUE, min_percent_samples = 75)
```

```
##                          pvals    pvalsBon    pvalsFDR   estimate std_error
## unclassified      0.0007829891 0.003914945 0.003914945  0.4319275 0.1285981
## p__Proteobacteria 0.0128164708 0.064082354 0.032041177 -0.6870532 0.2760548
## p__Bacteroidetes  0.1129178736 0.564589368 0.188196456 -0.5789602 0.3652254
## p__Actinobacteria 0.3799028832 1.000000000 0.460739618  0.2712648 0.3089311
## p__Firmicutes     0.4607396176 1.000000000 0.460739618  0.1371046 0.1858719
##                   note
## unclassified          
## p__Proteobacteria     
## p__Bacteroidetes      
## p__Actinobacteria     
## p__Firmicutes
```

The `estimate` column is the slope. For beta regression, it is the change in the log odds of abundance for each one unit increase in the variable. The `note` column shows any problems with the model for that taxon. With `ZI = TRUE`, the results describe how abundance changes where a taxon is present, not whether it is present. These models can give p values that are too small for taxa that are absent from many samples, so filter those taxa out first, especially if you have few samples.


#### Calculating mean dissimilarities

Sometimes it is necessary to calculate mean dissimilarities. This is important in cases where sample types are pseudoreplicated. This is not the case here, but this example demonstrates this functionality.


```r
dm = calc_dm(input_rar_filt$data_loaded)
dm_aggregated = calc_mean_dissimilarities(dm, input_rar_filt$map_loaded, 
                                          'Sample_Farming', return_map = TRUE)
ord = calc_ordination(dm_aggregated$dm, ord_type = 'nmds')
plot_ordination(dm_aggregated, ord, color_cat = 'Sample_type')
```

![](README_files/figure-html/unnamed-chunk-25-1.png)


#### Exporting a taxa table

Taxa tables that have been edited in **mctoolsr** can be exported in text (tab delimited) format for later use. Use this function:


```r
export_taxa_table(input_rar_filt, "export/path/otu_table_export.txt")
```



[ref1]: http://journals.plos.org/plosone/article?id=10.1371/journal.pone.0059310
