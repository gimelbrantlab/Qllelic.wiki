> The markdown for this use case is available via [this link](https://github.com/gimelbrantlab/Qllelic/wiki/markdowns/Qllelic_Manual_UseCase2_DifferentialAI.Rmd).

Prepare the environment...

``` r 
library("Qllelic")
library("tidyverse")

# To install Qllelic:
# devtools::install_github("gimelbrantlab/Qllelic")
```

...including data files with allelic counts

``` bash
wget -nc https://github.com/gimelbrantlab/Qllelic/wiki/data/UNTREATED_processed_gene.v3.1.txt
wget -nc https://github.com/gimelbrantlab/Qllelic/wiki/data/TREATED_processed_gene.v3.1.txt
# in a case of any error, please download directly, following the link  
```

***

## Data

For the walk-through, we are using a small example dataset, comparing AI in mouse lymphocytes before and after treatment with DNMT inhibitor [from Gupta et al]. Lymphocytes are from a female mouse with high SNP density, an F1 cross between B6 and Cast strains. 

Note that full-scale data may take substantial time to process, growing with gene coverage depth. To reduce processing time for the walk-through, we created a toy dataset, so that _the whole analysis takes a few minutes_: we randomly sampled 5M reads from each technical replicate, and then selected a subset of chromosomes (1-5,10,15,X). Note that this decreases the number of genes remaining in the analysis (after chromosome filtering and coverage thresholds) and sensitivity of the results (due to low gene coverage). For the full analysis, see [Gupta et al].

### Experiment design

We have 2 samples, control cells and cells treated with 10µM 5-aza-dC.

| #       | experiment          | number of repicates |
|---------|---------------------|---------------------|
| 1       | Control             | 2                   |
| 2       | Treated             | 2                   |
 
Design matrix describes the experiment, enabling convenient access to input parameters for _Qllelic_ functions.

``` r
experimentNames <- c("Control (sampled subset)", "Treated (sampled subset)")
techReps <- c(2, 2)
designMatrix <- BuildDesign(experimentNames = experimentNames, techReps = techReps)
```

### Load the data

Load tables of allelic counts into a dataframe. 

``` r
# (!) If you've used the cell above to download the example data files, they are in the working directory. Change as needed for your data.  
D <- getwd()
CTRL <- "UNTREATED_processed_gene.v3.1.txt"
TRTM <- "TREATED_processed_gene.v3.1.txt"

inTables <- file.path(D, c(CTRL,TRTM))
geneCountTab <- GetGatkPipelineTabs(inFiles = inTables, nReps = designMatrix$techReps, contigs = 1:19)
# (!) Note that we have filtered for mouse autosomes (contigs = 1:19)
```


# Differential AI analysis

Calculate allelic imbalances for all genes, pooling technical replicates. 
To exclude genes with very low coverage, we use threshold of 10 counts.

``` r
aiTable = Reduce(function(x,y){merge(x, y, by="ID")},
  lapply(1:length(designMatrix$techReps), function(i){
    CountsToAI(df = geneCountTab, reps = unlist(designMatrix$replicateNums[i]), thr=10)
  })
)
colnames(aiTable) <- c("ID", paste("Gene AI -", designMatrix$experimentNames))
```

And visualize AI correlations:

``` r
gg_AI <- ggplot(na.omit(aiTable), 
                aes_string(x = as.name(paste("Gene AI -", designMatrix$experimentNames[1])), 
                           y = as.name(paste("Gene AI -", designMatrix$experimentNames[2])))) +
           geom_point(size=0.5) +
           theme_bw() +
           coord_fixed() 
gg_AI
```
![pic1](https://github.com/gimelbrantlab/Qllelic/wiki/img/ucase2_ai.png)


Calculate QCC-corrected confidence intervals (CI) for AI values for all genes. 
To exclude genes with very low coverage, we use threshold of 10 counts.

``` r
diffAI <- PerformBinTestAIAnalysisForTwoConditions(geneCountTab, 
                                                   vect1CondReps = designMatrix$replicateNums[[1]], 
                                                   vect2CondReps = designMatrix$replicateNums[[2]], 
                                                   thr=10)

head(diffAI$Output, n = 5) # first rows
```

List genes that do show differential allelic imbalance between two conditions, based on the QCC-corrected proportional test (95%, MHT corrected). _NA_ mask is applied if the gene didn't pass the threshold.

> Note that QCC values and the resulting set of genes may vary slightly between runs, especially in our toy example with its very low counts.

``` r
diffAI$Output[!is.na(diffAI$Output$BT_CC) & diffAI$Output$BT_CC == T, ]
```
Columns:

**sumCOV_1** and **matCOV_1** : total allelic counts and "maternal" counts (for first allele) for sample 1

**AI_1** : point AI estimate for sample 1 (AI=matCOV/sumCOV)

**BT_CIleft_1** and **BT_CIright_1** : 95% CI boundaries for binomial test (Bonferroni-corrected)

**BT_CIleft_CC_1** and **BT_CIright_CC_1** : 95% CI boundaries for QCC-corrected proportional test 

*...same fields for sample 2...*

**BT_pval** and **BT** : test decision for binomial test

**BT_pval_CC** and **BT_CC** : test decision for QCC-corrected test


> Note: With precomputed QCC values for each sample, they may be used in function `PerformBinTestAIAnalysisForTwoConditions_knownCC` that skips procedure of fitting QCC and thus works faster.

Now we may add computed QCC (mean of QCCs for each experiment, in case of >2 replicates) to design matrix:

``` r
designMatrix <- BuildDesign(experimentNames = experimentNames, techReps = techReps, 
                            corrConst = sapply(diffAI$CC, function(cc){mean(cc)}))
```


Compare number of genes with differential AI before and after QCC correction:

``` r
paste("Before QCC correction:", nrow(diffAI$Output[!is.na(diffAI$Output$BT) & diffAI$Output$BT == T, ]))
paste("After QCC correction:", nrow(diffAI$Output[!is.na(diffAI$Output$BT_CC) & diffAI$Output$BT_CC == T, ]))
```

2/3 results in the uncorrected test appear to be false positives. Let us visualise this difference:

``` r
ggplot(na.omit(diffAI$Output), aes(AI_1, AI_2)) +
  geom_point(aes(fill=(sumCOV_1+sumCOV_2)/2, color=BT_CC, size=BT), shape=21) +
  scale_fill_gradient(low="lightgray", high="black", trans = "log2",
                       breaks = c(50, 500, 5000),
                       labels = c(50, 500, 5000)) +
  scale_color_manual(values = c('white', 'red')) +
  theme_bw() +
  labs(x = paste("Gene AI -", designMatrix$experimentNames[1]), 
       y = paste("Gene AI -", designMatrix$experimentNames[2]), 
       color = "diff. AI \n(QCC corrected test)", 
       size = "diff. AI \n(binomial test)", 
       fill = "Mean Allelic Counts") +
  theme(legend.key = element_blank(), legend.background=element_blank(),
        legend.position="right") +
  coord_fixed()
```
![pic2](https://github.com/gimelbrantlab/Qllelic/wiki/img/ucase2_diff.png)