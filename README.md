# NBBttest
## Introduction

 **NBBttest** is an R package that implements the negative binomial beta t-test (**NBBt-test**), a statistical method for differential expression analysis of multiple types of RNA-seq data.

### Statistical Model
The NBBt-test models count data using a negative binomial distribution, $x \sim \text{NB}(p, r)$, where:
* $r$ is the number of RNA sequences in the RNA library that failed to be sequenced.
* $p$ is the proportion of sequenced RNA species in the library, which follows a beta distribution: $p \sim \text{Beta}(\alpha, \beta)$.

We developed an iterative algorithm to optimally estimate the weight $w$ along with the shape parameters $\alpha$ and $\beta$. Using the resulting estimates ($\hat{\alpha}$ and $\hat{\beta}$), the method calculates $p$ based on its initial value and variance ($V$). Note that the initial value of $p$ varies depending on the specific type of RNA-seq data being analyzed.



### Handling Small Sample Sizes
RNA-seq datasets are frequently generated from experiments with small samples—typically 3 to 6 replicates (or libraries) per condition. Because small sample sizes result in high variance and a high probability of gaps in the data (see **Figure 1**), the NBBt-test is specifically designed to account for these challenges.


![image](https://user-images.githubusercontent.com/14003650/185705154-323cf284-fb98-49ac-9ee4-84c01cea82d2.png)

**Figure 1. Statistical effects of small sample sizes.**  
The dataset was simulated from 10,000 experiments with two conditions randomly sampled from a negative binomial distribution, $\text{NB}(100, 50)$. **(a)** Variance distribution along the mean. **(b)** Sorted variances across experiments. **(c)** Probability of a gap occurring between two datasets.

### Inflation-Shrinkage Variable
To handle high variance and data gaps in small samples, we introduce a gene-wise or isoform-wise inflation-shrinkage variable ($\rho_{gi}$):

$$\rho_{gi} = \varphi_{gi} \cdot \zeta_{gi}$$

where

$$\varphi_{gi} = \max\left[\frac{\min(X_{gAi})}{\max(X_{gBi})}, \frac{\min(X_{gBi})}{\max(X_{gAi})}\right]$$

and

$$\zeta_{gi} = \ln\left(1 + \frac{\bar{X}_{gi}\sigma_{gi}^2 + 1}{\bar{X}_{gAi}\sigma_{gAi}^2 + \bar{X}_{gBi}\sigma_{gBi}^2 + 1}\right)$$

with the mean expressions defined as:

$$\bar{X}_{gi} = \frac{1}{2}\left(\bar{X}_{gAi} + \bar{X}_{gBi}\right)$$

$$\bar{X}_{gki} = \frac{1}{m_k}\sum_{j=1}^{m_k}x_{gkij}$$

where $k = 1$ for condition $A$ and $k = 2$ for condition $B$. 

* **$\rho_{gi} > 1$:** Indicates a gap between datasets $A$ and $B$ for isoform $i$ within gene $g$.
* **$\rho_{gi} < 1$:** Indicates an overlap between datasets $A$ and $B$ for isoform $i$ within gene $g$.

### Hypothesis Testing
The NBBt-test calculates adjusted $t$-statistics depending on the level of analysis:

* **Differential screens of the $i$-th sgRNA targeting gene $g$:**
  $$t_{gi}^\alpha = \frac{\rho_g}{\omega_\alpha}t_{gi}$$

* **Differential expression of the $i$-th RNA isoform of gene $g$:**
  $$t_{gi}^\alpha = \frac{\rho_{gi}}{\omega_\alpha}t_{gi}$$

* **Differential expression or screen of gene $g$:**
  $$t_{g}^\alpha = \frac{\rho_{g}}{\omega_\alpha}t_{g}$$

Here, $\omega_\alpha$ is the averaged null $\rho$ at significance level $\alpha$, acting as a threshold for $\rho$:

* **Inflation ($\rho > \omega_\alpha \implies t^\alpha > t$):** The $t$-value is inflated, occurring when there is a significant difference between conditions.
* **Shrinkage ($\rho < \omega_\alpha \implies t^\alpha < t$):** The $t$-value is shrunken, occurring when there is no significant difference between the two datasets.
* **No Adjustment ($\rho = \omega_\alpha \implies t^\alpha = t$):** The $t$-value remains unchanged, which typically occurs when the sample size is greater than 15.

Compared to current differential RNA-seq analysis methods, the NBBt-test achieves the lowest Type I error rate and superior performance in small-sample studies.

## Installation

You can install **NBBttest** using one of the following three methods:

### 1. From GitHub (Development Version)
You can install the package directly from GitHub using `devtools` in RStudio, R Console (Mac), or RGui (Windows):

```r
library(devtools)
install_github("Yuande/NBBttest")
```

### 2. Via the R Menu (GUI)
In R Console (Mac) or RGui (Windows):
1. Click **Packages** in the top menu bar and select **Install package(s)...**
2. Choose a **CRAN mirror** and click **OK**.
3. Scroll down to find **NBBttest** and click **OK** to install.

### 3. From CRAN via R Console
Alternatively, install the package directly from CRAN using `install.packages()` (you may be prompted to select a CRAN mirror):

```r
install.packages("NBBttest")
```

### Loading the Package
Once installed, load the package into your R session with:

```r
library(NBBttest)
```

## Data Preparation

Once raw RNA-seq reads are generated from sequencing experiments, you must first run an alignment and quantification pipeline (such as the popular [nf-core/rnaseq](https://nf-co.re) pipeline) to map reads to a reference genome and produce a count matrix.

### Input Format Requirements
The input count matrix must be structured into two distinct parts from left to right:

1. **Annotation Information (Left Columns):** Metadata describing the genomic features. Depending on the upstream pipeline used, these columns may include `tagid` (e.g., `isoform_id` or `exon_id`), `geneid`, gene name, chromosome, and DNA strand. **At least one identifier column (`geneid` or `tagid`) is required.**
2. **Count Data (Right Columns):** Raw read counts for two experimental conditions (groups), with multiple replicate libraries per condition. All count columns must be placed to the right of the annotation columns.

### Example Dataset (`jkttcell`)
The package includes a built-in example dataset, `jkttcell`, which contains read counts from a differential polyadenylation study in Jurkat T-cells comparing resting and stimulated states (aligned using BWA). It consists of **7 annotation columns** describing poly(A) sites on the left, followed by **10 count columns** on the right.

You can load and inspect the dataset in R using:

```r
data(jkttcell)

# View the first 10 rows
jkttcell[1:10, ]

# Or use head() to view the first 6 rows
head(jkttcell)
```
## Performance & Core Workflow

`nbbttest()` integrates an end-to-end analytical workflow that includes:

* **Data Normalization:** Supports native library-size ratio scaling, **DESeq2** normalization, and $\log_2$ transformations. In addition, we also use native library-size normalization to normalize data across samples. 

When using native library-size scaling (`normal = "yes"`), count data normalized by DESeq2 are re-normalized as:

$$
y_{ij} = x_{ij}\frac{\bar{x}}{X_j}
$$

where $X_j$ is the total read count (library size) for sample $j$, and $\bar{x}$ is the mean library size across all $m$ samples:

$$
X_j = \sum_{i=1}^{N} x_{ij}, \qquad \bar{x} = \frac{1}{m} \sum_{j=1}^{m} X_j
$$

This scaling ensures that all samples have an identical total library size ($\bar{x}$):

$$
Y_j = \sum_{i=1}^{N} y_{ij} = \sum_{i=1}^{N} x_{ij}\frac{\bar{x}}{X_j} = X_j\frac{\bar{x}}{X_j} = \bar{x}
$$

Equalizing library sizes across replicates are critical so that gene- and isoform-level expression comparisons between two conditions are evaluated on the same scale and hence differentially expressed genes or isoforms detected between conditions are really true.


* **Quality Control:** Automated data quality checks via `QC`function. `QC`function would output (1) two-way scatter plots of counts or log2 counts of two samples, (2) heatmap for correlation coefficients between conditions or groups (3) PCA plot and are saved in a given physical path. 
* **Differential Testing:** Concurrent hypothesis testing across multiple distinct assay types—such as standard RNA-seq, ATAC-seq/ChIP-seq, alternative polyadenylation, CRISPR screens, and NanoString/GeoMx NGS platforms—powered by the underlying `mbetattest()` engine.
* **Visualization:** Automatically generate clustered heatmaps and are saved in a given physical path.
* **result:** **nbbttest** would output a csv table in a given physical path. This table shows three sets of columns: left set of columns saves annotation information including gene symbol (or gene_id), isoform id or exome id, chromosome, strand, depending on RNA-seq data type. Midden set of columns saves normalized dataset and right set of columns saves statistical results including t-value, $\rho$, p-value, adjust p-value, w(weight), log2FC.  
*(Note: If you prefer to run statistical modeling independently without the automated heatmap and QC pipelines, you can call `mbetattest()` directly.)*

### Usage of `nbbttest()`

```r
nbbttest(
  seq_count, nci, sample1, sample2, colors = "bluered", pcolor,
  sides = "both", comparison, tree = "both", trmethod = "euclidean",
  colclass = NULL, rowclass = NULL, annotation_row, annotation_col,
  padjust_methods = "fdr", fdr = 0.05, heatmap, normal, levels,
  path, filename, wth = 40, hth = 15, ctrw = 2, ctrc = 2
)
```

### Arguments

* **`seq_count`**: A list of count data frames or matrices (up to five datasets).
* **`nci`**: A vector or list of integers specifying the number of metadata annotation columns (e.g., gene ID, gene name, transcript ID) located to the left of the count columns.
* **`sample1`**: A vector or list of sample sizes (replicate counts) for condition 1.
* **`sample2`**: A vector or list of sample sizes (replicate counts) for condition 2.
* **`colors`**: Character string specifying the color palette for `myheatmap` and `myheatmap2`. Eight palettes are available; defaults to `"bluered"`.
* **`pcolor`**: Character vector specifying colors for `pheatmap` and `ComplexHeatmap` layouts (e.g., `pcolor = c("blue", "white", "red")`).
* **`sides`**: Character string or list specifying $t$-test tails. Defaults to `"both"`.
* **`comparison`**: A list containing the contrast groups to be evaluated across the datasets.
* **`tree`**: Character string or list configuring dendrogram clustering trees in heatmaps. Defaults to `"both"`.
* **`trmethod`**: Character string or list specifying the distance metric used for hierarchical clustering on rows and/or columns (e.g., `"euclidean"`).
* **`colclass`**: A list of classes or factors specifying column annotations in `myheatmap` or `myheatmap2`.
* **`rowclass`**: A list of classes or factors specifying row annotations in `myheatmap` or `myheatmap2`.
* **`annotation_row`**: A list of data frames containing row annotation features.
* **`annotation_col`**: A list of data frames containing column annotation features.
* **`padjust_methods`**: Character string specifying the multiple-testing $p$-value adjustment method. Options include `"TX"` (Tan and Xue method), `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"`, `"fdr"`, and `"none"`. Defaults to `"fdr"`.
* **`fdr`**: Numeric cutoff indicating the false discovery rate threshold for significance testing. Defaults to `0.05`.
* **`heatmap`**: Character vector or list specifying the visualization engines used to plot differentially expressed features. Options include:
  * `"myheatmap"`: Displays expression values using row $z$-scores.
  * `"myheatmap2"`: Displays expression values using row $n$-scores.
  * `"pheatmap"`: Displays row $z$-scores alongside multi-track annotations.
  * `"complexheatmap"`: Displays multi-panel heatmaps with extensive multi-dimensional annotations.
* **`normal`**: Character vector or list specifying the normalization strategy. Options include `"yes"`, `"DESeq2"`, and `"log2"`:
  * `"yes"`: Native library-size scaling calculated as:
    $$y_{ij} = x_{ij} \frac{\bar{S}}{S_{j}}, \quad \text{where } S_{j} = \sum_{i=1}^{n} x_{ij} \text{ and } \bar{S} = \frac{1}{m} \sum_{j=1}^{m} S_{j}$$
  * `"DESeq2"`: Normalizes counts using the **DESeq2** size-factor framework.
  * `"log2"`: Applies a standard $\log_2$ transformation.
* **`levels`**: A list of character vectors detailing the assay/structural level for each dataset (e.g., `c("RNA", "atac.gene", "polya.gene", "sgRNA.gene", "RNA")`).
* **`path`**: Character string defining the output directory path where result tables and plots will be saved.
* **`filename`**: A list of character strings specifying output filenames for result tables and plots.
* **`wth`**: Numeric value specifying the width (in inches) for generated PDF graphics. Defaults to `40`.
* **`hth`**: Numeric value specifying the height (in inches) for generated PDF graphics. Defaults to `15`.
* **`ctrw`**: Integer specifying the number of row cluster splits in `pheatmap`. Defaults to `2`.
* **`ctrc`**: Integer specifying the number of column cluster splits in `pheatmap`. Defaults to `2`.


## Examples 
```r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("ComplexHeatmap")
BiocManager::install("DESeq2")
library(ComplexHeatmap)
library(colorRamp2)
library(ggplot2)
library(gplots)
library(GGally)
library(DESeq2)
if(!require(gplots)) install.packages("gplots")
library(gplots)
if(!require(dendextend)) install.packages("dendextend")
library(dendextend)
library(colorRamps)
install.packages("colorRamps")

library(RColorBrewer)
library(colorRamp2)

#####################################################################################################################

                  RNA-seq count data

######################################################################################################################

data(RNA_data)
comp1=c("miRaPDL1","EaPDL1")
comp2=NULL
comp3=NULL
comp4=NULL
comp5=NULL

comparison<-list(comp1,comp2,comp3,comp4,comp5)
RNA_sub <- RNA_data[1:30, ]
seq_count<-list(RNA_sub,NA,NA,NA,NA)
nci<-c(2, NA, NA, NA, NA)
s1<-c(4,NA, NA, NA, NA)
s2<-c(4,NA, NA, NA, NA)

clclass1=rep(c("blue","red"),c(4,4))
clclass2=rep(c("blue","red"),c(3,3))
clclass3=rep(c("blue","red"),c(3,3))
clclass4=rep(c("blue","red"),c(4,4))
clclass5=rep(c("blue","red"),c(3,3))

colclass<-list(clclass1,clclass2,clclass3,clclass4,clclass5)

rwclass1=NULL
rwclass2=NULL
rwclass3=NULL
rwclass4=NULL
rwclass5=NULL
rowclass<-list(rwclass1,rwclass2,rwclass3,rwclass4,rwclass5)


pcol_ann1<-data.frame(condition=rep(c("miRaPDL1","EaPDL1"),c(4,4)),
                   phenotype=rep(c("trement","normal"),c(4,4))
                   )                   


pcol_ann2<-NULL  
pcol_ann3<-NULL 
pcol_ann4<-NULL 
pcol_ann5<-NULL   

pann_col<-list(pcol_ann1,pcol_ann2,pcol_ann3,pcol_ann4,pcol_ann5)



xcol_ann1 = HeatmapAnnotation(sample=rep(c("RNA_miRaPDL1","RNA_EaPDL1"),c(4,4)), 
        phenotype=rep(c("trement","normal"),c(4,4)),
        col = list(sample = c("RNA_miRaPDL1"="red", "RNA_EaPDL1" = "royalblue"),
        phenotype=c("trement"="green","normal"="blue")),    
        annotation_name_side = "left"
                              )


xcol_ann2 = NULL
xcol_ann3 = NULL
xcol_ann4 = NULL
xcol_ann5 = NULL
xann_col<-list(xcol_ann1,xcol_ann2,xcol_ann3,xcol_ann4,xcol_ann5)

prow_ann1=NULL
prow_ann2<-NULL
prow_ann3=NULL
prow_ann4<-NULL
prow_ann5=NULL
pann_row=list(prow_ann1,prow_ann2,prow_ann3,prow_ann4,prow_ann5)

xrow_ann1=NULL
xrow_ann2=NULL
xrow_ann3=NULL
xrow_ann4=NULL
xrow_ann5=NULL

xann_row=list(xrow_ann1,xrow_ann2,xrow_ann3,xrow_ann4,xrow_ann5)
lv<-c("RNA",NA,NA,NA,NA)

Normal<-rep("deseq2",5)

f1le1<-"RNA_seq"
f1le2<-NA
f1le3<-NA
f1le4<-NA
f1le5<-NA

file<-list(f1le1,f1le2,f1le3,f1le4,f1le5)

myHeatmap<-rep("myheatmap",5)
myHeatmap2<-rep("myheatmap2",5) 
pHeatmap<-rep("pheatmap",5)
xHeatmap<-rep("complexheatmap",5)

pcolr=c("blue","white","red")
colr="bluered"

Path <- tempdir()


nbbttest(seq_count=seq_count,
nci=nci,
sample1=s1,
sample2=s2,
colors=colr,
pcolor=pcolr,
sides="both",
comparison=comparison,
tree="both",
colclass=colclass,
rowclass=rowclass, 
annotation_row=pann_row, 
annotation_col=pann_col,
padjust_methods="fdr",
heatmap=pHeatmap,
normal=Normal,
levels=lv,
path=Path,
filename=file,
wth= c(25,30),
hth=c(30,45)
)
```

```r
#########################################################################################

              All types of sequence data at RNA-seq level

#########################################################################################

data(RNA_data)
data(atac_data)
data(jkttcell)
data(sgRNA)
data(NanoString)

head(atac_data)
dim(atac_data)
head(jkttcell)
dim(jkttcell)
head(sgRNA)
dim(sgRNA)
head(Nanostring)
dim(Nanostring)

colr1=colorRampPalette((c("blue", "white", "red")))(50)

colr="bluered"
pcolr=c("blue","white","red")

Path="D:/NBBttest_result2/All_types_data/"


comp1=c("miRaPDL1","EaPDL1")
comp2=c("Eiso","miRaPDL1")
comp3=c("Jurk_NS","Jurk_48h")
comp4=c("Low","High")
comp5=c("control","combination")

comparison<-list(comp1,comp2,comp3,comp4,comp5)


seq_count<-list(RNA_data,atac_data,jkttcell,sgRNA,Nanostring)
nci<-c(2,17,7,3,3)
s1<-c(4,3,3,4,3)
s2<-c(4,3,3,4,3)


clclass1=rep(c("blue","red"),c(4,4))
clclass2=rep(c("blue","red"),c(3,3))
clclass3=rep(c("blue","red"),c(3,3))
clclass4=rep(c("blue","red"),c(4,4))
clclass5=rep(c("blue","red"),c(3,3))

colclass<-list(clclass1,clclass2,clclass3,clclass4,clclass5)

rwclass1=NULL
rwclass2="Annotation"
rwclass3="anno"
rwclass4="class"
rwclass5=NULL
rowclass<-list(rwclass1,rwclass2,rwclass3,rwclass4,rwclass5)
#########################################################################

        column annotations in pheatmap

#########################################################################
pcol_ann1<-data.frame(condition=rep(c("miRaPDL1","EaPDL1"),c(4,4)),
                   phenotype=rep(c("trement","normal"),c(4,4))
                   )                   


pcol_ann2<-data.frame(condition=rep(c("Eiso","miRaPDL1"),c(3,3)),
                   phenotype=rep(c("trement","normal"),c(3,3))
                   )   

pcol_ann3<-data.frame(condition=rep(c("Jurk.NS","Jurk.48h"),c(3,3)),
                   phenotype=rep(c("normal","treatment"),c(3,3))
                   )  


pcol_ann4<-data.frame(group=rep(c("Low","High"),c(4,4)),
                   phenotype=rep(c("trement","normal"),c(4,4))
                   ) 

pcol_ann5<-data.frame(group=rep(c("control","combination"),c(3,3)),
                   phenotype=rep(c("normal","treatment"),c(3,3))
                   )    

pann_col<-list(pcol_ann1,pcol_ann2,pcol_ann3,pcol_ann4,pcol_ann5)

#########################################################################

        column annotations in complexheatmap

#########################################################################
xcol_ann1 = HeatmapAnnotation(sample=rep(c("RNA_miRaPDL1","RNA_EaPDL1"),c(4,4)), 
                              phenotype=rep(c("trement","normal"),c(4,4)),
                              col = list(sample = c("RNA_miRaPDL1"="red", "RNA_EaPDL1" = "royalblue"),
                              phenotype=c("trement"="green","normal"="blue")),    
                               annotation_name_side = "left"
                              )


xcol_ann2 = HeatmapAnnotation(sample=rep(c("atac_Eiso","atac_miRaPDL1"),c(3,3)), 
                               phenotype=rep(c("trement","normal"),c(3,3)),
                               col = list(sample = c("atac_Eiso"="red", "atac_miRaPDL1" = "royalblue"),
                               phenotype=c("trement"="green","normal"="blue")),    
                               annotation_name_side = "left"
                              )

xcol_ann3 = HeatmapAnnotation(condition=rep(c("RNA2_Jurk.NS","RNA2_Jurk.48h"),c(3,3)), 
                            phenotype=rep(c("normal","trement"),c(3,3)),
                           col = list(condition = c("RNA2_Jurk.NS"="red", "RNA2_Jurk.48h" = "royalblue"),
                             phenotype=c("normal"="green","trement"="blue")),    
                               annotation_name_side = "left"
                              )


xcol_ann4 = HeatmapAnnotation(sample=rep(c("sgRNA_Low","sgRNA_High"),c(4,4)), 
                            phenotype=rep(c("trement","normal"),c(4,4)),
                           col = list(sample = c("sgRNA_Low"="red", "sgRNA_High" = "royalblue"),
                                     phenotype=c("trement"="green","normal"="blue")),    
                               annotation_name_side = "left"
                              )


xcol_ann5 = HeatmapAnnotation(sample=rep(c("NS_control","NS_combination"),c(3,3)), 
                            phenotype=rep(c("normal","treatment"),c(3,3)),
                           col = list(sample = c("NS_control"="red", "NS_combination" = "royalblue"),
                                     phenotype=c("normal"="green","treatment"="blue")),    
                               annotation_name_side = "left"
                              )

xann_col<-list(xcol_ann1,xcol_ann2,xcol_ann3,xcol_ann4,xcol_ann5)

#####################################################################################################

          row annotation in pheatmap

#####################################################################################################

prow_ann1=NULL
prow_ann2<-c("Annotation","GeneType")
prow_ann3=NULL
prow_ann4<-"class"
prow_ann5="Code_Class"
pann_row=list(prow_ann1,prow_ann2,prow_ann3,prow_ann4,prow_ann5)

#####################################################################################################

          row annotation in complexheatmap

#####################################################################################################

xrow_ann1=NULL
xrow_ann2=list(class=list(c("Annotation","GeneType"),c("X1:anno","X2:GeneType")),phenotype=c("Distance_to_TSS","Length"))
xrow_ann3=list(class=list("anno","X1:Annotation"),phenotype=NULL)
xrow_ann4=list(class=list("class","X1:class"),phenotype=NULL)
xrow_ann5=list(class=list("Code_Class","X1:Code_Class"),phenotype=NULL)


xann_row=list(xrow_ann1,xrow_ann2,xrow_ann3,xrow_ann4,xrow_ann5)


lv<-c("RNA","atacseq","polya","sgRNA","RNA")

myHeatmap1<-re("myheatmap",5)

myHeatmap2<-rep("myheatmap2",5) 
pHeatmap<-rep("pheatmap",5)

xHeatmap<-rep("complexheatmap",5)

Normal<-rep("deseq2",5)

f1le1<-"RNA_seq"
f1le2<-"atac_seq_isoform"
f1le3<-"RNA_seq_inform"
f1le4<-"CRISPR_seq"
f1le5<-"NanoString"

file<-list(f1le1,f1le2,f1le3,f1le4,f1le5)

nbbttest(seq_count=seq_count,
nci=nci,
sample1=s1,
sample2=s2,
colors=colr,
pcolor=pcolr,
sides="both",
comparison=comparison,
tree="both",
colclass=colclass,
rowclass=rowclass, 
annotation_row=xann_row,
annotation_col=xann_col,
padjust_methods="fdr",
heatmap=xHeatmap,
normal=Normal,
levels=lv,
path=Path,
fname=file,
wth= c(25,30),
hth=c(30,45)
)

```
#########################################################################################

             All types of sequence data at gene level
             
#########################################################################################


```r
library(ComplexHeatmap)
library(pheatmap)
library(heatmap.2)

data(RNA_data)
data(atac_data)
data(jkttcell)
data(sgRNA)
data(NanoString)

jkttcell2 <- jkttcell[1:100, ]
Path <- tempdir()

comp1 <- c("miRaPDL1", "EaPDL1")
comp2 <- c("Eiso", "miRaPDL1")
comp3 <- c("Jurk_NS", "Jurk_48h")
comp4 <- c("Low", "High")
comp5 <- c("control", "combination")
comparison <- list(comp1, comp2, comp3, comp4, comp5)

seq_count <- list(RNA_data, atac_data, jkttcell2, sgRNA, NanoString)
nci <- c(2, 17, 7, 3, 3)
sample1 <- c(4, 3, 3, 4, 3)
sample2 <- c(4, 3, 3, 4, 3)

clclass1 <- rep(c("blue", "red"), c(4, 4))
clclass2 <- rep(c("blue", "red"), c(3, 3))
clclass3 <- rep(c("blue", "red"), c(3, 3))
clclass4 <- rep(c("blue", "red"), c(4, 4))
clclass5 <- rep(c("blue", "red"), c(3, 3))
colclass <- list(clclass1, clclass2, clclass3, clclass4, clclass5)

rwclass1 <- NULL
rwclass2 <- "Annotation"
rwclass3 <- "anno"
rwclass4 <- "class"
rwclass5 <- NULL
rowclass <- list(rwclass1, rwclass2, rwclass3, rwclass4, rwclass5)

pcol_ann1 <- data.frame(condition = rep(c("miRaPDL1", "EaPDL1"), c(4, 4)),
                        phenotype = rep(c("treatment", "normal"), c(4, 4)))                   
pcol_ann2 <- data.frame(condition = rep(c("Eiso", "miRaPDL1"), c(3, 3)),
                        phenotype = rep(c("treatment", "normal"), c(3, 3)))   
pcol_ann3 <- data.frame(condition = rep(c("Jurk.NS", "Jurk.48h"), c(3, 3)),
                        phenotype = rep(c("normal", "treatment"), c(3, 3)))  
pcol_ann4 <- data.frame(group = rep(c("Low", "High"), c(4, 4)),
                        phenotype = rep(c("treatment", "normal"), c(4, 4))) 
pcol_ann5 <- data.frame(sample = rep(c("NS_control", "NS_combination"), c(3,3)),
                        phenotype = rep(c("normal", "treatment"), c(3, 3)))
annotation_col <- list(pcol_ann1, pcol_ann2, pcol_ann3, pcol_ann4, pcol_ann5)

# Setup empty/NULL row annotations for the 5 datasets
ann_row <- list(NULL, NULL, NULL, NULL, NULL)

Path <- tempdir() # Safe path for package example testing execution

lv <- c("RNA", "atac.gene", "polya.gene", "sgRNA.gene", "RNA")

myHeatmap  <- rep("myheatmap", 5)
myHeatmap2 <- rep("myheatmap2", 5)
pHeatmap   <- rep("pheatmap", 5)
xHeatmap   <- rep("complexheatmap", 5)

file1 <- "RNA_seq"
file2 <- "atac_seq_gene"
file3 <- "RNA_seq_gene"
file4 <- "CRISPR_seq_gene"
file5 <- "NanoString"
fname <- list(file1, file2, file3, file4, file5)

Normal <- rep("DESeq2", 5)
pcolor <- c("blue", "white", "red")

# Main wrapper function execution showcase
nbbttest(
  seq_count = seq_count,
  nci = nci,
  sample1 = sample1,
  sample2 = sample2,
  colors = "bluered",
  pcolor = pcolor,
  sides = "both",
  comparison = comparison,
  tree = "both",
  colclass = colclass,
  rowclass = rowclass, 
  annotation_row = ann_row, 
  annotation_col = annotation_col,
  padjust_methods = "fdr",
  heatmap = pHeatmap,
  normal = Normal,
  levels = lv,
  path = Path,
  filename = fname,
  wth = 25,
  hth = 30
)
```

## Annotation

Alternative splicing can occur across 3' UTRs, 5' UTRs, exons, and introns within a gene when RNA-seq reads are mapped to a reference genome. For example, reads from human samples aligned to the human reference genome (`GRCh38`) using tools such as **HTSeq**, **SplAdder**, **rMATS**, or **Cufflinks** identify alternative splicing events, but often do not map these features back to gene annotations automatically. 

**NBBttest** provides the `annotat()` function to annotate genomic features with their corresponding genes, exons, or isoforms:

```r
data(DDX39_100)
data(gtfa)

DDX39_30 <- annotat(infile = DDX39_100, mfile = gtfa, type = "gene")
```

## Heatmaps for Differential Expression, Splicing, or CRISPR Screening

`nbbttest()` supports four visualization engines for generating clustered heatmaps: **`myheatmap`**, **`myheatmap2`**, **`pheatmap`**, and **`complexheatmap`**.

### 1. `myheatmap`
`myheatmap` standardizes expression values using row $z$-scores and renders clustered heatmaps via `heatmap.2` to visualize differentially expressed genes or isoforms detected by `mbetattest()`.

![Figure 4. Heatmap made with z-scores for differential expression of poly(A) RNA isoforms between stimulated and non-stimulated cells.](https://user-images.githubusercontent.com/14003650/185808658-ccad6681-be28-4f70-ae39-7c5b44fc4693.png)

**Figure 4.** Heatmap generated using row $z$-scores showing differential expression of poly(A) RNA isoforms between stimulated (`Jurk.48h`) and non-stimulated (`Jurk.NS`) Jurkat T-cells.

---

### 2. `myheatmap2`
`myheatmap2` filters selected genes or isoforms and normalizes values using **row $n$-scores**. Unlike $z$-scores (which follow a standard normal distribution with $\text{mean} = 0$ and $\text{variance} = 1$ per row), $n$-scores scale each row to share the same maximum value, highlighting magnitude differences across conditions with multi-color gradients. 

`myheatmap2` also offers flexible options for color palettes, distance metrics, clustering methods, and axis label angles, and can combine multiple datasets in two ways:
* **Shared features (rows):** Datasets with matching row names are placed side-by-side across columns, separated by blank spacer columns labeled with each dataset's name.
* **Shared samples (columns):** Datasets with matching column names are stacked vertically across rows, separated by blank spacer rows labeled with custom or dataset names.

![Figure 5. Heatmap made with n-scores for differential expression of poly(A) RNA isoforms between stimulated and non-stimulated cells.](https://user-images.githubusercontent.com/14003650/185811378-9af27083-16ef-4a47-937a-4af62d309caa.png)

**Figure 5.** Heatmap generated using row $n$-scores showing differential expression of poly(A) RNA isoforms between stimulated (`Jurk.48h`) and non-stimulated (`Jurk.NS`) Jurkat T-cells.

---

### 3. `pheatmap`
`pheatmap` adds clean color-coded annotation tracks along columns (e.g., experimental conditions such as `AP+HS` vs. `Control`) and/or rows (e.g., `Up` vs. `Down` regulated gene clusters).

<img width="800" alt="RNA_seq2_new_AP+HS_Control_NBBttest_pheatmap" src="https://github.com/user-attachments/assets/8ebf1fff-079a-4a60-b95f-74dffae319e3" />

**Figure 6.** Clustered heatmap generated with `pheatmap` showing 12,823 differentially expressed genes with sample group and direction-of-change annotations.

---

### 4. `complexheatmap`
`complexheatmap` supports rich, multi-dimensional column and row annotations—such as genomic feature annotations (exon, intron, promoter-TSS), gene biotypes, distance to TSS, and feature length—alongside clustered expression profiles.

<img width="800" alt="atac_seq_isoform_Eiso_miRaPDL1_atacseq_NBBttest_ComplexHeatmap" src="https://github.com/user-attachments/assets/146d694f-9b2b-4772-b6e7-04109d835527" />

**Figure 7.** Multi-panel heatmap generated with `ComplexHeatmap` combining expression profiles with multi-track genomic and sample annotations.

## `NBBplot`: Exon Structure & Expression Visualization

**NBBttest** includes `NBBplot()` to visualize both the exon-level expression profiles across replicates in two conditions and the underlying genomic exon map (in base pairs) for a target gene.

```r
data(exondata)

NBBplot(res = exondata, gene = "H2-DMb1", nci = 9, na = 3, nb = 3, C1 = "WT", C2 = "KO")
```

![Figure 8. Exon-level expression and genomic exon map for H2-DMb1 comparing WT and KO conditions.](https://user-images.githubusercontent.com/14003650/185812883-404f75c2-c07c-4ac0-8496-0af0e1f9ecbd.png)

**Figure 8.** Exon-level expression counts (top) and genomic exon coordinates (bottom) for the *H2-DMb1* gene comparing wild-type (`WT`, blue) and knockout (`KO`, red) replicates.
