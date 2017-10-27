Supplementary codes for "Amiri, S., Ivo, D. (2017). Information Theoretic Approach for Genome-Wide Association Study of Parkinson's Disease".

### Data Set
PPMI single nucleotide polymorphism (SNP) genotyping was done using Illumina Immunochip on 523 whole-blood extracted DNA samples collected according to the PPMI Research Biomarkers Laboratory Manual, see see IPDGC (2011). The Immunochip is an Illumina Infinium iSelect HD Custom Genotyping array containing 196,524 polymorphisms (718 small insertion deletions, 195,806 SNPs) designed to perform deep replication of major autoimmune and inflammatory diseases, and fine mapping of established GWAS significant loci. Included are 1,920 SNPs designed to replicate Parkinsons disease associated loci. Genotyping on Illumina Immunochip array relied on Illumina (Illumina, Inc. San Diego) protocol. The Genotyping Analysis Module within Genome Studio version 1.9.4 was used to analyze the data thresholding the call rate for sample inclusion at 95\%. Quality control of sample handling was determined by comparing the subjects sex reported by Coriell Institute for Medical Research with the genotypic sex estimated from X chromosome heterogeneity. X chromosome heterogeneity calculations were based on common SNPs from the International HapMap Project that had genotypes with missingness <5\% and Hardy-Weinberg equilibrium (HWE) p_values > 10^{-5}. Samples containing discrepancies between reported sex and genotypic estimated sex were excluded. 
Original data are accessible from www.ppmi-info.org/data. 


### Source of data :    
 Because of copyright, we can not publish original data. The updated data is accessible freely from www.ppmi-info.org/data. 
We prepared a synthetic data for training and demonstrating the library, they are not for research\citation. 

### library 
The source of library is stored in Github, to install the library, run the following codes 

 ```{r, echo = TRUE}
library(devtools)
install_github("saeidamiri1/mlgwsa")
``` 


### Convert data

The calculations in R on the numerical values is generally faster than the characteristic value and also take less storage space, hence we use {NA,1,2,3,4} instead {0,A,C,T,G}. Let the SNPexample be a matrix including the {A,C,T,G}  and unknown values of {0,I,D}, then they can be converted by the following codes, 
 ```{r, echo = TRUE}
SNPfemale<-CtN(SNPexample)
```


### Synthetic data

As mentioned earlier, the updated data is accessible freely from www.ppmi-info.org/data and we are not allowed to publish the original data. We created two datasets ```SNPgroupC``` and ```SNPgroupP``` for running the codes. Please replace ```SNPdatafemCO``` and ```SNPdatafemPD``` with  ```SNPgroupC``` and ```SNPgroupP``` in the following codes.  

### Feature selection via Information based criterion (IBC)

The informative variables via IBC can be obtained using the following codes, the library includes two synthetic data, ```SNPgroupC``` and ```SNPgroupP```, replace ```SNPdatafemCO``` and ```SNPdatafemPD``` and run them. 

 ```{r, echo = TRUE}
# load the data set
>data(SNPdatafemCO)
>data(SNPdatafemPD)

# Assign the label
>labfem<-c(rep("P",dim(SNPdatafemPD)[1]),rep("C",dim(SNPdatafemCO)[1]))

# Calculate the IBC for the Parkinson and Parkinson-free
>PDfe<-IBC(SNPdatafemPD)
>COfe<-IBC(SNPdatafemCO)

# Select variables with lower uncertainty for the Parkinson

> vsfeent1<-which(COfe>PDfe)
> length(vsfeent1)
[1] 141332

# calculate the dissimilarity of data on the informative variables
>dt1<-Distwhole(SNPdatafemPD,SNPdatafemCO,vsfeent1)
# calculate the dendrogram 
>hcdt1<-hclust(as.dist(dt1), method = "average", members = NULL)
>plot(hcdt1,label=labfem)
 ```

 <p><img src="https://github.com/saeidamiri1/generalfiles/blob/mlgwsa/hcen1.jpeg" alt="">

We can add more constraint,  
 ```{r, echo = TRUE}
> vsfeent2<-which(COfe/2>PDfe)
> length(vsfeent2)
[1] 40027

>dt2<-Distwhole(SNPdatafemPD,SNPdatafemCO,vsfeent2)
>hcdt2<-hclust(as.dist(dt2), method = "average", members = NULL)
>plot(hcdt2,label=labfem)
```

<p><img src="https://github.com/saeidamiri1/generalfiles/blob/mlgwsa/enhc.jpeg" alt="">

Plot the data on the increased scale 
 ```{r, echo = TRUE}
> hcdt2b<-hclust(as.dist(dt2/max(dt2)), method = "average", members = NULL)
> plot(hcdt2b,label=labfem)
```
<p><img src="https://github.com/saeidamiri1/generalfiles/blob/mlgwsa/hc1b.jpeg" alt="">


### High Frequent via  Bootstrap

To get HFb, one can run the following code, since it is time consuming, it is better to run the calculations in parallel 

 ```{r, echo = TRUE}
> nPD<-dim(SNPdatafemPD)[1]
> nCO<-dim(SNPdatafemCO)[1]
> 
> B<-500
> vsfeentR<-list()
> for(b in 1:B){
+     sxx1<-sort(unique(sample(nPD,nPD,replace=TRUE)))
+     sxx2<-sort(unique(sample(nCO,nCO,replace=TRUE)))
+     
+     SNPdatafemPDR<-SNPdatafemPD[ sxx1,]
+     SNPdatafemCOR<-SNPdatafemCO[ sxx2,]
+     PDfeR<-IBC(SNPdatafemPDR)
+     COfeR<-IBC(SNPdatafemCOR)
+     
+     vsfeentR[[b]]<-which(COfeR/2>PDfeR)
+ }


> Alpha<-0.80
> hfb<-HFB(vsfeentR,Alpha)
> length(hfb)
[1] 18543
> dt2<-Distwhole(SNPdatafemPD,SNPdatafemCO,hfb)
> hcdt2<-hclust(as.dist(dt2), method = "average", members = NULL)
> plot(hcdt2,label=labfem)
> plot(hcdt2,label=labfem,xlab="")

 ```

<p><img src="https://github.com/saeidamiri1/generalfiles/blob/mlgwsa/hcdt2.jpeg" alt="">


### Influential range. 
Influential Range is a subset of sequential informative variables and they can be parts of genes or chromosomes, the easiest way to find influential range is  exploring the sequential indices of informative variables,  plot the difference of sequential indices of informative variables. 

 ```{r, echo = TRUE}
ts.plot(diff(hfbs),xlab="diff", ylab="value")
 ```
The result is presented in the following figure. 

<p><img src="https://github.com/saeidamiri1/generalfiles/blob/mlgwsa/tshfbexample.jpeg" alt="">


One can put a constraint on the range to see the more clearly, for instance the following codes shows the range that the difference is not more than three. 

 ```{r, echo = TRUE}
hfbs3<-which(diff(hfbs)<3)+1
ts.plot(diff(hfbs[hfbs3]),xlab="diff", ylab="value")
 ```

<p><img src="https://github.com/saeidamiri1/generalfiles/blob/mlgwsa/tshfbexample3.jpeg" alt="">
