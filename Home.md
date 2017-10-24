Welcome to the ```mlgwsa``` wiki!

### library 
The source of library is stored in Github, to install the library, run the following codes 

 ```{r, echo = TRUE}
library(devtools)
install_github("saeidamiri1/mlgwsa")
``` 

### Data Set
PPMI single nucleotide polymorphism (SNP) genotyping was done using Illumina Immunochip on 523 whole-blood extracted DNA samples collected according to the PPMI Research Biomarkers Laboratory Manual, see see IPDGC (2011). The Immunochip is an Illumina Infinium iSelect HD Custom Genotyping array containing 196,524 polymorphisms (718 small insertion deletions, 195,806 SNPs) designed to perform deep replication of major autoimmune and inflammatory diseases, and fine mapping of established GWAS significant loci. Included are 1,920 SNPs designed to replicate Parkinsons disease associated loci. Genotyping on Illumina Immunochip array relied on Illumina (Illumina, Inc. San Diego) protocol. The Genotyping Analysis Module within Genome Studio version 1.9.4 was used to analyze the data thresholding the call rate for sample inclusion at 95\%. Quality control of sample handling was determined by comparing the subjects sex reported by Coriell Institute for Medical Research with the genotypic sex estimated from X chromosome heterogeneity. X chromosome heterogeneity calculations were based on common SNPs from the International HapMap Project that had genotypes with missingness <5\% and Hardy-Weinberg equilibrium (HWE) p_values > 10^{-5}. Samples containing discrepancies between reported sex and genotypic estimated sex were excluded. 
Original data are accessible from www.ppmi-info.org/data. 


### Convert data

The calculations in R on the numerical values is generally faster than the characteristic value and also take less storage space, hence we use {NA,1,2,3,4} instead {0,A,C,T,G}, it can be done using the  following codes


 ```{r, echo = TRUE}
CN4<-function(XX0){
  XX1<-NULL
  XX1[XX0=='0'| XX0=='I'| XX0=='D' ]<-NA  
  XX1[XX0=='A']<-1
  XX1[XX0=='T']<-2
  XX1[XX0=='C']<-3
  XX1[XX0=='G']<-4
  return(XX1)
}

CTN2<-function(x){
  x<-t(x)
  data0<-matrix(,nrow=(dim(x)[1]), ncol=(dim(x)[2]))
  for(i in 1:(dim(x)[2])){
    data0[,i]<-CN4(x[,i])
  }
  t(data0)
}
```


The result is presented in the following figure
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

