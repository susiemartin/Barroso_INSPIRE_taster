# Gene-Hunting Treasure Hunt: Investigating *G6PD* and HbA1c

## Overview

Step into the role of a genetic detective!

In this gene-hunting treasure hunt, you will explore real genetic data to investigate whether variants in the *G6PD* gene influence blood glucose regulation or whether they affect HbA1c measurements independently of glucose levels.

Using publicly available genome-wide association study (GWAS) summary statistics from:

>The Trans-Ancestral Genomic Architecture of Glycaemic Traits, Ji Chen et al. Nature Genetics (2021) PUBMED: 34059833; PMC: 7610958; DOI: 10.1038/s41588-021-00852-9

and the Posit Cloud platform, you will:

- Explore GWAS summary statistics
- Identify genetic signals near *G6PD*
- Create visualisations in R
- Compare HbA1c and fasting glucose associations
- Investigate differences across ancestry groups
- Compare your findings with published literature and the GWAS Catalog

At the end of the session, you will present your discoveries to the lab.

---

## Learning Objectives

By completing this project, you will:

- Understand the basics of genome-wide association studies (GWAS)
- Learn how genetic variants are represented in summary statistics
- Use R to analyse and visualise large genetic datasets
- Investigate genetic influences on clinically important biomarkers
- Interpret differences across ancestry groups
- Compare findings with published scientific evidence

---

## Background

### What is HbA1c?

HbA1c is a blood test used to:

- Monitor diabetes
- Assess long-term glucose exposure
- Help diagnose type 2 diabetes

Most genetic variants associated with HbA1c influence glucose metabolism.

However, some variants affect red blood cell biology instead.

One important example is *G6PD*, a gene involved in red blood cell function.

---

## Research Question

### Does *G6PD* affect:

- HbA1c?
- Blood glucose?
- Both?

And does this relationship differ between ancestry groups?

---

# Before the taster session

You will need to register for Cloud Free (the free option) on Posit Cloud

https://posit.cloud

## Loading and using RStudio

*Instructions adapted from Green, H.D., 'Doctors as Data Scientists', https://github.com/hdg204/DoctorsAsDataScientists*

We will be using the R programming language through a piece of software called RStudio, hosted on a website called Posit Cloud, which is free to use. R is used widely for data analyses and statistics in medical research and it is free to download and very flexible in what you can use it for. In comparison to using something like Excel, R is better able to work with 100,000s of records, is easier to automate and can easily allow steps in your analyses to be shared with others.

On the website https://posit.cloud, create a new RStudio project called Barroso Taster Session. This project is where you will be running the workshop commands, and saving your work.

1. Select “New RStudio Project” from the menu:

2. You will get a message saying “Deploying project”

3. Once the project has been created, you will see the main RStudio interface.

## Command line vs script window

4. First, create a new "R script" file.

Your window should now contain the script editor in the top-left panel and the console in the bottom-left panel.

There are two ways to run code in R. The script window (top-left box) allows you to write and save multiple lines of code to be executed in one batch. The console (bottom-left box) is useful for experimenting with code if you're not sure it will work. Put all of your answers in the script window so you can save a file called taster.R with this session's code.

## Simple commands

5. You can use R like a calculator.

To check R is running properly, in the console, type the following and press enter:

```r
40+30
```

6. Try doing the same in the script window. What happens?

7. To run the command in the script window, click at the end of the line and then click the “Run” icon.

# Part 1: Load the Data

## Packages

When you load up R, you don't typically get any specialist functions to use. To load the data and do anything interesting with it, we need three packages, which first need to be installed. The qqman package is very common in genetics and contains a lot of useful functions for visualising data. The others are used for accessing and reading the file.
```r
install.packages("data.table")
install.packages("R.utils")
install.packages("qqman")
```
A load of red text appears, just ignore it. Then, once the packages are installed, they need to be loaded.
```r
library(data.table)
library(R.utils)
library(qqman)
```
Now we have our packages loaded, we can read in the GWAS summary statistics data. I've stored this in the GitHub repository along with these instructions. Let's start with using the African-American (AA) ancestry data for HbA1c:

```r
haafile <- "https://raw.githubusercontent.com/susiemartin/Barroso_INSPIRE_taster/refs/heads/main/MAGIC1000G_HbA1c_AA_chrX.tsv.gz"
haadata <- fread(haafile)
```

As GWAS summary statistics are generally VERY LARGE datasets (think 30 million genetic variants, totaling 30+GB!), the provided data has been filtered to chromosome X only (where the *G6PD* gene is located). The complete datasets are publicly available at https://www.magicinvestigators.org/downloads/index.html.

Inspect the dataset:

```r
head(haadata)
```

### Questions
<details> 
<summary>Q1. How many variants are present?  </summary>
627,535
</details>
<details> 
<summary>Q2. What columns describe the effect size?</summary>
beta
</details>
<details> 
<summary>Q3. What column contains the P-value?</summary>
p_value
</details>

---

# Part 2: Locate *G6PD*

As previously mentioned, the *G6PD* gene is located on chromosome X. The data has already been filtered to this chromosome, but can be made even smaller by keeping only variants within a certain distance of the gene. For this, we need to know the base pair position of the gene on the chromosome.

```r
g6pd_pos <- 154531390
```

Create a dataset containing variants within ±1Mb (1 million base pairs) of *G6PD*.

```r
haadata <- afrdata[afrdata$base_pair_location > (g6pd_pos - 1000000) & afrdata$base_pair_location < (g6pd_pos + 1000000),]
```

Check how many variants were identified:

```r
nrow(g6pd_region)
```

### Questions

1. Which variant has the smallest P-value? Hint: Use the R function
```r
min()
```
2. What is its effect size?
3. Is the effect positive or negative?

---

# Part 3: Visualise the Signal

Create a Manhattan plot.

```r
lead_snp <- haadata$variant[which.min(haadata$p_value)]
haadata$CHR <- 23
manhattan(
  haadata,
  chr = "CHR",
  bp = "base_pair_location",
  p = "p_value",
  snp = "variant",
  main = "Manhattan plot for HbA1c in African Americans",
  highlight = lead_snp,
  genomewideline = TRUE,
  suggestiveline = TRUE,
  col = "steelblue4"
)
```

### Questions

1. Can you see a clear association peak?
2. Where is the strongest signal?
3. What does a larger -log10(P) value mean?

---

# Part 4: Compare HbA1c and Glucose

Load fasting glucose summary statistics for African American ancestry.

```r
gaafile <- "https://raw.githubusercontent.com/susiemartin/Barroso_INSPIRE_taster/main/MAGIC1000G_FG_AA_chrX.tsv.gz"
gaadata <- fread(gaafile)
```

Run parts 2-3 with this data. What is the association for the SNP found for HbA1c above? extracting the top *G6PD*-associated variant from both datasets.

Create a comparison table.

```r
comparison <- tibble(
 Trait = c("HbA1c","Glucose"),
 Beta = c(hba1c_beta,
          glucose_beta),
 P = c(hba1c_p,
       glucose_p)
)

comparison
```

### Questions

1. Is *G6PD* associated with HbA1c?
2. Is *G6PD* associated with glucose?
3. What does this suggest biologically?

---

# Part 5: Compare Across Ancestries

Wheeler et al. (2017) analysed multiple ancestry groups. Repeat parts 2-4 using the HbA1c and fasting glucose data provided for European ancestry group (EUR).

If you have time, also look at the other provided ancestry groups:
* EAS - East Asians
* HISP - Hispanics

Create a plot showing the effect size in different populations.

```r
ggplot(ancestry_results,
       aes(x = ancestry,
           y = beta,
           fill = ancestry)) +
 geom_col() +
 theme_minimal()
```

### Questions

1. Which ancestry group has the largest effect?
2. Which has the smallest effect?
3. Why might the results differ between populations?

---

# Part 6: Investigate the Literature

Using:

- GWAS Catalog
- Open Targets Genetics
- Wheeler E et al. PLoS Medicine (2017) 14:e1002383

determine:

### Questions

1. Has *G6PD* previously been associated with HbA1c?
2. Has it been associated with type 2 diabetes?
3. Do your results agree with the published findings?

---

# Biological Interpretation

Consider the following:

### Scenario A

*G6PD* influences glucose directly.

You would expect:

- HbA1c association
- Glucose association

### Scenario B

*G6PD* influences red blood cell biology.

You would expect:

- Strong HbA1c association
- Weak or absent glucose association

### Question

Which explanation is more consistent with your findings?

---

# Bonus Challenge

Research:

- G6PD deficiency
- Red blood cell lifespan
- HbA1c measurement

### Discussion

If a genetic variant lowers HbA1c without lowering glucose, how might this affect diabetes diagnosis?

Should clinicians rely solely on HbA1c in populations where G6PD deficiency is common?

---

# Deliverable

Prepare a short presentation (3–5 minutes) containing:

* Slide 1 - Background and hypothesis

* Slide 2 - Manhattan plot (N.B. you can export plots as shown below)
IMAGE

* Slide 3 - Lead SNP and comparison of results for HbA1c versus glucose

* Slide 4 - Comparison across ancestries

* Slide 5 - Biological interpretation and conclusions

---

# Expected Conclusion

Students should discover that genetic variation near *G6PD* shows a strong association with HbA1c but often has little or no effect on glucose levels.

This suggests that *G6PD* primarily influences HbA1c through changes in red blood cell biology rather than through glucose regulation itself.

This project demonstrates how genetics can influence clinical biomarkers and highlights important considerations for precision medicine and diabetes diagnosis.
