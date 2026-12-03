# Gene-Hunting Treasure Hunt: Investigating the *G6PD* gene and HbA1c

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

At the end of the session, you can present your discoveries to the lab (ideas for slides are at the end of this readme!)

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

One important example is *G6PD*, a gene on the X chromosome. Mutations in this gene cause G6PD deficiency, an inherited condition that can lead to haemolytic anemia when triggered.

---

## Research Question

Does *G6PD* affect:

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

![alt text](https://github.com/susiemartin/Barroso_INSPIRE_taster/blob/main/images/posit_1.png)

3. You will get a message saying “Deploying Project”

4. Once the project has been created, you will see the main RStudio interface.

## Command line vs script window

4. First, create a new "R script" file.


![alt text](https://github.com/susiemartin/Barroso_INSPIRE_taster/blob/main/images/posit_2.png)

Your window should now look something like this:


![alt text](https://github.com/susiemartin/Barroso_INSPIRE_taster/blob/main/images/posit_3.png)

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

It is handy to give your R objects meaningful names (e.g. here we're using haadata to indicate its <ins>H</ins>bA1c data for African Americans (<ins>AA</ins>). Your environment should now look like this:


![alt text](https://github.com/susiemartin/Barroso_INSPIRE_taster/blob/main/images/posit_4.png)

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

# Part 2: Identify the Lead HbA1c SNP

In a GWAS, the first step is to identify the variant with the strongest statistical evidence for association with the trait.

Find the SNP with the smallest P-value in the dataset.

Hint: to find the row number containing this variant use

```r
which.min(haadata$p_value)
```

You may find it useful to save the result for use later:

```r
lead_snp <- haadata$variant[which.min(haadata$p_value)]

lead_snp
```

You can also extract all information about the lead SNP:

```r
haadata[which.min(haadata$p_value),]
```

### Questions

<details>
<summary>Q4. Which variant has the smallest P-value?</summary>

rs1050828

</details>

<details>
<summary>Q5. What is its effect size (beta)?</summary>

-0.307

</details>

<details>
<summary>Q6. Is the effect positive or negative?</summary>

Negative

</details>

<details>
<summary>Q7. On which chromosome and at what position is the lead SNP located?</summary>

Chromosome X, position 153764217

</details>

---

# Part 3: Is the Lead SNP Near *G6PD*?

Now investigate whether the lead SNP might influence *G6PD*.

The *G6PD* gene is located on chromosome X at approximately:

```r
g6pd_pos <- 154531390
```

Calculate the distance between the lead SNP and *G6PD*.

You can compare their positions manually, or use R.

```r
lead_pos <- haadata$base_pair_location[which.min(haadata$p_value)]

lead_pos - g6pd_pos
```

Next, create a smaller dataset containing variants within ±1 Mb (1 million base pairs) of *G6PD*.

```r
g6pd_region <- haadata[
  haadata$base_pair_location > (g6pd_pos - 1000000) &
  haadata$base_pair_location < (g6pd_pos + 1000000),
]
```

Check how many variants remain:

```r
nrow(g6pd_region)
```

### Questions

<details>
<summary>Q8. Does the lead SNP fall within ±1 Mb of *G6PD*?</summary>

Yes

</details>

<details>
<summary>Q9. How many variants remain after filtering?</summary>

3,699

</details>

<details>
<summary>Q10. Based on the location of the lead SNP, do you think *G6PD* might be the gene responsible for the association? Why or why not? (Hint: You can search for the SNP on the dbSNP database at https://www.ncbi.nlm.nih.gov/snp/)</summary>

Yes - it is nearby and *G6PD* is listed as its gene on dbSNP.

</details>

---

# Part 4: Visualise the Signal

A Manhattan plot is one of the most common ways to visualise the results of a GWAS. Each dot represents a SNP.

The x-axis shows the position of each variant along the chromosome.
The y-axis shows the strength of evidence for association with the trait, measured as −log10(P-value).

Let's create a Manhattan plot for these GWAS results along the X chromosome. This function requires that the X chromosome is labelled numerically (so chromosome 23) - so let's add a column for that first.

```r
haadata$CHR <- 23
manhattan(
  haadata,
  chr = "CHR",
  bp = "base_pair_location",
  p = "p_value",
  snp = "variant",
  main = "Manhattan Plot for HbA1c in African Americans",
  highlight = lead_snp
)
```
Above, you can change the title ('main') to something meaningful. The blue and red horizontal lines on the plot represent suggestive and genome-wide (p=5E-8) significance levels respectively, where the latter is the standard threshold for genome-wide statistical significance.

### Questions

<details>
<summary>Q11. Can you see a clear association peak?</summary>

Yes

</details>

<details>
<summary>Q12. What does a larger -log10(P) value mean?</summary>

Stronger evidence that the variant is associated with the trait.

</details>

<details>
<summary>Q13. Does the highlighted lead SNP correspond to the association peak?</summary>

Yes

</details>

---

# Part 5: Compare HbA1c and Fasting Glucose

Load fasting glucose summary statistics for African-American ancestry.

```r
gaafile <- "https://raw.githubusercontent.com/susiemartin/Barroso_INSPIRE_taster/refs/heads/main/MAGIC1000G_FG_AA_chrX.tsv.gz"

gaadata <- fread(gaafile)
```

Find the lead SNP for HbA1c you identified in Part 2 (lead_snp) in the fasting glucose dataset and compare the results.

The following code extracts the corresponding row:

```r
glucose_result <- gaadata[
  gaadata$variant == lead_snp,
]

glucose_result
```

Create a comparison table containing the effect sizes (beta) and p-values for this variant for HbA1c and fasting glucose. You can do this manually or in R.

### Questions

<details>
<summary>Q14. Is the lead SNP significantly associated with HbA1c?</summary>

Yes

</details>

<details>
<summary>Q15. Is the same SNP significantly associated with fasting glucose?</summary>

No

</details>

<details>
<summary>Q16. Which trait shows the stronger association?</summary>

HbA1c

</details>

<details>
<summary>Q17. What does this suggest about how the G6PD gene influences HbA1c?</summary>

It does not influence glucose metabolism, so may affect HbA1c via red blood cell biology.

</details>

---

# Part 6: Compare Across Ancestries

Repeat Parts 2–5 using the European ancestry (EUR) datasets provided. You can read in the data as follows

```r
heurfile <- "https://raw.githubusercontent.com/susiemartin/Barroso_INSPIRE_taster/refs/heads/main/MAGIC1000G_HbA1c_EUR_chrX.tsv.gz"

heurdata <- fread(heurfile)

geurfile <- "https://raw.githubusercontent.com/susiemartin/Barroso_INSPIRE_taster/refs/heads/main/MAGIC1000G_FG_EUR_chrX.tsv.gz"

geurdata <- fread(geurfile)
```

Create a summary table (manually or in R) containing:

- Lead SNP
- Effect size
- P-value
- Allele frequency (if available) [the effect_allele_frequency column]

### Questions

<details>
<summary>Q18. Which ancestry group shows the largest effect on HbA1c?</summary>

African American (AA)

</details>

<details>
<summary>Q19. Which ancestry group shows the smallest effect?</summary>

European (EUR)

</details>

<details>
<summary>Q20. Why might the results differ between populations?</summary>

Prevalence of G6PD deficiency differs across ancestry groups.

</details>

---

# Part 7: Investigate the Literature

Using:

- GWAS Catalog
- Open Targets Genetics
- Wheeler, et al. "Impact of common genetic determinants of Hemoglobin A1c on type 2 diabetes risk and diagnosis in ancestrally diverse populations: A transethnic genome-wide meta-analysis." PLoS medicine 14.9 (2017): e1002383.

determine whether your findings match previously published results.

### Questions

<details>
<summary>Q21. Has the G6PD gene previously been associated with HbA1c?</summary>

Yes

</details>

<details>
<summary>Q22. Do your results agree with the published literature?</summary>

Yes

</details>

---

# Biological Interpretation

### Scenario A

*G6PD* influences glucose directly.

Expected findings:

- HbA1c association
- Glucose association

### Scenario B

*G6PD* influences red blood cell biology.

Expected findings:

- Strong HbA1c association
- Weak or absent glucose association

### Question

<details>
<summary>Q23. Which biological explanation is most consistent with your findings?</summary>

Scenario B

</details>

---

# Bonus Challenge

Research:

- G6PD deficiency
- Red blood cell lifespan
- HbA1c measurement

If time allows, investigate and compare your results with other ancestry groups using the data provided for:

- EAS (East Asian) [files MAGIC1000G_*_EAS_chrX.tsv.gz]
- HISP (Hispanic) [files MAGIC1000G_*_HISP_chrX.tsv.gz]

### Discussion

If a genetic variant lowers HbA1c without lowering glucose, how might this affect diabetes diagnosis?

Should clinicians rely solely on HbA1c in populations where G6PD deficiency is common?

---

# Deliverable

Prepare a short presentation (3–5 minutes) containing:

**Slide 1** - Background and hypothesis

**Slide 2** - Manhattan plot. Hint: you can export plots made in R as follows:

![alt text](https://github.com/susiemartin/Barroso_INSPIRE_taster/blob/main/images/posit_5.png)

**Slide 3** - Lead SNP and HbA1c versus glucose comparison

**Slide 4** - Comparison across ancestries

**Slide 5** - Biological interpretation and conclusions
