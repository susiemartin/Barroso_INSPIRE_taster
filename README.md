# Gene-Hunting Treasure Hunt: Investigating G6PD and HbA1c

## Overview

Step into the role of a genetic detective!

In this gene-hunting treasure hunt, you will explore real genetic data to investigate whether variants in the **G6PD** gene influence blood glucose regulation or whether they affect **HbA1c measurements independently of glucose levels**.

Using publicly available genome-wide association study (GWAS) summary statistics from:

> Impact of common genetic determinants of Hemoglobin A1c on type 2 diabetes risk and diagnosis in ancestrally diverse populations: A transethnic genome-wide meta-analysis.

Wheeler E et al.

PLoS medicine 2017;14;9;e1002383

PUBMED: 28898252; PMC: 5595282; DOI: 10.1371/journal.pmed.1002383

and the free **Posit Cloud** platform, you will:

- Explore GWAS summary statistics
- Identify genetic signals near G6PD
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

One important example is **G6PD**, a gene involved in red blood cell function.

---

## Research Question

### Does G6PD affect:

- HbA1c?
- Blood glucose?
- Both?

And does this relationship differ between ancestry groups?

---

# Before the taster session

You will need to register for the free option on Posit Cloud

https://posit.cloud

We will be using the R programming language through a piece of software called RStudio, hosted on a website called Posit Cloud, which is free to use. R is used widely for data analyses and statistics in medical research and it is free to download and very flexible in what you can use it for. In comparison to using something like Excel, R is better able to work with 100,000s of records, is easier to automate and can easily allow steps in your analyses to be shared with others.

## Loading and using RStudio

* Instructions derived from Green, H.D., 'Doctors as Data Scientists', https://github.com/hdg204/DoctorsAsDataScientists

On the website https://posit.cloud, create a new RStudio project called Barroso Taster Session. This project is where you will be running the workshop commands, and saving your work.

    Select “New RStudio Project” from the menu:

image

    You will get a message saying “Deploying project”

    You will see the following window – image

Command line vs script window

    First, create a new "R script" file.

image

Your window should now look something like this.

image

There are two ways to run code in R. The script window (top left bit) allows you to write and save multiple lines of code to be executed in one batch. The console (bottom left bit) is useful for experimenting with code if you're not sure it will work. Put all of your answers in the script window so you can save a file called week1.R with this session's code.
Simple commands

    You can use R like a calculator.

To check R is running properly, in the console, type the following and press enter:

40+30

    Try doing the same in the script window. What happens?

    To run the command in the script window, click at the end of the line and then click the “Run” icon

# Part 1: Load the Data

Open Posit Cloud and create a new project.

Load the required packages:

```r
library(tidyverse)
```

Load the GWAS summary statistics:

```r
afrfile <- "https://raw.githubusercontent.com/susiemartin/Barroso_INSPIRE_taster/refs/heads/main/HbA1c_METAL_AfricanAmerican_updatedSept2018_chr23.txt"
afrdata <- read.csv(afrfile)
```

Inspect the dataset:

```r
glimpse(hba1c)

head(hba1c)
```

### Questions

1. How many variants are present?
2. What columns describe the effect size?
3. What column contains the P-value?

---

# Part 2: Locate G6PD

The G6PD gene is located on chromosome X.

```r
g6pd_chr <- "X"

g6pd_pos <- 154531390
```

Create a dataset containing variants within ±1 Mb of G6PD.

```r
g6pd_region <- hba1c %>%
 filter(CHR == "X") %>%
 filter(BP > g6pd_pos - 1000000,
        BP < g6pd_pos + 1000000)
```

Check how many variants were identified:

```r
nrow(g6pd_region)
```

### Questions

1. Which variant has the smallest P-value?
2. What is its effect size?
3. Is the effect positive or negative?

---

# Part 3: Visualise the Signal

Create a regional association plot.

```r
ggplot(g6pd_region,
       aes(x = BP,
           y = -log10(P))) +
 geom_point() +
 theme_minimal() +
 labs(
   title = "Association signal near G6PD",
   x = "Chromosome X position",
   y = "-log10(P)"
 )
```

### Questions

1. Can you see a clear association peak?
2. Where is the strongest signal?
3. What does a larger -log10(P) value mean?

---

# Part 4: Compare HbA1c and Glucose

Load fasting glucose summary statistics.

```r
glucose <- read_tsv("glucose_summary_stats.txt")
```

Extract the top G6PD-associated variant from both datasets.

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

1. Is G6PD associated with HbA1c?
2. Is G6PD associated with glucose?
3. What does this suggest biologically?

---

# Part 5: Compare Across Ancestries

Wheeler et al. analysed multiple ancestry groups.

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
- Wheeler et al. (2017)

determine:

### Questions

1. Has G6PD previously been associated with HbA1c?
2. Has it been associated with type 2 diabetes?
3. Do your results agree with the published findings?

---

# Biological Interpretation

Consider the following:

### Scenario A

G6PD influences glucose directly.

You would expect:

- HbA1c association
- Glucose association

### Scenario B

G6PD influences red blood cell biology.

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

## Slide 1

Background and hypothesis

## Slide 2

Regional association plot

## Slide 3

HbA1c versus glucose comparison

## Slide 4

Comparison across ancestries

## Slide 5

Biological interpretation and conclusions

---

# Expected Conclusion

Students should discover that genetic variation near **G6PD** shows a strong association with **HbA1c** but often has little or no effect on **glucose levels**.

This suggests that G6PD primarily influences HbA1c through changes in red blood cell biology rather than through glucose regulation itself.

This project demonstrates how genetics can influence clinical biomarkers and highlights important considerations for precision medicine and diabetes diagnosis.
