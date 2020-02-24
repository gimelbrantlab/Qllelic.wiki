## Overview

**Qllelic** is a set of R tools for quantification of allelic imbalance and differential allele-specific expression. For each sample, **Qllelic** compares data from two or more technical replicate RNA-seq libraries to calculate Quality Correction Constant (QCC) and then uses it to correct for allelic imbalance overdispersion.
**Qllelic** analysis starts with a table of allelic counts per gene, calculated from RNA-seq data using any analysis pipeline such as **[ASEReadCounter*](https://github.com/gimelbrantlab/ASEReadCounter_star)**.

To install this package in R: `devtools::install_github("gimelbrantlab/Qllelic")`

For quick start, see walk-throughs: 
* allelic imbalance calculation for [one sample](https://github.com/gimelbrantlab/Qllelic/wiki/Use-case-1:-One-biological-sample); 
* differential allelic imbalance for [two samples](https://github.com/gimelbrantlab/Qllelic/wiki/Use-case-2:-Differential-AI-analysis).

For detailed information see [documentation](https://github.com/gimelbrantlab/Qllelic/wiki/documentation/Qllelic_documentation.pdf). For context help in R session, you can use `?function` notation. 

For [software dependencies](https://github.com/gimelbrantlab/Qllelic/wiki/Software-dependencies) see the corresponding wiki page.

Detailed description of statistical analysis implemented in **Qllelic** can be found in: 
Mendelevich A.\*, Vinogradova S.\*, Gupta S., Mironov A., Sunyaev S., Gimelbrant A.  _"Unexpected variability of allelic imbalance estimates from RNA sequencing"_. [bioRxiv link](https://www.biorxiv.org/content/10.1101/2020.02.18.948323v1)

![pic](https://github.com/gimelbrantlab/Qllelic/wiki/img/ASEReadsCounterstar_Qllelic_flowchart.svg)

***

