# Measuring General Associations in Time Series: An Adaptation and Empirical Evaluation of the CODEC Coefficient in Determining Autoregressive Dynamics

On this GitHub we provide all the code and files used in the paper *Measuring General Associations in Time Series: An Adaptation and Empirical Evaluation of the CODEC Coefficient in Determining Autoregressive Dynamics* by Juan Pablo Montaño & Mario Arrieta-Prieto

## Abstract

<blockquote><sub> Identifying the maximum informative lag to include in an autoregressive model remains an open research problem due to the computational burden of treating it as a hyperparameter, especially in complex models. This study explores model-agnostic association measures, including Pearson, Spearman, Kendall, and an adaptation of the recently proposed conditional dependence coefficient (CODEC), together with Akaike’s and Bayesian information criteria, for guiding lag selection in time series. We adapt and implement the CODEC-based Feature Ordering by Conditional Independence (CODEC-FOCI) algorithm and evaluate its performance through extensive simulations across linear, nonlinear, stationary, nonstationary, seasonal, and heteroskedastic processes. Results show that CODEC is particularly competitive in nonlinear and nonstationary settings, especially with larger sample sizes, whereas Pearson and Spearman perform well for predominantly linear dependence structures, and Kendall shows the best overall performance among the association measures. Moreover, the proposed methodology consistently identifies informative lag structures directly from the original series, with differencing and seasonal decomposition generally providing no improvement and often degrading performance. Applications to benchmark datasets confirm that the detected lag structures are consistent with those reported in the literature. These findings highlight CODEC’s potential as a practical, model-free tool for exploratory autoregressive lag identification in time series analysis. </sub></blockquote>

## About this repository

This repository contains the following components:

### 📁 Folders

1.  **Results_sim:** Contains CSV files with the estimates obtained by each auto-association method. The folder is divided into two subfolders, *`Results_sim_B`* and *`Results_sim_C`*, which contains results from two independent runs of the same Monte Carlo simulation, differing only in the random seed. Each run includes $B=100$ simulations, for a total of $200$ ***Monte Carlo Simulations*** .
2.  **plots:** Stores all the plots and tables used in the article.

### 📄 R Scripts

4.  **Functions.R:** This file defines some functions that are used in the *`Simulation.R`* file.
5.  **Simulation.R**: Monte Carlo simulation. This code constructs each of the time series generating processes and implements the auto-association measures considered for estimating the autocorrelation parameter $p$. The results are saved in the *`Results_sim`* folder.
6.  **plots.R**: After running *Simulation.R*, this script generates the plots shown in the paper (output is saved in the *`plots`* folder).
7.  **Errors.R**: After running *Simulation.R*, or loading the results csv files, this script generates the error tables and plots shown in the paper, as well as some supplementary material (output is saved in the *`plots/errors`* folder).
8.  **Application_real_data.R**: As indicated by the file name, this script implements the FOCI algorithm to estimate the autoregressive order $p$ on considered benchmark datasets. These datasets are:
    - The annual number of sunspots between 1700 and 1988, available in the `datasets` R package.

    - The annual number of lynx specimens trapped in Canada between 1821 and 1934, available in the `datasets` R package.

    - The monthly number of an airline passengers between 1949 and 1960, available in `datasets` R package.

    - The daily minimum temperatures in Melbourne, Australia, 1981-1990, originally provided by the Australian Bureau of Meteorology and publicly available through the Machine Learning Datasets repository of [jbrownlee](https://github.com/jbrownlee/Datasets) user.

> [!NOTE]
>
> - In case you wanna cite this GitHub, please use the same citation of the paper.
<blockquote><sub> Montaño Díaz, J. P., & Arrieta-Prieto, M. E. (2026). Measuring general associations in time series: an adaptation and empirical evaluation of the CODEC coefficient in determining autoregressive dynamics. Communications in Statistics - Simulation and Computation, 1–31. https://doi.org/10.1080/03610918.2026.2762352</sub></blockquote>
>
> - Feel free to contact the authors to give your feedback about the code and implementation.
