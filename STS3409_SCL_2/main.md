:::: titlepage
::: center
![image](./logo_UPM.eps){width="5in"}

**[STS3409 COMPUTATIONAL STATISTICS]{.smallcaps}**\
**[SCL 2]{.smallcaps}**\
**[]{.smallcaps}** \
**[FIRST SEMESTER]{.smallcaps}**\
**[SESI 2026/2027]{.smallcaps}**\
**[]{.smallcaps}** \
**[LECTURER: DR.AHMAD HAKIIM BIN JAMALUDDIN]{.smallcaps}** \

**GitHub Repository:**
<https://github.com/amrzrif/STS3409_GA2_GroupD_Java_Climate>\
**Shiny App:**
<https://sts3404-groupn.shinyapps.io/STS3409_GA2_GroupD_Java_Climate-main/>

   NO.  NAME                            METRICS NO
  ----- ------------------------------ ------------
    1   QIU TIANSHUO                      226955
    2   CHOW GUI ZHE                      228420
    3   MUHAMMAD AMIR ZARIF BIN AZMI      229425
:::
::::

# Introduction

Modeling long-term daily climate variables is essential for quantifying
regional moisture variability, solar energy availability, and extreme
weather risks in Southeast Asia. Because daily atmospheric and
land-surface records exhibit skewness, seasonality, and finite-sample
uncertainty, basic descriptive statistics alone are insufficient for
reliable inference. In this project, we aim to improve our existing
interactive ShinyR application of 51 years of daily NASA GLDAS climate
data to perform hypothesis testing, ANOVA, fitting generalized linear
model(GLM) and advance outlier detection. (code repository:
<https://github.com/amrzrif/STS3409_GA2_GroupD_Java_Climate>).\
To avoid spatial aggregation bias from averaging across Indonesia's
diverse equatorial archipelago, our study focuses on **Java Island,
Indonesia** (query domain:
$106.00^\circ\text{E}$--$114.30^\circ\text{E}$,
$8.80^\circ\text{S}$--$6.00^\circ\text{S}$; effective GLDAS land grid:
$106.125^\circ\text{E}$--$114.125^\circ\text{E}$,
$8.625^\circ\text{S}$--$6.125^\circ\text{S}$). Situated in the Southern
Hemisphere, Java experiences a distinct tropical monsoon cycle governing
atmospheric specific humidity, land-surface evapotranspiration, and
downward shortwave radiation. Fitting GLM, carrying out hypothesis
testing, ANOVA and outlier detection allow us to evaluate and compare
the data of each variable in different season or period.\
The remainder of this report presents the hypothesis testing, ANOVA, GLM
and outlier detection method, report GLM and outliers diagnostic and
concludes with key statistical and climatological insights.

# Methodology

## Hypothesis Testing and ANOVA

Various test hypothesis and Analysis of Variance (ANOVA) will be
conducted to determine whether there are statistically significant
differences in the mean or variance of climate indicators across the
seasons, decade or El Niño--Southern Oscillation(ENSO) phase in Java. As
daily values are strongly dependent, the tests will use one mean per
year and season (seasonal comparison, $N=153$) or per year (decade and
ENSO comparisons, $N=51$). The analysis will be performed separately for
specific humidity, evapotranspiration and shortwave radiation.

For ANOVA, the null hypothesis states that the population means across
the seasons, decade or ENSO phase are equal, while the alternative
hypothesis states that at least one seasonal mean differs. A
significance level of 0.05 are used as default. Before conducting ANOVA,
box plots, Shapiro-Wilk test and Bartlett's test are used to assess the
assumptions of normality of residuals and homogeneity of variance.
One-way ANOVA, Welch ANOVA and Kruskal--Wallis test are perform to
obtain the p-value. If the p-value is less than 0.05 as default, the
null hypothesis will be rejected. After that, Tukey's Honestly
Significant Difference (HSD) test are conducted to identify which pairs
differ significantly.

For one-way ANOVA, the F-test statistic are calculte based on the
formula:
$$F=\frac{\sum_j n_j(\bar y_j-\bar y)^2/(k-1)}{\sum_j\sum_i (y_{ij}-\bar y_j)^2/(N-k)}\sim F_{k-1,N-k}.$$

While the Walch ANOVA are calculated using the formula:
$$F^* = \frac{\frac{1}{k - 1} \sum_{i=1}^{k} w_i (\bar{x}_i - \bar{x}_w)^2}{1 + \frac{2(k - 2)}{k^2 - 1} \sum_{i=1}^{k} \frac{1}{n_i - 1} \left(1 - \frac{w_i}{W}\right)^2}$$

## Generalized Linear Model

Because daily climate records have strong autocorrelation, we used
monthly mean data (N=612, 1964--2014) for our main continuous models.
This reduces short-term dependence while keeping the monsoon seasonal
pattern. We also fitted daily models (n=18,627) to check consistency.
The general model is written as
$$g\big(E[Y_t]\big) = \beta_0 + \beta_1 \text{year}_{c,t} + \beta_2 I_{\text{Trans},t} + \beta_3 I_{\text{Wet},t} + \beta_4 X_{1,t} + \beta_5 X_{2,t},$$
where $\text{year}_c=\text{year}-1964$ is the centered year, the Dry
Season is the reference category, and $X_1,X_2$ are the other two
climate variables. We compared Gaussian (identity and log links) and
Gamma (log, inverse, and identity links) models using the Akaike
Information Criterion (AIC). Since evapotranspiration and shortwave
radiation are strictly positive and right-skewed, we used a Gamma model
with a log link, where $e^{\beta}$ gives the multiplicative effect for a
one-unit increase in a predictor. For specific humidity, which is close
to symmetric, we used a Gaussian model with an identity link.

To study extreme weather events, we counted the number of days per year
(N=51) above the 95th percentile for each variable. We fitted log-linear
count models,
$$\log E[C_y] = \beta_0 + \beta_1 \text{year}_{c,y} + \beta_2 \bar{X}_{1,y} + \beta_3 \bar{X}_{2,y},$$
using $\text{year}_c$ and the annual means of the other two variables,
and compared Poisson with Negative Binomial models. The Negative
Binomial model allows $Var(C)=\mu+\mu^2/\theta$, which handles
overdispersion when extreme days cluster in certain years. Model
assumptions were checked using deviance residual plots, normal Q--Q
plots, scale--location plots, and Cook's distance (threshold 4/N). We
also refitted each model without influential points to check whether the
estimated signs stayed stable.

## Outliers detection

Outlier detection will be conducted to identify unusually high or low
observations in the dataset that may represent extreme weather
conditions, natural variability or potential data errors. Several
methods are employed to detect the outliers in each climate indicator
which includes Interquartile Range (IQR) method, the Z-score method, the
modified Z-score method and the Mahalanobis distance method.

Under the IQR method, observations falling below the first quartile
minus 1.5 times the IQR or above the third quartile plus 1.5 times the
IQR will be flagged as potential outliers. The Z-score method will
identify observations with absolute standardized scores greater than 3,
while the modified Z-score method will use the median and raw median
absolute deviation (MAD), with an absolute threshold of 3.5. The
modified Z-score will not be calculated when the raw MAD is zero. For
Mahalanobis distance method, it identifies observations that are unusual
when multiple variables are considered simultaneously. A chi-square
distribution with three degrees of freedom is used as an approximate
reference threshold. Observations exceeding the threshold of
approximately 9.35 will be flagged as potential multivariate outliers.
The formula to obtain the Mahalanobis distance is:
$$D_t^2=(\mathbf z_t-\bar{\mathbf z})^\top \mathbf S^{-1}(\mathbf z_t-\bar{\mathbf z})>\chi^2_{3,\,0.999}=16.27.$$

These methods will be applied to each climate indicator both overall and
within individual monsoon seasons to distinguish seasonal variation from
unusual observations. Time series plots, scatter plot and box plots will
be used to visualise the flagged observations. The results from all
methods will be compared to assess their consistency in detecting
potential outliers.

# Findings

## Specific Humidity

Through Shapiro-Wilk test and Shapiro-Wilk test and Bartlett's test, it
can be assume that the specific humidity data have equal variance and
normally distributed residue when compare across all season, decade or
ENSO phase. Thus a one-way ANOVA is preferred, and it is concluded that
the mean across season and decade are different but not statistically
difference across ENSO phase. It is observe that the transition period
shows the highest mean specific humidity when compare across season.

::: {#tab:anova_humidity}
  Factor          $F$ (df)        $p$   $\eta^2$   Welch $p$   K--W $p$
  -------- --------------- ---------- ---------- ----------- ----------
  Season     27.73 (2,150)   $<0.001$       0.27    $<0.001$   $<0.001$
  Decade      13.63 (5,45)   $<0.001$       0.60    $<0.001$   $<0.001$
  ENSO         1.74 (2,48)      0.187       0.07       0.350      0.319

  : One-way ANOVA with robust checks for Humidity.
:::

Using different methods to determined outliers in the data set, we were
able to obtained different amount of outliers for each methods. The
result can refer to
Table [2](#tab:outlier_summary_1){reference-type="ref"
reference="tab:outlier_summary_1"}. The Mahalanobis distance used a
chi-square cut off at 97.5 percentile.

::: {#tab:outlier_summary_1}
  Method                      Threshold / Notes     Outliers Flagged (Days)   Percentage (%)
  --------------------------- ------------------- ------------------------- ----------------
  Mahalanobis distance        Multivariate                               79            0.42%
  Z-score                     Threshold = 3                              88            0.47%
  Modified Z-score            Threshold = 3                             135            0.72%
  Interquartile Range (IQR)   Standard                                    1            0.01%

  : Summary of outliers flagged by different detection methods (out of
  18,627 total days).
:::

## Evapotranspiration

Through Shapiro-Wilk test and Shapiro-Wilk test and Bartlett's test, it
can be assume that the evapotranspiration data have equal variance and
normally distributed residue when compare across all season, decade or
ENSO phase. Thus a one-way ANOVA is preferred, and it is concluded that
the mean across season and ENSO phase are different but not
statistically difference across decade. It is observe that the wet
season has the highest mean evapotranspiration when compare across
season.

::: {#tab:anova_evapotransp}
  Factor          $F$ (df)        $p$   $\eta^2$   Welch $p$   K--W $p$
  -------- --------------- ---------- ---------- ----------- ----------
  Season     66.07 (2,150)   $<0.001$       0.47    $<0.001$   $<0.001$
  Decade       0.82 (5,45)      0.544       0.08       0.647      0.668
  ENSO         7.58 (2,48)      0.001       0.24       0.002      0.003

  : One-way ANOVA with robust checks for Evapotranspiration.
:::

Using different methods to determined outliers in the data set, we were
able to obtained different amount of outliers for each methods. The
result can refer to
Table [4](#tab:outlier_summary_2){reference-type="ref"
reference="tab:outlier_summary_2"}. The Mahalanobis distance used a
chi-square cut off at 97.5 percentile.

::: {#tab:outlier_summary_2}
  Method                      Threshold / Notes     Outliers Flagged (Days)   Percentage (%)
  --------------------------- ------------------- ------------------------- ----------------
  Mahalanobis distance        Multivariate                               79            0.42%
  Z-score                     Threshold = 3                             139            0.75%
  Modified Z-score            Threshold = 3                             275            1.48%
  Interquartile Range (IQR)   Standard                                   16            0.09%

  : Summary of outliers flagged by different detection methods (out of
  18,627 total days).
:::

## Shortwave Radiation

Through Shapiro-Wilk test and Shapiro-Wilk test and Bartlett's test, it
can be assume that only when compare across decade, the shortwave
radiation data have equal variance and normally distributed residue,
with the data compare across season and ENSO phase failed to meet this
assumption. Thefore, a Welch ANOVA is preferred for season and ENSO
phase comparison and a one-way ANOVA for comparison across decade. It
can be concluded that the mean shortwave radiation across season and
decade are different but not statistically difference across ENSO phase.
It is observe that the transition period has the highest mean shortwave
radiation when compare across season.

::: {#tab:anova_radiation}
  Factor          $F$ (df)        $p$   $\eta^2$   Welch $p$   K--W $p$
  -------- --------------- ---------- ---------- ----------- ----------
  Season     42.67 (2,150)   $<0.001$       0.36    $<0.001$   $<0.001$
  Decade       4.33 (5,45)      0.003       0.32       0.016      0.007
  ENSO         8.29 (2,48)   $<0.001$       0.26       0.077      0.011

  : One-way ANOVA with robust checks for Radiation.
:::

Using different methods to determined outliers in the data set, we were
able to obtained different amount of outliers for each methods. The
result can refer to
Table [6](#tab:outlier_summary_3){reference-type="ref"
reference="tab:outlier_summary_3"}. The Mahalanobis distance used a
chi-square cut off at 97.5 percentile.

::: {#tab:outlier_summary_3}
  Method                      Threshold / Notes     Outliers Flagged (Days)   Percentage (%)
  --------------------------- ------------------- ------------------------- ----------------
  Mahalanobis distance        Multivariate                               79            0.42%
  Z-score                     Threshold = 3                             106            0.57%
  Modified Z-score            Threshold = 3                             144            0.77%
  Interquartile Range (IQR)   Standard                                    0            0.00%

  : Summary of outliers flagged by different detection methods (out of
  18,627 total days).
:::

# Discussion

## Generalized Linear Model

### Model Family and Link Selection {#model-family-and-link-selection .unnumbered}

Table [7](#tab:glm_family){reference-type="ref"
reference="tab:glm_family"} compares the candidate GLM families and link
functions using AIC. Three main results stand out:

- **Specific humidity:** On daily data, Gaussian (identity) clearly has
  a lower AIC than Gamma (identity) ($\Delta$AIC=54.18). On monthly
  data, the two models are almost identical ($\Delta$AIC=0.51), so we
  chose the simpler Gaussian (identity) model.

- **Evapotranspiration and shortwave radiation:** Gamma models perform
  much better than standard Gaussian (identity) regression on both daily
  ($\Delta$AIC=2,082.75 for evapotranspiration; 458.63 for radiation)
  and monthly scales. Although Gamma (identity) and Gamma (inverse) give
  slightly lower AIC values on monthly data, we report Gamma (log) as
  our main model because it still beats Gaussian (identity), ensures
  positive fitted means ($\mu>0$), and allows clear percentage-change
  interpretation.

- **Annual extreme-day counts:** Poisson models show strong
  overdispersion for all three variables, with dispersion ratios between
  6.25 and 17.80. Switching to Negative Binomial reduces AIC by 136.89
  to 653.65 and brings dispersion close to 1 (1.24--1.30), showing that
  extreme days are clustered in anomalous years.

::: {#tab:glm_family}
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
| Response (Scale)                    | Family       | Log-Lik     | AIC         | $\Delta$AIC | Dispersion  |
|                                     | (Link)       |             |             |             |             |
+:====================================+:=============+============:+============:+============:+============:+
| *Monthly continuous models (N=612)*                                                                        |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
| Specific humidity                   | Gamma        | -450.24     | 914.47      | 0.00        | 0.0009      |
|                                     | (identity)   |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
|                                     | Gaussian     | -450.49     | 914.99      | 0.51        | 0.2577      |
|                                     | (identity)\* |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
|                                     | Gamma (log)  | -450.54     | 915.08      | 0.61        | 0.0009      |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
| Evapotranspiration                  | Gamma        | -702.34     | 1418.68     | 0.00        | 0.0286      |
|                                     | (identity)   |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
|                                     | Gamma        | -712.88     | 1439.77     | 21.09       | 0.0297      |
|                                     | (log)\*      |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
|                                     | Gaussian     | -714.26     | 1442.52     | 23.84       | 0.6103      |
|                                     | (identity)   |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
| Shortwave radiation                 | Gamma        | -2614.69    | 5243.37     | 0.00        | 0.0070      |
|                                     | (inverse)    |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
|                                     | Gamma        | -2620.23    | 5254.45     | 11.08       | 0.0072      |
|                                     | (log)\*      |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
|                                     | Gaussian     | -2626.75    | 5267.50     | 24.13       | 316.1222    |
|                                     | (identity)   |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
| *Annual extreme-day counts (N=51, $\ge$`<!-- -->`{=html}95th percentile)*                                  |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
| Evap. ($\ge$`<!-- -->`{=html}6.69)  | Negative     | -190.31     | 390.63      | 0.00        | 1.2969      |
|                                     | Binomial     |             |             |             |             |
|                                     | (log)\*      |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
|                                     | Poisson      | -259.76     | 527.51      | 136.89      | 6.2519      |
|                                     | (log)        |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
| Rad. ($\ge$`<!-- -->`{=html}255.06) | Negative     | -183.12     | 376.24      | 0.00        | 1.2397      |
|                                     | Binomial     |             |             |             |             |
|                                     | (log)        |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
|                                     | Poisson      | -492.32     | 992.64      | 616.40      | 16.9182     |
|                                     | (log)        |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
| Hum. ($\ge$`<!-- -->`{=html}18.29)  | Negative     | -190.83     | 391.66      | 0.00        | 1.2481      |
|                                     | Binomial     |             |             |             |             |
|                                     | (log)        |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
|                                     | Poisson      | -518.66     | 1045.31     | 653.65      | 17.8037     |
|                                     | (log)        |             |             |             |             |
+-------------------------------------+--------------+-------------+-------------+-------------+-------------+
| Selected main model reported in Table [8](#tab:glm_coefs){reference-type="ref" reference="tab:glm_coefs"}. |
| Count dispersion is residual deviance divided by residual df.                                              |
+------------------------------------------------------------------------------------------------------------+

: Comparison of candidate GLM families and link functions for monthly
means (N=612) and annual extreme-day counts ($\ge$`<!-- -->`{=html}95th
percentile, N=51).
:::

### Parameter Estimates and Interpretation

Table [8](#tab:glm_coefs){reference-type="ref"
reference="tab:glm_coefs"} reports the coefficients, 95% confidence
intervals, and sensitivity results for the four main models.

- **Evapotranspiration (Gamma, log link; 43.27% deviance explained):**
  Season is the strongest factor. Transition and Wet Season means are
  $17.1\%$ ($e^{0.1575}=1.171$) and $15.1\%$ ($e^{0.1408=1.151}$) higher
  than the Dry Season (p\<0.001). Humidity and radiation both have
  negative partial coefficients, which reflect conditional associations
  rather than direct cause: during dry spells, clear skies often occur
  with drier soil and lower actual evapotranspiration. The year term
  suggests a small decline of $-1.36\%$ per decade (p=0.0114), but
  because monthly residuals still have strong lag-1 autocorrelation
  ($r_1=0.610, n_{eff}=148$) and year alone is not significant in the
  sequential deviance test (p=0.919), this trend should be treated
  carefully.

- **Specific humidity (Gaussian, identity link; 28.30% deviance
  explained):** Humidity shows a clear upward trend of +0.0152g/kg per
  year (+0.152g/kg per decade, t=10.33, p\<0.001), or about +0.76g/kg
  over 50 years. This trend remains highly significant even after
  considering moderate residual autocorrelation
  ($r_1=0.343, n_{eff}=300$). Transition (+0.613g/kg) and Wet Season
  (+0.262g/kg) months are also significantly more humid than the Dry
  Season.

- **Shortwave radiation (Gamma, log link; 41.70% deviance explained):**
  Radiation shows a significant downward trend of $-1.71\%$ per decade
  (t=-6.73, p\<0.001; $r_1=0.397, n_{eff}=264$), which is consistent
  with increased cloud cover or regional dimming. Transition months
  receive $7.52\%$ more radiation than Dry Season months (p\<0.001).

- **Annual extreme evapotranspiration days (Negative Binomial, log link;
  9.95% deviance explained):** Using annual counts removes residual
  autocorrelation ($r_1=-0.047, n_{eff}=51$). Controlling for annual
  mean humidity and radiation, extreme-event days increase by $2.22\%$
  per year (p=0.0164), and are negatively related to annual mean
  humidity (p=0.0117).

::: {#tab:glm_coefs}
+--------------------+----------+----------+----------------------+----------+---------------+
| Predictor          | Estimate | SE       | 95% CI               | p-value  | Sign Stable?  |
+:===================+=========:+=========:+=====================:+=========:+:=============:+
| *Model 1: Monthly Evapotranspiration G̃amma (log), N=612, Dev. Expl. $= 43.27\%$,           |
| $r_1=0.610$*                                                                               |
+--------------------+----------+----------+----------------------+----------+---------------+
| (Intercept)        | 3.5384   | 0.2359   | \[3.0752,4.0017\]    | \<0.001  | Yes           |
+--------------------+----------+----------+----------------------+----------+---------------+
| Year               | -0.0014  | 0.0005   | \[-0.0024,-0.0003\]  | 0.0114   | Yes           |
| ($\text{year}_c$)  |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| Transition vs. Dry | 0.1575   | 0.0218   | \[0.1148,0.2002\]    | \<0.001  | Yes           |
+--------------------+----------+----------+----------------------+----------+---------------+
| Wet vs. Dry        | 0.1408   | 0.0161   | \[0.1093,0.1724\]    | \<0.001  | Yes           |
+--------------------+----------+----------+----------------------+----------+---------------+
| Specific humidity  | -0.0503  | 0.0136   | \[-0.0769,-0.0237\]  | \<0.001  | Yes           |
| ($g/kg$)           |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| Shortwave          | -0.0059  | 0.0003   | \[-0.0065,-0.0052\]  | \<0.001  | Yes           |
| radiation          |          |          |                      |          |               |
| ($W/m^2$)          |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| *Model 2: Monthly Specific Humidity G̃aussian (identity), N=612, Dev. Expl. $= 28.30\%$,    |
| $r_1=0.343$*                                                                               |
+--------------------+----------+----------+----------------------+----------+---------------+
| (Intercept)        | 17.5693  | 0.3285   | \[16.9242,18.2144\]  | \<0.001  | Yes           |
+--------------------+----------+----------+----------------------+----------+---------------+
| Year               | 0.0152   | 0.0015   | \[0.0123,0.0181\]    | \<0.001  | Yes           |
| ($\text{year}_c$)  |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| Transition vs. Dry | 0.6130   | 0.0622   | \[0.4908,0.7351\]    | \<0.001  | Yes           |
+--------------------+----------+----------+----------------------+----------+---------------+
| Wet vs. Dry        | 0.2620   | 0.0495   | \[0.1648,0.3593\]    | \<0.001  | Yes           |
+--------------------+----------+----------+----------------------+----------+---------------+
| Evapotranspiration | -0.1183  | 0.0260   | \[-0.1692,-0.0673\]  | \<0.001  | Yes           |
| ($mm/day$)         |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| Shortwave          | -0.0023  | 0.0012   | \[-0.0046,-0.00002\] | 0.0483   | Yes           |
| radiation          |          |          |                      |          |               |
| ($W/m^2$)          |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| *Model 3: Monthly Shortwave Radiation G̃amma (log), N=612, Dev. Expl. $= 41.70\%$,          |
| $r_1=0.397$*                                                                               |
+--------------------+----------+----------+----------------------+----------+---------------+
| (Intercept)        | 5.8481   | 0.1159   | \[5.6205,6.0756\]    | \<0.001  | Yes           |
+--------------------+----------+----------+----------------------+----------+---------------+
| Year               | -0.0017  | 0.0003   | \[-0.0022,-0.0012\]  | \<0.001  | Yes           |
| ($\text{year}_c$)  |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| Transition vs. Dry | 0.0725   | 0.0108   | \[0.0514,0.0936\]    | \<0.001  | Yes           |
+--------------------+----------+----------+----------------------+----------+---------------+
| Wet vs. Dry        | -0.0078  | 0.0085   | \[-0.0244,0.0088\]   | 0.3536   | Yes           |
+--------------------+----------+----------+----------------------+----------+---------------+
| Specific humidity  | -0.0133  | 0.0068   | \[-0.0266,-0.0001\]  | 0.0489   | Yes$^\dagger$ |
| ($g/kg$)           |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| Evapotranspiration | -0.0550  | 0.0037   | \[-0.0624,-0.0477\]  | \<0.001  | Yes           |
| ($mm/day$)         |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| *Model 4: Annual Extreme Evap. Days ($\ge6.69$) NegBin (log), N=51, Dev. Expl. $= 9.95\%$, |
| $r_1=-0.047$*                                                                              |
+--------------------+----------+----------+----------------------+----------+---------------+
| (Intercept)        | 16.9838  | 7.0452   | \[3.1755,30.7921\]   | 0.0159   | Yes           |
+--------------------+----------+----------+----------------------+----------+---------------+
| Year               | 0.0220   | 0.0091   | \[0.0040,0.0399\]    | 0.0164   | Yes           |
| ($\text{year}_c$)  |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| Specific humidity  | -0.9700  | 0.3846   | \[-1.7237,-0.2162\]  | 0.0117   | Yes           |
| ($g/kg$)           |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| Shortwave          | 0.0095   | 0.0101   | \[-0.0102,0.0293\]   | 0.3452   | Yes           |
| radiation          |          |          |                      |          |               |
| ($W/m^2$)          |          |          |                      |          |               |
+--------------------+----------+----------+----------------------+----------+---------------+
| $^\dagger$Significant in the full model (p=0.0489), but becomes non-significant (p=0.1558) |
| after removing 31 influential months.                                                      |
+--------------------------------------------------------------------------------------------+

: Parameter estimates, 95% confidence intervals, and sensitivity check
results for the four main GLMs.
:::

### Diagnostics, Influential Events, and Sensitivity Check

Figure [1](#fig:glm_evap_diag){reference-type="ref"
reference="fig:glm_evap_diag"} shows the diagnostic plots for the
monthly evapotranspiration Gamma (log) model. Deviance residuals are
evenly scattered around zero over the main fitted range
(3.5--5.5mm/day), with only slight curvature at the upper end (panel a),
supporting the log link. Standardized deviance residuals follow the
normal Q--Q line closely in the center, with small deviations only in
the tails (panel b). The scale--location trend stays flat around
0.8--0.9 (panel c), showing that the Gamma variance function handles
changing spread well.

<figure id="fig:glm_evap_diag" data-latex-placement="H">
<img src="./glm_evap_diag_2x2_2.jpeg" />
<figcaption>Diagnostic plots for the monthly evapotranspiration Gamma
GLM (log link, N=612): (a) deviance residuals vs. fitted values, (b)
normal Q–Q plot of standardized deviance residuals, (c) scale–location
plot, and (d) Cook’s distance over time (dashed threshold 4/N=0.00654,
38 influential months flagged).</figcaption>
</figure>

Using Cook's distance ($D_i>4/N$), 38 months ($6.21\%$) are flagged for
evapotranspiration, 33 ($5.39\%$) for humidity, 31 ($5.07\%$) for
radiation, and 6 years ($11.76\%$) for extreme counts. All maximum
Cook's distances are far below 1 (0.0213--0.0318 for monthly models and
0.1935 for annual counts), so no single observation distorts the models.
Importantly, the top influential dates match major historical ENSO
events in Java: May 1998 ranks first for both evapotranspiration
(D=0.0213) and humidity (D=0.0318), while November 1997 shows a sharp
drought drop in evapotranspiration (observed 2.35 vs. fitted
3.60mm/day). In the annual count model, 1998 had 0 extreme
evapotranspiration days (D=0.1935), followed by 51 extreme days in the
1999 La Niña (D=0.1227). Other strong peaks match the 1972 and
1982--1983 El Niño years. When we refitted all four models without
observations above 4/N, none of the 22 coefficients changed sign, and
most estimates changed by less than $15\%$. Because these points
represent real climate extremes rather than data errors, all
observations were kept in the final models.

## Anomalies and climate context

<figure id="label1" data-latex-placement="htbp">
<img src="./newplot.png" style="width:100.0%" />
<figcaption>Timeline of daily values with flagged outliers</figcaption>
</figure>

Filtering by year shows 12 flagged days in 1998, 8 in 1968 and 7 in
2010. Both 1998 and 2010 saw La Niña develop after El Niño, with
unusually wet conditions in the Indonesian dry season [@wfp]. The humid,
dull days of May 1998 and May 2010 are consistent with this. This is
agreement in timing, not proof of cause, and we did not match individual
days to documented floods or storms. Some isolated spikes, such as
evapotranspiration near 12 mm day$^{-1}$, may be model or forcing
artefacts and should be verified against station data.

  Date            Rad.   Evap.    Hum.   $D^2$
  ------------ ------- ------- ------- -------
  1988-06-12     186.0    7.61   16.75    32.7
  1966-04-12     184.6    9.00   16.32    28.6
  1966-04-11     182.3    9.01   16.68    28.0
  1998-05-06     161.3    6.05   20.78    27.2
  2005-03-10     205.1   10.85   16.79    25.6

  : Five largest multivariate outliers.

# Limitations and Conclusion

**Limitations.** First, the dataset is a regional average from a
reanalysis model rather than local station measurements, so local
extremes are smoothed and long-term trends may partly reflect changes in
the input forcing data. Second, rainfall is not included in the dataset,
so we cannot directly test soil moisture effects on evapotranspiration.
Third, although monthly aggregation reduces daily dependence, moderate
lag-1 residual autocorrelation remains in the monthly GLMs
($r_1=0.34--0.61$). This means standard errors may be slightly too small
for borderline terms such as the monthly evapotranspiration trend.
Future work could add AR(1) error structures or include an ENSO index
(such as Niño 3.4) directly in the models.

**Conclusion.** Within these limits, our 51-year analysis of Java's
climate (1964--2014) gives three clear findings. First, monsoon
seasonality drives large differences across all three variables, while
long-term specific humidity has risen significantly (+0.152g/kg per
decade) and shortwave radiation has declined ($-1.71\%$ per decade).
Second, non-Gaussian GLMs are necessary for skewed and clustered climate
data: Gamma models outperform normal regression for evapotranspiration
and radiation, and Negative Binomial models solve severe overdispersion
in extreme-day counts (lowering AIC by 137--654 points). Third, both
multivariate outlier detection and GLM Cook's distance point to major
ENSO anomalies such as 1997--1999, 1982--1983, and 1972, and sensitivity
checks confirm that our regression results stay stable when these
extreme events are excluded.

# References

- D'Arrigo, R., & Smerdon, J. E. (2008). Tropical climate influences on
  drought variability over Java, Indonesia. *Geophysical Research
  Letters*, *35*, Article L05707.

- D'Arrigo, R., & Wilson, R. (2008). El Niño and Indian Ocean influences
  on Indonesian drought: Implications for forecasting rainfall and crop
  productivity. *International Journal of Climatology*, *28*(5),
  611--616.

- NOAA Climate Prediction Center. (n.d.). *Oceanic Niño Index*.\
  <https://www.cpc.ncep.noaa.gov/products/analysis_monitoring/enso/oni/v5/>

- Rodell, M., et al. (2004). The Global Land Data Assimilation System.
  *Bulletin of the American Meteorological Society*, *85*(3), 381--394.

- Sheffield, J., Goteti, G., & Wood, E. F. (2006). Development of a
  50-year high-resolution global dataset of meteorological forcings.
  *Journal of Climate*, *19*(13), 3088--3111.

- World Food Programme. (n.d.). *La Niña and its impact in Indonesia*.\
  <https://documents.wfp.org/stellent/groups/public/documents/ena/wfp286268.pdf>

# Peer Review Evaluation {#peer-review-evaluation .unnumbered}

## Individual contributions {#individual-contributions .unnumbered}

  -----------------------------------------------------------------
  Member      Contribution
  ----------- -----------------------------------------------------
  Qiu         GLM implementation and interpretation; conclusion;
  Tianshuo    slides compilation and finalisation.

  Chow        ANOVA test implementation; Introduction; ANOVA test
              interpretation; report template and compilation.

  Amir        Outlier identification; Java map implementation;
              Outlier interpretation; GitHub setup; app integration
              and deployment.
  -----------------------------------------------------------------

## Confidential peer-rating matrix {#confidential-peer-rating-matrix .unnumbered}

Scale: 1 (very little contribution) to 5 (excellent).

  Rater $\downarrow$ / Rated $\rightarrow$    Qiu   Chow   Amir
  ------------------------------------------ ----- ------ ------
  Qiu                                         --     5      5
  Chow                                         5     --     5
  Amir                                         5     5      --
