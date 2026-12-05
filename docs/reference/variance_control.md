# Loci that control the environmental variance

Adds loci whose genotype sets the environmental variance of an
individual, as in models of genetic control of environmental variance
(Hill & Mulder 2010) and of the evolution of environmental canalization
(Wagner, Booth & Bagheri-Chaichian 1997). Pass the result to
[`evomod_model()`](https://diogro.github.io/evomod2/reference/evomod_model.md)
as `environment`. The phenotype becomes \$\$z = x + \sigma_e\\ s(m)
\odot e, \quad e \sim N(0, I),\$\$ where \\m\\ is the value of the
variance-control loci and \\s\\ is applied trait by trait:

## Usage

``` r
variance_control(
  loci,
  scale = c("exponential", "linear", "quadratic"),
  per_trait = FALSE,
  dominance = 0.5,
  rate,
  sd,
  persistence = 1,
  init_sd = 0
)
```

## Arguments

- loci:

  number of variance-control loci.

- scale:

  `"exponential"`, `"linear"` or `"quadratic"`, see above.

- per_trait:

  if `TRUE`, one value of \\m\\ per trait; if `FALSE` (the default), one
  value that scales every trait.

- dominance:

  dominance coefficient \\h\\ of the allele with the larger value (0.5:
  additive).

- rate:

  mutation probability per allele per generation.

- sd:

  standard deviation of mutations.

- persistence:

  as in
  [`mutation()`](https://diogro.github.io/evomod2/reference/mutation.md):
  1 (random walk) to 0 (house of cards).

- init_sd:

  standard deviation of allele values in a new population.

## Value

An `evomod_environment` object, for
[`evomod_model()`](https://diogro.github.io/evomod2/reference/evomod_model.md).

## Details

- `scale = "exponential"`: \\s = e^{m/2}\\, so the environmental
  variance is \\\sigma_e^2 e^m\\. Convex in \\m\\, so inbreeding raises
  the mean environmental variance even without dominance.

- `scale = "linear"`: \\s = \sqrt{\max(0, 1 + m)}\\, so the
  environmental variance is \\\sigma_e^2 \max(0, 1 + m)\\. Linear in
  \\m\\ (while \\m \> -1\\), so only dominance makes inbreeding change
  the mean environmental variance. Use it to isolate the effect of
  dominance.

- `scale = "quadratic"`: \\s = \max(0, 1 + m)\\, so the environmental
  variance is \\\sigma_e^2 \max(0, 1 + m)^2\\. Convex in \\m\\. Before
  version 0.3.1 this scale was called `"linear"`.

Each locus has two alleles with values \\a_1, a_2\\; it contributes
\\2\[(1 - h) \min(a_1, a_2) + h \max(a_1, a_2)\]\\ to \\m\\, with \\h\\
= `dominance` (componentwise when `per_trait`). With `h = 0.5` this is
\\a_1 + a_2\\ (additive). With `h < 0.5` alleles that raise the
environmental variance are partially recessive, so inbreeding, which
exposes them as homozygotes, raises it.

Each allele mutates with probability `rate` per generation; a mutation
replaces its value \\a\\ by \\\rho a + \delta\\, with \\\delta \sim N(0,
\mathrm{sd}^2)\\ (per trait when `per_trait`).

In the genomes
([`genomes()`](https://diogro.github.io/evomod2/reference/genomes.md))
the variance-control loci come after the architecture's loci: the last
`2 * loci` columns. Each allele uses the first row (or the first
`traits` rows when `per_trait`); the other rows stay zero. Under a
genetic map the variance-control loci are placed after the
architecture's loci;
[`linkage()`](https://diogro.github.io/evomod2/reference/recombination.md)
can place them anywhere. The architecture, its mutation model,
[`genotypic_values()`](https://diogro.github.io/evomod2/reference/genomes.md),
[`g_decomposition()`](https://diogro.github.io/evomod2/reference/g_decomposition.md),
[`additive_covariance()`](https://diogro.github.io/evomod2/reference/additive_covariance.md)
and
[`mutational_covariance()`](https://diogro.github.io/evomod2/reference/mutational_covariance.md)
only use the architecture's loci.

## References

Hill, W. G., & Mulder, H. A. (2010). Genetic analysis of environmental
variation. *Genetics Research*, 92(5-6), 381-395.
[doi:10.1017/S0016672310000546](https://doi.org/10.1017/S0016672310000546)

Wagner, G. P., Booth, G., & Bagheri-Chaichian, H. (1997). A population
genetic theory of canalization. *Evolution*, 51(2), 329-347.
[doi:10.1111/j.1558-5646.1997.tb02420.x](https://doi.org/10.1111/j.1558-5646.1997.tb02420.x)

## Examples

``` r
model <- evomod_model(additive(loci = 20, traits = 2), mutation(0.005, 0.1),
                      env_sd = 1,
                      environment = variance_control(loci = 5, rate = 0.005, sd = 0.2,
                                                     dominance = 0.25))
pop <- evolve(model, stabilizing(50, omega = 5), n = 100, seed = 1)
environmental_variances(pop)
#>     generation  trait        Ve         P        m_mean        m_var
#> 1            0 trait1 1.0000000 0.8392519  0.0000000000 0.0000000000
#> 2            0 trait2 1.0000000 0.8932535  0.0000000000 0.0000000000
#> 3            1 trait1 1.0000000 1.2380247  0.0000000000 0.0000000000
#> 4            1 trait2 1.0000000 1.3459780  0.0000000000 0.0000000000
#> 5            2 trait1 1.0031755 0.9808231  0.0030090578 0.0003147686
#> 6            2 trait2 1.0031755 1.0202854  0.0030090578 0.0003147686
#> 7            3 trait1 0.9999424 0.9410964 -0.0008310624 0.0016122577
#> 8            3 trait2 0.9999424 1.0469741 -0.0008310624 0.0016122577
#> 9            4 trait1 1.0046098 1.1535809  0.0032643967 0.0026980146
#> 10           4 trait2 1.0046098 1.0312384  0.0032643967 0.0026980146
#> 11           5 trait1 0.9980278 0.8493025 -0.0040322319 0.0043180379
#> 12           5 trait2 0.9980278 0.8874321 -0.0040322319 0.0043180379
#> 13           6 trait1 0.9932075 1.2094863 -0.0102030926 0.0070909176
#> 14           6 trait2 0.9932075 0.7673966 -0.0102030926 0.0070909176
#> 15           7 trait1 0.9888770 1.3375304 -0.0156148538 0.0093996116
#> 16           7 trait2 0.9888770 0.7842650 -0.0156148538 0.0093996116
#> 17           8 trait1 0.9863507 0.9387674 -0.0206286794 0.0145514196
#> 18           8 trait2 0.9863507 1.2252312 -0.0206286794 0.0145514196
#> 19           9 trait1 0.9647124 1.0920706 -0.0455123174 0.0196854840
#> 20           9 trait2 0.9647124 0.7704398 -0.0455123174 0.0196854840
#> 21          10 trait1 0.9498795 0.9089100 -0.0595155174 0.0170898478
#> 22          10 trait2 0.9498795 1.0620277 -0.0595155174 0.0170898478
#> 23          11 trait1 0.9535058 1.1375961 -0.0563043060 0.0183953692
#> 24          11 trait2 0.9535058 0.7729815 -0.0563043060 0.0183953692
#> 25          12 trait1 0.9479137 1.0090765 -0.0625878804 0.0191420137
#> 26          12 trait2 0.9479137 1.2594600 -0.0625878804 0.0191420137
#> 27          13 trait1 0.9716315 0.9731476 -0.0361586811 0.0159199118
#> 28          13 trait2 0.9716315 0.9723220 -0.0361586811 0.0159199118
#> 29          14 trait1 0.9548240 1.0050799 -0.0581104724 0.0248634272
#> 30          14 trait2 0.9548240 1.0832636 -0.0581104724 0.0248634272
#> 31          15 trait1 0.9540376 0.7795129 -0.0590140811 0.0252000662
#> 32          15 trait2 0.9540376 0.7414508 -0.0590140811 0.0252000662
#> 33          16 trait1 0.9629388 1.1290102 -0.0487206797 0.0248219882
#> 34          16 trait2 0.9629388 0.8648600 -0.0487206797 0.0248219882
#> 35          17 trait1 0.9712214 0.9686788 -0.0451258653 0.0341206652
#> 36          17 trait2 0.9712214 0.9982246 -0.0451258653 0.0341206652
#> 37          18 trait1 0.9697478 1.0904556 -0.0405137023 0.0211552138
#> 38          18 trait2 0.9697478 0.9835398 -0.0405137023 0.0211552138
#> 39          19 trait1 0.9785339 0.7936382 -0.0298235157 0.0174568367
#> 40          19 trait2 0.9785339 1.0419301 -0.0298235157 0.0174568367
#> 41          20 trait1 0.9701091 0.8991693 -0.0398985928 0.0202360934
#> 42          20 trait2 0.9701091 1.1580450 -0.0398985928 0.0202360934
#> 43          21 trait1 0.9491780 0.9886315 -0.0667575608 0.0319597936
#> 44          21 trait2 0.9491780 0.7799240 -0.0667575608 0.0319597936
#> 45          22 trait1 0.9433366 1.2480451 -0.0719371036 0.0296287256
#> 46          22 trait2 0.9433366 1.1024380 -0.0719371036 0.0296287256
#> 47          23 trait1 0.9213647 0.8792508 -0.0942898999 0.0261929654
#> 48          23 trait2 0.9213647 0.8285571 -0.0942898999 0.0261929654
#> 49          24 trait1 0.9230754 1.1014682 -0.0928158591 0.0271212428
#> 50          24 trait2 0.9230754 0.9847073 -0.0928158591 0.0271212428
#> 51          25 trait1 0.9178344 1.2165502 -0.0994352992 0.0291501180
#> 52          25 trait2 0.9178344 0.9820528 -0.0994352992 0.0291501180
#> 53          26 trait1 0.9463023 0.7951506 -0.0673807289 0.0264292609
#> 54          26 trait2 0.9463023 1.0771326 -0.0673807289 0.0264292609
#> 55          27 trait1 0.9475025 0.8637424 -0.0651433674 0.0239752616
#> 56          27 trait2 0.9475025 0.8561313 -0.0651433674 0.0239752616
#> 57          28 trait1 0.9306959 1.1296352 -0.0841197491 0.0261665227
#> 58          28 trait2 0.9306959 1.3361405 -0.0841197491 0.0261665227
#> 59          29 trait1 0.9202756 0.8379987 -0.0947880999 0.0248669992
#> 60          29 trait2 0.9202756 0.9773360 -0.0947880999 0.0248669992
#> 61          30 trait1 0.9254935 0.8822131 -0.0910659524 0.0295559973
#> 62          30 trait2 0.9254935 1.0471209 -0.0910659524 0.0295559973
#> 63          31 trait1 0.9272795 1.1795905 -0.0881496768 0.0275461095
#> 64          31 trait2 0.9272795 0.8343331 -0.0881496768 0.0275461095
#> 65          32 trait1 0.9015175 0.9434603 -0.1196962179 0.0356994142
#> 66          32 trait2 0.9015175 1.0089898 -0.1196962179 0.0356994142
#> 67          33 trait1 0.9102256 0.9366817 -0.1105915332 0.0368058405
#> 68          33 trait2 0.9102256 1.0201383 -0.1105915332 0.0368058405
#> 69          34 trait1 0.9250664 0.8282816 -0.0888229534 0.0236055906
#> 70          34 trait2 0.9250664 0.8832256 -0.0888229534 0.0236055906
#> 71          35 trait1 0.9370862 1.4103059 -0.0760529200 0.0241066860
#> 72          35 trait2 0.9370862 0.7743038 -0.0760529200 0.0241066860
#> 73          36 trait1 0.9480462 0.9884738 -0.0606553209 0.0160359223
#> 74          36 trait2 0.9480462 1.0876171 -0.0606553209 0.0160359223
#> 75          37 trait1 0.9318331 0.8349840 -0.0805897039 0.0218138196
#> 76          37 trait2 0.9318331 1.0771672 -0.0805897039 0.0218138196
#> 77          38 trait1 0.9337626 0.9825593 -0.0830789269 0.0338379780
#> 78          38 trait2 0.9337626 0.9648513 -0.0830789269 0.0338379780
#> 79          39 trait1 0.9375099 1.0090070 -0.0763775955 0.0259613835
#> 80          39 trait2 0.9375099 1.0183365 -0.0763775955 0.0259613835
#> 81          40 trait1 0.9076172 0.8330343 -0.1160814127 0.0419090855
#> 82          40 trait2 0.9076172 0.8869868 -0.1160814127 0.0419090855
#> 83          41 trait1 0.9009966 1.1368293 -0.1227235250 0.0436392514
#> 84          41 trait2 0.9009966 0.9353365 -0.1227235250 0.0436392514
#> 85          42 trait1 0.8871977 1.0888445 -0.1382189651 0.0397458988
#> 86          42 trait2 0.8871977 1.0954962 -0.1382189651 0.0397458988
#> 87          43 trait1 0.8537503 0.9582617 -0.1778500861 0.0419002719
#> 88          43 trait2 0.8537503 1.0881116 -0.1778500861 0.0419002719
#> 89          44 trait1 0.8412881 0.9908740 -0.1920132690 0.0425852369
#> 90          44 trait2 0.8412881 1.1241130 -0.1920132690 0.0425852369
#> 91          45 trait1 0.8541371 0.9104465 -0.1748665713 0.0354806462
#> 92          45 trait2 0.8541371 1.0247859 -0.1748665713 0.0354806462
#> 93          46 trait1 0.8550312 0.8959580 -0.1779967740 0.0449826258
#> 94          46 trait2 0.8550312 0.6710975 -0.1779967740 0.0449826258
#> 95          47 trait1 0.8500559 0.8178218 -0.1884062393 0.0538806662
#> 96          47 trait2 0.8500559 0.7186599 -0.1884062393 0.0538806662
#> 97          48 trait1 0.8391729 0.8228030 -0.2030490787 0.0590422169
#> 98          48 trait2 0.8391729 0.9987758 -0.2030490787 0.0590422169
#> 99          49 trait1 0.8207503 0.9176250 -0.2177923556 0.0419080076
#> 100         49 trait2 0.8207503 0.8171404 -0.2177923556 0.0419080076
#> 101         50 trait1 0.8196122 1.0292443 -0.2221571666 0.0495017760
#> 102         50 trait2 0.8196122 0.9463309 -0.2221571666 0.0495017760
```
