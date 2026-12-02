# qPCR: 2^-ddCt vs Pfaffl

> 2^-ddCt assumes your primers double the product every cycle. Did you check?

## Demo Output

![Demo](figures/demo.png)

Produced from simulated qPCR runs by `demo.py`: standard curves for an 85%-efficient target and a 98%-efficient reference, and the fold changes each method reports.

## Why This Exists

The ddCt method is everywhere because it's simple. Its key assumption, that target and reference both amplify at about 100% efficiency, is rarely tested. When efficiencies differ, the error isn't constant. It grows with the size of the fold change, so your biggest, most exciting results are the most inflated. The Pfaffl method fixes this with one extra measurement: a dilution series for each assay.

## The Workflow

1. Run a 5-point, 10-fold dilution series for each primer pair in triplicate.
2. Fit Ct against log10(input). Efficiency E = 10^(-1/slope) - 1. A slope of -3.32 means 100%.
3. If both efficiencies are 90-110% *and* within 5% of each other, ddCt is fine.
4. Otherwise use Pfaffl: ratio = (1+E_target)^dCt_target / (1+E_ref)^dCt_ref.

```python
from qpcr import standard_curve, fold_pfaffl
eff = standard_curve(log10_copies, ct)["efficiency"]
```

## When NOT to Use This

| Situation | Better approach |
|-----------|-----------------|
| Reference gene changes with treatment | Validate references first (geNorm, NormFinder), or use several |
| Ct above 35 | You're measuring noise and stochastic sampling. Don't quantify |
| Absolute copy numbers needed | Use a standard curve of known copies, or digital PCR |

## The Uncomfortable Truth

An 85%-efficient assay reported with 2^-ddCt overstates a true 32x change by roughly half. Reviewers rarely ask for efficiencies. The MIQE guidelines do.

## Further Reading

- Livak K. J. & Schmittgen T. D. "Analysis of relative gene expression data using real-time quantitative PCR and the 2^-ddCT method." Methods (2001).
- Pfaffl M. W. "A new mathematical model for relative quantification in real-time RT-PCR." Nucleic Acids Research (2001).
- Bustin S. A. et al. "The MIQE guidelines: minimum information for publication of quantitative real-time PCR experiments." Clinical Chemistry (2009).
