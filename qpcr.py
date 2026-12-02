# qPCR relative quantification: standard-curve efficiency, 2^-ddCt and Pfaffl ratios.
import numpy as np


def standard_curve(log10_input, ct):
    """Fit Ct = slope*log10(input) + intercept; efficiency E = 10^(-1/slope) - 1."""
    slope, intercept = np.polyfit(log10_input, ct, 1)
    pred = slope * np.asarray(log10_input) + intercept
    ss_res = np.sum((np.asarray(ct) - pred) ** 2)
    ss_tot = np.sum((np.asarray(ct) - np.mean(ct)) ** 2)
    return {"slope": slope, "intercept": intercept,
            "efficiency": 10 ** (-1 / slope) - 1, "r2": 1 - ss_res / ss_tot}


def fold_ddct(ct_target_treat, ct_ref_treat, ct_target_ctrl, ct_ref_ctrl):
    # Livak: assumes both assays are 100% efficient (exact doubling each cycle).
    dd = (np.mean(ct_target_treat) - np.mean(ct_ref_treat)) - (np.mean(ct_target_ctrl) - np.mean(ct_ref_ctrl))
    return 2 ** -dd


def fold_pfaffl(ct_target_treat, ct_ref_treat, ct_target_ctrl, ct_ref_ctrl, eff_target, eff_ref):
    # Pfaffl: each assay amplifies by its own (1 + E) per cycle.
    d_target = np.mean(ct_target_ctrl) - np.mean(ct_target_treat)
    d_ref = np.mean(ct_ref_ctrl) - np.mean(ct_ref_treat)
    return (1 + eff_target) ** d_target / (1 + eff_ref) ** d_ref
