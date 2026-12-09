# MR-level uncertainty for the counterfactual RSRP model

## 1. Task and scope

Extend the existing RSRP UQ implementation with an individual, data-driven model-quality estimate for each MR–cell link. Use measured per-beam RSRP and the existing analytic antenna gain model to estimate the reconstruction error at the original RF configuration `x0`. Propagate this information into the uncertainty of the counterfactual RSRP at a candidate configuration `x`.

Keep the existing antenna model, handover model, coverage objective and aggregation unchanged unless a baseline inconsistency requires an explicit, documented correction. Do not fit individual HAOA/VAOA uncertainties in this task: keep `sigma_H = sigma_V = 2 degrees` (existing configurable constants). Do not infer new cell-level or network-level correlation parameters. The main deliverable is a validated MR-level uncertainty module and a report of its limitations.

**Important:** calibration at `x0` is mandatory. Without before/after RF intervention data, baseline beam reconstruction error is observable, but counterfactual prediction error is not directly identifiable. Do not claim calibrated predictive coverage for the latter.

## 2. Data and notation

Let `i` denote an MR, `c` a cell and `k` an SSB beam. In the derivations below, suppress `i,c` when considering a single link.

| Quantity | Source / field |
|---|---|
| Cell ID | `CellIndex` (serving cell) |
| $H,V$ | `MR_SC_Info.hAoA`, `MR_SC_Info.vAoA` |
| $r^{obs}$ | `MR_SC_Info.cellRsrp` |
| $r^{calc}$ | `MR_SC_Info.cellRsrpCalc` |
| $y_k$ | Measured beam RSRP vector and corresponding beam IDs; locate actual CHR fields in the schema |
| $x_0$ | `ParameterRf_org.csv`: `E-TILT`, `E-AZIMUTH` |
| $x$ | Candidate `E-TILT`, `E-AZIMUTH` |
| Beam geometry | `engineer_param_base.csv`: `Antenna_Type`, `Maxbeamnum`, `RimAlgoSwitch`; existing beam library |
| Consolidation threshold | `ssbConsolidationThld - 157` dBm |
| Max. beams for consolidation | `ssbNumToAverage` (existing default 3) |
| $G_k(x,H,V)$ | Existing analytic beam gain function, in dB |

Locate and document the exact beam vector and beam ID fields; their names are not available in the supplied report. Check the mapping from measured beam IDs to library beam IDs, RF configuration, angular convention, RSRP units, invalid/missing codes, power offsets and whether the vector contains all beams or only reported top beams. Use only correctly matched valid measurements. Do not treat unreported beams as zero-power measurements or as missing at random without checking the reporting mechanism.

Start with serving links. For neighbor links, compute the same estimate only where the corresponding valid beam measurements and angles exist; otherwise use an explicitly flagged pooled fallback. Never silently reuse the serving-link error as a neighbor-specific measurement.

## 3. Mandatory baseline audit and calibration at x0

### 3.1. Verify the RSRP definition and anchoring

The existing report (sections 2–2.1) describes `init_serving_pathloss` as

$$
b=r^{obs}-g^{avg}(x_0),
$$

with subsequent predictions

$$
r^{ssb}(x)=b+\Delta^{pwr}(x)+g^{avg}(x),\qquad
m^{max}(x)=b+\Delta^{pwr}(x)+g^{max}(x).
$$

Here `max_rsrp` is used for coverage. The average/max mismatch is documented in the existing report. Inspect the actual implementation and all SSB power offsets; distinguish absolute offsets from changes relative to x0.

At `x=x0` explicitly compare:

- Observed `MR_SC_Info.cellRsrp`, `cellRsrpCalc` and consolidated measured beam RSRP.
- Predicted consolidated cell RSRP (with the appropriate offset removed if required by its definition) and predicted `max_rsrp`.
- Predicted and measured best-beam RSRP, where the true best beam is available.

Do not require a best-beam estimate to equal an average-beam measurement. Compare like with like. Where possible use the measured best beam as the anchor for a best-beam counterfactual, and the measured consolidated cell RSRP as the anchor for a consolidated counterfactual. A maximum over a truncated beam report is only an observed maximum unless the reporting rule guarantees the best beam is included.

A consistent anchored prediction for target type `t` is

$$
m^t(x)=r_0^t+g^t(x)-g^t(x_0)+[\Delta^{pwr}(x)-\Delta^{pwr}(x_0)],\quad t\in\{avg,max\}.
$$

For fixed power and a consistent target this gives $m^t(x_0)=r_0^t$. Do not silently change the existing deterministic objective. If preserving legacy `max_rsrp` for compatibility, anchor its *increment* to its own baseline, report the baseline mismatch separately, and use the same gain branch for the angular derivative. Provide a separately flagged consistent baseline if appropriate. Never hide an avg/max mismatch inside random uncertainty.

Also audit beam consolidation: the report writes `G_k >= tau_cons - r_ssb(x)` while `r_ssb(x)` itself includes the consolidated gain. Check whether this is a documented normalization, a previous-iteration value, or a genuine circular dependency. Compare the implementation against the physically transparent reference: select the top `K` beams whose predicted **per-beam RSRP** exceeds the threshold, average their powers in linear units, and fall back to the best beam if none qualifies. Do not silently replace the legacy algorithm in this task.

### 3.2. Reconstruct measured beam profile at x0

Evaluate the existing model for each valid measured beam:

$$
g_k=G_k(x_0,H,V),\qquad y_k=r_k^{obs}.
$$

Model the profile in dB units as

$$
y_k=b_{fit}+g_k+e_k.
$$

Estimate the common offset (a nuisance parameter, not an independently measured path loss):

$$
\hat b_{fit}=\frac1n\sum_{k\in B}(y_k-g_k),
$$

where `B` is the valid matched beam set and `n=|B|` (not `ssbNumToAverage`). Use median fitting as a robustness diagnostic, not as a drop-in replacement for the degrees-of-freedom formula below.

Residuals and sample scale:

$$
e_k=y_k-\hat b_{fit}-g_k,\qquad
q^2=\frac{1}{n-1}\sum_{k\in B}e_k^2.
$$

The offset fit removes the common link-budget shift, so `q` measures mismatch of the relative beam profile. Equivalently, use pairwise beam differences to cross-check. The original cell RSRP is not used to fit this diagnostic offset. Keep `b_fit` distinct from the production propagation anchor; do not replace the latter automatically.

Report the signed residuals under the *production* anchor as well as the centered profile residuals. The former expose baseline bias/offset inconsistencies that the latter deliberately remove. Show measured and predicted profiles for representative good, median and poor MRs, with beam IDs and dBm units.

### 3.3. Stabilize the individual MR estimate

One or two observed beams cannot give a reliable individual variance estimate. Use an empirical-Bayes-style shrinkage estimator as the first implementation:

$$
\tilde q^2=\frac{(n-1)q^2+\nu q_{pool}^2}{n-1+\nu}.
$$

`q_pool` is a training-set pooled residual scale (start globally; optionally stratify by antenna type, number of valid beams, and beam reporting regime if sufficient data). `nu` controls shrinkage; tune on validation data. For `n=1`, use the pooled scale; for `n=0` or invalid metadata, return a flagged fallback rather than zero uncertainty. For `n=2` allow strong shrinkage and flag low support. Do not clamp away large genuine errors without reporting the effect; exclude malformed records using documented validity checks.

Precompute `q`, `q_tilde`, `n`, fallback flags and diagnostics once at x0; keep them fixed during optimization.

### 3.4. Calibrate the baseline error scale using held-out beams

An anchored cell prediction matching `cellRsrp` at x0 is an algebraic identity, not a validation result. The calibration must use measurements not used to fit the offset or the MR error scale.

Split the dataset into train / calibration / test groups before fitting pooled statistics or shared parameters. Prefer separate cells/sites or independent time blocks when feasible; prevent duplicated or strongly overlapping MRs across splits. Keep a final untouched test set.

On each suitable MR, hold out beam `j`, and fit `b_-j` and `q_tilde_-j` using the remaining valid beams. For meaningful individual scale validation prefer `n>=4`; evaluate low-support cases separately with pooled fallback. Predict the held-out beam:

$$
\hat y_j^{(-j)}=\hat b_{-j}+G_j(x_0,H,V),\qquad
u_j=y_j-\hat y_j^{(-j)}.
$$

For the simple independent, equal-variance residual model with `n_train=n-1` beams, the predictive standard deviation includes the fitted-offset uncertainty:

$$
s_{beam,j}=a_{cal}\tilde q_{-j}\sqrt{1+1/n_{train}}.
$$

Estimate `a_cal` on the calibration split (e.g. Gaussian NLL scale fit or empirical quantiles of absolute standardized residuals). If Gaussian coverage is poor, report empirical quantiles rather than pretending normality. Check bias, RMSE/MAE, NLL, standardized residuals and empirical 68%, 90%, 95% interval coverage on test, globally and by relevant bins. Compare with a pooled constant scale. Account for clustering when reporting validation uncertainty; held-out beams from the same MR are not independent. Selection of top beams can bias results: state that validation is conditional on the reported beam set unless censoring is explicitly modeled.

Define `q_cal = a_cal * q_tilde` for production. This is a calibrated **baseline beam-profile residual scale** under the validation protocol, not a calibrated standard deviation of cell-level counterfactual RSRP. If available, independent repeat MRs or direct measurement-quality metadata may additionally calibrate an absolute RSRP measurement-noise term. `cellRsrp - cellRsrpCalc` can diagnose consolidation mismatch but is not an independent measurement noise ground truth.

## 4. Counterfactual uncertainty model

### 4.1. Separate baseline measurement noise and intervention error

Use a consistent nominal RSRP branch `m(x)` as defined above. For the difference relative to the observed snapshot write

$$
R(x)-R(x_0)=m(x)-m(x_0)+\eta_{cf}(x),\qquad \eta_{cf}(x_0)=0.
$$

For absolute or future RSRP, add a separate baseline measurement/temporal error `epsilon_0` if needed. Its standard deviation `sigma_base` cannot be obtained merely by forcing the anchored mean to reproduce `cellRsrp` at x0. If independent calibration data are unavailable, keep `sigma_base` as a configurable prior (including zero for the observed-snapshot convention), and report sensitivity. Do not carry over the previous 4 dB rescaling as a measured fact.

### 4.2. Keep existing angular uncertainties constant

Use `sigma_H = sigma_V = 2 degrees` without fitting per-MR angles or angle variances. Define

$$
\Delta G(x,H,V)=g(x,H,V)-g(x_0,H,V),
$$

where the same gain branch is used at both configurations. Compute

$$
 s_{ang}^2(x)=\sigma_H^2\left(\frac{\partial\Delta G}{\partial H}\right)^2+\sigma_V^2\left(\frac{\partial\Delta G}{\partial V}\right)^2.
$$

Reuse automatic differentiation with `create_graph=True`. Check angular units and do not detach the baseline gain from the angle graph before differentiating. The RF reference `x0` is frozen, but its angular derivatives must remain available. Verify $s_{ang}(x_0)=0$ and finite gradients. Use a consistent branch around beam switches; flag nondifferentiable points.

### 4.3. MR-dependent model-error term

For a first implementation use a local linear-growth prior on uncertainty as a function of intervention magnitude:

$$
 d^2(x,x_0)=\left(\frac{E\!\operatorname{-}TILT-E\!\operatorname{-}TILT_0}{\ell_V}\right)^2+\left(\frac{E\!\operatorname{-}AZIMUTH-E\!\operatorname{-}AZIMUTH_0}{\ell_H}\right)^2,
$$

$$
\boxed{s_{model,i c}^2(x)=q_{cal,i c}^2\,d^2(x,x_0).}
$$

`ell_V`, `ell_H` are positive angular scales (degrees). Make them configurable. For tilt, start with an illustrative sensitivity grid of 2, 4 and 8 degrees; choose azimuth scales from the relevant beam widths and allowed RF range and document them. No universal scale is implied. If azimuth is frozen or has zero gradient, its contribution is zero when unchanged. Do not fit the intervention scale from baseline residuals alone: at x0 this term is identically zero and `ell` is not identifiable. If actual before/after data become available, calibrate `ell` against errors of **changes** in matched links, with a separate validation set.

The design ensures large baseline profile mismatch leads to less trust in a given nonzero intervention, while the extra model uncertainty vanishes at x0. This is a proposed prior for local interventions, not a physical theorem: even a perfect baseline fit does not guarantee a correct gain derivative. Retain a pooled scale/floor only if justified by calibration or an explicitly stated prior.

### 4.4. Avoid double-counting angular error

The raw beam-profile residual already contains possible AoA errors. Adding its full scale to the angular propagation term assumes independent error components, which is not automatically true.

Implement the full residual scale as a **conservative sensitivity variant**, not as an independently calibrated antenna-model variance. As a diagnostic, estimate the expected baseline profile mismatch due to the fixed angular prior. Let `J0` be the `n x 2` Jacobian of beam gains at x0 with respect to H,V, and `P=I-11^T/n` the centering projector. Then

$$
q_{ang,0}^2=\frac{\operatorname{tr}(P J_0\Sigma_a J_0^T P)}{n-1},\qquad \Sigma_a=\operatorname{diag}(\sigma_H^2,\sigma_V^2).
$$

Under the linearization and independent-component assumptions, a candidate residual-only variance proxy is `max(q^2 - q_ang,0^2, 0)` (also subtract independent beam measurement noise only if known). Shrink and calibrate that proxy with a held-out predictive variance that includes the angular component; otherwise it is not calibrated. This subtraction is approximate and can be unstable for small `n`. Compare it with the full-residual variant, report the frequency of zero/negative pre-clamp values, and do not overstate the separation of physical sources. Keep H,V constants in all variants.

### 4.5. Total variance

First-pass model, with explicitly stated independent-component assumption:

$$
\boxed{s_{ic}^2(x)=\sigma_{base,ic}^2+s_{ang,ic}^2(x)+s_{model,ic}^2(x).}
$$

`q_cal` or the residual-only variant is cached; only the angular and intervention terms change during optimization. For the pure snapshot-change convention set `sigma_base=0`; then both counterfactual terms vanish at x0. For an absolute/future RSRP convention `s(x0)=sigma_base`. These are different estimands; label them clearly.

## 5. Integrate into the existing UQ pipeline

Replace the old `sigma_R(m)` piecewise lookup in the new experimental mode with the baseline + MR model term above; retain the legacy mode for reproducible comparison. Do not silently add the new term on top of the old 4 dB table. The existing angular term stays, subject to the same-branch baseline audit.

Keep the existing safe-RSRP interface and objective unchanged:

$$
r^{safe}_{ic}(x)=m_{ic}(x)-z s_{ic}(x),\qquad z=1.645\ \text{(existing default)}.
$$

Pass the new `s_ic(x)` to the existing coverage and reporting code; do not change handover or correlation assumptions in this task. The 1.645 multiplier is a risk/stress setting unless the target prediction error distribution is validated.

Implementation sketch (PyTorch-like pseudocode; use existing project interfaces):

```python
# offline at x0: aligned to MR–cell link indices
q_cal, n_beams, fallback = build_calibrated_beam_profile_scale(raw_mrs, x0)
# cache q_cal and the optional residual-only scale; never recompute from x

# differentiable runtime
x_delta = x - x0
# index/gather RF changes by each link's cell ID
D2 = (delta_tilt / ell_v)**2 + (delta_azimuth / ell_h)**2
s_model2 = q_cal.square() * D2

g_delta = gain(x, H, V) - gain(x0, H, V)
# compute linkwise partial derivatives; check no cross-link mixing
jH, jV = linkwise_angle_grad(g_delta, H, V, create_graph=True)
s_ang2 = (sigma_H * jH)**2 + (sigma_V * jV)**2
s2 = sigma_base**2 + s_model2 + s_ang2
# A smooth sqrt near zero avoids NaN gradients. Subtract sqrt(eps)
# if using this smoothing so the zero-baseline convention is exact.
s = torch.sqrt(s2 + eps2) - eps
r_safe = m - z * s
```

Use a small documented `eps` in dB (`eps2=eps**2`); check numerical impact. For exact reporting use `sqrt(s2)` without smoothing when no derivative is needed. Preserve tensor alignment, invalid-link masks, device/dtype and batching. Validate that `z=0` reproduces the corresponding deterministic objective.

## 6. Required experiments and deliverables (MR level)

1. **Baseline x0 audit:** verify offset conventions, baseline identities, avg/max mismatch distribution, measured/predicted beam profiles, beam ID matching rate and number of usable beams per MR. Report the discrepancy of `cellRsrpCalc` versus consolidation of observed beam RSRPs separately.
2. **Baseline calibration:** show held-out beam prediction results before/after scale calibration, test interval reliability, comparison with constant pooled scale, and distribution of raw/shrunk/calibrated MR scales. Plot examples for representative MRs; report fallback rate. Do not label x0 anchoring as independent validation.
3. **MR-level perturbation test:** use actual allowed tilt changes, including 0, +/-1, +/-2 degrees and additional permitted values. At fixed MR, plot nominal RSRP, angular uncertainty, model uncertainty and safe RSRP versus tilt. Compare links with low/high `q_cal` and similar baseline RSRP. Include any best-beam switching cases.
4. **Ablation:** legacy UQ, fixed baseline only, angular only, MR model term only, and full model (both full-residual and, if feasible, angular-adjusted proxy). Compare under identical nominal predictions. The purpose is to show what contributes to uncertainty, not to demand an improvement in nominal coverage.
5. **Tests:** `Delta G(x0)=0`, zero intervention variance at x0, correct total baseline scale, invariance of `q` to a common dB shift, correct fallback behavior for n=0/1/2, finite autograd gradients (including x0), expected effect of larger `q_cal` at a fixed nonzero intervention, `z=0` regression test, and no invalid-link leakage. Check finite-difference vs autograd away from beam-switch discontinuities.
6. **Deliverables:** implementation + tests, a concise report with actual schema mapping, calibration protocol and metrics, MR-level plots, selected hyperparameters and provenance, limitations, and a reproducible run command. Do not initiate broader network optimization experiments until this MR-level check is complete.

## 7. Acceptance criterion

The new model must assign a defensible, individually estimated quality score to each supported MR–cell link at x0, demonstrate out-of-fit baseline beam calibration, and propagate that score into a differentiable, configuration-dependent uncertainty at x. Separate measurement noise, angular error and counterfactual model error conceptually. Clearly distinguish what is identified from existing CHR from what is still a prior requiring intervention data.

## Comments 1

Review of the first MR-level reconstruction report. The raw per-MR beam-profile mismatch is informative: positional matching gives median q = 6.16 dB (p95 = 13.24 dB), versus 9.21 dB with naive label matching, and 4.95 dB when excluding the wide beam. However, fix the following issues before integrating the scale into UQ. Keep the work at MR level; do not modify the handover model or initiate coverage optimization. Keep sigma_H = sigma_V = 2 degrees.

### 1. Fix the pooled variance calculation (mandatory)

The reported q_pool = 2.68 dB is inconsistent with the reported centered residual standard deviation of 6.41 dB, assuming both statistics use the same valid residuals and MRs. From the estimator in Section 3.3 and the definition of q_i,

$$
q_{pool}^2 = \frac{\sum_i (n_i-1)q_i^2}{\sum_i(n_i-1)}
=\frac{\sum_i\sum_k e_{ik}^2}{\sum_i(n_i-1)}.
$$

Because the mean residual within each MR is zero by construction, the population variance of the concatenated residuals is

$$
\sigma_e^2=\frac{\sum_i\sum_k e_{ik}^2}{\sum_i n_i}.
$$

Therefore,

$$
q_{pool}=\sigma_e\sqrt{\frac{\sum_i n_i}{\sum_i(n_i-1)}}.
$$

The reported counts for n=2,...,8 are 306, 362, 538, 580, 531, 680, 1832. They imply 4,829 MRs, 29,352 valid beam residuals and 24,523 residual degrees of freedom. Thus the implied pooled scale on this sample is approximately 7.01 dB, not 2.68 dB. Using a sample rather than population variance for sigma_e makes a negligible difference here.

Check the actual masks, sample membership, weights, denominator and units. Print the total residual sum of squares, total valid beam count, MR count, total degrees of freedom and both independently computed pooled estimates. If the reported scales refer to different samples, identify them explicitly and reconcile the numbers on an identical sample. The explanation that numerous low-error beams make the pooled scale smaller than the concatenated residual standard deviation does not hold for the stated estimator on the same residual set.

Recompute the pooled scale for every matching variant, the shrinkage estimates (including their quantiles) and all dependent outputs. Use training-only pooled statistics for calibration/test evaluation; the 7.01 dB calculation above is a consistency check on the reported sample, not a prescribed training prior. Add an automated test of the pooled variance identity.

### 2. Validate the beam matching across cells

The newly identified columns are MR_SC_Info.beamRsrp (invalid value -999) and MR_SC_BeamRsrp_Index (invalid label -1). The correlation analysis on 400 MRs of one cell favors positional matching, but it does not establish a universal beam mapping.

Repeat the matching audit across all 54 supported cells and available antenna/library configurations. Compare positional, naive label, fixed shifted label and, if useful, the best one-to-one assignment of measured positions to library beams. Fit any inferred mapping on training MRs and verify on separate MRs. Report per-cell matching stability, sample counts, missing/invalid entries and errors on identical valid subsets. Do not select a separate permutation for each MR merely to minimize its residual. Document any unresolved mapping cases rather than treating them as random antenna-model uncertainty.

### 3. Investigate the wide beam and systematic model bias

The drop in median q from 6.16 to 4.95 dB after excluding beam 0 is interesting, but the two reported variants have different sample sizes. Repeat the comparison on a matched MR subset with a valid wide beam and sufficient narrow beams.

Fit the nuisance offset using only the narrow beams and independently predict the wide beam:

$$
\hat b_{i,narrow}=\operatorname{mean}_{k\in B_{i,narrow}}(y_{ik}-G_{ik}(x_0)),\qquad
e_{i0}^{held}=y_{i0}-\hat b_{i,narrow}-G_{i0}(x_0).
$$

Report the signed residual distribution, mean/median bias, MAE/RMSE and dependence on hAoA, vAoA, cell and antenna configuration. Inspect residual bias for every beam as well, using held-out predictions where possible. Check the library/deployed power offsets, beam direction and gain conventions, especially for the wide beam. A systematic signed bias is potentially a correctable model error, not automatically zero-mean uncertainty.

Do not remove the wide beam from the production RSRP model or introduce gain corrections without separate evidence and a documented validation comparison.

### 4. Complete independent baseline calibration at x0 (mandatory)

The reported standard deviation of e_ik/q_i = 0.914 is not independent evidence of calibration. By construction, for q_i > 0,

$$
\sum_k e_{ik}^2/q_i^2=n_i-1,
$$

and each MR's standardized residuals have zero mean. For the reported counts, assuming all these MRs have positive q_i, the concatenated population standard deviation is therefore

$$
\sqrt{24523/29352}\simeq 0.914.
$$

This is an algebraic identity, not a predictive reliability test. Handle any zero-q MRs explicitly.

Perform the leave-one-beam-out protocol in Section 3.4: fit the offset and shrinkage scale without the held-out beam; predict that beam; fit a global calibration multiplier on a separate calibration split; evaluate empirical 68%, 90% and 95% interval coverage, NLL, MAE/RMSE and bias on an untouched test split. Include offset-estimation uncertainty, compare to a pooled constant scale, and assess whether individual MR scales improve held-out prediction relative to the constant baseline. Report results by beam count and beam type. Respect MR/cell grouping and reported-beam selection/censoring. Do not infer counterfactual interval calibration from this baseline test.

### 5. Characterize the MR-level error

Inspect q and calibrated held-out errors as functions of MR_SC_Info.cellRsrp, MR_SC_Info.hAoA, MR_SC_Info.vAoA, number of valid beams, cell and beam type. Show counts and uncertainty of summaries; control for beam count and wide-beam inclusion when comparing groups. Identify angular regions with systematic mismatch, and distinguish bias from residual spread. The spread of raw q alone does not prove that individual scales improve prediction: this must be established by the held-out test.

Return a short follow-up report with the corrected statistics, mapping audit, wide-beam diagnostics, and held-out calibration plots/metrics before proceeding to the configuration-dependent error term. All observed RF configurations in the current report are E-TILT=6 degrees and E-AZIMUTH=0 degrees. The resulting baseline reconstruction calibration is not a calibration of the derivative of RSRP with respect to tilt or azimuth; intervention scales remain priors until before/after data are available.
