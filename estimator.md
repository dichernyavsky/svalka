# MR-level RSRP model error estimator

## 1. Idea

Start from the classical radio link budget (in logarithmic units) for an SSB beam $k$:

$$
P_{\mathrm{RX},k}
=P_{\mathrm{TX}}+G_{\mathrm{TX},k}
+G_{\mathrm{UE}}-PL+S-L.
$$

Here $P_{\mathrm{TX}}$ is the reference-signal transmit power (dBm, per reference-signal RE), $G_{\mathrm{TX},k}$ is the beam-specific transmit antenna gain, $G_{\mathrm{UE}}$ is the receive antenna gain, $PL$ is the path loss, $S$ is the signed shadowing contribution (if not already included in $PL$), and $L$ denotes other losses. All gains and losses are in dB.

For one MR and one serving cell, assume that all contributions except the modeled beam gain are common across beams. Group them into one unknown parameter:

$$
\boxed{b=P_{\mathrm{TX}}+G_{\mathrm{UE}}-PL+S-L.}
$$

The existing antenna model supplies $G_k(x_0,H,V)$ for the reported angles and original RF configuration. Any beam-specific transmit-power offsets must be included in $G_k$ consistently, not counted twice. Denote the measured beam RSRP (MR_SC_Info.beamRsrp) by $y_k$. The model then reduces to

$$
\boxed{y_k=b+G_k(x_0,H,V)+e_k,}
$$

where $e_k$ captures the remaining mismatch. The common offset $b$ is an effective link-budget term, not a separately measured path loss.

If the model were perfect, all beams would give the same value of $y_k-G_k$. Equivalently,

$$
y_k-y_l=G_k-G_l.
$$

The unknown propagation term cancels. This is precisely the physical assumption that the MR-level estimator tests without changing the RF configuration.

![SSB beam geometry and the UE direction in horizontal and vertical planes](estimator_beams.svg)

At the reported direction (H, V), the gain model evaluates every beam pattern to obtain $G_k(x_0,H,V)$. CHR provides the measured RSRP of those beams. The figure is schematic, not a measured antenna pattern; AoA is a proxy for the effective propagation direction. B0 denotes the wide beam in the antenna library, shown with an orange dashed outline.

## 2. Inputs

| Symbol | Actual field / source |
|---|---|
| Cell | **CellIndex** |
| $y_k$ | **MR_SC_Info.beamRsrp** (dBm; -999 invalid) |
| Beam label | **MR_SC_BeamRsrp_Index** (-1 invalid) |
| $H,V$ | **MR_SC_Info.hAoA**, **MR_SC_Info.vAoA** |
| $x_0$ | ParameterRf_org.csv: **E-TILT**, **E-AZIMUTH** |
| Beam library selection | engineer_param_base.csv: **Antenna_Type**, **Maxbeamnum**, **RimAlgoSwitch** |
| $G_k$ | ExplicitAntennaGain evaluated at $x_0$ |

Use the audited positional matching: compare position $k$ of the measured RSRP vector with library beam $k$. This is an empirical mapping supported by this dataset, not a universal rule. Preserve original positions when filtering invalid beams.

Neither **MR_SC_Info.cellRsrp** nor **MR_SC_Info.cellRsrpCalc** is needed for this estimator.

## 3. Estimate the error for one MR

Compute $b_k=y_k-G_k$. The best common offset in least squares is

$$
\hat b=\arg\min_b\sum_k(y_k-b-G_k)^2
=\frac{1}{n}\sum_k(y_k-G_k).
$$

Example with four valid beams (illustrative values):

| Beam | Measured $y_k$ (dBm) | Gain $G_k$ (dB) | $b_k$ (dBm) | Predicted $\hat y_k$ (dBm) | Residual $e_k$ (dB) |
|---|---:|---:|---:|---:|---:|
| 1 | -110 | 10 | -120 | -113 | +3 |
| 2 | -109 | 15 | -124 | -108 | -1 |
| 3 | -106 | 20 | -126 | -103 | -3 |
| 4 | -110 | 12 | -122 | -111 | +1 |

Here $\hat b=-123$ dBm and $\hat y_k=\hat b+G_k$.

![Fitting the common propagation term and measuring the remaining beam-profile mismatch](estimator.svg)

Changing $b$ shifts all predicted powers together but cannot change the relative beam profile. The remaining residuals measure the mismatch that cannot be removed by fitting a common propagation term.

$$
e_k=y_k-\hat b-G_k,\qquad
\boxed{q_i^2=\frac{\sum_{k=1}^{n_i}e_{ik}^2}{n_i-1}}.
$$

The denominator is $n_i-1$ because one parameter was fitted. In this example, $q_i=\sqrt{20/3}=2.58$ dB. This is one model-quality score per MR. Equivalently,

$$
q_i^2=\frac{1}{n_i(n_i-1)}
\sum_{k<l}[(y_{ik}-y_{il})-(G_{ik}-G_{il})]^2.
$$

The estimator is invariant to a common RSRP shift and directly tests the relative powers predicted by the model. It captures combined model/input mismatch, including AoA errors, multipath, measurement noise and imperfect beam geometry; it is not a pure antenna-pattern variance.

## 4. Stabilize the estimate (shrinkage)

An MR with two valid beams gives only one residual degree of freedom. Use the training-set pooled variance as a prior:

$$
q_{\mathrm{pool}}^2=
\frac{\sum_i\sum_k e_{ik}^2}{\sum_i(n_i-1)}
=\frac{\sum_i(n_i-1)q_i^2}{\sum_i(n_i-1)}.
$$

$$
\boxed{
\tilde q_i^2=w_iq_i^2+(1-w_i)q_{\mathrm{pool}}^2,\qquad
w_i=\frac{n_i-1}{n_i-1+\nu}.
}
$$

The current implementation uses $\nu=4$: fewer valid beams means more weight on the pooled estimate. For fewer than two valid beams, use a flagged pooled fallback.

Corrected reported results: 4,829 MRs, 29,352 valid beam measurements, $q_{\mathrm{pool}}=7.01$ dB, median $q_i=6.16$ dB, median $\tilde q_i=6.58$ dB.

## 5. Connection to UQ

The anchored RSRP model predicts a gain difference $\Delta G(x)=g(x)-g(x_0)$ using a consistent gain definition. Its counterfactual error is the change in model discrepancy between configurations. A large baseline $q_i$ is a reason to distrust the modeled response for that MR, but does not directly measure the response error.

A proposed local uncertainty prior is

$$
s_{\mathrm{model},i}^2(x)=q_{i,\mathrm{cal}}^2
\left[
\frac{(\Delta\mathrm{Tilt})^2}{\ell_V^2}
+\frac{(\Delta\mathrm{Azimuth})^2}{\ell_H^2}
\right].
$$

This term vanishes at $x_0$. Calibrate the baseline scale $q_{i,\mathrm{cal}}$ on held-out beams: fit the offset and scale without the test beam, then evaluate its prediction error. The intervention scales $\ell_V,\ell_H$ remain priors without before/after RF data. Keep HAOA/VAOA uncertainties at 2 degrees; check for possible double-counting of angular errors.

The diagnostic offset does not replace the production RSRP anchor. No change to handover or coverage optimization is implied.

See [MR_level_UQ_calibration.md](MR_level_UQ_calibration.md) for the full task and calibration protocol.
