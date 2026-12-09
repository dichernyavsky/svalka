# MR-level RSRP model error estimator

## 1. Idea

The RSRP of beam $k$ is described by the link budget:

$$
\mathrm{RSRP}_k=P_{\mathrm{TX}}+G_k-PL.
$$

$P_{\mathrm{TX}}$ is the reference-signal transmit power per RE, $G_k$ is the beam gain towards the UE, and $PL$ is the effective path loss (including other common gains and losses).

For one MR, assume that $P_{\mathrm{TX}}$ and $PL$ are the same for all beams. Define $b=P_{\mathrm{TX}}-PL$. Let $y_k$ be the measured beam RSRP. Then

$$
\boxed{y_k=b+G_k(x_0,H,V)+e_k,}
$$

where $G_k$ is calculated by the existing antenna model at the original RF configuration $x_0$, and $e_k$ is the error. Include any beam-specific power offsets in $G_k$ only once.

If the model were perfect, the difference between two measured beam RSRPs would equal the difference between their gains:

$$
y_k-y_l=G_k-G_l.
$$

The unknown $b$ cancels. We can therefore test the model using the measured beams of a single MR.

![SSB beam geometry and the UE direction in horizontal and vertical planes](estimator_beams.svg)

For the reported angles $(H,V)$, the model calculates one gain per beam. CHR provides one measured RSRP per reported beam. B0 is the wide beam (orange dashed outline). The beam patterns are schematic; the reported AoA is used as the direction input.

## 2. Inputs

| Symbol | Field / source |
|---|---|
| Cell | **CellIndex** |
| $y_k$ | **MR_SC_Info.beamRsrp** (dBm; -999 invalid) |
| Beam label | **MR_SC_BeamRsrp_Index** (-1 invalid) |
| $H,V$ | **MR_SC_Info.hAoA**, **MR_SC_Info.vAoA** |
| $x_0$ | ParameterRf_org.csv: **E-TILT**, **E-AZIMUTH** |
| Beam library | engineer_param_base.csv: **Antenna_Type**, **Maxbeamnum**, **RimAlgoSwitch** |
| $G_k$ | ExplicitAntennaGain at $x_0$ |

Use positional matching: compare position $k$ in the measured vector with beam $k$ in the library. This is supported by the current data but is not proven for every cell. Keep original positions when removing invalid beams.

The estimator does not use **MR_SC_Info.cellRsrp** or **MR_SC_Info.cellRsrpCalc**.

## 3. Error for one MR

Each beam gives an estimate of the same unknown $b$:

$$
b_k=y_k-G_k.
$$

If the model is correct, all $b_k$ should be equal. Fit a single common value by minimizing the squared RSRP errors:

$$
\hat b=\arg\min_b\sum_k(y_k-b-G_k)^2
=\frac{1}{n}\sum_k(y_k-G_k).
$$

Example with four valid beams (illustrative values):

| Beam | Measured $y_k$ (dBm) | Gain $G_k$ (dB) | $b_k$ (dBm) | Predicted $\hat y_k$ (dBm) | Error $e_k$ (dB) |
|---|---:|---:|---:|---:|---:|
| 1 | -110 | 10 | -120 | -113 | +3 |
| 2 | -109 | 15 | -124 | -108 | -1 |
| 3 | -106 | 20 | -126 | -103 | -3 |
| 4 | -110 | 12 | -122 | -111 | +1 |

Here $\hat b=-123$ dBm and $\hat y_k=\hat b+G_k$.

![Fitting the common propagation term and measuring the remaining beam-profile mismatch](estimator.svg)

Changing $b$ shifts the predicted RSRP of all beams by the same amount. It cannot change the shape of the beam profile. The remaining errors show how poorly the model reproduces the measured differences between beams.

For MR $i$ with $n_i$ valid beams:

$$
e_{ik}=y_{ik}-\hat b_i-G_{ik},\qquad
\boxed{q_i^2=\frac{\sum_k e_{ik}^2}{n_i-1}}.
$$

We divide by $n_i-1$ because we fitted one parameter. In the example, $q_i=\sqrt{20/3}=2.58$ dB.

Equivalently, the same error can be calculated directly from beam differences:

$$
q_i^2=\frac{1}{n_i(n_i-1)}
\sum_{k<l}[(y_{ik}-y_{il})-(G_{ik}-G_{il})]^2.
$$

Thus $q_i$ is one error estimate per MR. It includes any mismatch caused by the antenna model, AoA errors, multipath, measurement noise or incorrect beam matching. It is not a pure antenna-gain error.

## 4. Shrinkage

With only two valid beams, the individual error estimate is unreliable. Calculate a common variance over the training MRs:

$$
q_{\mathrm{pool}}^2=
\frac{\sum_i\sum_k e_{ik}^2}{\sum_i(n_i-1)}
=\frac{\sum_i(n_i-1)q_i^2}{\sum_i(n_i-1)}.
$$

Combine the individual and common estimates:

$$
\boxed{
\tilde q_i^2=w_iq_i^2+(1-w_i)q_{\mathrm{pool}}^2,\qquad
w_i=\frac{n_i-1}{n_i-1+\nu}.
}
$$

The current implementation uses $\nu=4$. Fewer valid beams means more weight on the common estimate. For fewer than two valid beams, use the pooled value and flag the fallback.

Reported results: 4,829 MRs, 29,352 valid beam measurements, pooled error 7.01 dB, median raw error 6.16 dB, median shrunk error 6.58 dB.

## 5. Connection to UQ

The RSRP model predicts a change in gain:

$$
\Delta G(x)=g(x)-g(x_0),
$$

using the same gain definition at both configurations. If the model poorly describes a particular MR at $x_0$, we have less reason to trust its predicted RSRP change. But $q_i$ does not directly measure that change error.

The proposed model-error variance is

$$
s_{\mathrm{model},i}^2(x)=q_{i,\mathrm{cal}}^2
\left[
\frac{(\Delta\mathrm{Tilt})^2}{\ell_V^2}
+\frac{(\Delta\mathrm{Azimuth})^2}{\ell_H^2}
\right].
$$

It is zero when the RF parameters are unchanged. Calibrate $q_{i,\mathrm{cal}}$ at $x_0$ by predicting held-out beams using the offset and error scale fitted on the other beams. The scales $\ell_V,\ell_H$ cannot be calibrated without before/after RF data.

Keep HAOA/VAOA uncertainties at 2 degrees and check whether their contribution is already included in the beam errors. The fitted $\hat b$ is used only for this error estimate; do not replace the existing RSRP anchor or change handover or coverage optimization.

See [MR_level_UQ_calibration.md](MR_level_UQ_calibration.md) for the full task.
