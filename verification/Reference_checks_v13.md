# Source checks for the [V13 audit](../papers/Quantized_Inertia_Audit_v13.pdf)

13 December 2026

## Wide binaries

**[42] Chae et al.** The [article in ApJ 1013, 133](https://doi.org/10.3847/1538-4357/aec134) appeared on 9 December 2026 in the 10 December issue. The publisher PDF matches the supplied journal article byte for byte. Table 2 on pp. 7–9 identifies the 36 retained systems. Figure 16 on p. 23 gives Γ = 0.102 for all 36 and 0.042 for the 34 remaining after excluding pairs 3 and 59. In the lower-acceleration subset the corresponding results are 0.132 and 0.057 for 25 and 23 systems. Figure 26 on p. 31 gives 0.108 for a separate 21-system control. The audit converts the first two central estimates using γ = 10^(2Γ), giving 1.600 and 1.213. See also the [v5 preprint](https://arxiv.org/abs/2601.21728v5).

**[43] Saad and Ting.** The [journal record](https://doi.org/10.33232/001c.170182) is dated 10 September 2026. In the [journal-linked text](https://arxiv.org/pdf/2603.11015v2#page=5), Eq. (12) specifies the broken power law. Table 1 gives the first two posterior summaries. The exact projected-separation variant appears on pp. 7–8, including Appendix A. The March version uses a different prior. Its median of 1.12 belongs to that earlier analysis.

**[44] Software and posterior draws.** The audit checked the [2 July 2026 revision](https://github.com/seratsaad/wb3d-gamma/tree/4333e9fbb437142ce14e01b9451719a79a0113e7) against the Git object identifiers of the analysis script, both input catalogues, both README files and the [posterior archive](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/posterior_samples.npz). All 540 fields in the audit subset matched after joining on the ordered Gaia identifiers of the 36 pairs. The public sample shares 33 pairs with the February list and 32 with the journal list.

For each model, The [verification program](check_released_draws.py) computes the 16th, 50th and 84th percentiles of 12,000 archived γ draws by linear interpolation. The interval endpoints and asymmetric errors agree at the published precision.

- The broken power law gives a median of 0.998439 and a central 68% interval of 0.809449 to 1.239508. These round to **1.00 [0.81, 1.24]**.
- Geometric deprojection gives 1.557046 and 1.375030 to 1.766583. These round to **1.56 [1.38, 1.77]**.
- Geometric deprojection with exact projected separation gives 1.594029 and 1.404144 to 1.819981. These round to **1.59 [1.40, 1.82]**.

Five of the 12,000 geometric draws lie below unity. Their fraction of 0.000417 explains the printed 0.00 at two decimal places. The baseline has 6,036 draws below unity, or 0.503.

The public formula for projected-separation uncertainty gives a median fractional value of 1.876, above unity in 24 of 36 cases. Propagating only distance uncertainty at fixed angular separation gives 0.000881. A full error model would include angular uncertainties and covariances. These comparisons reproduce the archived summaries. They do not identify the run that generated each chain. No new orbit fit was performed.

**[45] Chae, Park and Yoon.** The [v2 reply](https://arxiv.org/pdf/2610.40388v2#page=5) is a preprint submitted on 3 November 2026. The draft header is dated 4 November. Equations (11)–(15) and Figs. 2–6 distinguish the orbital-scale choices. The explicit-scale result is Γ = 0.112 with upper and lower errors of 0.025 and 0.023. The authors explore added radial-velocity scatter up to 250 m/s. Footnote 4 records inadequate convergence at 0.1% separation uncertainty.

## The sign of the α Centauri orbit

**[48] Akeson et al.** The [Astronomical Journal article](https://doi.org/10.3847/1538-3881/abfaff), volume 162, article 14, appeared online on 14 June 2021. Figure 5 on journal p. 11 and [preprint p. 14](https://arxiv.org/pdf/2104.10086#page=14) shows A's radial velocity increasing and B's decreasing over 2008–2016. The difference B minus A therefore decreases. This selects the line-of-sight sign in the adopted convention. The orbital elements and position data come from the two Kervella papers. The value 0.06876 a_Q is the audit's calculation for the norm of the resolved vector mean over one inner orbit with the outer direction fixed.

## Redshift dependence

**[54] Ciocan et al.** The [A&A record](https://doi.org/10.1051/0004-6361/202659230) is volume 709, L16, published online on 19 May 2026. The audit explicitly ties equation numbers to [arXiv v1](https://arxiv.org/pdf/2604.22613v1#page=3). For the fit to the resolved measurements of 79 galaxies, the abstract gives a slope of 1.59 with upper error 0.11 and lower error 0.10. Equation (4) on p. 3 gives 1.59 ± 0.10 at 95% confidence, in units of 10⁻¹⁰ m s⁻² per unit redshift. Figure 3 and Appendix F distinguish that fit from fitting the four binned points. The audit preserves the difference between the two printed errors. The publisher's full text was inaccessible during this check. The comparison applies to the cited preprint.

**[55] Alcock.** The [MNRAS publication](https://doi.org/10.1093/mnras/stag1485) on 7 September 2026 predates the arXiv submission on 30 September. In [Tables 1–2 on pp. 2–3](https://arxiv.org/pdf/2609.38796#page=2), interpreting the plotted bars as one standard deviation gives the power-law exponent 0.78 ± 0.15. The 5.3σ comparison tests the nested zero-exponent hypothesis under that interpretation. The Hubble-tracking model has a corrected Akaike information criterion of 9.2. The fixed exponent of one is a separate calculation in the audit.
