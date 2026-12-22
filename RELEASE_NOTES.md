# PHASE v7.6.4

- **Temporal collocation threshold.** The default minimum signal-to-noise ratio for collocation in the temporal model is 0.10 again. It had been 100.10 since 2026-07-31, so with the automatic setting the collocation stage almost never ran.
- **Citation metadata.** The repository includes a `CITATION.cff` file with the authors and title of the software.

Temporal results can change for PS whose spline residuals still contain a correlated signal. For these PS the reported uncertainty is that of the collocation stage only and can be smaller than before. The synthetic benchmark of the PHASE paper gives the same values as v7.6.3. Spatio-temporal models are unchanged, and projects with a manual threshold keep their value.

Existing projects are supported. Select **Check for updates** in the hub or download the installer for your platform. The macOS installer targets Apple Silicon and is ad-hoc signed. MATLAB and ESA SNAP are external prerequisites.
