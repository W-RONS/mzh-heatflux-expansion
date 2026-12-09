# Scope and limits

The Ver1.0 baseline includes the PIB near-elastic average and the single TBBA viscoelastoplastic material, a common composition, the original experiments, and the macroscopic model source. The historical sensitivity cards, alternative fits, and full solved MPH files are held in the separate research archive.

See [fit errors and monitoring thresholds](fit_accuracy_and_checks.md) for the experimental fits, approximation to self-consistent calculations, and provisional 0.05 monitoring value. The archived TBBA and PIB metrics reach approximately 0.140 and 0.0694 under different definitions. The approximation errors at those states have not been quantified. Maximum local opening at the paired steel interfaces was about 103.20 µm (TBBA) and 129.22 µm (PIB), pending independent validation of the contact approximation. Accumulated TBBA plasticity was zero in the archived first cycle.

The maximum temperature difference across the electrode over the cycle was approximately 0.106/0.104 K for TBBA/PIB. Near the peak it was about 0.00038 K. The virtual temperatures near 1232/1236 K drive expansion. The constitutive model contains no calibrated high-temperature dependence.

Thermal-cycle mesh and time-step convergence remain unchecked. [Reproduction status](../validation/reproduction_status.json) records implementation checks, unrun stages, and environmental blockers. Physical validation requires independent composite-electrode measurements.

Changing material, contact, driving history, or geometry requires a new run and a new preload background. A continuous 100-cycle simulation must carry over all material state variables, time, temperature, displacement, and the initial fixed fixture reference.
