# Ver1.0 material cards

The baseline uses the near-elastic PIB average and one TBBA viscoelastoplastic parameter set. Earlier recovery, low-yield, and dual-regime candidates are kept in the separate research archive.

## Shared composition

The dry mass fractions are 80% Si, 11% sulfide electrolyte (SE), 4.66% binder, and 4.34% conductive carbon (0.15% CNT and 4.19% VGCF). Reference porosity is 30%. Phase densities are 2330, 1850, 1000, and 1800 kg/m³ for Si, SE, binder, and carbon. Both binder densities are estimated.

Divide each dry mass fraction by its density, normalize the solid volumes, and multiply by 0.70. Electrode volume fractions Si/SE/binder/carbon/pore are 0.5075693871/0.0878986716/0.0688885861/0.0356433552/0.30. Reference density is 1478.2958398 kg/m³.

For Si, E = 163 GPa and ν = 0.223. The internal SE phase uses E = 27.4 GPa and ν = 0.37. Carbon uses E = 10 GPa and ν = 0.30. These are published proxies, including graphite for conductive carbon. The separate macroscopic SSE layer uses 20 GPa. PIB uses a 2.5 GPa bulk modulus from a PIB-85000 reference. TBBA is assigned half that value, 1.25 GPa. Intrinsic binder bulk modulus is time independent. Phase redistribution can still relax the effective electrode bulk modulus.

See [adopted setup](common/adopted_setup.json), [public sources](common/public_sources.json), and [phase properties](common/material_reference.json). The baseline assumes isotropic spherical phases, perfect solid bonding, and zero pore stiffness. Binder bridges, conductive networks, lithiation softening, interface damage, and pore compaction are outside the model.

## PIB

- [Neat binder](PIB/PIB_average_Ogden_verified_card.json) fits the 100-cycle midline using one Ogden term, G = 181307.060104 Pa, exponent 3.719255813, and K = 2.5 GPa. Its convention is Wiso = 2G/a² × (Σλ̄ᵢᵃ − 3). Convert parameters when using a different energy convention.
- [Electrode macro card](PIB/PIB_electrode_macro_card.json) uses a conservative six-coefficient invariant energy with K₀ = 15.324812168 GPa and G₀ = 9.976375387 GPa. The COMSOL expression and [MATLAB entry](../src/matlab/apply_pib_electrode_macro_material.m) are provided.
- [Phase parameters](PIB/parameters.json), [finite-F SC expressions](PIB/finite_sc_expressions.json), and [path catalog](PIB/path_catalog.json) describe the synthetic multiaxial runs.

Neat-film fit NRMSE is about 2.983%. The adopted energy surrogate has maximum training, holdout, and refinement errors of 2.775%, 2.217%, and 2.837% against SC paths in the selected domain. The wide-domain six-term candidate had a 6.579% maximum error and exceeded the 3% target. Error at the first-cycle value of 0.0694 remains unknown. Maxwell and plastic terms are omitted as a modeling approximation.

## TBBA

- [Adopted neat-binder fit](TBBA/TBBA_joint_candidate.json) retains its historical filename. G∞ = 146.498465 kPa, Gᵥ = 381.260284 kPa, τ = 1.479517 s, Y = 294.090342 kPa, H₁ = 90.642197 kPa, H₃ = 85231.227731 kPa, Ogden exponent = 2.630748896, and K = 1.25 GPa.
- [Incremental SC parameters](TBBA/incremental_sc_parameters.json) supply the small-mechanical-strain SC core, phase localization and history, and J2 linear/cubic hardening.
- [Unyielded Prony reference](TBBA/TBBA_updated_linear_SC_card.json) has K∞ = 14.956133515 GPa, G∞ = 9.911019479 GPa, branch K/G ≈ 0.259849/0.260570 MPa, and τ ≈ 1.479603 s. The full implementation is needed for plasticity and phase history.

The build step compiles [native TBBA C](../src/native/tbba_sc_thermal.c). The COMSOL generalStressStrain interface uses absolute time, sc_static, and λ_th. Among the 98 states, hist32 is accumulated plasticity, hist97 is time, and hist98 is the binder-phase mechanical strain bound. External stresses are in Pa. See the source for tensor order and internal GPa scaling.

The deployed C source SHA-256 was `fd4e19688ea885da8c0fe0f2803559efcbb4a9ced67df9972db977ab40e38e41`, including the initialization revision and the static substitute step of 1e30 × τ. Compare source, parameters, and responses when build paths change binary hashes.

Cyclic training/holdout NRMSE is 4.31%/3.85% using 180 kPa normalization. Monotonic holdout C peak-normalized RMSE is 5.30%. The small-mechanical-strain kernel uses an objective StVK-type extension. The macroscopic first-cycle error and the basis for the provisional hist98 monitor remain unquantified. Without unloading recovery data, permanent plasticity and slow recovery are not uniquely identifiable. The adopted fit predicts zero permanent plasticity and about 5.36% immediate free residual stretch in the cyclic experiment. Load-loss and wrinkle observation terms are confined to the tensile specimen.

## Regeneration

Use the [data guide](../data/README.md), [Python sources](../src/python), and [reproduction guide](../docs/reproduction.md). Regenerated fits are candidates until separately checked and adopted. The [material index](INDEX.json) identifies the archived baseline cards. Composite-electrode experiments remain necessary for physical validation.
