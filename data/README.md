# Experimental data and fitting splits

The raw directory contains ten GB18030 instrument exports: three cyclic segments and one monotonic test for PIB, and three cyclic segments and three monotonic tests for TBBA. The three segments for each material belong to one continuous 100-cycle test. File hashes are in [raw_manifest.json](raw_manifest.json).

Cyclic specimens were 4 mm wide with a 25 mm gauge length, thicknesses of 0.686 mm for PIB and 0.714 mm for TBBA, and a reported rate of 50 mm/min. Engineering strain is crosshead travel divided by gauge length. Engineering stress uses the initial area. Raw time, negative load, and low-strain plateaus are retained.

For TBBA monotonic tension, the specimen thicknesses are 0.594 mm (A), 0.768 mm (B), and 0.714 mm (C). Each specimen's dimensions are read from its instrument export. The pre-peak portions of A/B are used for training and C is held out. Cycles divisible by five are held out while the material state advances continuously through all cycles. The observation baseline is modeled with a single global linear term. The monotonic load drop was not used to identify fracture or damage.

For PIB, loading and unloading from all 100 cycles are interpolated to common strains and averaged with equal weights. An Ogden curve is fitted to the midpoint. The separate monotonic PIB file is used for a path check.

[PIB self-consistent paths](../reference/sc_paths/PIB) are synthetic homogenization data. [First-cycle outputs](../reference/cycle1) are archived COMSOL results. Net loop work includes changes in stored energy, plasticity, and observation effects. Within-specimen holdout cycles provide a separate check from testing independent replicate specimens.
