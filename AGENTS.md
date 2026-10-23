# Repository scope

Read README.md, docs/reproduction.md, materials/INDEX.json and validation/reproduction_status.json. This is the five-layer 10 MPa equivalent-heat model, not the separate 50 kPa particle task.

Preserve materials/, data/raw/ and reference/. New outputs belong in an explicit work/ run. Do not auto-run full cycles or resume paused tasks; preparing a repository does not authorize 100 macro cycles. Keep all 98 TBBA states and absolute time continuous for future cyclic work. Subtract preload stress tensors before von Mises evaluation.

On the original machine, all generated files remain on external MZH storage and Python uses the configured Agent interpreter. Configure software and a short external runtime_root in ignored config/local.json. Never commit login.properties, preferences, tokens, binary material libraries, solved MPH or work/ output. Do not alter global or installation security policy. Stop and report environment restrictions if the project session cannot load its external material.

Distinguish file checks, implementation verification, material qualification and physical validation. Current first-cycle reference exceeds material qualification and has unvalidated steel-contact opening. Keep these limitations visible. Regenerated candidates are not automatically adopted or physically validated.
