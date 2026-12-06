# Maintenance

- Preserve the original research files outside this checkout.
- Support linear standard L-peptides with charged termini initially. Do not silently add caps, disulfides or protonation prediction.
- Keep CHARMM36m and AMBER ff19SB settings separate. Preserve CMAP and water/ion parameters on conversion.
- Do not describe mocked command tests as molecular-dynamics validation.
- Run `python -m unittest discover -s tests -v` after changes to planning or execution.
- Keep force-field distributions, local paths, logs and trajectories outside Git. Cite dependencies separately from the workflow author's contribution.
- Never submit cluster jobs, commit or push without user authorization.
