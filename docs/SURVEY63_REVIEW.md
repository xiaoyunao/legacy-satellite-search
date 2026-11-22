# Dual-scale survey63 review

The visual reference is the paired [survey63 wide panel](https://github.com/xiaoyunao/legacy-satellite-search/blob/b70e5ae7f664214792bda94ea55514589a72b000/results/v11/figures/survey63.png) and [survey63 core panel](https://github.com/xiaoyunao/legacy-satellite-search/blob/b70e5ae7f664214792bda94ea55514589a72b000/results/v11/figures/survey63_core.png). Both are rendered through `paper_diagnostic.py`. The updated release preserves the identities, screen, audit probabilities, membership files and representative mode from the delivered v14-final-3. It keeps the same 120 review units, including its frozen audit controls, and all 163 machine-evaluated units.

Each main page shows the 1.5° square wide view with a 1.62′ Gaussian and the 0.5° square core view with a 0.5′ Gaussian. Both groups retain the original six panels. The radial profile, local on–off aperture and CMD background use the same saved distance, position and fitted radius on both views. The sky maps show the two requested fields at the requested smoothing widths. Candidate headers show the anonymous alias, distance modulus, half-light radius and the saved C TS. The A discovery score, absolute coordinates, true names and audit assignment remain private.

The figure closure uses the production aperture and masks. A gray map pixel has insufficient valid support for that statistic. The on–off and Hess labels describe local nominal contrasts. They do not include a search trials correction. In crowded panels, the rendered member circles and points use a deterministic subset that retains the strongest sources and represents a range of other saved probabilities. The masks, counts, science values, CMD histograms and full C records are evaluated without display thinning.

Hercules, DELVE 5, a galaxy fragment, a known stellar environment, an ordinary L0 and a measured coverage edge were assembled as six real pilot pages. Side-by-side checks against the two v11 references verified the panels, scales and portrait layout. The boundary pilot has a fitted radius of 22.4′, larger than the half-width of the core image. Lower-support parts of that field appear gray. Isolated membership circles demonstrate the original fit-domain evidence without blanketing the map.

The optional supplement provides a wide six-panel view for each of the 451 alternate modes already retained in the prior presentation. A separate machine-screened PDF provides both scales for each of the 43 units outside the frozen human sample, with the archived machine evidence flags. The original 765-view ledger, all C variants, source image evidence and private environment annotations remain available through the sealed crosswalk. The latter does not enter the anonymous ZIP.

## Reproduce on NERSC

Use the approved project environment on allocated CPUs and the frozen `tan_v3` archive. Once the real pilot receipt is accepted, use the registered `double_v4` root.

```bash
export PYTHONPATH=src:. MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
private_runs="$LS_SAT_DATA/runs/v14/human_review/final_private"
python -m scripts.v14_double_review all "$private_runs/tan_v3" "$private_runs/double_v4" --workers 30
python -m scripts.v14_double_pdf prepare "$private_runs/double_v4" "$private_runs/double_v4/assembled"
```

Build and verify each PDF with `scripts.v14_double_pdf build` using the project's DejaVu Sans font path. Verify the actual rendered pages independently and bind the private archive and current form through `scripts.v14_double_release`.
