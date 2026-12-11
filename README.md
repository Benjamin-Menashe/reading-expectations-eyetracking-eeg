# Expectation-Management Cues Modify Delayed Processing of Unexpected Words

**Authors:** Benjamin A. Menashe, Oren Kadosh, Yoram S. Bonneh, Michal Ben-Shachar (Bar-Ilan University)  
**Preprint:** [PsyArXiv (`4tfz9_v1`)](https://osf.io/preprints/psyarxiv/4tfz9_v1)

---

## Overview

Simultaneous 500 Hz eye-tracking and EEG study ($N = 30$ native Hebrew speakers) testing how expectation-management discourse cues (*mirative markers*, e.g., *"surprisingly"*) modulate real-time lexical prediction during RSVP sentence reading across a 2 × 2 design (`Expectedness`: expected vs. unexpected × `Mirativity`: neutral vs. mirative):

- **N400 (350–450 ms, EEG):** Mirative cues did **not** eliminate the classic N400 surprisal response at the target word.
- **Oculomotor Inhibition (OMI, 200–600 ms, Eye-Tracking):** Mirative cues significantly modulated **delayed processing** across the target and post-target (`T+1`) words, speeding oculomotor recovery after unexpected words.

![OMI Results](figs/Figure_2_omi_results.png)
![N400 ERP Results](figs/Figure_3_erp_n400.png)

---

## Repository Structure

```text
reading-expectations-eyetracking-eeg/
├── Sent_EEG/
│   ├── eeg_trials_processed.csv        # Trial-level EEG & ET features (P2, N400, Late, OMI)
│   └── eeg_epochs_processed.zip        # 500 Hz EEG epochs (CSV inside zip; read directly by readr)
├── Sent_ET/
│   ├── msbk_leye_trials_processed.csv  # Trial-level microsaccade & blink OMI measures (left eye)
│   └── msbk_leye_epochs_processed.zip  # 500 Hz eye-tracking event epochs (CSV inside zip)
├── preprocessing/                      # Reference preprocessing scripts (raw data excluded)
├── figs/                               # Manuscript figures (.png)
├── stats/                              # Linear mixed-effects (LME) model summaries (.txt)
├── bad_subjects_C3C4.rds               # Excluded EEG subjects (artifact/noise criteria)
├── EEG_2_plot_ERP.R                    # Grand-average ERP waveforms (C3/C4, Fz, Fp1)
├── EEG_3_extract_components.R          # Extract P2, N400, and Late ERP window means
├── EEG_4_LME.R                         # LME models for EEG components & trial-level plots
├── EEG_5_combine.R                     # Combine ERP & point-estimate figures
├── msbk_2_plot_raster.R                # Microsaccade & blink raster plots
├── msbk_3_LME.R                        # Main LME models for OMI duration (msbkRT)
└── msbk_3_LME_msRT_supp.R              # Supplementary LME models for microsaccade RT (msRT)
```

---

## Running the Code

1. Open the repository root as your working directory in R / RStudio (do not change paths inside the scripts).
2. `readr::read_csv()` natively reads the compressed `.zip` epoch files (`Sent_EEG/eeg_epochs_processed.zip` and `Sent_ET/msbk_leye_epochs_processed.zip`), so no manual unzipping is required.
3. Run the analysis scripts in numbered order:
   - **EEG:** `EEG_2_plot_ERP.R` → `EEG_3_extract_components.R` → `EEG_4_LME.R` → `EEG_5_combine.R`
   - **Eye-Tracking:** `msbk_2_plot_raster.R` → `msbk_3_LME.R` → `msbk_3_LME_msRT_supp.R`

---

## Privacy & Data Notes

- **Anonymization:** All participant demographic fields (`date`, `start_time`, `gender`, `yob`) and unaggregated raw recordings are excluded.
- **Self-Contained Epoch Archives:** To host the 500 Hz epoch time-series directly in this repository, `eeg_epochs_processed.zip` contains the 22 analyzed EEG participants (excluding `bad_subjects_C3C4.rds`), analyzed sentence positions (`word_n_in_sentence` 6–8: target, `T+1`, `T+2`), and analyzed channels (`C3C4`, `Fz`, `Fp1`) rounded to `0.001 µV`.
