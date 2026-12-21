# OncoKB is a live call

- **Date:** 2026-12-19
- **Decision:** OncoKB is a live call with the host's own token (`ONCOKB_TOKEN`). Only gene names and the SV type are
  sent. With no token or no network the OncoKB columns stay empty with one warning, and only the MSK wording's
  "fusion"/"rearrangement" choice falls back to the bundled January 2019 list, so the profile columns stay stable on
  HPC. The token is never logged.
- **Not taken:** using the 2019 list as the source of OncoKB status.
- **Source:** spec section 4 "OncoKB"; open question in section 6 (do HPC compute nodes reach the internet?).
