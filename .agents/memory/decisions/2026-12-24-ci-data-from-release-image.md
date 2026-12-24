# CI takes the LFS data from the pinned release image

- **Date:** 2026-12-24 (owner)
- **Decision:** no workflow checks out with `lfs: true`. `full-assets.yml` and `release.yml` check out without LFS and
  run `scripts/data_from_image.sh`. It takes each LFS file from the release image pinned by digest in
  `.github/data-image.txt`, keeps it only when its sha256 equals its pointer's oid, and downloads from Git LFS only
  the files that fail that test (new or changed after that release). `check_data.py tree` then checks the whole tree,
  as before. `full-assets.yml` runs on pull requests and by hand only, no longer on the push that merges a change or
  on a tag. After a release that changes an LFS file, the pin moves to that release's image (`git-flow.md`, step 5).
  Agents working locally use the LFS files already in the main checkout's `.git/lfs/objects`.
- **Reason (owner, 2026-12-24):** GitHub's notice that 9.02 GB of the account's 10.0 GB of monthly LFS bandwidth was
  used, with the reset on 2027-01-01; then "Yes do both and use local copy of the data if needed", and "We did
  something similarly to krewlyzer should we check that?" The facts, as of 2026-12-24:
  - Since 2026-12-01, full-assets ran 28 times and the release workflow 8 times, each downloading every LFS file
    (about 236 MB, about 300 MB before the slim DGV): about 9 GB. One data change ran full-assets up to five times (PR
    to develop, push to develop, release PR, push to master, tag push).
  - GitHub Packages is free for public packages, and the container registry's bandwidth is free, so a GHCR pull does
    not count against LFS. The image already carries the data inside the installed package.
  - krewlyzer hit its LFS budget on 2026-08-17 and moved to the same pattern (msk-access/krewlyzer,
    `.github/data-image.txt`). Its note gives the reason an Actions cache was not used: a checkout with `lfs: true`
    downloads before any step can cache.
- **Not taken:** an Actions cache of `.git/lfs`, proposed first. Its caches are per branch and are dropped after 7 days
  without use, so quiet weeks and new pull requests would download the data again; the image has neither limit.
- **Amends:** `2026-12-19-data-in-repo-lfs.md`, where the full-assets check and the release pull LFS. The data still
  lives in the repo under LFS, and the wheel and the image still carry it.
