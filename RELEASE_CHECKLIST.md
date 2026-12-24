# Release checklist

1. Check the package version, lock file, CITATION.cff, .zenodo.json and intended tag together.
2. Run the README reproduction steps from a fresh checkout. Check the ledger against both author sources
   with `scripts/check_manuscript_numbers.py SOURCE.md --sections '.*'`. These private sources are not archived.
   Check the plotted files separately against the submission. Verify the release inventory and credits.
3. Confirm that the public Git history contains only material intended for distribution. Removing a file
   from the current archive leaves earlier Git commits intact.
4. For [GitHub archiving](https://help.zenodo.org/docs/vcs/enable-repository/), enable the public repository
   in Zenodo before publishing the GitHub release. Check .zenodo.json because it takes precedence over CITATION.cff.
   Verify the archived tag, licence statement, download and version DOI. Cite that DOI in the main text and supplement.
5. To obtain an identifier before publication instead, use [a draft deposit](https://help.zenodo.org/docs/deposit/describe-records/reserve-doi/)
   and reserve its DOI. Use one archival route per version to avoid duplicate records.
6. Record the concept DOI separately. Do not move a published tag to insert a DOI.
