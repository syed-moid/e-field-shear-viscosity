# Release checklist

Steps for the author at release. None of them has been done yet.

1. Re-run the full pipeline and checks from a clean checkout:
   - `uv sync` and `uv run pytest` (all pass, apart from tests that need the zero-field study's raw files);
   - regenerate `data/processed/` with the scripts listed in `data/README.md`, then `scripts/build_numbers_ledger.py`
     and `scripts/build_data_inventory.py`; `git status` must show no change;
   - run `scripts/check_manuscript_numbers.py` on every section of the main text and the supplement (0 mismatches).
2. Confirm that every input in `provenance/inputs.csv` matches its SHA-256 (`tests/test_provenance.py`) and that the
   licence column of `data/README.md` has no "unknown" entry.
3. Make the GitHub repository public.
4. Tag the release commit (for example `v1.0.0`) and create the GitHub release.
5. Create the archive record from that release (`.zenodo.json` supplies the metadata) and note the version DOI and
   the concept DOI.
6. Fill in the DOI in:
   - `CITATION.cff` (`doi:` field, and set `version:` to the tag);
   - `.zenodo.json` (if the record is edited later);
   - the data-availability statement and the repository reference of the main text;
   - the repository reference of the supplement.
7. Rebuild the documents, re-run the number checker and confirm that the cited version matches the tag.
