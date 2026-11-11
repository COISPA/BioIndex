## Submission comments (BioIndex v0.6.5)

This is a package update submission from version 0.6.4 to version 0.6.5.

### Summary of Changes in v0.6.5

This maintenance release enhances the core data merge functions to provide greater flexibility and performance when processing survey datasets:

*   **Multi-species merging support**: Updated `merge_TATB()`, `merge_TATC()`, and `merge_TATBTC()` to handle `species = "all"`. When `species = "all"` is specified, the functions retain all species records from TB and TC tables without filtering by a single MEDITS species code. Output filenames automatically use `"all_species"` as suffix (e.g. `mergeTATB_all_species.csv`).
*   **Optional syntactic validation**: Introduced the `rome_checks` argument (default `FALSE`) in `merge_TATB()`, `merge_TATC()`, and `merge_TATBTC()`. Users can now choose to bypass or explicitly execute internal syntactic checks based on RoME (v0.2.3) logic.
*   **Standardized file output & depth stratum logic**: Ensured robust output directory creation (`file.path(wd, "output")`) and consistent depth stratum calculation across all merge routines.
*   **Documentation & Examples**: Updated Roxygen documentation and expanded function examples to demonstrate the usage of `species = "all"` and `rome_checks = FALSE`.

### Test environments

- Local Windows 10/11, R 4.5.1
- win-builder (R-devel): `devtools::check_win_devel()`

### R CMD check results

0 errors | 0 warnings | 0 notes

(Any domain-specific acronyms in DESCRIPTION like MEDITS, GSAs, RDBFIS are listed in the package WORDLIST file.)
