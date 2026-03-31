# Changelog

All notable changes to this project will be documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

---

## [1.0.0] – 2025-04-01

### Added
- Initial release.
- ABI-style chromatogram rendering (G/A/T/C traces, quality-coloured base-call squares, per-base Phred labels).
- Full AB1 tag extraction: run metadata, instrument info, signal-to-noise ratios, clear range, peak spacing.
- Phred quality profile colour bar.
- Colour-coded called sequence (80 bases/line with position numbers).
- Batch processing of entire run directories.
- `--merge` flag to combine all individual PDFs into a single file.
- `--bases-per-row` flag to control chromatogram row density.
- Graceful degradation when Pillow is not installed (all sections except chromatogram panels are still generated).
- Tags absent from a file are silently omitted rather than shown as "N/A".
