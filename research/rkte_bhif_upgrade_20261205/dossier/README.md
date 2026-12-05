# Native dossier source export

The seven TeX files here are the frozen 2026-12-05 edition inputs. The continuing native sources of VIII–XII are the R162–R166 paths in `../DOSSIER_SOURCE_MAP.json`; their bytes match this edition snapshot. Edit those native paths for later research and regenerate the export.

Run `python build.py` to compile the seven editable documents. An installed XeLaTeX distribution and the standard AMS/geometry/hyperref/xurl packages are required. The build creates a local format when the environment has none; it does not change system configuration. Actual commands and warnings are retained in the sibling `build_dossier/`.

The standalone source-and-evidence archive also contains the original I–VII PDFs under `intake_dropbox/originals/dossier/`. With that archive layout, `python revised_dossier/assemble.py` rebuilds the integrated edition and verifies its links and page content. From this Git source export, `python assemble.py --root /path/to/extracted/archive` uses those declared inputs. Original PDFs are not rewritten.

Content replacements and later typography changes have separate manifests. The pre-typesetting hashes in the content changelog are historical input identities; final TeX/PDF hashes come from the final build and assembly receipts.
