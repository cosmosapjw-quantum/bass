# BASS integrated dossier assembly — 2026-12-05

Output: `BASS_Integrated_Dossier_20261205.pdf`, 204 pages, 4,433,980 bytes.
SHA-256: `6cf830fcf9c27b3968efc114e5d5dafd170bbe8bf8ee844bff914838786d3043`.

## Component map

| Volume | Integrated pages (1-based) | Component pages | PDF input SHA-256 |
|---|---:|---:|---|
| Guide | 1–4 | 4 | `d04f07dc40afcb0ff8b168b048b0621190bdc600c91a84feeabec1a66096cdb8` |
| I | 5–16 | 12 | `ce2e1b930612f0672e88284fd74b0660d1986fee093ad8fc760e89631bc49dc3` |
| II | 17–31 | 15 | `8e4a20c228cb4f6760d258b9ecafb142423a7140698d45871b0151593feef075` |
| III | 32–60 | 29 | `8d513df88fe8607d519115c30861657b7327dbcc81aceabf192edf76bb0164c5` |
| IV | 61–93 | 33 | `2efa8872985f152153a31ec2766c67b2b87dca9b83bd8c6d12d7a7024e1cb75a` |
| V | 94–100 | 7 | `6b390fb089dc0d442f45c6df08267768bce752e53c3a72ed2a5b5df646783024` |
| VI | 101–107 | 7 | `0016c29fdf056327b558e8e3b10ca8182931fd77616442869aaeb533fb2738ea` |
| VII | 108–116 | 9 | `562db108b9a6ce5a80e60d3c1303a89b65580168b06b2a6c45d62e11196034ad` |
| VIII | 117–134 | 18 | `578a621e6939ef6105c4279b36883e438486c1d4291b071841eb7696d3a0e4fe` |
| IX | 135–154 | 20 | `bd858bf3cabd99f6f7431255182c893196f345f3cd3b89edd8be6a17c0bc7a7e` |
| X | 155–171 | 17 | `9a218928de5262a993b3b3a342f8dce9cdc906cc5ddf5aec950ea92556d0ddea` |
| XI | 172–185 | 14 | `1087998775dbbf0507d65aa0206b5aee0d1ca2acc2ae1294b2f8b507efe7069d` |
| XII | 186–197 | 12 | `47e6dfdb670209441dc27f84a9edcfa20b79425a39e1f28953f74028e9a95035` |
| XIII | 198–204 | 7 | `4634db982e25ba433d98988167ba86921bbe2a480614fcae0ac947205dcd5c2d` |

## Validation

All 14 volume bookmarks and 252 original sub-bookmarks are preserved. Four guide sub-bookmarks are added; the complete tree has 270 entries.
All 845 links are preserved with their targets and rectangles: 817 internal and 28 URI links. Every named destination is scoped to its volume; all internal targets remain in their source volume.
Page labels retain each printed local sequence with a volume prefix. Original unnumbered title pages use `I-cover`, etc.; front matter retains `I-i`, `I-ii`, etc.
Every output page matches its input extracted text and rendered pixels at 48 dpi. All source bytes remain unchanged. A fresh second assembly is byte-identical.
The seven rebuilt components match the current source and build-receipt hashes. Their final logs contain no overfull boxes, undefined references, duplicate labels, missing glyphs or unresolved cross-reference rerun warning. Other preserved warnings are recorded in the JSON.
Guide pages 1–4 were rendered with Poppler and visually inspected; the separate visual-review receipt records images and observations.

## Reproduce

```bash
python revised_dossier/assemble.py
```

The script is independent of the caller working directory. An alternate project root can be passed with `--root`. It requires pypdf and PyMuPDF; actual versions are recorded in the JSON. It does not rebuild or change individual components.

## Evidence

`BASS_Integrated_Dossier_20261205_MANIFEST.json` includes exact input/output SHA-256, page ranges, per-page labels/text/render hashes, all link targets, complete outline and final-log checks. `EDITION_GUIDE_VISUAL_REVIEW.json` records the separate direct visual review.
