#!/usr/bin/env python3
"""Assemble the current BASS dossier edition without changing component content.

Run from any working directory:
    python revised_dossier/assemble.py

The default project root is this script's parent directory's parent. An alternate
root can be supplied with --root. The required layout is build_dossier/ plus the
preserved intake_dropbox/originals/dossier/. Output goes to deliverables/.

This uses pypdf append with imported outlines. Before append, named destinations
and their internal links are namespaced in memory, because independently built
LaTeX PDFs reuse names such as section.1. Original files are never rewritten.
The result is verified independently with PyMuPDF, including every internal link,
every imported outline destination, every page label, and every page's text and
48-dpi rendered pixels. A second fresh assembly checks deterministic bytes.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import platform
import re
import sys

import fitz
import pypdf
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ArrayObject, DictionaryObject, NameObject, TextStringObject

EDITION = '2026-12-05'
OUTPUT = 'BASS_Integrated_Dossier_20261205.pdf'
SPECS = [
    ('Guide', 'Dossier_00_Edition_Guide', 'Current edition and reading guide', True),
    ('I', 'Dossier_I_Homogeneous_Geometry', 'Homogeneous geometry', False),
    ('II', 'Dossier_II_Kinetic_Transport', 'Kinetic transport', False),
    ('III', 'Dossier_III_Atomic_Processes', 'Atomic processes', False),
    ('IV', 'Dossier_IV_Reionization', 'Reionization and nonthermal matter', False),
    ('V', 'Dossier_V_Conservative_Approximation', 'Conservative approximation', False),
    ('VI', 'Dossier_VI_Nuclear_Reactions', 'Nuclear reactions', False),
    ('VII', 'Dossier_VII_Observation', 'Finite-aperture observations', False),
    ('VIII', 'Dossier_VIII_Perturbations_Harmonic_Analysis', 'Perturbations and harmonic analysis', True),
    ('IX', 'Dossier_IX_Fully_Nonlinear_1p3_R164', 'Fully nonlinear 1+3 equations (R164)', True),
    ('X', 'Dossier_X_Generalized_Harmonics_FRG', 'Generalized harmonics and finite responses', True),
    ('XI', 'Dossier_XI_Bianchi_Harmonics_Plancherel', 'Bianchi harmonics and Plancherel measure', True),
    ('XII', 'Dossier_XII_Bianchi_Line_of_Sight', 'Bianchi line of sight', True),
    ('XIII', 'Dossier_XIII_RKTE_BHIF_Integration', 'RKTE-BHIF theory-to-implementation connection', True),
]
GUIDE_OUTLINE = [
    ('Purpose and connected reading route', 0),
    ('Source identity and preserved foundation', 1),
    ('Changes in VIII-XII', 2),
    ('XIII, implementation evidence and companion records', 3),
]


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def relative(path: Path, root: Path) -> str:
    return path.resolve().relative_to(root.resolve()).as_posix()


def namespace_destinations(reader: PdfReader, prefix: str) -> dict:
    """Rename destination keys and references without changing page content."""
    old = reader.named_destinations
    mapping = {name: f'{prefix}::{name}' for name in old}
    for name, destination in old.items():
        page = reader.get_destination_page_number(destination)
        require(page is not None and 0 <= page < len(reader.pages),
                f'{prefix}: invalid source named destination {name!r}')
    pairs = ArrayObject()
    for name in sorted(old):
        pairs.extend([TextStringObject(mapping[name]),
                      DictionaryObject({NameObject('/D'): ArrayObject(old[name].dest_array)})])
    root = reader.root_object
    names = root.get('/Names')
    if names is None:
        names = DictionaryObject()
        root[NameObject('/Names')] = names
    else:
        names = names.get_object()
    names[NameObject('/Dests')] = DictionaryObject({NameObject('/Names'): pairs})
    root.pop(NameObject('/Dests'), None)

    changed = 0

    def rewrite_holder(holder: DictionaryObject) -> None:
        nonlocal changed
        dest = holder.get('/Dest')
        if isinstance(dest, str):
            require(str(dest) in mapping, f'{prefix}: unresolved /Dest {dest!r}')
            holder[NameObject('/Dest')] = TextStringObject(mapping[str(dest)])
            changed += 1
        action = holder.get('/A')
        if action is not None:
            action = action.get_object()
            dest = action.get('/D')
            if action.get('/S') == '/GoTo' and isinstance(dest, str):
                require(str(dest) in mapping, f'{prefix}: unresolved /GoTo {dest!r}')
                action[NameObject('/D')] = TextStringObject(mapping[str(dest)])
                changed += 1

    for page in reader.pages:
        for annotation in page.get('/Annots', []):
            rewrite_holder(annotation.get_object())

    seen = set()

    def rewrite_outline(node) -> None:
        if node is None:
            return
        node = node.get_object()
        if id(node) in seen:
            return
        seen.add(id(node))
        rewrite_holder(node)
        rewrite_outline(node.get('/First'))
        rewrite_outline(node.get('/Next'))

    rewrite_outline(root.get('/Outlines'))
    # PdfReader caches names. Invalidate the documented implementation cache
    # after replacing the name tree, then verify the new public property.
    reader._named_destinations_cache = None
    require(set(reader.named_destinations) == set(mapping.values()),
            f'{prefix}: destination namespace replacement failed')
    return {'named_destinations': len(mapping), 'rewritten_named_references': changed}


def build_inputs(root: Path) -> list[dict]:
    build_path = root/'build_dossier/BUILD_RESULTS.json'
    builds = {x['source']: x for x in json.loads(build_path.read_text())}
    records = []
    offset = 0
    for volume, stem, title, rebuilt in SPECS:
        path = (root/'build_dossier'/stem/(stem+'.pdf') if rebuilt else
                root/'intake_dropbox/originals/dossier'/(stem+'.pdf'))
        require(path.is_file(), f'Missing input {path}')
        data = path.read_bytes()
        reader = PdfReader(io.BytesIO(data))
        labels = list(reader.page_labels)
        doc = fitz.open(stream=data, filetype='pdf')
        require(len(reader.pages) == len(doc), f'Page count disagreement: {stem}')
        rec = {
            'volume': volume, 'title': title, 'path': relative(path, root),
            'sha256': sha(data), 'bytes': len(data), 'pages': len(doc),
            'integrated_start_page': offset+1,
            'integrated_end_page': offset+len(doc),
            'source_page_labels': labels,
            'source_outline_count': len(doc.get_toc()),
            'source_link_count': sum(len(p.get_links()) for p in doc),
            'rebuilt_current_source': rebuilt,
        }
        output_labels = []
        for local, label in enumerate(labels):
            # The preserved title page carries no printed number but its PDF
            # default label is 1, repeated by the later main text. Give it a
            # unique cover label, while retaining roman front matter and the
            # printed Arabic labels of the body.
            if not rebuilt and local == 0 and label in labels[1:]:
                label = 'cover'
            output_labels.append(f'{volume}-{label}')
        rec['integrated_page_labels'] = output_labels
        if rebuilt:
            receipt = builds[stem+'.tex']
            source = root/'revised_dossier'/(stem+'.tex')
            require(receipt['status'] == 'BUILD_OK', f'{stem}: missing successful build')
            require(sha(source.read_bytes()) == receipt['source_sha256'], f'{stem}: stale source build')
            require(sha(data) == receipt['pdf']['sha256'], f'{stem}: stale PDF receipt')
            require(all(x['exit_code'] == 0 for x in receipt['steps']), f'{stem}: TeX step failed')
            require(receipt['conversion']['exit_code'] == 0, f'{stem}: PDF conversion failed')
            log = root/'build_dossier'/stem/(stem+'.log')
            content = log.read_text(errors='replace')
            checks = {
                'overfull_hboxes': len(re.findall(r'Overfull \\hbox', content)),
                'overfull_vboxes': len(re.findall(r'Overfull \\vbox', content)),
                'undefined_references': bool(re.search(r'There were undefined references|(?:Reference|Citation).*undefined', content)),
                'duplicate_labels': bool(re.search(r'multiply[- ]defined|multiply defined', content)),
                'missing_glyphs': len(re.findall(r'Missing character:', content)),
                'rerun_required': bool(re.search(r'Rerun to get cross-references right|Label\(s\) may have changed', content)),
            }
            require(not any(checks.values()), f'{stem}: final log verification failed: {checks}')
            rec['build_verification'] = {
                'source_sha256': receipt['source_sha256'],
                'final_log': relative(log, root), 'final_log_sha256': sha(log.read_bytes()),
                'checks': checks, 'other_warnings': receipt.get('warnings', []),
            }
        records.append(rec)
        offset += len(doc)
        doc.close()
    require(records[0]['pages'] == 4, 'The visually reviewed edition guide must remain four pages')
    require(len(set(l for r in records for l in r['integrated_page_labels'])) == offset,
            'Integrated labels must be unique')
    return records


def assemble_bytes(root: Path, inputs: list[dict]) -> tuple[bytes, list[list], list[dict]]:
    writer = PdfWriter()
    writer.add_metadata({
        '/Title': 'BASS Research Dossiers - Integrated Edition, 5 December 2026',
        '/Subject': 'Edition guide, preserved I-VII, revised VIII-XII, and RKTE-BHIF integration XIII',
        '/Creator': 'BASS dossier assemble.py',
        '/Producer': f'pypdf {pypdf.__version__}',
    })
    writer.root_object[NameObject('/Lang')] = TextStringObject('en-US')
    writer.page_mode = '/UseOutlines'
    expected_toc = []
    namespace_records = []
    for rec in inputs:
        data = (root/rec['path']).read_bytes()
        reader = PdfReader(io.BytesIO(data))
        original = fitz.open(stream=data, filetype='pdf')
        offset = rec['integrated_start_page']-1
        title = (f"Edition guide - {rec['title']}" if rec['volume']=='Guide' else
                 f"Volume {rec['volume']} - {rec['title']}")
        expected_toc.append([1, title, offset+1])
        names = namespace_destinations(reader, rec['volume'])
        namespace_records.append({'volume': rec['volume'], **names})
        writer.append(reader, outline_item=title, import_outline=True)
        if rec['volume'] == 'Guide':
            # The unnumbered native guide has no source outline. These four
            # added children identify its four unchanged pages.
            parent = writer.get_outline_root()['/Last']
            for child, page in GUIDE_OUTLINE:
                writer.add_outline_item(child, offset+page, parent=parent)
                expected_toc.append([2, child, offset+page+1])
        else:
            for level, name, target in original.get_toc():
                require(1 <= target <= len(original), f"Invalid source outline in {rec['volume']}: {name}")
                expected_toc.append([level+1, name, target+offset])
        for local, label in enumerate(rec['integrated_page_labels']):
            writer.set_page_label(offset+local, offset+local, prefix=label)
        original.close()
    stream = io.BytesIO()
    writer.write(stream)
    writer.close()
    return stream.getvalue(), expected_toc, namespace_records


def canonical_link(link: dict, *, offset=0, prefix=None) -> dict:
    result = {'rect': [round(float(x), 3) for x in link['from']]}
    kind = link['kind']
    if kind in (fitz.LINK_GOTO, fitz.LINK_NAMED) and link.get('page', -1) >= 0:
        result.update(type='internal', target_page=link['page']+offset+1)
        if 'to' in link:
            result['to'] = [round(float(x), 3) for x in link['to']]
        result['zoom'] = round(float(link.get('zoom', 0)), 6)
        if 'nameddest' in link:
            result['named_destination'] = ((prefix+'::') if prefix else '')+link['nameddest']
    elif kind == fitz.LINK_URI:
        result.update(type='uri', uri=link['uri'])
    else:
        raise RuntimeError(f'Unsupported or unresolved link cannot be silently dropped: {link}')
    return result


def stable_link_list(links: list[dict], **kwargs) -> list[dict]:
    result = [canonical_link(x, **kwargs) for x in links]
    return sorted(result, key=lambda x: json.dumps(x, sort_keys=True))


def validate(root: Path, data: bytes, inputs: list[dict], expected_toc: list[list], namespaces: list[dict]) -> dict:
    merged = fitz.open(stream=data, filetype='pdf')
    reader = PdfReader(io.BytesIO(data))
    total = sum(x['pages'] for x in inputs)
    require(len(merged) == total == len(reader.pages), 'Output page count mismatch')
    require(merged.get_toc() == expected_toc, 'Output outline hierarchy/target mismatch')
    expected_labels = [label for rec in inputs for label in rec['integrated_page_labels']]
    require(reader.page_labels == expected_labels, 'pypdf page-label mismatch')
    require([page.get_label() for page in merged] == expected_labels, 'PyMuPDF page-label mismatch')
    require(len(reader.named_destinations) == sum(x['named_destinations'] for x in namespaces),
            'Namespaced destination count mismatch')
    pages = []
    link_totals = Counter()
    for rec in inputs:
        original_data = (root/rec['path']).read_bytes()
        require(sha(original_data) == rec['sha256'], 'Input file changed during assembly')
        original = fitz.open(stream=original_data, filetype='pdf')
        offset = rec['integrated_start_page']-1
        for local, src in enumerate(original):
            dst = merged[offset+local]
            require(tuple(src.rect) == tuple(dst.rect), f'Page geometry changed: {rec["volume"]}/{local+1}')
            src_text = src.get_text().encode('utf-8')
            dst_text = dst.get_text().encode('utf-8')
            require(src_text == dst_text, f'Extracted page text changed: {rec["volume"]}/{local+1}')
            expected = stable_link_list(src.get_links(), offset=offset, prefix=rec['volume'])
            actual = stable_link_list(dst.get_links())
            require(expected == actual, f'Link mismatch: {rec["volume"]}/{local+1}\n{expected}\n{actual}')
            for link in actual:
                if link['type']=='internal':
                    require(rec['integrated_start_page'] <= link['target_page'] <= rec['integrated_end_page'],
                            f'Cross-volume destination collision on {rec["volume"]}/{local+1}')
                link_totals[link['type']] += 1
            # Annotation rendering is disabled so namespaced link metadata has
            # no visual role. Main content must reproduce pixel for pixel.
            src_pix = src.get_pixmap(dpi=48, alpha=False, annots=False)
            dst_pix = dst.get_pixmap(dpi=48, alpha=False, annots=False)
            require((src_pix.width,src_pix.height,src_pix.samples)==(dst_pix.width,dst_pix.height,dst_pix.samples),
                    f'Rendered pixels changed: {rec["volume"]}/{local+1}')
            pages.append({
                'page': offset+local+1, 'volume': rec['volume'], 'local_pdf_page': local+1,
                'label': expected_labels[offset+local], 'text_sha256': sha(dst_text),
                'pixel_48dpi_sha256': sha(dst_pix.samples), 'links': actual,
                'text_matches_input': True, 'pixels_match_input': True,
            })
        original.close()
    result = {
        'page_count': total, 'volume_bookmarks': len(inputs),
        'total_bookmarks': len(expected_toc),
        'preserved_source_bookmarks': sum(x['source_outline_count'] for x in inputs),
        'added_guide_sub_bookmarks': len(GUIDE_OUTLINE),
        'outline_tree_and_targets_match': True,
        'all_page_labels_verified_by_two_libraries': True,
        'named_destination_count': len(reader.named_destinations),
        'all_link_targets_preserved': True, 'no_cross_volume_destination_collisions': True,
        'link_counts': dict(link_totals),
        'all_page_texts_match': True, 'all_page_renders_match_at_48dpi': True,
        'expected_outline': expected_toc, 'pages': pages,
    }
    merged.close()
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()
    root = args.root.resolve()
    out = root/'deliverables'
    out.mkdir(parents=True, exist_ok=True)
    inputs = build_inputs(root)
    data, toc, namespaces = assemble_bytes(root, inputs)
    print(f'Assembled {len(inputs)} components, {sum(x["pages"] for x in inputs)} pages; validating.', flush=True)
    validation = validate(root, data, inputs, toc, namespaces)
    repeat, repeat_toc, repeat_names = assemble_bytes(root, inputs)
    require(data == repeat and toc == repeat_toc and namespaces == repeat_names,
            'Fresh repeat assembly is not byte reproducible')
    target = out/OUTPUT
    target.write_bytes(data)
    reopened = fitz.open(target)
    require(len(reopened)==validation['page_count'] and reopened.get_toc()==toc,
            'Saved-file reopen validation failed')
    reopened.close()
    receipt = {
        'schema': 'bass.dossier.integrated-assembly.v1', 'edition': EDITION,
        'script': relative(Path(__file__), root), 'script_sha256': sha(Path(__file__).read_bytes()),
        'python_version': platform.python_version(), 'pypdf_version': pypdf.__version__,
        'pymupdf_version': fitz.VersionBind,
        'policy': 'Guide, preserved I-VII, current VIII, IX_R164, X, XI, XII, XIII; no duplicated old Integrated PDF; component page content unchanged.',
        'named_destination_policy': 'Per-volume prefix before pypdf append; destination coordinates and local targets preserved.',
        'page_label_policy': 'Volume-original-label; unnumbered legacy cover uses volume-cover to avoid duplicated volume-1.',
        'build_receipt': 'build_dossier/BUILD_RESULTS.json',
        'build_receipt_sha256': sha((root/'build_dossier/BUILD_RESULTS.json').read_bytes()),
        'inputs': inputs, 'namespaces': namespaces,
        'validation': validation,
        'fresh_repeat_byte_identical': True,
        'all_input_bytes_unchanged_after_assembly': all(sha((root/x['path']).read_bytes())==x['sha256'] for x in inputs),
        'output': {'path': relative(target,root), 'bytes': len(data), 'sha256': sha(data), 'pages': validation['page_count']},
        'visual_review_receipt': 'deliverables/EDITION_GUIDE_VISUAL_REVIEW.json',
    }
    require(receipt['all_input_bytes_unchanged_after_assembly'], 'Input changed after validation')
    (out/'BASS_Integrated_Dossier_20261205_MANIFEST.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n')
    md = ['# BASS integrated dossier assembly — 2026-12-05','',
          f"Output: `{OUTPUT}`, {validation['page_count']} pages, {len(data):,} bytes.",
          f"SHA-256: `{sha(data)}`.",'',
          '## Component map','',
          '| Volume | Integrated pages (1-based) | Component pages | PDF input SHA-256 |',
          '|---|---:|---:|---|']
    for r in inputs:
        md.append(f"| {r['volume']} | {r['integrated_start_page']}–{r['integrated_end_page']} | {r['pages']} | `{r['sha256']}` |")
    md += ['', '## Validation', '',
           f"All {len(inputs)} volume bookmarks and {validation['preserved_source_bookmarks']} original sub-bookmarks are preserved. Four guide sub-bookmarks are added; the complete tree has {validation['total_bookmarks']} entries.",
           f"All {sum(validation['link_counts'].values())} links are preserved with their targets and rectangles: {validation['link_counts'].get('internal',0)} internal and {validation['link_counts'].get('uri',0)} URI links. Every named destination is scoped to its volume; all internal targets remain in their source volume.",
           'Page labels retain each printed local sequence with a volume prefix. Original unnumbered title pages use `I-cover`, etc.; front matter retains `I-i`, `I-ii`, etc.',
           'Every output page matches its input extracted text and rendered pixels at 48 dpi. All source bytes remain unchanged. A fresh second assembly is byte-identical.',
           'The seven rebuilt components match the current source and build-receipt hashes. Their final logs contain no overfull boxes, undefined references, duplicate labels, missing glyphs or unresolved cross-reference rerun warning. Other preserved warnings are recorded in the JSON.',
           'Guide pages 1–4 were rendered with Poppler and visually inspected; the separate visual-review receipt records images and observations.',
           '', '## Reproduce', '', '```bash','python revised_dossier/assemble.py','```','',
           'The script is independent of the caller working directory. An alternate project root can be passed with `--root`. It requires pypdf and PyMuPDF; actual versions are recorded in the JSON. It does not rebuild or change individual components.',
           '', '## Evidence', '',
           '`BASS_Integrated_Dossier_20261205_MANIFEST.json` includes exact input/output SHA-256, page ranges, per-page labels/text/render hashes, all link targets, complete outline and final-log checks. `EDITION_GUIDE_VISUAL_REVIEW.json` records the separate direct visual review.', '']
    (out/'BASS_Integrated_Dossier_20261205_MANIFEST.md').write_text('\n'.join(md))
    print(json.dumps({'output':receipt['output'],'bookmarks':validation['total_bookmarks'],
                      'links':validation['link_counts'],'fresh_repeat_byte_identical':True},indent=2))


if __name__ == '__main__':
    main()
