#!/usr/bin/env python3
"""Restore the exact DRNAS release into a fresh git checkout; never commit or push."""
import argparse, hashlib, json, shutil, stat, subprocess, sys, tempfile, zipfile
from pathlib import Path

HASHES = {
    'DRNAS_INTEGRATED_0.32.0_DIO_1.zip': '5b714f999ff74f3f847c5581a8a4d77a34459d9ea72227e25ced6a2acc234923',
    'DRNAS_INTEGRATED_0.32.0_DIO_2.zip': '18860462fce39460c0d6121cd46841fd8e44902b830a9a313522e9be3e8279bb',
    'DRNAS_INTEGRATED_0.41.0_UPDATE.zip': 'ccf8300bd4e81ac9a714297a93a15aa54ff79406eef858deb1eadcc7840037c7',
    'DRNAS_INTEGRATED_0.41.1_STRUCTURE_UPDATE.zip': '7ea4bc5308d431eac5fd6edf85bee5ed407c30bed0f606e155642d224c778aa5',
}

def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def unpack(src, root):
    root.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(src) as z:
        for entry in z.infolist():
            p = root / entry.filename
            mode = entry.external_attr >> 16
            if not p.resolve().is_relative_to(root.resolve()) or stat.S_ISLNK(mode):
                raise ValueError('Unsafe archive entry: ' + entry.filename)
            if entry.is_dir():
                p.mkdir(parents=True, exist_ok=True)
                continue
            p.parent.mkdir(parents=True, exist_ok=True)
            with z.open(entry) as a, p.open('wb') as b:
                shutil.copyfileobj(a, b, 1024 * 1024)
            if mode & 0o777:
                p.chmod(mode & 0o777)

def run(*args, cwd=None):
    subprocess.run([str(a) for a in args], cwd=cwd, check=True)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base-zips', required=True, type=Path)
    p.add_argument('--kit', type=Path, default=Path(__file__).resolve().parent)
    p.add_argument('--repo', required=True, type=Path)
    a = p.parse_args()
    repo, kit = a.repo.resolve(), a.kit.resolve()
    if not (repo / '.git').exists():
        raise SystemExit('Use a fresh git checkout of the migration branch.')
    target, candidates = repo / 'runtime', repo / 'research' / 'migration_candidates'
    if target.exists() or candidates.exists():
        raise SystemExit('Target exists; refusing to overwrite or duplicate migration.')
    archives = []
    for name, sha in HASHES.items():
        src = (a.base_zips if '_DIO_' in name else kit / 'updates') / name
        if digest(src) != sha:
            raise SystemExit('Archive SHA-256 mismatch: ' + str(src))
        archives.append(src)
    catalog = json.loads((kit / 'candidate_manifest.json').read_text())
    for entry in catalog:
        if digest(kit / 'candidates' / entry['file']) != entry['sha256']:
            raise SystemExit('Candidate SHA-256 mismatch: ' + entry['file'])
    with tempfile.TemporaryDirectory(prefix='drnas-import-', dir=repo.parent) as d:
        work = Path(d)
        for src in archives:
            unpack(src, work)
        root = work / 'DRNAS_INTEGRATED_0.32.0'
        for update in ('DRNAS_INTEGRATED_0.41.0_UPDATE', 'DRNAS_INTEGRATED_0.41.1_STRUCTURE_UPDATE'):
            installer = work / update / 'apply_update.py'
            run(sys.executable, installer, root, '--check-only')
            run(sys.executable, installer, root)
        run(sys.executable, 'verify_installation.py', cwd=root)
        manifest = json.loads((root / 'RELEASE_MANIFEST.json').read_text())
        if (root / 'INTEGRATION_VERSION').read_text().strip() != '0.41.1':
            raise SystemExit('Unexpected release version')
        # Preserve every manifested file; exclude installer backups and scratch files.
        clean = work / 'runtime'
        clean.mkdir()
        for name in [*manifest['files'], 'RELEASE_MANIFEST.json']:
            dest = clean / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            (root / name).replace(dest)
        # LFS covers every vault blob and any other manifested file over 50 MiB.
        rules = ['* -text', 'core/physics/ym_vault/blobs/** filter=lfs diff=lfs merge=lfs -text']
        for name, entry in manifest['files'].items():
            if entry['bytes'] > 50 * 1024**2 and not name.startswith('core/physics/ym_vault/blobs/'):
                rules.append('"' + name + '" filter=lfs diff=lfs merge=lfs -text')
        (clean / '.gitattributes').write_text('\n'.join(rules) + '\n')
        run(sys.executable, 'verify_installation.py', cwd=clean)
        staged = work / 'candidates'
        staged.mkdir()
        for entry in catalog:
            src = kit / 'candidates' / entry['file']
            dest = staged / src.name
            shutil.copy2(src, dest)
        shutil.copy2(kit / 'candidate_manifest.json', staged / 'candidate_manifest.json')
        (staged / 'README.md').write_text('Research archive only. Not registered with NHC or GENESIS. Review and reproduce each candidate before activation. No general 3D NS regularity claim.\n')
        clean.rename(target)
        candidates.parent.mkdir(parents=True, exist_ok=True)
        staged.rename(candidates)
    print('Prepared runtime 0.41.1,', len(manifest['files']), 'manifest files,', len(catalog), 'research source files. No commit or push performed.')

if __name__ == '__main__':
    main()
