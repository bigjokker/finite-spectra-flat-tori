"""Verify this edition's files from any directory, then replay examples."""
import hashlib
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent


def verify_files():
    seen = set()
    for line in (ROOT / 'SHA256SUMS').read_text(encoding='utf-8').splitlines():
        value, name = line.split('  ', 1)
        file = ROOT / name
        if (name in seen or name.startswith('/') or '\\' in name or
                '..' in file.parts or file.is_symlink() or
                ROOT not in file.resolve().parents):
            raise ValueError('Invalid manifest entry: ' + name)
        if hashlib.sha256(file.read_bytes()).hexdigest() != value:
            raise ValueError('File differs: ' + name)
        seen.add(name)
    required = {'paper.pdf', 'paper.tex', 'README.md', 'CITATION.cff',
                'LICENSE.md', 'SOURCES.md', 'VERIFY.md', 'LICENSES/MIT.txt',
                'LICENSES/CC-BY-4.0.txt', '.gitattributes', 'verify.py',
                'check.py',
                'moving.pdf',
                'moving.tex',
                'local.py',
                'witnesses.py',
                'long.py',
                'long.pdf',
                'long.tex'}
    if seen != required:
        raise ValueError('Incomplete or different manifest')
    print('File digests match:', len(seen))


def main():
    if len(sys.argv) != 1:
        raise SystemExit('Run verify.py with no arguments.')
    verify_files()
    runpy.run_path(str(ROOT / "check.py"), run_name="__main__")


if __name__ == '__main__':
    main()
