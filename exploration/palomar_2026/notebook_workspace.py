"""Paths and reversible migration for question notebooks and reference studies."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import re
import zipfile
import nbformat

HERE = Path(__file__).resolve().parent
ACTIVE = HERE/'notebooks'
REFERENCE = ACTIVE/'reference'


def reference_links(book):
    """Move notebook-relative links down one level, exactly once."""
    if book.metadata.get('palomar_reference_location'):
        return book
    def shift(text):
        # Source notebooks used ../outputs, ../METHODS.md and ../../../repo paths.
        return re.sub(r'(?<![\w./])((?:\.\./)+)', r'../\1', text)
    for cell in book.cells:
        cell.source = shift(cell.source)
        for output in cell.get('outputs', []):
            for mime in ['text/html', 'text/markdown']:
                if mime in output.get('data', {}):
                    output.data[mime] = shift(output.data[mime])
    book.metadata['palomar_reference_location'] = True
    return book


def save_reference(book, name):
    REFERENCE.mkdir(parents=True, exist_ok=True)
    name = name if name.endswith('.ipynb') else name+'.ipynb'
    reference_links(book)
    nbformat.validate(book)
    nbformat.write(book, REFERENCE/name)


def archive_and_move_reference_notebooks():
    """Back up original bytes before moving the eight previous notebooks."""
    paths = [p for p in sorted(ACTIVE.glob('*.ipynb'))
             if not nbformat.read(p, as_version=4).metadata.get('palomar_question')]
    if not paths:
        return
    folder = HERE/'outputs/workspace_backups'
    folder.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    backup = folder/f'notebooks_before_question_layout_{stamp}.zip'
    manifest = {}
    with zipfile.ZipFile(backup, 'w', zipfile.ZIP_DEFLATED) as z:
        for path in paths:
            if (REFERENCE/path.name).exists():
                raise FileExistsError(REFERENCE/path.name)
            raw = path.read_bytes()
            z.writestr(path.name, raw)
            manifest[path.name] = hashlib.sha256(raw).hexdigest()
        z.writestr('sha256.json', json.dumps(manifest, indent=2))
    with zipfile.ZipFile(backup) as z:
        assert all(hashlib.sha256(z.read(name)).hexdigest() == h for name, h in manifest.items())
    for path in paths:
        book = nbformat.read(path, as_version=4)
        save_reference(book, path.name)
        assert (REFERENCE/path.name).exists()
        path.unlink()
    print(f'Moved {len(paths)} reference notebooks; verified original-byte backup: {backup}')


if __name__ == '__main__':
    archive_and_move_reference_notebooks()
