"""Execute notebooks and export standalone HTML, failing on any cell error."""
import os
from pathlib import Path
import json
import time
import sys
import re
import argparse
import html
from urllib.parse import urlsplit, urlunsplit, unquote, quote
import nbformat
from nbclient import NotebookClient
from nbconvert import HTMLExporter

HERE = Path(__file__).resolve().parent
for key, suffix in [('MPLCONFIGDIR', 'matplotlib'), ('JUPYTER_RUNTIME_DIR', 'jupyter'), ('IPYTHONDIR', 'ipython')]:
    directory = HERE/'.cache'/suffix
    directory.mkdir(parents=True, exist_ok=True)
    os.environ[key] = str(directory)


def write_index(out):
    groups = []
    for title, folder in [('Current questions', HERE/'notebooks'),
                          ('Earlier reference studies', HERE/'notebooks/reference')]:
        links = []
        for path in sorted(folder.glob('*.ipynb')):
            relative = path.relative_to(HERE/'notebooks').with_suffix('.html')
            if not (out/relative).exists():
                continue
            book = nbformat.read(path, as_version=4)
            heading = next((c.source.splitlines()[0].lstrip('# ').strip()
                            for c in book.cells if c.cell_type == 'markdown'), path.stem)
            links.append(f'<li><a href="{html.escape(str(relative))}">{html.escape(heading)}</a></li>')
        groups.append(f'<h2>{title}</h2><ol>'+''.join(links)+'</ol>')
    (out/'index.html').write_text('''<!doctype html><html lang="en"><meta charset="utf-8">
<title>Palomar — questions and plots</title>
<style>body{font:17px/1.6 system-ui;max-width:960px;margin:3rem auto;padding:0 1.5rem;color:#243344}
a{color:#146b8a}li{margin:.7rem 0}h1,h2{line-height:1.2}p{max-width:780px}</style>
<h1>Palomar — questions and plots</h1>
<p>Current discussion: 12 December 2026. Start with reliable contrast changes (08), archival predictions (07), selection history and redshift (06),
the line–continuum comparison (03), or physical explanations (05).
These pages contain executed local notebook outputs. Edit discussion notes in the corresponding Jupyter notebooks.</p>
<p><a href="../../README.md">Workspace guide</a> · <a href="../../notebooks/">Editable notebooks</a></p>
'''+''.join(groups)+'</html>')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('selectors', nargs='*', help='Notebook filename or two-digit prefix; default: all current question notebooks.')
    parser.add_argument('--reference', action='store_true', help='Run reference notebooks instead of the current questions.')
    args = parser.parse_args()
    out = HERE/'outputs/html'
    out.mkdir(parents=True, exist_ok=True)
    result_path = HERE/'outputs/notebook_execution.json'
    results = json.loads(result_path.read_text()) if result_path.exists() else []
    results = [r for r in results if (HERE/'notebooks'/r['notebook']).exists()]
    folder = HERE/'notebooks/reference' if args.reference else HERE/'notebooks'
    paths = []
    for path in sorted(folder.glob('*.ipynb')):
        if args.selectors and path.name[:2] not in args.selectors and path.name not in args.selectors:
            continue
        paths.append(path)
    if not paths:
        parser.error('No matching notebooks found.')
    for path in paths:
        start = time.monotonic()
        print('Executing '+path.name, flush=True)
        book = nbformat.read(path, as_version=4)
        client = NotebookClient(book, timeout=900, kernel_name='python3', resources={'metadata': {'path': str(path.parent)}})
        client.execute()
        nbformat.write(book, path)
        exporter = HTMLExporter()
        body, _ = exporter.from_notebook_node(book)
        destination = out/path.relative_to(HERE/'notebooks').with_suffix('.html')
        destination.parent.mkdir(parents=True, exist_ok=True)
        def relocate(match):
            url = urlsplit(match.group(1))
            if url.scheme or url.netloc or not url.path or url.path.startswith('/'):
                return match.group(0)
            target = (path.parent/unquote(url.path)).resolve()
            if target.suffix == '.ipynb' and target.is_relative_to(HERE/'notebooks'):
                target = out/target.relative_to(HERE/'notebooks').with_suffix('.html')
            relative = quote(os.path.relpath(target, destination.parent), safe='/')
            return 'href="'+urlunsplit(('', '', relative, url.query, url.fragment))+'"'
        body = re.sub(r'href="([^"]+)"', relocate, body)
        destination.write_text(body)
        rows = [c for c in book.cells if c.cell_type == 'code']
        notebook_key = str(path.relative_to(HERE/'notebooks'))
        results = [r for r in results if r['notebook'] != notebook_key]
        results.append(dict(notebook=notebook_key, code_cells=len(rows),
            executed_cells=sum(c.execution_count is not None for c in rows),
            errors=sum(o.output_type=='error' for c in rows for o in c.outputs), seconds=round(time.monotonic()-start, 1)))
        result_path.write_text(json.dumps(sorted(results, key=lambda r:r['notebook']), indent=2)+'\n')
        print(results[-1], flush=True)
    write_index(out)


if __name__ == '__main__':
    main()
