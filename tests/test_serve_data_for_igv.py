"""URL discovery for the optional, development-environment IGV HTTP server."""
import importlib.util
import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

if importlib.util.find_spec('aiohttp') is not None:
    from tools.serve_data_for_igv import main, session_urls


@unittest.skipUnless(importlib.util.find_spec('aiohttp'), 'Optional IGV server needs requirements-dev.txt')
class IgvServerTests(unittest.TestCase):
    def test_session_urls_use_selected_port_natural_order_and_only_xml_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.assertEqual(session_urls(root, 9123), [])
            for chrom in ('chr22', 'chr2', 'chr10'):
                (root / 'igv' / chrom).mkdir(parents=True)
                (root / 'igv' / chrom / 'trio.xml').touch()
            for name in ('notes.xml', 'K.bed.gz', 'trio.chr22.xml'):
                (root / 'igv' / name).touch()
            (root / 'igv/not-a-file/trio.xml').mkdir(parents=True)
            self.assertEqual(session_urls(root, 9123), [
                f'http://127.0.0.1:9123/igv/chr{chrom}/trio.xml' for chrom in (2, 10, 22)])
            self.assertEqual(session_urls(root, 8000)[0], 'http://127.0.0.1:8000/igv/chr2/trio.xml')

    def test_startup_prints_session_url_and_passes_selected_port_to_server(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / 'igv/chr22').mkdir(parents=True)
            (Path(tmp) / 'igv/chr22/trio.xml').touch()
            output = io.StringIO()
            with patch.object(sys, 'argv', ['serve-igv', '--data-dir', tmp, '--port', '9123']), \
                    patch('tools.serve_data_for_igv.web.run_app') as run_app, redirect_stdout(output):
                main()
            self.assertIn('File > Load from URL', output.getvalue())
            self.assertIn('http://127.0.0.1:9123/igv/chr22/trio.xml', output.getvalue())
            self.assertEqual(run_app.call_args.kwargs['port'], 9123)
