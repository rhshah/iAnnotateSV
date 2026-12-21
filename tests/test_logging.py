import logging
import os
import subprocess
import sys

from support import PACKAGE, REPO


def test_import_leaves_logging_alone():
    code = ('import logging, importlib, pkgutil, iAnnotateSV\n'
            'for m in pkgutil.iter_modules(iAnnotateSV.__path__):\n'
            '    importlib.import_module("iAnnotateSV." + m.name)\n'
            'root = logging.getLogger()\n'
            'print(len(root.handlers), root.level)')
    # The package uses flat imports (`import helper as hp`), so its folder is on the path.
    env = {**os.environ, 'PYTHONPATH': str(PACKAGE)}
    out = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, check=True,
                         cwd=REPO, env=env).stdout.split()
    assert out == ['0', str(logging.WARNING)]
