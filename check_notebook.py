"""Run all recovery cells in a fresh in-process IPython kernel."""
import json
from pathlib import Path
from ipykernel.inprocess.manager import InProcessKernelManager

manager = InProcessKernelManager()
manager.start_kernel()
try:
    notebook = json.loads(Path('recovery.ipynb').read_text())
    for cell in notebook['cells']:
        if cell['cell_type']=='code':
            result=manager.kernel.shell.run_cell(''.join(cell['source']))
            result.raise_error()
finally:
    manager.shutdown_kernel()
