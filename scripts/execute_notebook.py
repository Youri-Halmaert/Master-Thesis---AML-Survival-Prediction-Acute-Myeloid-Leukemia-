"""Build the readable percent-format notebook and optionally execute it."""

import argparse
import json
import os
from pathlib import Path
import re
import sys

import nbformat


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "01_prise_en_main.py"
TARGET = ROOT / "01_prise_en_main.ipynb"


def build_notebook(source=SOURCE, target=TARGET):
    text = source.read_text(encoding="utf-8")
    blocks = re.split(r"^# %%([^\n]*)\n", text, flags=re.MULTILINE)
    cells = []
    for i in range(1, len(blocks), 2):
        tag, body = blocks[i], blocks[i + 1].rstrip()
        if "[markdown]" in tag:
            body = "\n".join(line[2:] if line.startswith("# ") else line[1:]
                             if line.startswith("#") else line for line in body.splitlines())
            cells.append(nbformat.v4.new_markdown_cell(body))
        elif body.strip():
            cells.append(nbformat.v4.new_code_cell(body))
    if not cells:
        raise RuntimeError("No notebook cells found")
    notebook = nbformat.v4.new_notebook(cells=cells)
    notebook.metadata.kernelspec = {
        "display_name": "Python (environnement du projet)", "language": "python", "name": "python3"
    }
    notebook.metadata.language_info = {"name": "python", "version": sys.version.split()[0]}
    nbformat.validate(notebook)
    nbformat.write(notebook, target)
    return notebook


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--build-only", action="store_true")
    parser.add_argument("--source", default=SOURCE.name)
    parser.add_argument("--timeout", type=int, default=300)
    args = parser.parse_args()
    source = (ROOT / args.source).resolve()
    if source.parent != ROOT or source.suffix != ".py":
        raise ValueError("Notebook source must be a .py file in the project root")
    target = source.with_suffix(".ipynb")
    notebook = build_notebook(source, target)
    if not args.build_only:
        # Use this interpreter without installing or modifying a user-level kernel.
        from jupyter_client import KernelManager
        from jupyter_client.kernelspec import KernelSpecManager
        from nbclient import NotebookClient

        runtime = ROOT / ".jupyter_runtime"
        runtime.mkdir(exist_ok=True)
        os.environ["JUPYTER_RUNTIME_DIR"] = str(runtime)
        os.environ["IPYTHONDIR"] = str(runtime / "ipython")
        os.environ["MPLCONFIGDIR"] = str(runtime / "matplotlib")
        os.environ["MPLBACKEND"] = "Agg"
        kernel_root = runtime / "kernels"
        kernel_dir = kernel_root / "aml-discovery"
        kernel_dir.mkdir(parents=True, exist_ok=True)
        specification = {
            "argv": [sys.executable, "-m", "ipykernel_launcher", "-f", "{connection_file}"],
            "display_name": "Python (environnement du projet)", "language": "python"
        }
        (kernel_dir / "kernel.json").write_text(json.dumps(specification), encoding="utf-8")
        manager = KernelManager(kernel_name="aml-discovery", kernel_spec_manager=KernelSpecManager(
            kernel_dirs=[str(kernel_root)]
        ))
        client = NotebookClient(notebook, km=manager, timeout=args.timeout,
                                resources={"metadata": {"path": str(ROOT)}})
        try:
            client.execute()
        finally:
            nbformat.write(notebook, target)
        errors = [output for cell in notebook.cells if cell.cell_type == "code"
                  for output in cell.get("outputs", []) if output.output_type == "error"]
        if errors:
            raise RuntimeError(f"Notebook execution returned {len(errors)} errors")
        print(f"Executed {sum(c.cell_type == 'code' for c in notebook.cells)} code cells successfully.")
    print(target)


if __name__ == "__main__":
    main()
