"""
Build a JupyterLite site with the exercises (docs/docs/exercises.md).

    python docs/exercises/build.py site/jupyter

The site has the notebooks examples/exs_*.ipynb and CALFEM from this repository. The notebooks
that need Gmsh, exm_*.ipynb, can not run in a web browser. The packages that are needed are in
docs/exercises/requirements.txt.
"""

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

root_dir = Path(__file__).resolve().parent.parent.parent


def build(site_dir):
    site_dir = Path(site_dir).resolve()

    with tempfile.TemporaryDirectory() as tmp:
        lite_dir = Path(tmp).resolve() / "lite"
        notebook_dir = Path(tmp).resolve() / "notebooks"
        lite_dir.mkdir()
        notebook_dir.mkdir()

        # %pip install in a notebook looks for packages in pypi before it asks PyPI
        subprocess.run([sys.executable, "-m", "pip", "wheel", "--no-deps", "--quiet",
                        "--wheel-dir", str(lite_dir / "pypi"), str(root_dir)], check=True)

        for notebook in sorted((root_dir / "examples").glob("exs_*.ipynb")):
            shutil.copy(notebook, notebook_dir)

        config = {"LiteBuildConfig": {"contents": [str(notebook_dir)],
                                      "output_dir": str(site_dir)}}
        (lite_dir / "jupyter_lite_config.json").write_text(json.dumps(config), encoding="utf-8")
        subprocess.run([sys.executable, "-m", "jupyterlite_core", "build"], cwd=lite_dir, check=True)

    # Only used to debug JupyterLite, and a third of the size
    for source_map in site_dir.rglob("*.map"):
        source_map.unlink()

    files = [path for path in site_dir.rglob("*") if path.is_file()]
    print("%d files, %.0f MB" % (len(files), sum(path.stat().st_size for path in files)/1e6))


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else root_dir / "site" / "jupyter")
