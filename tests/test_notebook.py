# -*- coding: utf-8 -*-
"""
Test the functions that display text and tables, in a Jupyter kernel and outside it.
"""

import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
src_dir = root_dir / "src"
sys.path.insert(0, str(src_dir))

import pytest

import calfem.utils as cfu

USE_SRC = "import sys; sys.path.insert(0, %r)" % str(src_dir)


def run_notebook(notebook):
    """Run a notebook in a new kernel. An error in a cell gives an error here."""
    pytest.importorskip("ipykernel")
    nbclient = pytest.importorskip("nbclient")
    nbclient.NotebookClient(notebook, timeout=120, kernel_name="python3").execute()
    return notebook


def test_display_in_a_notebook():
    nbformat = pytest.importorskip("nbformat")
    lines = [
        USE_SRC + "; import calfem.utils as cfu; import numpy as np",
        "cfu.disp('text')",
        "cfu.disp_par('text')",
        "cfu.disp_bold('text')",
        "cfu.disp_bold_par('text')",
        "cfu.disp_h1('text')",
        "cfu.disp_h2('text')",
        "cfu.disp_h3('text')",
        "cfu.disp_array(np.array([[1.0, 2.0]]), ['a', 'b'], fmt='.1f')",
    ]
    cells = [nbformat.v4.new_code_cell(line) for line in lines]
    notebook = run_notebook(nbformat.v4.new_notebook(cells=cells))

    shown = [cell.outputs[0].data for cell in notebook.cells[1:]]
    assert [data["text/html"] for data in shown[:-1]] == [
        "text", "<p>text</p>", "<b>text</b>", "<p><b>text</b></p>",
        "<h1>text</h1>", "<h2>text</h2>", "<h3>text</h3>"]
    assert [data["text/plain"] for data in shown[:-1]] == [
        "text", "text", "**text**", "**text**", "# text", "## text", "### text"]

    table = shown[-1]
    assert table["text/html"].startswith("<table>")
    assert "1.0<" in table["text/html"] and "2.0<" in table["text/html"]
    assert "| 1.0 | 2.0 |" in table["text/plain"]


def test_matrix_and_geometry_in_a_notebook():
    nbformat = pytest.importorskip("nbformat")
    lines = [
        USE_SRC + "; import calfem.utils as cfu; import calfem.geometry as cfg",
        "cfu.disp_matrix([[1.0, 0.0], [0.0, 2.0]], bc=[1])",
        "cfg.Geometry()",
    ]
    cells = [nbformat.v4.new_code_cell(line) for line in lines]
    notebook = run_notebook(nbformat.v4.new_notebook(cells=cells))
    matrix, geometry = [cell.outputs[0].data for cell in notebook.cells[1:]]
    assert matrix["text/html"].startswith("<table") and "rgba" in matrix["text/html"]
    assert matrix["text/plain"].split() == ["1", "2", "1", "1", "0", "2", "0", "2"]
    assert geometry == {"text/plain": "Geometry without points"}


def loads_plotly(output):
    """Older versions of Plotly write a script before the first figure."""
    data = output.get("data", {})
    return list(data) == ["text/html"] and "window.PlotlyConfig" in data["text/html"]


def test_plotly_figures_are_shown_once(monkeypatch):
    pytest.importorskip("plotly")
    # Plotly shows figures in another way in a terminal in VS Code
    monkeypatch.delenv("VSCODE_PID", raising=False)
    nbformat = pytest.importorskip("nbformat")
    lines = [
        USE_SRC + "; import calfem.vis_plotly as cfv",
        "cfv.figure(); cfv.draw_matrix([[1.0]])",     # shown by the notebook
        "cfv.show()",
        "cfv.figure(); cfv.draw_matrix([[1.0]])",
        "cfv.title('Changed'); cfv.show()",
        "cfv.figure(); fig = cfv.draw_matrix([[1.0]]); cfv.show()",
        "cfv.show_and_wait()",
    ]
    cells = [nbformat.v4.new_code_cell(line) for line in lines]
    notebook = run_notebook(nbformat.v4.new_notebook(cells=cells))
    figures = [["application/vnd.plotly.v1+json" in output.get("data", {})
                for output in cell.outputs if output.output_type != "stream"
                and not loads_plotly(output)]
               for cell in notebook.cells[1:]]
    assert figures == [[True], [], [True], [True], [True], []]


@pytest.mark.parametrize("name", ["exs_beam1.ipynb", "exs_beam2.ipynb", "exs_beam2_study.ipynb",
                                  "exm_plate_study.ipynb", "exs_bar2_assembly.ipynb"])
def test_example_notebooks(name):
    if name.endswith(("_study.ipynb", "_assembly.ipynb")):
        pytest.importorskip("ipywidgets")
    nbformat = pytest.importorskip("nbformat")
    notebook = nbformat.read(root_dir / "examples" / name, as_version=4)
    notebook.cells.insert(0, nbformat.v4.new_code_cell(USE_SRC))
    run_notebook(notebook)


def test_display_in_a_script(capsys, monkeypatch):
    monkeypatch.setattr(cfu, "type_of_script", lambda: "terminal")
    cfu.disp("text")
    cfu.disp_par("text")
    cfu.disp_h2("text")
    cfu.disp_array([[1.0, 2.0]], ["a", "b"], fmt=".1f", tablefmt="plain")
    assert capsys.readouterr().out == "text\n\ntext\n\n\n## text\n\n  a    b\n1.0  2.0\n"


def shell(module, *bases):
    """An object with the class name and module of a shell in IPython."""
    return type("Shell", bases, {"__module__": module})()


def test_type_of_script(monkeypatch):
    class IPython:
        @staticmethod
        def get_ipython():
            return IPython.shell

    class TerminalInteractiveShell:
        pass

    monkeypatch.setitem(sys.modules, "IPython", IPython)
    for IPython.shell, expected in [
        (None, "terminal"),
        (TerminalInteractiveShell(), "ipython"),
        (shell("IPython.terminal.embed", TerminalInteractiveShell), "ipython"),
        (shell("ipykernel.zmqshell"), "jupyter"),
        (shell("google.colab._shell"), "jupyter"),
        (shell("pyodide_kernel.interpreter"), "jupyter"),
    ]:
        assert cfu.type_of_script() == expected

    monkeypatch.delitem(sys.modules, "IPython")
    assert cfu.type_of_script() == "terminal"
