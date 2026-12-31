# Course notebooks for JupyterLite and Colab (track 3.5)

Agreed and implemented, December 2026. The links to Colab wait until 4.0 is on PyPI.

## Result

- [Exercises in the Browser](../docs/exercises.md) has links to eight notebooks, `examples/exs_*.ipynb`. They are on
  GitHub Pages, `calfem.github.io/calfem-python/`, while the documentation is on Read the Docs.
- `docs/exercises/build.py` builds the site, 24 MB. `docs/exercises/run_in_browser.py` runs all notebooks in Chrome and stops
  if one of them gives an error. `.github/workflows/exercises.yml` does both for each push to `develop`, and publishes the
  site only if all notebooks work.
- The versions of JupyterLite are fixed in `docs/exercises/requirements.txt`, since they decide which Python, NumPy and
  SciPy the exercises use.
- New exercises: copy the first cell from another notebook, name the file `exs_*.ipynb` and add it to the page. A test
  compares the page with the folder.

When 4.0 is released:

1. Change `>=4.0.0.dev0` to `>=4` in the first cell of the notebooks, and in `tests/test_notebook.py`.
2. Change `/en/develop/` to `/en/latest/` in `README.md` and `exs_own_element.ipynb`.
3. Add links to Colab in the page, also for `exm_plate_study.ipynb`, and try them with a Google account.

This is a working document for developers and is not part of the published
documentation.

## Purpose

A student should be able to click a link and start with an exercise, without installing Python. The first
exercise in a course often goes to installation problems instead of the finite element method.

| | JupyterLite | Colab |
| --- | --- | --- |
| Where Python runs | In the student's web browser | On a computer at Google |
| Account | None | Google |
| Who runs the service | We publish files on a web page. No server | Google |
| Gmsh | No | Yes, after two system libraries are installed |
| Where the student's work is saved | In that browser, until the browser data is cleared | Google Drive |

## Prototype

A JupyterLite site was built with `calfem-python` from `develop` and the example notebooks, and was run in Chrome:

![exs_beam2_study in JupyterLite](images/course_notebooks.png)

- The first figure was shown about 20 seconds after the link was opened. That includes downloading Python,
  NumPy, SciPy and Matplotlib and installing CALFEM.
- `exs_beam1`, `exs_beam2`, `exs_beam2_study` and `exs_bar2_assembly` run to the end, with sliders, colored tables
  and figures. The figure follows the slider in 0.2 seconds.
- A mesh with 1600 `plani4e` elements was assembled with a sparse `K` in 1.2 seconds and solved in 0.06 seconds.
- A changed notebook is still there after the page is loaded again.

This needed four changes in the test copy, which are in the table below.

## What was found

Tested with JupyterLite 0.9.0, which has Python 3.14, NumPy 2.4 and IPython 9.12. The versions in Colab are from
the lists that Google publishes: Python 3.13, NumPy 2.4, IPython 7.34 and ipywidgets 7.7.1.

| Where | Problem | Correction |
| --- | --- | --- |
| JupyterLite | **`calfem-python` can not be installed.** It needs `gmsh`, which does not exist for the browser | `"gmsh>=4.12; sys_platform != 'emscripten'"` in `pyproject.toml` |
| JupyterLite | `!pip install`, in the first cell of our notebooks, gives `OSError: Not available` | `%pip install`, which works everywhere |
| JupyterLite | `calfem.vis_plotly` does not recognise the notebook, and writes the figure to a file that can not be opened | Recognise it in the same way as `calfem.utils` |
| JupyterLite | The group `notebook` does not install plotly, and plotly also needs `nbformat` | Write the packages directly in the group, and add `nbformat` |
| JupyterLite | `import calfem.mesh` gives only "No module named 'gmsh'" | A message that Gmsh does not work in the browser, and that `calfem.structured` does |
| Colab | **`calfem-python[notebook]` replaces IPython**, 7.34 with 9, in a running notebook, since the group needs IPython 8 | Allow 7.34 in the group |
| Colab | `import gmsh` needs `libGLU` and `libXinerama`, which are not in Colab's list | `!apt-get install -y libglu1-mesa libxinerama1` in notebooks that use Gmsh |
| Colab | `pip install calfem-python` gives 3.6.16, the latest version on PyPI | Notebooks for 4.0 ask for version 4, and work when 4.0 is on PyPI |

The tests for notebooks, sliders and tables pass with the package versions in Colab, but with Python 3.12 on
Windows. **Colab itself has not been tried**, since that needs a Google account. The libraries were found by comparing what
Gmsh 5.0 asks for with Colab's list. Firefox, Safari, tablets and phones have not been tried.

## Which notebooks?

The exercises in the CALFEM manual start with springs and end with plane problems. Four of eight exist:

| | Notebook | Content | JupyterLite |
| --- | --- | --- | --- |
| 1 | `exs_spring.ipynb` (new) | The steps in the method, with three springs | Yes |
| 2 | `exs_bar2_assembly.ipynb` | Assembly step by step, with a truss | Yes |
| 3 | `exs_flw_temp1.ipynb` (new) | Heat flow through a wall | Yes |
| 4 | `exs_beam1.ipynb` | A beam, with displacements and section forces | Yes |
| 5 | `exs_beam2.ipynb`, `exs_beam2_study.ipynb` | A frame, and what happens when it is changed | Yes |
| 6 | `exs_own_element.ipynb` (new) | Write your own element, with `calfem.check` | Yes |
| 7 | `exs_flw_ring.ipynb` (new) | A plane problem without Gmsh, compared with the exact solution | Yes |
| 8 | `exm_plate_study.ipynb` | A plate with a hole, meshed with Gmsh | Colab only |

The new ones are made from scripts with the same names. Each ends with a few questions, as the notebooks from
3.3 and 3.4 do. K, f, a, r and the element loop are always written out.

## Alternatives

| | For | Against |
| --- | --- | --- |
| A. JupyterLite as the first choice, and Colab for Gmsh | No account, and no server to run. The version of CALFEM is chosen by us | No Gmsh. Work is saved in one browser |
| B. Only Colab | Everything works, also Gmsh | Every student needs a Google account. Google changes versions when it wants to |
| C. A JupyterHub at the university | Everything works, and work is saved | Someone must run it, and other universities can not use it |
| D. Binder | No account, and Gmsh works | Slow to start, and depends on donated computers |

## Decisions

1. **Which service?** A.
2. **Install in the browser?** Leave out Gmsh there, with the line in the table above.
   `calfem.mesh` gives a clear message.
3. **First cell?** Only `%pip install -q "calfem-python[notebook]>=4.0.0.dev0"`, in all notebooks. It replaces the
   test with `find_spec`, and is quick if everything is already installed. With `>=4`, development versions are not
   accepted. It is changed to `>=4` when 4.0 is released.
4. **IPython in the group `notebook`?** `ipython>=7.34`, for Colab, tested on GitHub in the job with the oldest
   versions.
5. **Which notebooks?** The eight above, so four new ones.
6. **Where is the site?** On GitHub Pages, at `calfem.github.io/calfem-python/`. It was first published on Read the
   Docs, together with the documentation, but could not be used by several students at the same time: opening an exercise
   takes about 130 requests, and Read the Docs answers 429, "too many requests", when three browsers with the same
   address open one at once. GitHub also has limits, which are not published. If they are a problem, the
   files can be placed on any web server.
7. **Which version of CALFEM does the site have?** The one in the repository, built together with the site.
   Then the notebooks and the library always match, and it can be tried before 4.0 is on PyPI.
8. **Links to Colab?** On the documentation page for all notebooks, but published when 4.0 is on PyPI. Until then
   they would install 3.6.
9. **Tests?** The notebooks are run by the ordinary tests. GitHub also builds the site and runs all eight in Chrome.
10. **Documentation?** A page "Exercises in the Browser" with the table of notebooks and links, how to download
    your work, and that it is otherwise only saved in that browser.
11. **`maint/3.6`?** No changes.

## Not done

To be tried by hand by someone with a Google account: one notebook with sliders and `exm_plate_study.ipynb` in Colab.

Not included: handing in and grading, notebooks in Swedish, and Gmsh in the browser.
