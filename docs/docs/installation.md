# Installation instructions

To try CALFEM without installing it, use the [exercises in the browser](exercises.md).

CALFEM for Python needs Python 3.10 or later. Install it with pip:

    pip install calfem-python

This gives the element functions, meshing with Gmsh and plots with Matplotlib.

## Optional parts

Some functions need more packages. Add the name of a group in brackets to
install them:

    pip install "calfem-python[notebook]"

| Group | Gives | Packages |
| --- | --- | --- |
| `notebook` | Interactive plots, `calfem.vis_plotly`, and sliders in notebooks | plotly, nbformat, ipython, ipywidgets, anywidget |
| `3d` | 3D visualisation, `calfem.vis_vedo` | vedo, vtk |
| `qt` | The geometry editor and figures in Qt windows | qtpy, PySide6 |
| `export` | Export to ParaView and other formats | meshio, h5py, pyvtk |
| `all` | All of the above | |

Several groups can be combined, as in `"calfem-python[notebook,export]"`. The
quotes are needed in some shells.

## Using an environment

It is a good idea to install CALFEM in an environment of its own, so that it does
not affect other Python programs.

With Python's own tool on Windows:

    python -m venv calfem-env
    calfem-env\Scripts\activate
    pip install calfem-python

On macOS and Linux, activate it with `source calfem-env/bin/activate` instead.

With Anaconda or Miniconda:

    conda create -n calfem-env python=3.13
    conda activate calfem-env
    pip install calfem-python

With conda, install Qt from conda-forge instead of using the `qt` group, since
mixing Qt from pip and conda can fail with DLL errors:

    conda install -c conda-forge pyside6
    pip install "calfem-python[qtpy]"

## Linux

Gmsh needs some system libraries that may be missing on a server or in a
container. On Ubuntu and Debian:

    sudo apt-get install libglu1-mesa libxrender1 libxcursor1 libxft2 libxinerama1
