# Exercises in the Browser

These exercises run in your web browser. You do not need to install anything or have an account.
Click a link, wait until the notebook has opened, and choose **Run > Run All Cells**. The first
time it takes about 20 seconds, since Python and CALFEM are downloaded.

| Exercise | What you do |
| --- | --- |
| [Three springs](https://calfem.github.io/calfem-python/lab/index.html?path=exs_spring.ipynb) | The steps in the finite element method, with the smallest possible model |
| [Assembly step by step](https://calfem.github.io/calfem-python/lab/index.html?path=exs_bar2_assembly.ipynb) | See where each element is added in `K`, for a truss and a larger mesh |
| [Heat flow through a wall](https://calfem.github.io/calfem-python/lab/index.html?path=exs_flw_temp1.ipynb) | Temperatures in a wall with insulation |
| [A simply supported beam](https://calfem.github.io/calfem-python/lab/index.html?path=exs_beam1.ipynb) | Displacements and section forces |
| [A plane frame](https://calfem.github.io/calfem-python/lab/index.html?path=exs_beam2.ipynb) | Section force diagrams and the deformed frame |
| [Parameter study of the frame](https://calfem.github.io/calfem-python/lab/index.html?path=exs_beam2_study.ipynb) | Change the load and the stiffness with sliders |
| [The shape of a truss](https://calfem.github.io/calfem-python/lab/index.html?path=exs_truss_shape.ipynb) | Move the nodes with the mouse, and see how the forces change |
| [Write your own element](https://calfem.github.io/calfem-python/lab/index.html?path=exs_own_element.ipynb) | Write a heat flow element with four nodes, and check it |
| [Heat flow through a pipe](https://calfem.github.io/calfem-python/lab/index.html?path=exs_flw_ring.ipynb) | A plane problem, compared with the exact solution |

## Save your work

!!! warning
    Your changes are only saved in this web browser on this computer. They disappear if you
    clear the data of the browser, and can not be seen on another computer.

Choose **File > Download** when you have finished, to get the notebook as a file. The file can be
handed in, or opened in Jupyter or VS Code on a computer where CALFEM is
[installed](installation.md). To continue in the browser on another computer, drag the file to the
list of files on the left.

To get the original notebook back, right-click your changed copy in the list of files, choose
**Delete**, and load the page again.

## What does not work in the browser

- **Gmsh**, so `calfem.mesh` can not be used. `calfem.structured` makes meshes of rectangles, and
  the nodes can be moved to get other shapes, as in the exercise with the pipe.
- The geometry editor and `calfem.vis_vedo`.
- Large models. A mesh with some thousand elements is no problem, but calculations are slower than
  in Python on your computer.

[Install CALFEM](installation.md) on your computer for these. The notebooks are in the folder
[examples](https://github.com/CALFEM/calfem-python/tree/develop/examples), together with
`exm_plate_study.ipynb`, which uses Gmsh.
