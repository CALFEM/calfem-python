# Developing CALFEM for Python

## Creating an environment for development

Create an environment for development, for example with Anaconda:

    conda create -n calfem-dev python=3.13
    conda activate calfem-dev

## Installing CALFEM from the source code

Check out the source code as described below. Then run this command in its root
directory:

    pip install -e ".[all,test]"

The environment now uses the checked out source code, so changes take effect the
next time Python starts. The command also installs all optional packages and
pytest.

## Running the tests

    python -m pytest

GitHub runs the same tests on Windows, macOS and Linux for each pull request, with
Python 3.10 and 3.14. They are defined in `.github/workflows/tests.yml`.

## Building the documentation

    pip install -r docs/requirements.txt
    zensical build

Read the Docs builds the documentation for each push.

The [exercises that run in the browser](exercises.md) are a site of their own, on GitHub Pages.
To build it, and run all notebooks in Chrome:

    pip install -r docs/exercises/requirements.txt
    python docs/exercises/build.py site/jupyter
    python docs/exercises/run_in_browser.py site/jupyter

GitHub does the same for each push to `develop`, and publishes the site if all notebooks work.
See `.github/workflows/exercises.yml`.

## Creating a fork in GitHub

To be able to submit code changes and addition it is a good idea to
create a fork on GitHub. A fork is your own version of CALFEM for Python
in which you can track changes. From the fork you can also easily create
a pull request, that is a suggested change that you can submit to CALFEM
for Python.

Please see

<https://reflectoring.io/github-fork-and-pull/>

for more information on how to create and manage forks.

## Checking out code from github

It is also possible to check out a local version of the code from the
command line. The master or develop branches can be checkout with the
following procedures:

Cloning the master branch on your local computer.:

    git clone https://github.com/CALFEM/calfem-python.git

Cloning the develop branch on your local computer.:

    git clone https://github.com/CALFEM/calfem-python.git
    git checkout develop

It is also possible to use the command line tools to clone your github
fork:

> git clone <https://github.com/USERNAME/calfem-python.git>

## Using GitHub Desktop to manage your code

GitHub Desktop is a graphical client for GitHub that makes the procedure
working with git-repos much more easy. More information on how to use
GitHub Desktop can be found here:

<https://desktop.github.com/>

<https://docs.github.com/en/desktop>

## Guidelines

If you want to develop standalone element routines for CALFEM it is
probarbly a good idea to develop them standalone and then submit a
change request for inclusion in the calfem.extension module.

Element routines should be named according to the following rule:

> \[name\]\[13\]\[e\|s\]

Where 1,2 and 3 indicates element dimensions. e - denotes that the
routine returns element stiffness matrix and or force vector. s -
denotes that the routines returns element forces given element nodal
values.

Please look at existing routines to familiar yourself with how they are
constructued.

All routines should have documentation strings describing input and
output parameters. Code comments describing the general flow should be
added to the function at relevant positions.

## Submit a Pull request

If you want your changes to be included in future releases of CALFEM
please create a pull request against GitHub. More information on this
can be found here:

<https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/proposing-changes-to-your-work-with-pull-requests/creating-a-pull-request>
