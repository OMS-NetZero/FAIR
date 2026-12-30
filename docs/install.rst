Installation
============

`fair` requires `python` 3.11 or later.

From anaconda (recommended)
---------------------------

::

    conda install -c conda-forge fair


From the Python Package Index (PyPI)
------------------------------------

::

    pip install fair


From GitHub
-----------

The latest release can be obtained from https://github.com/OMS-NetZero/FAIR/releases as zip or tarball files, or the most current unreleased version can be cloned from https://github.com/OMS-NetZero/FAIR.

To install::

    pip install -e .[dev]

This will also give access to the notebooks in the `examples` directory, so you can experiment with the model using these as a starting point. For this to work, you should launch notebooks from the same directory in which you install `FAIR` locally.

Guide for developers
--------------------

See the `contributing guide <https://github.com/OMS-NetZero/FAIR/blob/master/CONTRIBUTING.md>`_
for how to set up a development environment, test your changes and open a pull request.
