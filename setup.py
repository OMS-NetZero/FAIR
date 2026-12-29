"""Set the version from git; all other metadata is in pyproject.toml."""

import os
import sys

from setuptools import setup

# the build backend does not put the project root on the import path
sys.path.insert(0, os.path.dirname(__file__))

import versioneer  # noqa: E402

setup(version=versioneer.get_version(), cmdclass=versioneer.get_cmdclass())
