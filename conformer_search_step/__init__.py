# -*- coding: utf-8 -*-

"""
conformer_search_step
A SEAMM plug-in for Conformer Search
"""

# Bring up the classes so that they appear to be directly in
# the conformer_search_step package.

from .conformer_search import ConformerSearch  # noqa: F401, E501
from .conformer_search_parameters import ConformerSearchParameters  # noqa: F401, E501
from .conformer_search_step import ConformerSearchStep  # noqa: F401, E501
from .tk_conformer_search import TkConformerSearch  # noqa: F401, E501

from .metadata import metadata  # noqa: F401

# Handle versioneer
from ._version import get_versions

__author__ = "Paul Saxe"
__email__ = "psaxe@molssi.org"
versions = get_versions()
__version__ = versions["version"]
__git_revision__ = versions["full-revisionid"]
del get_versions, versions
