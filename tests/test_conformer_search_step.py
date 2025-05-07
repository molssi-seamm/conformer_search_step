#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""Tests for `conformer_search_step` package."""

import pytest  # noqa: F401
import conformer_search_step  # noqa: F401


def test_construction():
    """Just create an object and test its type."""
    result = conformer_search_step.ConformerSearch()
    assert (
        str(type(result))
        == "<class 'conformer_search_step.conformer_search.ConformerSearch'>"
    )
