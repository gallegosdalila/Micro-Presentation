"""
Test for the data layer: parsing, alphabet, duplicate detection, non-standard residue handling,
and synthetic ground truth values.

Run with: pytest tests/test_data_loader.py -v

These tests run without downloading the full proteome.
"""

from __future__ import annotations

import json
import pathlib
import sys

import pytest 

