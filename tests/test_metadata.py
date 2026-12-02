# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""metadata.txt parses the way plugins.qgis.org reads it (ConfigParser with
interpolation: a bare % is an error) and carries the required fields.

    python -m flooddepth.tests.test_metadata
"""

import configparser
import os

from .common import check, finish

REQUIRED = ("name", "qgisMinimumVersion", "description", "about", "version", "author", "email", "repository")


def main():
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "metadata.txt")
    print("\n1. metadata.txt as the plugin repository reads it")
    cp = configparser.ConfigParser()
    try:
        cp.read(path, encoding="utf-8")
        g = {k: cp["general"][k] for k in cp["general"]}     # interpolation happens on access
        ok = True
    except (configparser.Error, KeyError) as exc:
        g, ok = {}, False
        print("   ", exc)
    check("parses with interpolation (no bare %)", ok)
    check("required fields present", all(k.lower() in g for k in REQUIRED),
          ", ".join(k for k in REQUIRED if k.lower() not in g))
    check("version is x.y.z", len(g.get("version", "").split(".")) == 3, g.get("version", ""))


if __name__ == "__main__":
    main()
    finish("test_metadata")
