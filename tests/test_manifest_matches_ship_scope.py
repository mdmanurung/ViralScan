"""Every docs page the ship scope lists for the sdist has an `include` line in MANIFEST.in.

A page missing from MANIFEST.in passes the local docs tests and fails the CI sdist member check
("missing sdist member"). This test fails first, with the page name.
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_docs_members_are_included_by_the_manifest() -> None:
    members = json.loads((ROOT / "config" / "public_ship_scope.json").read_text())["sdist"][
        "members"
    ]
    includes = {
        line.split(None, 1)[1].strip()
        for line in (ROOT / "MANIFEST.in").read_text().splitlines()
        if line.startswith("include ")
    }
    missing = sorted(m for m in members if m.startswith("docs/") and m not in includes)
    assert not missing, (
        f"in config/public_ship_scope.json sdist.members but not in MANIFEST.in: {missing}"
    )


def test_sdist_ships_the_spec_the_image_lock_was_solved_from() -> None:
    # environment.explicit.txt says it was solved from environment.image.yml.
    members = json.loads((ROOT / "config" / "public_ship_scope.json").read_text())["sdist"][
        "members"
    ]
    lines = (ROOT / "MANIFEST.in").read_text().splitlines()
    assert "environment.image.yml" in members
    assert "include environment.image.yml" in lines
