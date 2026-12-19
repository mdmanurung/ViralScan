"""Source-licence records for the reference manifest (PLAN REF-02 / REF-05).

Reviewed maintainer summaries of each source's published terms. Keep in step with the
table in ``docs/reference_licences.md``.
"""

from typing import Any

DRAFT_PREFIX = ""

#: source label (the manifest ``source`` field) -> (terms summary, URL of the published terms)
SOURCE_LICENCES: dict[str, tuple[str, str]] = {
    "NCBI nuccore": (
        "NCBI places no restrictions on use of GenBank/RefSeq sequence data; a submitter may "
        "claim patent or copyright on a record, so redistribution is not cleared per record.",
        "https://www.ncbi.nlm.nih.gov/home/about/policies/",
    ),
    "Ensembl cDNA": (
        "Ensembl data are freely available without restriction under the EMBL-EBI terms of use; "
        "cite the Ensembl release.",
        "https://www.ensembl.org/info/about/legal/disclaimer.html",
    ),
    "local_input": (
        "User-supplied FASTA/GTF; its terms are unknown to ViralScan and are the user's to check.",
        "",
    ),
}
_DRAFTS = SOURCE_LICENCES


def source_licence(source: str) -> dict[str, Any]:
    """Return the manifest ``source_licence`` record for *source*."""
    terms, url = SOURCE_LICENCES.get(source, ("", ""))
    if not terms:
        return {"status": "unreviewed", "terms": None, "source": source, "review_required": True}
    text = f"{terms} {url}".strip()
    return {"status": "reviewed", "terms": text, "source": source, "review_required": False}


draft_source_licence = source_licence
