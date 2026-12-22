"""OncoKB structural-variant annotation: the only network call in iAnnotateSV."""
import http.client
import json
import logging
import re
import urllib.request
from typing import NamedTuple

logger = logging.getLogger(__name__)

DEFAULT_URL = "https://www.oncokb.org/api/v1/annotate/structuralVariants"
BATCH_SIZE = 100
# OncoKB's texts go to the output, the XLSX included, where a text starting with `=` is a formula: a text with any
# character outside this set is written empty.
PLAIN_TEXT = re.compile(r"[A-Za-z0-9 _-]*")


class Result(NamedTuple):
    """OncoKB's answer for one query; `highest_level` is empty when there is no sensitive level."""

    known_fusion: bool  # the exact queried variant is curated (`variantExist`)
    oncogenic: str
    highest_level: str


def check_url(url):
    """Refuse an endpoint that is not https, which would send the token in clear text. The message does not quote
    the URL, which could hold the token."""
    if not str(url).lower().startswith("https://"):
        raise ValueError("the OncoKB URL must start with https://")


def annotate(queries, token, url=DEFAULT_URL, timeout=30):
    """Return `{query: Result}` for queries `(geneA, geneB, svtype, functional_fusion)`.

    `svtype` is DELETION, DUPLICATION, INVERSION or TRANSLOCATION, as OncoKB names them. Without a token
    nothing is sent; a `url` that is not https raises ValueError (`check_url`). If any batch fails the result is
    empty, with one warning, so a run never mixes live and missing answers because of a failure. An `oncogenic` or
    highest-level value that is not `PLAIN_TEXT` is written empty, with one warning for the run.
    """
    if not token:
        return {}
    check_url(url)
    unique = list(dict.fromkeys(queries))
    results, refused = {}, 0
    try:
        for start in range(0, len(unique), BATCH_SIZE):
            batch = unique[start:start + BATCH_SIZE]
            for entry in _post(batch, token, url, timeout):
                texts = [entry["oncogenic"] or "", entry.get("highestSensitiveLevel") or ""]
                plain = [isinstance(text, str) and PLAIN_TEXT.fullmatch(text) is not None for text in texts]
                refused += plain.count(False)
                # OncoKB echoes the id of each query; the order of the answers is not documented.
                results[batch[int(entry["query"]["id"])]] = Result(
                    entry["variantExist"], *(text if ok else "" for text, ok in zip(texts, plain)))
    except (OSError, http.client.HTTPException, ValueError, LookupError, TypeError) as error:
        # Only the error's type and HTTP status: its text can quote the request headers, and so the token.
        logger.warning("OncoKB lookup at %s failed (%s %s); no live OncoKB annotation for this run",
                       url, type(error).__name__, getattr(error, "code", ""))
        return {}
    if refused:
        logger.warning("OncoKB: %d oncogenic or highest-level values held characters other than letters, digits, "
                       "space, underscore and hyphen; they are written empty", refused)
    return results


def _post(batch, token, url, timeout):
    body = [
        {"id": str(index), "geneA": {"hugoSymbol": gene_a}, "geneB": {"hugoSymbol": gene_b},
         "structuralVariantType": svtype, "functionalFusion": functional_fusion}
        for index, (gene_a, gene_b, svtype, functional_fusion) in enumerate(batch)
    ]
    request = urllib.request.Request(
        url, data=json.dumps(body).encode(), headers={"Content-Type": "application/json", "Accept": "application/json"})
    # Unredirected, so a redirect cannot carry the token to another host.
    request.add_unredirected_header("Authorization", f"Bearer {token}")
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.load(response)
