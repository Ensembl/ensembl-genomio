# See the NOTICE file distributed with this work for additional information
# regarding copyright ownership.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""Assembly metadata retrieval and GoaT / NCBI-Taxonomy enrichment."""

import logging
import re as _re
import time
from typing import Any
from xml.etree import ElementTree as _ET

import requests

from ensembl.io.genomio.literature.ncbi import entrez_get

logger = logging.getLogger(__name__)

Metadata = dict[str, Any]


class MissingNCBIScientificNameError(RuntimeError):
    """Raised when NCBI does not provide an assembly scientific name."""


class NCBIAssemblyNotFoundError(RuntimeError):
    """Raised when NCBI returns no assembly report."""


class NCBIRequestError(RuntimeError):
    """Raised when the NCBI Datasets request fails."""


class NCBIResponseError(RuntimeError):
    """Raised when NCBI returns an invalid assembly response."""


class GoaTRequestError(RuntimeError):
    """Raised when a GoaT request fails after retries."""


_TRANSIENT_STATUS_CODES = {429, 500, 502, 503, 504}


def _request_ncbi_datasets(url: str, attempts: int = 3, timeout: int = 30) -> requests.Response:
    """Request an NCBI Datasets URL with bounded exponential backoff.

    Retries connection/timeouts, rate limiting, and transient 5xx responses.
    Permanent HTTP errors, such as 400 or 404, fail immediately.
    """
    for attempt in range(attempts):
        try:
            response = requests.get(url, timeout=timeout)
            response.raise_for_status()
            return response
        except requests.RequestException as error:
            status = getattr(error.response, "status_code", None)
            retryable = status in _TRANSIENT_STATUS_CODES or isinstance(
                error, (requests.ConnectionError, requests.Timeout)
            )
            if not retryable or attempt == attempts - 1:
                raise NCBIRequestError(f"NCBI request failed for {url!r}") from error

            delay = 2**attempt
            logger.warning(
                f"  [NCBI] transient request failure ({status or type(error).__name__}); "
                f"retrying in {delay}s ({attempt + 1}/{attempts - 1})"
            )
            time.sleep(delay)

    raise NCBIRequestError(f"NCBI request failed for {url!r}")


def _fetch_assembly_report(accession: str) -> list[Metadata]:
    """Return raw NCBI Datasets reports for an assembly accession."""
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession" f"/{accession}/dataset_report"
    response = _request_ncbi_datasets(url)

    try:
        payload = response.json()
    except ValueError as e:
        logger.warning(f"  [NCBI] Invalid response for {accession}: {e}")
        raise NCBIResponseError(f"Invalid NCBI response for {accession!r}") from e

    if not isinstance(payload, dict):
        raise NCBIResponseError(f"Invalid NCBI response shape for {accession!r}")

    reports = payload.get("reports", [])
    if not isinstance(reports, list):
        raise NCBIResponseError(f"Invalid NCBI reports field for {accession!r}")

    return reports


def _request_goat(taxon_id: str, attempts: int = 3, timeout: int = 30) -> requests.Response:
    """Request GoaT with bounded retries for transient failures."""
    url = "https://goat.genomehubs.org/api/v2/record"
    params = {"recordId": str(taxon_id), "result": "taxon", "taxonomy": "ncbi"}

    for attempt in range(attempts):
        try:
            response = requests.get(url, params=params, timeout=timeout)
            response.raise_for_status()
            return response
        except requests.RequestException as error:
            status = getattr(error.response, "status_code", None)
            retryable = status in _TRANSIENT_STATUS_CODES or isinstance(
                error, (requests.ConnectionError, requests.Timeout)
            )
            if not retryable or attempt == attempts - 1:
                raise GoaTRequestError(f"GoaT request failed for taxon {taxon_id!r}") from error

            delay = 2**attempt
            logger.warning(
                f"  [GoaT] transient request failure ({status or type(error).__name__}); "
                f"retrying in {delay}s ({attempt + 1}/{attempts - 1})"
            )
            time.sleep(delay)

    raise GoaTRequestError(f"GoaT request failed for taxon {taxon_id!r}")


def fetch_assembly_metadata(accession: str) -> Metadata:
    """Fetch required assembly identity and optional metadata from NCBI Datasets.

    A versionless accession is retried when the requested version has no report.
    ``scientific_name`` is required; ``taxon_id`` is optional.
    """
    reports = _fetch_assembly_report(accession)

    # A stale version suffix (e.g. GCA_000001405.15 when .29 is current) makes
    # NCBI return an empty report. A version-less accession resolves to the
    # latest version, so retry without the ".N" suffix before giving up — this
    # keeps the pipeline working when accession lists drift out of date.
    if not reports and "." in accession:
        base = accession.split(".", maxsplit=1)[0]
        logger.info(f"  [NCBI] No report for {accession}; retrying latest version ({base}) ...")
        reports = _fetch_assembly_report(base)

    if not reports:
        logger.info(f"  [NCBI] No report found for {accession}")
        raise NCBIAssemblyNotFoundError(f"NCBI assembly report not found for {accession!r}")

    report = reports[0]
    if not isinstance(report, dict):
        raise NCBIResponseError(f"Invalid NCBI report for {accession!r}")

    resolved_accession = report.get("accession")
    if not isinstance(resolved_accession, str) or not resolved_accession.strip():
        raise NCBIResponseError(f"NCBI report has no accession for {accession!r}")

    assembly_info = report.get("assembly_info") or {}
    organism = report.get("organism") or {}
    assembly_stats = report.get("assembly_stats") or {}
    if not all(isinstance(value, dict) for value in (assembly_info, organism, assembly_stats)):
        raise NCBIResponseError(f"Invalid nested NCBI metadata for {accession!r}")

    scientific_name = (organism.get("organism_name") or "").strip()

    if not scientific_name:
        raise MissingNCBIScientificNameError(
            f"NCBI scientific_name is missing for assembly {resolved_accession or accession!r}"
        )

    chromosome_number = assembly_stats.get("total_number_of_chromosomes") or assembly_info.get(
        "chromosome_count"
    )

    biosample = assembly_info.get("biosample") or {}
    if not isinstance(biosample, dict):
        biosample = {}
    linked_pmid_field = assembly_info.get("linked_pmid") or biosample.get("linked_pmid")
    pmid_values = (
        linked_pmid_field
        if isinstance(linked_pmid_field, list)
        else [linked_pmid_field]
        if linked_pmid_field
        else []
    )
    linked_pmids = list(dict.fromkeys(str(pmid).strip() for pmid in pmid_values if str(pmid).strip()))

    return {
        "assembly_accession": resolved_accession,
        "assembly_name": assembly_info.get("assembly_name"),
        "taxon_id": str(organism.get("tax_id") or "") or None,
        "scientific_name": scientific_name,
        "common_name": organism.get("common_name"),
        "linked_pmids": linked_pmids,
        "chromosome_number": chromosome_number,
        "chromosome_source": "ncbi" if chromosome_number else None,
    }


def fetch_taxonomy_common_name(taxon_id: str) -> str | None:
    """Return the preferred NCBI Taxonomy common name for a taxon, if available."""
    # Caller (enrich_assembly_metadata) guards on taxon_id before calling this.
    try:
        r = entrez_get("efetch.fcgi", {"db": "taxonomy", "id": str(taxon_id)})
        root = _ET.fromstring(r.text)
        taxon = root.find("Taxon")
        if taxon is None:
            return None
        # GenbankCommonName preferred, else the first CommonName
        genbank_cname = taxon.find(".//OtherNames/GenbankCommonName")
        if genbank_cname is not None and genbank_cname.text:
            return genbank_cname.text.strip()
        common_name = taxon.find(".//OtherNames/CommonName")
        if common_name is not None and common_name.text:
            return common_name.text.strip()
    except (requests.RequestException, _ET.ParseError):
        pass
    return None


def fetch_goat_reference(taxon_id: str) -> Metadata:
    """Return direct GoaT ploidy and chromosome references for a taxon.

    GoaT stores attributes under records[0].record.attributes. Each attribute
    carries an `aggregation_source`: "direct" = a directly measured/curated
    value; "ancestor"/"descendant" = phylogenetically *inferred*. We only trust
    DIRECT values — inferred ones repeat the polyploid-ancestor trap (e.g. for
    Arabidopsis, GoaT's ploidy_inferred is 4 via the tribe, which is wrong).
    Ploidy is further required to be unanimous across GoaT's direct records
    (min == max): a mode over conflicting records can be wrong (Sorghum bicolor:
    six Kew C-value entries say 4, one says 2, true value 2).
    Any unexpected shape -> returns Nones so the pipeline falls back safely.
    """
    out: dict[str, int | None] = {"reference_ploidy": None, "reference_chromosome": None}
    # GoaT is optional when no taxon ID is available.
    if not str(taxon_id).isdigit():
        return out

    try:
        r = _request_goat(taxon_id)
        payload = r.json()
        recs = payload.get("records", []) if isinstance(payload, dict) else []
        if not recs:
            return out
        first_record = recs[0] if isinstance(recs[0], dict) else {}
        attrs = (first_record.get("record", {}) or {}).get("attributes", {}) or {}
        if not isinstance(attrs, dict):
            return out

        def _direct_int(*keys: str, unanimous: bool = False) -> int | None:
            # try each attribute key in order; accept only directly-measured values
            for key in keys:
                attr = attrs.get(key)
                if not isinstance(attr, dict):
                    continue
                if attr.get("aggregation_source") != "direct":
                    continue  # skip inferred (ancestor/descendant) values
                if unanimous and attr.get("min") != attr.get("max"):
                    logger.info(
                        f"      GoaT {key} records disagree (min {attr.get('min')}, "
                        f"max {attr.get('max')}); not used"
                    )
                    continue
                for value_key in ("value", "median", "mode", "max", "min"):
                    value = attr.get(value_key)
                    if value is None:
                        continue
                    match = _re.search(r"\d+", str(value))
                    if match and int(match.group()) > 0:
                        return int(match.group())
            return None

        out["reference_ploidy"] = _direct_int("ploidy", "ploidy_inferred", unanimous=True)
        out["reference_chromosome"] = _direct_int("chromosome_number", "haploid_chromosome_count")
    except (GoaTRequestError, ValueError, KeyError, TypeError) as error:
        logger.warning(f"  [GoaT] Failed to fetch references for taxon {taxon_id}: {error}")
        pass
    return out


def enrich_assembly_metadata(assembly: Metadata) -> Metadata:
    """Add optional taxonomy and GoaT values to an assembly metadata record."""
    taxon_id = assembly.get("taxon_id")
    if not taxon_id:
        return assembly

    if not assembly.get("common_name"):
        common_name = fetch_taxonomy_common_name(taxon_id)
        if common_name:
            assembly["common_name"] = common_name
            assembly["common_name_source"] = "ncbi_taxonomy"
            logger.info(f"      common_name filled from NCBI Taxonomy: {common_name}")

    goat = fetch_goat_reference(taxon_id)
    assembly["reference_ploidy"] = goat.get("reference_ploidy")
    assembly["reference_chromosome"] = goat.get("reference_chromosome")
    if goat.get("reference_ploidy") is not None:
        logger.info(f"      GoaT reference ploidy (taxon {taxon_id}): {goat['reference_ploidy']}")
    return assembly
