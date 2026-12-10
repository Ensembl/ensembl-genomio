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
"""Score candidate papers and orchestrate literature metadata retrieval for an assembly."""

import logging
import re

import requests

from ensembl.io.genomio.literature.extract import target_names
from ensembl.io.genomio.literature.metadata import (
    MissingNCBIScientificNameError,
    enrich_assembly_metadata,
    fetch_assembly_metadata,
)
from ensembl.io.genomio.literature.ncbi import (
    fetch_linked_pubmed_for_assembly,
    fetch_bioproject_reference_papers,
    fetch_bioproject_accessions_for_assembly,
    search_ncbi_entrez,
)
from ensembl.io.genomio.literature.europepmc import (
    search_by_pmid,
    search_europe_pmc,
    search_europe_pmc_by_name,
    search_europe_pmc_fulltext,
    get_fulltext_by_pmcid,
    validate_paper_ids,
    get_best_available_text,
)

logger = logging.getLogger(__name__)


ORGANELLE_KEYWORDS = [
    "chloroplast",
    "mitochondria",
    "plastid",
    "organelle",
    "cpdna",
    "mtdna",
    "plastome",
]


GENOME_KEYWORDS = [
    "genome assembly",
    "genome sequence",
    "reference genome",
    "chromosome-level",
    "chromosome-scale",
    "de novo assembly",
    "whole genome",
    "whole-genome",
    "genome of",
]


# Phrases that mark the target organism as a *habitat/host*, not the subject
# of the paper — e.g. "Draft genome of Bacillus ... isolated from cotton". Such
# papers mention the target's name only as the source and otherwise score high
# on name + genome keywords, so they need a hard penalty (see scorer).
HOST_CONTEXT_KEYWORDS = [
    "isolated from",
    "associated with",
    "endophyt",
    "rhizosphere",
    "phyllosphere",
    "symbiont",
    "symbiotic bacteri",
    "pathogen of",
    "microbiome",
    "microbiota",
    "gut of",
    "gut microb",
]


PLOIDY_HINTS = [
    "diploid",
    "triploid",
    "tetraploid",
    "pentaploid",
    "hexaploid",
    "octoploid",
    "polyploid",
    "allopolyploid",
    "autopolyploid",
    "amphidiploid",
    "ploidy",
    "2n=",
    "2n =",
]


# A candidate scoring >= STRONG_SCORE is treated as a confident genome paper,
# so Mode B will NOT escalate to extra name-based searches.
STRONG_SCORE = 5.0


SCORE_SCIENTIFIC_NAME_TITLE = 3.0
SCORE_SCIENTIFIC_NAME_TEXT = 1.5
SCORE_COMMON_NAME_TITLE = 1.0
SCORE_GENOME_TITLE = 3.0
SCORE_GENOME_ASSEMBLY_TITLE = 2.5
SCORE_GENOME_WORD_TITLE = 1.5
SCORE_GENOME_TEXT = 1.0
SCORE_PLOIDY = 1.0
SCORE_FULLTEXT = 2.0
SCORE_ACCESSION_LINKED = 2.5
SCORE_ACCESSION_LINKED_NAME = 2.0
SCORE_FULLTEXT_NAME_CONFIRMED = 4.0
PENALTY_ORGANELLE_TITLE = -10.0
PENALTY_ORGANELLE_ABSTRACT = -2.0
PENALTY_HOST_TITLE = -10.0
PENALTY_HOST_ABSTRACT = -2.0


def _contains_phrase(text: str, phrase: str) -> bool:
    """Return whether ``phrase`` occurs as a complete phrase in ``text``."""
    return bool(re.search(rf"(?<!\w){re.escape(phrase)}(?!\w)", text, re.IGNORECASE))

def _paper_score_breakdown(paper: dict, identifiers: dict) -> dict[str, float]:
    """Return the individual relevance signals used to score a paper."""
    title = (paper.get("title") or "").lower()
    abstract = (paper.get("abstractText") or "").lower()
    text = f"{title} {abstract}"

    sci = (identifiers.get("scientific_name") or "").lower()
    common = (identifiers.get("common_name") or "").lower()

    signals: dict[str, float] = {}

    # Name match: the exact scientific name is the trustworthy signal. Common
    # name and (especially) genus-only matches are too generic to rank a paper
    # on their own, so common name only adds a small nudge and genus-only is not
    # scored here (it is still used as a relevance filter in the name searches).
    if sci and _contains_phrase(title, sci):
        signals["scientific_name_title"] = SCORE_SCIENTIFIC_NAME_TITLE
    elif sci and _contains_phrase(text, sci):
        signals["scientific_name_text"] = SCORE_SCIENTIFIC_NAME_TEXT
    if common and len(common) >= 4 and _contains_phrase(title, common):
        signals["common_name_title"] = SCORE_COMMON_NAME_TITLE

    # genome-paper signal (word-order tolerant: "assembly of the ... genome")
    if any(k in title for k in GENOME_KEYWORDS):
        signals["genome_title"] = SCORE_GENOME_TITLE
    elif "genome" in title and "assembl" in title:
        signals["genome_assembly_title"] = SCORE_GENOME_ASSEMBLY_TITLE
    elif "genome" in title or "assembl" in title:
        signals["genome_word_title"] = SCORE_GENOME_WORD_TITLE
    elif any(k in text for k in GENOME_KEYWORDS):
        signals["genome_text"] = SCORE_GENOME_TEXT

    # ploidy signal
    if any(k in text for k in PLOIDY_HINTS):
        signals["ploidy"] = SCORE_PLOIDY

    # Full-text availability: a PMCID means the article's full text is open access
    # in Europe PMC, so the pipeline can read the whole body (where ploidy,
    # chromosome and cultivar statements usually sit) rather than only the
    # abstract. Papers with retrievable full text are therefore preferred.
    if paper.get("pmcid") or paper.get("pmCid"):
        signals["fulltext_available"] = SCORE_FULLTEXT

    # Provenance: a paper linked to THIS assembly by accession (directly linked
    # PMID / Entrez elink) or by its BioProject is far more trustworthy than a
    # name-search hit, which is too generic on its own. Reward that provenance,
    # and reward it more strongly when the scientific name also matches, so an
    # accession/BioProject + scientific-name paper reliably outranks name-only hits.
    source = paper.get("retrieval_source")
    accession_linked = source in ("linked_pmid", "elink")
    bioproject_linked = source == "bioproject" or paper.get("is_reference_paper")
    if accession_linked or bioproject_linked:
        signals["accession_or_bioproject"] = SCORE_ACCESSION_LINKED
        if sci and (_contains_phrase(title, sci) or _contains_phrase(text, sci)):
            signals["linked_scientific_name"] = SCORE_ACCESSION_LINKED_NAME

    # Full-text-confirmed species source: the exact binomial was found in the
    # article body (confirmation pass in fetch_papers_for_assembly) even though
    # it is absent from title/abstract — a multi-species / methods paper that
    # assembled this genome. Reward it like a strong name-in-title match so it
    # can outrank an off-target paper that merely names the species up front.
    if paper.get("_fulltext_name_confirmed"):
        signals["fulltext_name_confirmed"] = SCORE_FULLTEXT_NAME_CONFIRMED

    # organelle penalty (a chloroplast/mito paper must never rank as a strong
    # nuclear-genome candidate, so the title penalty is large)
    if any(k in title for k in ORGANELLE_KEYWORDS):
        signals["organelle_title"] = PENALTY_ORGANELLE_TITLE
    elif any(k in abstract for k in ORGANELLE_KEYWORDS):
        signals["organelle_abstract"] = PENALTY_ORGANELLE_ABSTRACT

    # host-context penalty: a paper about a microbe *isolated from* / *associated
    # with* the target (e.g. "Draft genome of Bacillus ... isolated from cotton")
    # names the target only as its habitat. These otherwise rank top on
    # name + genome-keyword hits, so penalise as hard as organelle papers.
    if any(k in title for k in HOST_CONTEXT_KEYWORDS):
        signals["host_context_title"] = PENALTY_HOST_TITLE
    elif any(k in abstract for k in HOST_CONTEXT_KEYWORDS):
        signals["host_context_abstract"] = PENALTY_HOST_ABSTRACT

    return signals


def score_paper_candidate(paper: dict, identifiers: dict) -> float:
    """Return the relevance score used to rank a paper candidate."""
    return round(sum(_paper_score_breakdown(paper, identifiers).values()), 2)


def _normalise_identifier(value: object, kind: str) -> str:
    """Normalise a paper identifier for duplicate detection."""
    identifier = str(value or "").strip().casefold()
    if kind == "doi":
        identifier = re.sub(r"^https?://doi\.org/", "", identifier)
        identifier = re.sub(r"^doi:", "", identifier)
    return identifier


def _paper_identifier_keys(paper: dict) -> set[str]:
    """Return stable identifiers for a paper, using title only as a fallback."""
    keys = set()
    for field, kind in (("pmid", "pmid"), ("pmcid", "pmcid"), ("pmCid", "pmcid"), ("doi", "doi")):
        value = _normalise_identifier(paper.get(field), kind)
        if value:
            keys.add(f"{kind}:{value}")

    if not keys:
        title = re.sub(r"\s+", " ", str(paper.get("title") or "")).strip().casefold()
        if title:
            keys.add(f"title:{title}")
    return keys


def _record_quality(record: dict, score: float) -> tuple:
    """Rank a paper by relevance, then by metadata completeness."""
    return (
        score,
        bool(record.get("pmcid") or record.get("pmCid")),
        bool(record.get("validation")),
        bool(record.get("text_data")),
    )


def _merge_paper_group(records: list[tuple[dict, float]]) -> dict:
    """Keep the strongest complete record and retain missing fields/provenance."""
    strongest, strongest_score = max(
        records,
        key=lambda item: _record_quality(item[0], item[1]),
    )
    merged = dict(strongest)

    for record, _score in records:
        for key, value in record.items():
            if merged.get(key) in (None, "") and value not in (None, ""):
                merged[key] = value

    sources = sorted({record.get("retrieval_source") for record, _ in records if record.get("retrieval_source")})
    if sources:
        merged["retrieval_sources"] = sources
    merged["relevance_score"] = round(strongest_score, 2)
    return merged


def _dedupe_and_rank(candidates: list[dict], identifiers: dict) -> list[dict]:
    """Deduplicate papers by identifiers, keep the strongest record, and rank."""
    groups: list[list[tuple[dict, float]]] = []
    group_keys: list[set[str]] = []

    for candidate in candidates:
        paper = dict(candidate)
        score = round(score_paper_candidate(paper, identifiers), 2)
        keys = _paper_identifier_keys(paper)
        if not keys:
            continue

        matching_groups = [index for index, keys_seen in enumerate(group_keys) if keys & keys_seen]
        if not matching_groups:
            groups.append([(paper, score)])
            group_keys.append(set(keys))
            continue

        target = matching_groups[0]
        groups[target].append((paper, score))
        group_keys[target].update(keys)

        # A record can bridge two groups, for example one record has a PMID and
        # DOI while another has only the DOI. Merge those groups into one.
        for index in reversed(matching_groups[1:]):
            groups[target].extend(groups.pop(index))
            group_keys[target].update(group_keys.pop(index))

    ranked = [_merge_paper_group(records) for records in groups]
    ranked.sort(key=lambda paper: paper["relevance_score"], reverse=True)
    return ranked


def has_usable_fulltext(papers: list[dict]) -> bool:
    """Return True if at least one paper has a PMCID (open-access full text) and
    is not an organelle (chloroplast/mitochondrion) genome paper."""
    for p in papers:
        pmcid = p.get("pmcid") or p.get("pmCid") or ""
        if not pmcid:
            continue
        title = p.get("title", "").lower()
        abstract = (p.get("abstractText", "") or "").lower()
        is_organelle = any(kw in title or kw in abstract for kw in ORGANELLE_KEYWORDS)
        if not is_organelle:
            return True
    return False


def search_semantic_scholar(scientific_name: str, max_results: int = 5) -> list:
    """Last-resort search: query Semantic Scholar for genome-assembly papers by
    scientific name, keeping only genus-relevant hits. Returns Europe-PMC-shaped
    records ([] on failure or without a scientific name).
    """
    if not scientific_name.strip():
        return []
    logger.info(f"  [Semantic Scholar] Searching for {scientific_name} ...")

    url = "https://api.semanticscholar.org/graph/v1/paper/search"
    try:
        response = requests.get(
            url,
            params={  # type: ignore[arg-type]
                "query": f"{scientific_name} genome assembly ploidy",
                "fields": "title,abstract,externalIds,openAccessPdf",
                "limit": max_results * 2,
            },
            timeout=30,
        )
        response.raise_for_status()
        papers_raw = response.json().get("data", [])
    except requests.RequestException as e:
        logger.warning(f"  [Semantic Scholar] Search failed: {e}")
        return []

    genus = scientific_name.split()[0].lower()
    papers = []
    for p in papers_raw:
        title = p.get("title", "")
        abstract = p.get("abstract", "") or ""
        if genus not in (title + abstract).lower():
            continue
        ext_ids = p.get("externalIds", {})
        papers.append(
            {
                "title": title,
                "pmcid": f"PMC{ext_ids['PubMedCentral']}" if "PubMedCentral" in ext_ids else "",
                "pmid": str(ext_ids.get("PubMed", "")),
                "doi": ext_ids.get("DOI", ""),
                "abstractText": abstract,
                "source": "semantic_scholar",
            }
        )
        logger.info(f"  [Semantic Scholar] {title[:60]}...")
        if len(papers) >= max_results:
            break

    logger.info(f"  [Semantic Scholar] Found {len(papers)} relevant paper(s)")
    return papers


def _strongest_score(candidates: list, identifiers: dict) -> float:
    """Highest relevance score among candidates (0.0 if the list is empty)."""
    return max((score_paper_candidate(p, identifiers) for p in candidates), default=0.0)


# A paper citing this many other assembly accessions is a comparative / resource
# paper that merely used the assembly, unless it names the organism up front.
MANY_OTHER_ACCESSIONS = 5

# Characters from the start of the text treated as "title + abstract".
HEAD_CHARS = 3000


def _names_target_up_front(paper: dict, names: list[str]) -> bool:
    """True if the target organism (genus, epithet or common name, see
    extract.target_names) appears in the paper's title or the opening of its text
    (where the abstract sits)."""
    if not names:
        return True  # nothing to check against
    head = " ".join(
        [paper.get("title", "") or "", ((paper.get("text_data", {}) or {}).get("text") or "")[:HEAD_CHARS]]
    ).lower()
    return any(re.search(rf"\b{re.escape(name)}", head) for name in names)


def _paper_is_accession_linked(
    paper: dict,
    accession: str,
    names: list[str] | None = None,
    bioproject_accessions: tuple[str, ...] = (),
) -> bool:
    """Strict acceptance gate: a paper is trusted only if it is tied to THIS assembly
    by its accession or BioProject. Papers retrieved via a direct accession link
    (NCBI-established) qualify on provenance. BioProject-linked papers must also name
    the target organism up front, since umbrella BioProjects (e.g. RefSeq) link papers
    about other topics. Papers found by name / full-text search qualify only if the
    assembly accession (version-less) appears in the paper's title, abstract or full
    text, or a linked BioProject accession appears in the paper metadata/text.
    """
    if paper.get("retrieval_source") in ("linked_pmid", "elink"):
        return True
    if paper.get("retrieval_source") == "bioproject" or paper.get("is_reference_paper"):
        if _names_target_up_front(paper, names or []):
            return True
        logger.info(
            f"      [strict] BioProject paper does not name the organism: {paper.get('title', '')[:60]}"
        )
        return False
    acc_base = accession.split(".")[0].lower()
    text = " ".join(
        [
            paper.get("title", "") or "",
            paper.get("abstractText", "") or "",
            (paper.get("text_data", {}) or {}).get("text") or "",
        ]
    ).lower()
    # Record any other assembly accession the paper cites (e.g. the GCF twin, or a
    # different version) so a curator can see we matched on a related-but-different id.
    other_accessions = {
        other_acc
        for other_acc in re.findall(r"gc[af]_\d+(?:\.\d+)?", text)
        if other_acc.split(".")[0] != acc_base
    }
    if other_accessions:
        paper["other_accessions_in_text"] = sorted(other_accessions)
    paper_bioprojects = paper.get("bioproject") or paper.get("bioprojects") or []
    if isinstance(paper_bioprojects, str):
        paper_bioprojects = [paper_bioprojects]
    project_text = " ".join(str(value) for value in paper_bioprojects).lower()
    linked_bioproject = any(
        project.casefold() in text or project.casefold() in project_text
        for project in bioproject_accessions
    )
    if acc_base not in text and not linked_bioproject:
        return False
    if len(other_accessions) >= MANY_OTHER_ACCESSIONS and not _names_target_up_front(paper, names or []):
        logger.info(
            f"      [strict] {accession} cited among {len(other_accessions)} other assemblies in a paper "
            f"that does not name the organism: {paper.get('title', '')[:60]}"
        )
        return False
    return True

def _gather_paper_candidates(accession: str, assembly: dict, identifiers: dict, max_results: int) -> list:
    """Run the Mode-B retrieval escalation and return the pooled candidate papers.

    Sources are tried in priority order (directly linked PMIDs -> Entrez elink ->
    BioProject reference -> accession search -> multi-identifier name search ->
    full-text species search -> Entrez PMC -> Semantic Scholar) and only escalated
    to weaker
    sources while no STRONG genome paper has surfaced. Each paper is tagged with
    its `retrieval_source`."""
    scientific_name = identifiers["scientific_name"]
    common_name = identifiers["common_name"]
    taxon_id = identifiers["taxon_id"]
    candidates: list = []

    # Priority 1: directly linked PMIDs from the NCBI assembly record
    linked_pmids = assembly.get("linked_pmids", [])
    if linked_pmids:
        logger.info(f"\n[2/4] Fetching {len(linked_pmids)} directly linked paper(s) ...")
        for pmid in linked_pmids:
            paper = search_by_pmid(pmid)
            if paper:
                paper["retrieval_source"] = "linked_pmid"
                candidates.append(paper)
                logger.info(f"      Found: {paper.get('title', '')[:70]}...")

    # Priority 2: NCBI Entrez elink (curated assembly -> pubmed)
    if not candidates:
        logger.info(f"\n[2/4] Trying NCBI Entrez elink for {accession} ...")
        for p in fetch_linked_pubmed_for_assembly(accession, max_results=max_results):
            p["retrieval_source"] = "elink"
            candidates.append(p)

    # Priority 2b: BioProject reference paper (assembly -> bioproject -> pubmed).
    # Always pooled — the canonical reference paper should be attachable even
    # when it carries no ploidy information (mentor item 3).
    logger.info(f"\n[2/4] Looking up BioProject reference paper for {accession} ...")
    for p in fetch_bioproject_reference_papers(accession, max_results=max_results):
        candidates.append(p)

    # ---- Mode B escalation: if the accession-linked candidates contain no
    #      STRONG genome paper, search directly by accession before using names.
    if _strongest_score(candidates, identifiers) < STRONG_SCORE:
        accession_queries = [f'"{accession}"']
        accession_base = accession.split(".", maxsplit=1)[0]
        if accession_base != accession:
            accession_queries.append(f'"{accession_base}"')

        for query in accession_queries:
            for p in search_europe_pmc(query, max_results=max_results):
                p.setdefault("retrieval_source", "europepmc_accession")
                candidates.append(p)

    # If accession search still has no strong genome paper, search by scientific
    # and common name and merge. Name-search results remain subject to the strict
    # accession/full-text validation gate below.
    if _strongest_score(candidates, identifiers) < STRONG_SCORE:
        logger.info(
            f"\n[2/4] No strong genome paper from accession/name links "
            f"(best score {_strongest_score(candidates, identifiers):.1f}) "
            f"-> multi-identifier name search ..."
        )
        for p in search_europe_pmc_by_name(taxon_id, scientific_name, common_name, max_results=max_results):
            p.setdefault("retrieval_source", "europepmc_name")
            candidates.append(p)

    # Priority 3c: full-text species search. When no clearly-strong genome paper
    # has surfaced, the true source may be a multi-species / methods paper that
    # names this species only in its body (e.g. an assembly reported alongside
    # others). Search Europe PMC full text and pool the open-access hits; a
    # confirmation pass below verifies each before it can rank.
    if _strongest_score(candidates, identifiers) < STRONG_SCORE + 2.0:
        for p in search_europe_pmc_fulltext(scientific_name, max_results=max_results):
            p.setdefault("retrieval_source", "europepmc_fulltext")
            candidates.append(p)

    # Priority 4: NCBI Entrez PMC search — still no strong candidate
    if _strongest_score(candidates, identifiers) < STRONG_SCORE:
        logger.info(f"\n[2/4] Trying NCBI Entrez PMC search for {scientific_name} ...")
        for p in search_ncbi_entrez(accession, scientific_name, max_results=max_results):
            p.setdefault("retrieval_source", "entrez")
            candidates.append(p)

    # Priority 5: Semantic Scholar — nothing found at all
    if not candidates:
        logger.info(f"\n[2/4] Trying Semantic Scholar for {scientific_name} ...")
        for p in search_semantic_scholar(scientific_name, max_results=max_results):
            p.setdefault("retrieval_source", "semantic_scholar")
            candidates.append(p)

    if not candidates:
        logger.info(f"\n[2/4] All search sources exhausted. No papers found.")

    return candidates


def _confirm_fulltext_candidates(candidates: list, scientific_name: str) -> list:
    """Verify full-text-only species matches and drop spurious ones.

    Candidates tagged `_needs_fulltext_confirm` matched the species only in their
    full text. Fetch the text and keep only those where the exact binomial really
    appears (marking them so scoring can reward a genuine source); drop spurious
    matches. Bounded to a few fetches so cost stays predictable."""
    sci_lower = scientific_name.lower()
    confirmed, ft_checks = [], 0
    for p in candidates:
        if not p.get("_needs_fulltext_confirm"):
            confirmed.append(p)
            continue
        pmcid = p.get("pmcid") or p.get("pmCid")
        if pmcid and ft_checks < 5:
            ft_checks += 1
            ft = get_fulltext_by_pmcid(pmcid)
            if ft and sci_lower in ft.lower():
                p["_fulltext_name_confirmed"] = True
                p.pop("_needs_fulltext_confirm", None)
                confirmed.append(p)
                logger.info(
                    f"      [fulltext-confirm] {scientific_name} found in {pmcid}: "
                    f"{p.get('title', '')[:55]}..."
                )
            # else: species not actually in the body -> drop spurious match
    return confirmed


def _prepare_papers(papers_found: list) -> list:
    """Validate IDs and attach the best available text for each ranked paper."""
    logger.info(f"\n[3/4] Validating IDs and fetching text ...")
    enriched_papers = []
    for paper in papers_found:
        validation = validate_paper_ids(paper)
        text_data = get_best_available_text(paper)
        enriched_papers.append(
            {
                "title": paper.get("title", ""),
                "pmcid": paper.get("pmcid"),
                "pmid": paper.get("pmid"),
                "doi": paper.get("doi"),
                "retrieval_source": paper.get("retrieval_source"),
                "relevance_score": paper.get("relevance_score"),
                "is_reference_paper": bool(paper.get("is_reference_paper")),
                "validation": validation,
                "text_data": text_data,
            }
        )
        logger.info(
            f"      [{validation['best_available']:>10}]  "
            f"(score {paper.get('relevance_score')}, {paper.get('retrieval_source')})  "
            f"{paper.get('title', '')[:52]}..."
        )
    return enriched_papers


def _extract_reference_paper(papers_found: list) -> dict | None:
    """Return the canonical BioProject-linked reference paper, if one is present.

    Attached regardless of whether it ends up carrying ploidy (mentor item 3)."""
    for paper in papers_found:
        if paper.get("is_reference_paper"):
            return {
                "title": paper.get("title", ""),
                "pmcid": paper.get("pmcid"),
                "pmid": paper.get("pmid"),
                "doi": paper.get("doi"),
                "retrieval_source": "bioproject",
                "relevance_score": paper.get("relevance_score"),
            }
    return None


def fetch_papers_for_assembly(accession: str, max_results: int = 5) -> dict:
    """Retrieve assembly metadata and the ranked candidate papers for one accession.

    Orchestrates the workflow stages and returns {assembly, papers, reference_paper}:
      1. fetch + enrich assembly metadata (NCBI Datasets, Taxonomy, GoaT);
      2. gather candidate papers (`_gather_paper_candidates`);
      3. confirm full-text-only species matches (`_confirm_fulltext_candidates`);
      4. de-duplicate and rank (`_dedupe_and_rank`);
      5. validate IDs and fetch text (`_prepare_papers`)."""
    logger.info(f"\n[1/4] Fetching assembly metadata for {accession} ...")
    assembly = fetch_assembly_metadata(accession)
    assembly = enrich_assembly_metadata(assembly)  # common_name + GoaT reference via taxon_id
    # fetch_assembly_metadata may have resolved a stale version to the latest;
    # use that for all downstream accession-based lookups (elink, BioProject).
    accession = assembly.get("assembly_accession", accession) or accession
    scientific_name = assembly.get("scientific_name", "") or ""
    common_name = assembly.get("common_name", "") or ""
    taxon_id = assembly.get("taxon_id", "") or ""

    # Mentor's "key metadata fields" — used as multiple retrieval identifiers
    identifiers = {
        "accession": accession,
        "assembly_name": assembly.get("assembly_name"),
        "scientific_name": scientific_name,
        "common_name": common_name,
        "taxon_id": taxon_id,
    }

    logger.info(f"      taxon_id          = {taxon_id}")
    logger.info(f"      scientific_name   = {scientific_name}")
    logger.info(f"      common_name       = {common_name or '(none)'}")
    logger.info(f"      assembly_name     = {assembly.get('assembly_name')}")
    logger.info(
        f"      chromosome_number = {assembly.get('chromosome_number')} "
        f"(source: {assembly.get('chromosome_source') or 'not found -> will try text extraction'})"
    )

    if not scientific_name:
        raise MissingNCBIScientificNameError(
            f"NCBI scientific_name is missing for assembly {accession!r}"
        )

    bioproject_accessions = fetch_bioproject_accessions_for_assembly(accession)
    candidates = _gather_paper_candidates(accession, assembly, identifiers, max_results)
    candidates = _confirm_fulltext_candidates(candidates, scientific_name)

    # ---- de-duplicate across sources + rank best-first by relevance ----
    papers_found = _dedupe_and_rank(candidates, identifiers)
    if papers_found:
        top = papers_found[0]
        logger.info(
            f"\n      {len(papers_found)} unique candidate(s) ranked; "
            f"top score {top['relevance_score']} ({top.get('retrieval_source')})"
        )

    enriched_papers = _prepare_papers(papers_found)

    # ---- strict acceptance gate (precision-first) ----
    # `papers` keeps only those tied to THIS assembly by its accession or BioProject
    # (linked in NCBI, or the accession appears in the paper text). Name-only matches
    # are discarded rather than offered as suggestions, since they are the main source
    # of false positives; the pipeline reports "No relevant papers found" instead.
    accepted = [
        paper
        for paper in enriched_papers
        if _paper_is_accession_linked(
            paper,
            accession,
            target_names(scientific_name, common_name),
            bioproject_accessions,
        )
    ]
    if len(accepted) < len(enriched_papers):
        logger.info(
            f"      [strict] kept {len(accepted)}/{len(enriched_papers)} paper(s) "
            f"linked to {accession} (accession/BioProject); the rest are discarded"
        )

    reference_paper = _extract_reference_paper(papers_found)

    logger.info(f"\n[4/4] Done. {len(accepted)} accession-linked paper(s) ready for extraction.")
    logger.info(
        f"      chromosome_number will be "
        f"{'used from NCBI' if assembly.get('chromosome_number') else 'extracted from text in extract.py'}"
    )

    return {
        "assembly": assembly,
        "papers": accepted,
        "reference_paper": reference_paper,
    }
