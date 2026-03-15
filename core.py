import os
import requests
import pandas as pd
import time
from Bio import Entrez

Entrez.email = "your.email@example.com"

# --- GO DAG (loaded once globally on first use) ---
_godag = None

def _get_godag():
    """
    Lazily load the GO DAG using goatools' built-in downloader.
    The file is cached locally as go-basic.obo.
    """
    global _godag
    if _godag is not None:
        return _godag

    from goatools.obo_parser import GODag
    from goatools.base import get_godag

    obo_path = "go-basic.obo"

    if not os.path.exists(obo_path):
        print("Downloading go-basic.obo via goatools...")
        # goatools' get_godag handles the download internally
        _godag = get_godag(obo_path, optional_attrs={"relationship"})
    else:
        _godag = GODag(obo_path, optional_attrs={"relationship"})

    return _godag


def get_ncbi_taxon_name(taxon_id):
    if not taxon_id:
        return "Unknown"
    try:
        handle = Entrez.efetch(db="taxonomy", id=str(taxon_id), retmode="xml")
        records = Entrez.read(handle)
        handle.close()
        if records:
            return records[0].get("ScientificName", "Unknown")
    except Exception:
        pass
    return f"ID:{taxon_id}"


def get_uniprot_protein_name(uniprot_id):
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
    try:
        resp = requests.get(url, timeout=10)
        if resp.status_code != 200:
            return "Unknown"
        data = resp.json()
        protein = data.get("proteinDescription") or {}
        rec = (protein.get("recommendedName") or {}).get("fullName") or {}
        if isinstance(rec, dict) and "value" in rec:
            return rec["value"]
        if isinstance(rec, str):
            return rec
        alts = protein.get("alternativeNames") or []
        if alts:
            full = alts[0].get("fullName")
            if isinstance(full, dict) and "value" in full:
                return full["value"]
            if isinstance(full, str):
                return full
    except Exception:
        pass
    return "Unknown"


def get_go_names_and_aspects_batch(go_ids):
    if not go_ids:
        return {}
    go_info_map = {}
    unique_ids = list(set(go_ids))
    for i in range(0, len(unique_ids), 50):
        chunk = unique_ids[i:i + 50]
        url = f"https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/{','.join(chunk)}"
        try:
            resp = requests.get(url, headers={"Accept": "application/json"}, timeout=10)
            if resp.status_code == 200:
                for term in resp.json().get("results", []):
                    go_info_map[term["id"]] = {
                        "name":   term.get("name", "Unknown"),
                        "aspect": term.get("aspect", None)
                    }
            time.sleep(0.2)
        except Exception:
            pass
    return go_info_map


def get_all_quickgo_annotations(uniprot_id):
    base_url = "https://www.ebi.ac.uk/QuickGO/services/annotation/search"
    page, limit, all_results = 1, 100, []
    while True:
        params = {"geneProductId": uniprot_id, "limit": limit, "page": page}
        try:
            resp = requests.get(base_url, params=params,
                                headers={"Accept": "application/json"}, timeout=10)
            if resp.status_code == 200:
                data = resp.json()
                all_results.extend(data.get("results", []))
                page_info = data.get("pageInfo", {})
                if page_info.get("current", 1) >= page_info.get("total", 1):
                    break
                page += 1
            else:
                break
        except Exception:
            break
    return all_results


def get_parents_from_godag(go_ids):
    """
    Use the local GO DAG (goatools) to get all ancestors for each GO ID.
    Returns {child_GO_ID: set_of_parent_GO_IDs}.
    Ancestors are all terms reachable upward through is_a and part_of.
    """
    godag = _get_godag()
    parent_map = {}
    for go_id in go_ids:
        if go_id not in godag:
            parent_map[go_id] = set()
            continue
        term = godag[go_id]
        # get_all_parents() traverses all is_a/part_of edges upward
        ancestors = term.get_all_parents()
        # exclude the root terms (depth 0) to avoid uninformative rows
        ancestors = {a for a in ancestors if godag[a].depth > 0}
        parent_map[go_id] = ancestors
    return parent_map


def wang_distance(child_id, parent_id, godag):
    """
    Wang DAG distance = 1 - Wang_similarity.
    Wang similarity is computed using goatools' semantic_similarity helper,
    which uses the S-value formula (edge-weighted DAG contribution).
    Falls back to None if either term is not in the DAG.
    """
    try:
        from goatools.semantic import semantic_similarity
        sim = semantic_similarity(child_id, parent_id, godag)
        if sim is None:
            return None
        # semantic_similarity returns inverse of branch distance;
        # convert to a 0-1 Wang-style distance: 1 - sim (normalised)
        # For a proper Wang similarity we use the S-value approach below.
        return None  # placeholder — see wang_sim below
    except Exception:
        return None


def wang_sim(child_id, parent_id, godag):
    """
    Computes Wang semantic similarity between two GO terms using
    the S-value / DAG contribution method from goatools.
    Returns similarity in [0, 1], or None on failure.
    DAG distance = 1 - similarity.
    """
    if child_id not in godag or parent_id not in godag:
        return None
    try:
        # Edge weights as per Wang 2007
        edge_weights = {"is_a": 0.8, "part_of": 0.6,
                        "regulates": 0.6, "negatively_regulates": 0.6,
                        "positively_regulates": 0.6}

        def s_values(term_id):
            """
            Compute S-values for a term: contribution of each ancestor
            (including the term itself) to its semantic value.
            S(t, t) = 1; S(t, a) = max over edges e: w(e) * S(t, child(a))
            """
            sv = {term_id: 1.0}
            # BFS from the term upward
            queue = [term_id]
            while queue:
                current = queue.pop(0)
                term_obj = godag.get(current)
                if term_obj is None:
                    continue
                current_sv = sv[current]
                # is_a parents
                for parent in term_obj.parents:
                    pid = parent.item_id
                    w = edge_weights.get("is_a", 0.8)
                    new_sv = w * current_sv
                    if pid not in sv or sv[pid] < new_sv:
                        sv[pid] = new_sv
                        queue.append(pid)
                # relationship parents (part_of etc.)
                for rel, rel_parents in (term_obj.relationship or {}).items():
                    w = edge_weights.get(rel, 0.6)
                    for parent in rel_parents:
                        pid = parent.item_id
                        new_sv = w * current_sv
                        if pid not in sv or sv[pid] < new_sv:
                            sv[pid] = new_sv
                            queue.append(pid)
            return sv

        sv_a = s_values(child_id)
        sv_b = s_values(parent_id)

        shared = set(sv_a.keys()) & set(sv_b.keys())
        if not shared:
            return 0.0

        numerator   = sum(sv_a[t] + sv_b[t] for t in shared)
        denominator = sum(sv_a.values()) + sum(sv_b.values())

        if denominator == 0:
            return None
        return round(numerator / denominator, 6)

    except Exception:
        return None


def expand_with_parents(df, compute_distance=False, log=print):
    """
    Expand the annotations DataFrame to include all ancestor (parent) GO terms.

    - Term_Type column: "original" or "parent"
    - DAG_Distance column: 1 - Wang_similarity (only if compute_distance=True)
    - Deduplication rules:
        * If a GO ID appears as both original and parent, keep original only.
        * Among parent-only duplicates, keep the one with the lowest DAG distance.
          If distances are equal or not computed, keep the first occurrence.
    """
    if df.empty:
        return df

    df = df.copy()
    df["Term_Type"]    = "original"
    df["DAG_Distance"] = None

    godag = _get_godag()

    all_go_ids = df["GO_ID"].dropna().unique().tolist()
    log("Fetching parent GO terms from local GO DAG...")
    parent_map = get_parents_from_godag(all_go_ids)

    all_parent_ids = list({pid for pset in parent_map.values() for pid in pset})
    log(f"  -> {len(all_parent_ids)} unique ancestor GO IDs found")

    # Fetch names and aspects for parent terms
    parent_info = get_go_names_and_aspects_batch(all_parent_ids)

    parent_rows = []
    total = len(df)
    for idx, row in df.iterrows():
        child_id = row["GO_ID"]
        if idx % 50 == 0:
            log(f"  -> Expanding parents: row {idx}/{total}")

        for parent_id in parent_map.get(child_id, set()):
            info = parent_info.get(parent_id, {})
            dist = None
            if compute_distance:
                sim = wang_sim(child_id, parent_id, godag)
                dist = round(1.0 - sim, 6) if sim is not None else None

            parent_rows.append({
                "Queried_ID":   row["Queried_ID"],
                "UniProt_ID":   row["UniProt_ID"],
                "Protein_Name": row["Protein_Name"],
                "GO_ID":        parent_id,
                "GO_Name":      info.get("name", "Unknown"),
                "GO_Aspect":    info.get("aspect") or row.get("GO_Aspect"),
                "Source":       row["Source"],
                "Assigned_By":  row["Assigned_By"],
                "Reference":    row["Reference"],
                "Taxon_ID":     row["Taxon_ID"],
                "Taxon_Name":   row["Taxon_Name"],
                "Term_Type":    "parent",
                "DAG_Distance": dist
            })

    if not parent_rows:
        return df

    parent_df = pd.DataFrame(parent_rows)
    combined  = pd.concat([df, parent_df], ignore_index=True)

    log("Deduplicating...")
    key_cols  = ["Queried_ID", "UniProt_ID", "GO_ID"]
    deduped   = []

    for _, group in combined.groupby(key_cols, dropna=False):
        originals = group[group["Term_Type"] == "original"]
        if not originals.empty:
            deduped.append(originals)
        else:
            parents = group[group["Term_Type"] == "parent"].copy()
            if compute_distance:
                parents = parents.sort_values("DAG_Distance", na_position="last")
            deduped.append(parents.iloc[[0]])

    result = pd.concat(deduped, ignore_index=True)

    cols = [
        "Queried_ID", "UniProt_ID", "Protein_Name",
        "GO_ID", "GO_Name", "GO_Aspect",
        "Term_Type", "DAG_Distance",
        "Source", "Assigned_By", "Reference",
        "Taxon_ID", "Taxon_Name"
    ]
    return result[cols]


def parse_input_id(raw_id):
    """
    Parse an input ID string.

    Supported forms:
      Q12330              UniProt only
      3JCM                PDB only
      3JCM:B              PDB + chain
      3JCM:B+Q12330       PDB + chain + explicit UniProt

    Returns (kind, pdb_id, chain_id, uniprot_id).
    """
    s = raw_id.strip()
    explicit_uniprot = None
    if "+" in s:
        s, explicit_uniprot = s.split("+", 1)
        s, explicit_uniprot = s.strip(), explicit_uniprot.strip()

    if len(s) >= 6 and s[0].isdigit() and ":" in s and len(s.split(":", 1)[0]) == 4:
        pdb_id, chain_part = s.split(":", 1)
        return "pdb", pdb_id.upper(), chain_part.strip().upper() or None, explicit_uniprot

    if len(s) == 4 and s[0].isdigit():
        return "pdb", s.upper(), None, explicit_uniprot

    return "uniprot", None, None, explicit_uniprot or s


def get_uniprot_from_pdb(pdb_id):
    url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
    try:
        resp = requests.get(url, timeout=10)
        if resp.status_code != 200:
            return None
        data = resp.json()
        polymer_ids = data.get("rcsb_entry_container_identifiers", {}).get("polymer_entity_ids", [])
        for entity_id in polymer_ids:
            entity_url = f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{entity_id}"
            resp_entity = requests.get(entity_url, timeout=10)
            if resp_entity.status_code != 200:
                continue
            container = resp_entity.json().get("rcsb_polymer_entity_container_identifiers", {})
            for ref in container.get("reference_sequence_identifiers", []):
                if ref.get("database_name") == "UniProt":
                    return ref.get("database_accession")
    except Exception:
        pass
    return None


GRAPHQL_URL = "https://data.rcsb.org/graphql"


def _extract_entity_go_records(entity, queried_id_label, queried_uniprot=None):
    records = []
    taxon_id = None
    organisms = entity.get("rcsb_entity_source_organism") or []
    if organisms and organisms[0].get("ncbi_taxonomy_id"):
        taxon_id = str(organisms[0]["ncbi_taxonomy_id"])

    entity_ref = f"PDB:{entity.get('rcsb_id', queried_id_label)}"
    seen_go = set()

    for ann in entity.get("rcsb_polymer_entity_annotation") or []:
        if ann.get("type") != "GO":
            continue
        candidates = []
        if ann.get("annotation_id"):
            candidates.append(ann["annotation_id"])
        for item in ann.get("annotation_lineage") or []:
            if item.get("id"):
                candidates.append(item["id"])
        for go_id in candidates:
            if go_id in seen_go:
                continue
            seen_go.add(go_id)
            records.append({
                "Queried_ID":   queried_id_label,
                "UniProt_ID":   queried_uniprot or "",
                "Protein_Name": None,
                "GO_ID":        go_id,
                "GO_Aspect":    None,
                "Source":       "RCSB_PDB",
                "Assigned_By":  "RCSB_PDB",
                "Reference":    entity_ref,
                "Taxon_ID":     taxon_id
            })
    return records


def _pdb_graphql_go(pdb_id, chain_id=None, queried_uniprot=None, queried_id_label=None):
    if queried_id_label is None:
        queried_id_label = f"{pdb_id}:{chain_id}" if chain_id else pdb_id

    query = """
    query($entry_id: [String!]!) {
      entries(entry_ids: $entry_id) {
        polymer_entities {
          rcsb_id
          rcsb_polymer_entity_container_identifiers { asym_ids }
          rcsb_entity_source_organism { ncbi_taxonomy_id }
          rcsb_polymer_entity_annotation {
            annotation_id name type
            annotation_lineage { id name depth }
          }
        }
      }
    }
    """
    records = []
    try:
        resp = requests.post(
            GRAPHQL_URL,
            json={"query": query, "variables": {"entry_id": [pdb_id.upper()]}},
            headers={"Content-Type": "application/json"},
            timeout=15
        )
        if resp.status_code != 200:
            return records
        entries = (resp.json().get("data") or {}).get("entries") or []
        if not entries:
            return records
        for ent in entries[0].get("polymer_entities") or []:
            if chain_id:
                asym_ids = (ent.get("rcsb_polymer_entity_container_identifiers") or {}).get("asym_ids", []) or []
                if chain_id.upper() not in [a.upper() for a in asym_ids]:
                    continue
            records.extend(_extract_entity_go_records(ent, queried_id_label, queried_uniprot))
    except Exception:
        pass
    return records


def process_protein_list(input_ids, pdb_enrichment=False,
                         fetch_parents=False, compute_distance=False,
                         progress_callback=None):
    """
    Main pipeline.

    Parameters
    ----------
    input_ids        : list of ID strings
    pdb_enrichment   : if True, PDB IDs are accepted and RCSB GO data is fetched
    fetch_parents    : if True, expand each GO term with all its ancestor terms
    compute_distance : if True (and fetch_parents=True), compute Wang DAG distance
                       for each parent-child pair using the local GO DAG
    progress_callback: callable(str) for log messages; defaults to print

    Returns
    -------
    annotations_df, summary_df
    """
    log = progress_callback if callable(progress_callback) else print
    raw_records = []
    protein_name_cache = {}

    for input_id in input_ids:
        input_id = input_id.strip()
        if not input_id:
            continue

        log(f"Processing {input_id}...")
        kind, pdb_id, chain_id, parsed_uniprot = parse_input_id(input_id)

        if kind == "pdb" and not pdb_enrichment:
            log(f"  [!] PDB enrichment disabled — skipping {input_id}.")
            continue

        if kind == "uniprot":
            query_uniprot  = parsed_uniprot
            clean_queried_id = query_uniprot
        else:
            clean_queried_id = f"{pdb_id}:{chain_id}" if chain_id else pdb_id
            if parsed_uniprot:
                query_uniprot = parsed_uniprot
                log(f"  -> Using explicit UniProt {query_uniprot}")
            else:
                query_uniprot = get_uniprot_from_pdb(pdb_id)
                if query_uniprot:
                    log(f"  -> Mapped to UniProt {query_uniprot}")
                else:
                    log("  -> No UniProt mapping found; PDB annotations only.")

        if query_uniprot:
            if query_uniprot not in protein_name_cache:
                protein_name_cache[query_uniprot] = get_uniprot_protein_name(query_uniprot)
            protein_name = protein_name_cache[query_uniprot]
        else:
            protein_name = "Unknown"

        # QuickGO
        if query_uniprot:
            quickgo_results = get_all_quickgo_annotations(query_uniprot)
            log(f"  -> QuickGO: {len(quickgo_results)} annotations")
            for item in quickgo_results:
                ref = item.get("reference")
                if isinstance(ref, list):
                    ref = ", ".join(str(r) for r in ref)
                taxon_raw = str(item.get("taxonId") or "")
                raw_records.append({
                    "Queried_ID":   clean_queried_id,
                    "UniProt_ID":   query_uniprot,
                    "Protein_Name": protein_name,
                    "GO_ID":        item.get("goId"),
                    "GO_Aspect":    item.get("goAspect"),
                    "Source":       "QuickGO",
                    "Assigned_By":  item.get("assignedBy"),
                    "Reference":    str(ref),
                    "Taxon_ID":     taxon_raw.replace("NCBITaxon:", "") or None
                })

        # PDB GO
        if pdb_enrichment and kind == "pdb":
            pdb_records = _pdb_graphql_go(
                pdb_id,
                chain_id=chain_id,
                queried_uniprot=query_uniprot,
                queried_id_label=clean_queried_id
            )
            for r in pdb_records:
                r["Protein_Name"] = protein_name
            log(f"  -> RCSB PDB ({'chain ' + chain_id if chain_id else 'all entities'}): {len(pdb_records)} GO terms")
            raw_records.extend(pdb_records)

    if not raw_records:
        log("No records collected.")
        return pd.DataFrame(), pd.DataFrame()

    df = pd.DataFrame(raw_records)

    log("Fetching GO names and aspects...")
    go_info_map = get_go_names_and_aspects_batch(df["GO_ID"].dropna().tolist())

    def resolve_aspect(row):
        if pd.notna(row["GO_Aspect"]) and row["GO_Aspect"]:
            return row["GO_Aspect"]
        return (go_info_map.get(row["GO_ID"]) or {}).get("aspect", None)

    df["GO_Aspect"] = df.apply(resolve_aspect, axis=1)
    df["GO_Name"]   = df["GO_ID"].map(lambda x: (go_info_map.get(x) or {}).get("name", "Unknown"))

    log("Fetching taxon names from NCBI...")
    taxon_map = {}
    for tax_field in df["Taxon_ID"].dropna().unique():
        tax_id = str(tax_field).strip()
        if tax_id and tax_id not in taxon_map:
            taxon_map[tax_id] = get_ncbi_taxon_name(tax_id)
            time.sleep(0.4)

    df["Taxon_Name"] = df["Taxon_ID"].map(
        lambda x: taxon_map.get(str(x).strip(), f"ID:{x}") if pd.notna(x) and str(x).strip() else "Unknown"
    )

    base_cols = [
        "Queried_ID", "UniProt_ID", "Protein_Name",
        "GO_ID", "GO_Name", "GO_Aspect",
        "Source", "Assigned_By", "Reference",
        "Taxon_ID", "Taxon_Name"
    ]
    annotations_df = df[base_cols].copy()

    # Parent expansion
    if fetch_parents:
        log("Expanding with parent GO terms...")
        annotations_df = expand_with_parents(
            annotations_df,
            compute_distance=compute_distance,
            log=log
        )

    # Summary (based on original terms only to avoid inflating counts)
    log("Building summary...")
    summary_source = annotations_df[annotations_df.get("Term_Type", "original") == "original"] \
        if "Term_Type" in annotations_df.columns else annotations_df

    summary_rows = []
    for (uniprot_id, protein_name), group in summary_source.groupby(
            ["UniProt_ID", "Protein_Name"]):
        summary_rows.append({
            "Protein_Name":         protein_name,
            "UniProt_ID":           uniprot_id,
            "n_biological_process": int((group["GO_Aspect"] == "biological_process").sum()),
            "n_molecular_function": int((group["GO_Aspect"] == "molecular_function").sum()),
            "n_cellular_component": int((group["GO_Aspect"] == "cellular_component").sum()),
            "n_total_GO_terms":     len(group)
        })

    summary_df = pd.DataFrame(summary_rows, columns=[
        "Protein_Name", "UniProt_ID",
        "n_biological_process", "n_molecular_function",
        "n_cellular_component", "n_total_GO_terms"
    ])

    log("Done.")
    return annotations_df, summary_df
