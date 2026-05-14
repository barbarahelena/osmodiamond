#!/usr/bin/env python3
"""
fetch_osmo_refs.py  —  osmodiamond reference sequence fetcher
Fetches protein sequences from UniProt for osmoadaptation gene families,
retags headers, and writes a combined FASTA + manifest for reproducibility.

Usage:  python fetch_osmo_refs.py
Output: osmo_refs_raw.faa
        osmodiamond_manifest.tsv

UniProt release and fetch date are recorded in the manifest for
methods reporting and reproducibility.
"""

import requests
import time
import sys
from datetime import date

# ---------------------------------------------------------------------------
# Gene family definitions
# (gene_name, family_label, query, description)
# betL uses TrEMBL (reviewed:false) because only 1 reviewed entry exists;
# all others use Swiss-Prot (reviewed:true).
# All queries are restricted to Bacteria (taxonomy_id:2).
# ---------------------------------------------------------------------------
GENE_FAMILIES = [
    (
        "ectA", "ectA",
        "gene:ectA AND reviewed:true AND taxonomy_id:2",
        "L-2,4-diaminobutyric acid acetyltransferase; ectoine synthesis step 1"
    ),
    (
        "ectB", "ectB",
        "gene:ectB AND reviewed:true AND taxonomy_id:2",
        "Diaminobutyric acid aminotransferase; ectoine synthesis step 2"
    ),
    (
        "ectC", "ectC",
        "gene:ectC AND reviewed:true AND taxonomy_id:2",
        "Ectoine synthase; ectoine synthesis step 3"
    ),
    (
        "betL", "betL",
        "gene:betL AND taxonomy_id:2",          # reviewed + unreviewed
        "Glycine betaine transporter; compatible solute import (Firmicutes). "
        "Swiss-Prot contains only 1 reviewed entry; TrEMBL included for coverage."
    ),
    (
        "kdpA", "kdpA",
        "gene:kdpA AND reviewed:true AND taxonomy_id:2",
        "K+-translocating ATPase subunit A; high-affinity K+ uptake"
    ),
    (
        "nhaA", "nhaA",
        "gene:nhaA AND reviewed:true AND taxonomy_id:2",
        "Na+/H+ antiporter A; Na+ extrusion under osmotic stress"
    ),
]

UNIPROT_API  = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_INFO = "https://rest.uniprot.org/utils/release"
BATCH_SIZE   = 500      # sequences per API page (UniProt max is 500)
SLEEP_BETWEEN_PAGES = 0.5   # seconds; be polite to the API


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def get_uniprot_release():
    """Return the current UniProt release string, e.g. '2025_02'."""
    try:
        r = requests.get(UNIPROT_INFO, timeout=10)
        r.raise_for_status()
        data = r.json()
        return data.get("releaseNumber", "unknown")
    except Exception:
        return "unknown"


def fetch_all_sequences(query):
    """
    Paginate through UniProt results for a query and return combined FASTA text.
    Uses cursor-based pagination via the Link header.
    """
    params = {
        "query":  query,
        "format": "fasta",
        "size":   BATCH_SIZE,
    }
    all_fasta = []
    url = UNIPROT_API
    page = 1

    while url:
        r = requests.get(url, params=params if page == 1 else None, timeout=60)
        r.raise_for_status()
        all_fasta.append(r.text)

        # Follow Link header for next page
        link_header = r.headers.get("Link", "")
        next_url = None
        for part in link_header.split(","):
            part = part.strip()
            if 'rel="next"' in part:
                next_url = part.split(";")[0].strip().strip("<>")
                break
        url = next_url
        page += 1
        if url:
            time.sleep(SLEEP_BETWEEN_PAGES)

    return "".join(all_fasta)


def retag_fasta(fasta_text, family_label):
    """
    Retag FASTA headers to: >familyLabel|UniProtID|OrganismName
    Input header examples:
      >sp|P0AFA4|NHAA_ECOLI  Na(+)/H(+) antiporter ... OS=Escherichia coli OX=...
      >tr|A0A000|...          ... OS=... OX=...
    """
    lines = fasta_text.strip().split("\n")
    retagged = []
    for line in lines:
        if not line:
            continue
        if line.startswith(">"):
            parts = line[1:].split("|")
            uniprot_id = parts[1] if len(parts) >= 2 else parts[0].strip()
            os_start = line.find("OS=")
            ox_start = line.find("OX=")
            if os_start != -1 and ox_start != -1:
                organism = line[os_start+3:ox_start].strip().replace(" ", "_")
            elif os_start != -1:
                organism = line[os_start+3:].split()[0]
            else:
                organism = "unknown"
            retagged.append(f">{family_label}|{uniprot_id}|{organism}")
        else:
            retagged.append(line)
    return "\n".join(retagged) + "\n"


def count_seqs(fasta_text):
    return fasta_text.count("\n>") + (1 if fasta_text.lstrip().startswith(">") else 0)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    output_fasta    = "osmo_refs_raw.faa"
    output_manifest = "osmodiamond_manifest.tsv"
    fetch_date      = date.today().isoformat()

    print("Fetching UniProt release info...")
    uniprot_release = get_uniprot_release()
    print(f"UniProt release: {uniprot_release}")
    print(f"Fetch date:      {fetch_date}\n")

    manifest_rows = []
    total_seqs = 0

    with open(output_fasta, "w") as out_fh:
        for gene_name, family_label, query, description in GENE_FAMILIES:
            print(f"[{family_label}]")
            print(f"  Query:  {query}")
            try:
                fasta_raw = fetch_all_sequences(query)
                if not fasta_raw.strip():
                    print(f"  WARNING: No sequences returned — check query")
                    manifest_rows.append({
                        "family": family_label,
                        "n_sequences": 0,
                        "uniprot_release": uniprot_release,
                        "date_fetched": fetch_date,
                        "query": query,
                        "description": description,
                    })
                    continue

                fasta_retagged = retag_fasta(fasta_raw, family_label)
                n = count_seqs(fasta_retagged)
                print(f"  Retrieved: {n} sequences")
                total_seqs += n
                out_fh.write(fasta_retagged)

                manifest_rows.append({
                    "family": family_label,
                    "n_sequences": n,
                    "uniprot_release": uniprot_release,
                    "date_fetched": fetch_date,
                    "query": query,
                    "description": description,
                })

            except requests.RequestException as e:
                print(f"  ERROR: {e}", file=sys.stderr)
                manifest_rows.append({
                    "family": family_label,
                    "n_sequences": "ERROR",
                    "uniprot_release": uniprot_release,
                    "date_fetched": fetch_date,
                    "query": query,
                    "description": description,
                })

            print()

    # Write manifest
    with open(output_manifest, "w") as mf:
        cols = ["family", "n_sequences", "uniprot_release", "date_fetched", "query", "description"]
        mf.write("\t".join(cols) + "\n")
        for row in manifest_rows:
            mf.write("\t".join(str(row[c]) for c in cols) + "\n")

    print(f"{'='*60}")
    print(f"Total sequences written : {total_seqs}")
    print(f"FASTA output            : {output_fasta}")
    print(f"Manifest                : {output_manifest}")
    print(f"\nNext steps:")
    print(f"  1. Check per-family counts:")
    print(f"       grep '>' {output_fasta} | cut -d'|' -f1 | sed 's/>//' | sort | uniq -c | sort -rn")
    print(f"  2. Cluster with CD-HIT (compute node):")
    print(f"       cd-hit -i {output_fasta} -o osmo_refs_clustered.faa -c 0.90 -n 5 -T 8 -M 16000 -d 0")
    print(f"  3. Build DIAMOND database:")
    print(f"       diamond makedb --in osmo_refs_clustered.faa --db osmoadaptation --threads 8")


if __name__ == "__main__":
    main()