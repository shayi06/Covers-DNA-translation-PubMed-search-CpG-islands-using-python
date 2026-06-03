"""
Biopython Exercises
====================
1. DNA to Protein Translation
2. PubMed Search - Beta Thalassemia in Sri Lanka
3. CpG Island Finder
"""

from Bio.Seq import Seq
from Bio import Entrez, SeqIO
import re


# Exercise 1: DNA → Protein Translation
def translate_dna():
    """Ask user for a DNA sequence and translate it to protein."""
    print("=" * 50)
    print("Exercise 1: DNA to Protein Translation")
    print("=" * 50)

    dna_input = input("Enter a DNA sequence: ").strip().upper()

    # Basic validation
    valid_bases = set("ATCGN")
    if not all(base in valid_bases for base in dna_input):
        print("Invalid DNA sequence. Only A, T, C, G, N are allowed.")
        return

    # Trim to multiple of 3 (remove incomplete codon at end)
    trimmed = dna_input[:len(dna_input) - (len(dna_input) % 3)]
    if len(trimmed) == 0:
        print("Sequence too short to translate (need at least 3 bases).")
        return

    dna_seq = Seq(trimmed)
    protein = dna_seq.translate(to_stop=True)

    print(f"\nDNA Sequence  : {dna_input}")
    print(f"Length        : {len(dna_input)} bp")
    print(f"Protein       : {protein}")
    print(f"Protein length: {len(protein)} aa")


# ─────────────────────────────────────────────
# Exercise 2: PubMed Search - Beta Thalassemia
# ─────────────────────────────────────────────

def search_pubmed():
    """Search PubMed for Beta Thalassemia articles from Sri Lanka (last 5 years)."""
    print("\n" + "=" * 50)
    print("Exercise 2: PubMed Search - Beta Thalassemia in Sri Lanka")
    print("=" * 50)

    Entrez.email = "your_email@example.com"  # Required by NCBI

    query = 'Beta Thalassemia[Title/Abstract] AND "Sri Lanka"[Affiliation] AND ("2020"[PDAT]:"2025"[PDAT])'

    # Search
    handle = Entrez.esearch(db="pubmed", term=query, retmax=100)
    record = Entrez.read(handle)
    handle.close()

    ids = record["IdList"]
    total = record["Count"]

    print(f"\nTotal articles found: {total}")
    print(f"Fetching details for {len(ids)} articles...\n")

    if not ids:
        print("No articles found.")
        return

    # Fetch details
    fetch_handle = Entrez.efetch(db="pubmed", id=ids, rettype="medline", retmode="text")
    records = list(SeqIO.parse(fetch_handle, "medline") if False else [])
    fetch_handle.close()

    # Use Entrez.efetch with xml for cleaner parsing
    fetch_handle = Entrez.efetch(db="pubmed", id=",".join(ids), rettype="xml", retmode="xml")
    xml_records = Entrez.read(fetch_handle)
    fetch_handle.close()

    print(f"{'─' * 50}")
    for i, article in enumerate(xml_records["PubmedArticle"], 1):
        try:
            title = article["MedlineCitation"]["Article"]["ArticleTitle"]
            authors_list = article["MedlineCitation"]["Article"].get("AuthorList", [])
            authors = []
            for author in authors_list:
                last = author.get("LastName", "")
                fore = author.get("ForeName", "")
                if last:
                    authors.append(f"{last} {fore}".strip())

            print(f"\n[{i}] {title}")
            print(f"    Authors: {', '.join(authors) if authors else 'N/A'}")
        except Exception as e:
            print(f"[{i}] Could not parse article: {e}")

    print(f"\n{'─' * 50}")
    print(f"Total articles printed: {len(xml_records['PubmedArticle'])}")


# ─────────────────────────────────────────────
# Exercise 3: CpG Island Finder
# ─────────────────────────────────────────────

def find_cpg_islands(sequence, window_size=200, step_size=1,
                     gc_threshold=0.5, obs_exp_threshold=0.6, min_length=200):
    """
    Find CpG islands in a DNA sequence using a sliding window approach.

    Criteria (Gardiner-Garden & Frommer, 1987):
      - GC content >= 50%
      - Observed/Expected CpG ratio >= 0.6
      - Length >= 200 bp
    """
    sequence = sequence.upper()
    n = len(sequence)
    cpg_positions = []

    for i in range(0, n - window_size + 1, step_size):
        window = sequence[i:i + window_size]
        length = len(window)

        c_count = window.count("C")
        g_count = window.count("G")
        cg_count = window.count("CG")  # Observed CpG

        gc_content = (c_count + g_count) / length

        # Expected CpG = (C count × G count) / length
        expected_cpg = (c_count * g_count) / length if length > 0 else 0
        obs_exp_ratio = cg_count / expected_cpg if expected_cpg > 0 else 0

        if gc_content >= gc_threshold and obs_exp_ratio >= obs_exp_threshold:
            cpg_positions.append(i)

    # Merge consecutive windows into islands
    islands = []
    if cpg_positions:
        start = cpg_positions[0]
        end = cpg_positions[0] + window_size

        for pos in cpg_positions[1:]:
            if pos <= end:
                end = pos + window_size
            else:
                if (end - start) >= min_length:
                    islands.append((start, end))
                start = pos
                end = pos + window_size

        if (end - start) >= min_length:
            islands.append((start, end))

    return islands


def run_cpg_finder():
    """Interactive CpG island finder."""
    print("\n" + "=" * 50)
    print("Exercise 3: CpG Island Finder")
    print("=" * 50)

    # Example sequence (you can replace with any DNA)
    example_seq = (
        "ATGCGATCGATCGATCGCGCGCGCGCGCGCGCGCGCGCGATCGATCGATCG"
        "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"
        "CGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGATCGATCGATCGATCG"
        "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"
        "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"
    )

    print("Enter a DNA sequence (or press Enter to use example sequence):")
    user_seq = input().strip().upper()
    sequence = user_seq if user_seq else example_seq

    if user_seq == "":
        print(f"\nUsing example sequence ({len(example_seq)} bp)")

    print(f"\nSequence length: {len(sequence)} bp")
    print("Scanning for CpG islands...")

    islands = find_cpg_islands(sequence)

    if islands:
        print(f"\nFound {len(islands)} CpG island(s):\n")
        for idx, (start, end) in enumerate(islands, 1):
            island_seq = sequence[start:end]
            gc = (island_seq.count("C") + island_seq.count("G")) / len(island_seq) * 100
            cpg_obs = island_seq.count("CG")
            c = island_seq.count("C")
            g = island_seq.count("G")
            exp = (c * g) / len(island_seq) if len(island_seq) > 0 else 0
            obs_exp = cpg_obs / exp if exp > 0 else 0

            print(f"  Island {idx}:")
            print(f"    Position  : {start + 1} - {end} bp")
            print(f"    Length    : {end - start} bp")
            print(f"    GC Content: {gc:.1f}%")
            print(f"    Obs/Exp   : {obs_exp:.3f}")
            print(f"    CpG count : {cpg_obs}")
    else:
        print("\nNo CpG islands found in the given sequence.")
        print("(Tip: CpG islands need length ≥ 200bp, GC ≥ 50%, Obs/Exp ≥ 0.6)")


# ─────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────

if __name__ == "__main__":
    print("\n🧬 Biopython Exercises\n")
    print("Select an exercise:")
    print("  1 - DNA to Protein Translation")
    print("  2 - PubMed Search (Beta Thalassemia in Sri Lanka)")
    print("  3 - CpG Island Finder")
    print("  0 - Run All\n")

    choice = input("Enter choice: ").strip()

    if choice == "1":
        translate_dna()
    elif choice == "2":
        search_pubmed()
    elif choice == "3":
        run_cpg_finder()
    elif choice == "0":
        translate_dna()
        search_pubmed()
        run_cpg_finder()
    else:
        print("Invalid choice.")