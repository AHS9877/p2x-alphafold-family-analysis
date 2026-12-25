"""Comparative analysis of human P2X receptor AlphaFold models.

The workflow verifies the reviewed human UniProt entry for each P2RX gene,
retrieves the corresponding canonical AlphaFold Protein Structure Database
model, and compares sequence identity, per-residue pLDDT confidence and
C-alpha structural similarity across P2RX1-P2RX7.

Downloaded UniProt/AlphaFold files are cached under data/cache/ and are not
redistributed with the repository.
"""

from __future__ import annotations

import argparse
import json
import urllib.parse
import urllib.request
from dataclasses import dataclass
from datetime import date
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_CACHE_DIR = ROOT / "data" / "cache"
DEFAULT_RESULTS_DIR = ROOT / "results"

# Reviewed human entries verified through the UniProt REST API. The script
# re-checks these accessions against a reviewed, human, exact-gene query on
# every run and fails loudly if UniProt no longer returns the expected entry.
EXPECTED_ACCESSIONS = {
    "P2RX1": "P51575",
    "P2RX2": "Q9UBL9",
    "P2RX3": "P56373",
    "P2RX4": "Q99571",
    "P2RX5": "Q93086",
    "P2RX6": "O15547",
    "P2RX7": "Q99572",
}

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O", "MSE": "M",
}


@dataclass
class Protein:
    gene: str
    accession: str
    entry_name: str
    sequence: str
    tm_ranges: list[tuple[int, int]]
    alphafold_entry: str
    alphafold_version: int
    model_created_date: str
    global_plddt: float
    pdb_url: str
    residue_numbers: np.ndarray
    residue_names: list[str]
    ca_coords: np.ndarray
    plddt: np.ndarray

    @property
    def length(self) -> int:
        return len(self.sequence)


def fetch_json(url: str, cache_path: Path) -> dict | list:
    """Fetch JSON with a local cache."""
    if cache_path.exists():
        return json.loads(cache_path.read_text())
    request = urllib.request.Request(
        url, headers={"User-Agent": "p2x-alphafold-family-analysis/1.0"}
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        payload = response.read()
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_bytes(payload)
    return json.loads(payload)


def fetch_bytes(url: str, cache_path: Path) -> bytes:
    if cache_path.exists():
        return cache_path.read_bytes()
    request = urllib.request.Request(
        url, headers={"User-Agent": "p2x-alphafold-family-analysis/1.0"}
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        payload = response.read()
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_bytes(payload)
    return payload


def fetch_uniprot_entry(gene: str, cache_dir: Path) -> dict:
    query = f"(gene_exact:{gene}) AND (organism_id:9606) AND (reviewed:true)"
    params = {
        "query": query,
        "format": "json",
        "fields": "accession,id,gene_names,protein_name,length,ft_transmem,sequence",
        "size": 5,
    }
    url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode(params)
    data = fetch_json(url, cache_dir / "uniprot" / f"{gene}.json")
    results = data.get("results", []) if isinstance(data, dict) else []
    expected = EXPECTED_ACCESSIONS[gene]
    matches = [r for r in results if r.get("primaryAccession") == expected]
    if len(matches) != 1:
        found = [r.get("primaryAccession") for r in results]
        raise ValueError(
            f"UniProt verification failed for {gene}: expected reviewed human "
            f"accession {expected}, found {found}"
        )
    return matches[0]


def fetch_alphafold_prediction(accession: str, cache_dir: Path) -> dict:
    url = f"https://alphafold.ebi.ac.uk/api/prediction/{accession}"
    data = fetch_json(url, cache_dir / "alphafold" / f"{accession}_prediction.json")
    if not isinstance(data, list):
        raise ValueError(f"Unexpected AlphaFold API response for {accession}")
    # The API also returns isoform models; select the canonical accession only.
    matches = [d for d in data if d.get("uniprotAccession") == accession]
    if len(matches) != 1:
        raise ValueError(
            f"Expected one canonical AlphaFold model for {accession}, "
            f"found {len(matches)}"
        )
    return matches[0]


def parse_alphafold_pdb(payload: bytes) -> tuple[np.ndarray, list[str], np.ndarray, np.ndarray]:
    """Parse C-alpha coordinates and pLDDT values stored as B-factors."""
    residues: dict[int, tuple[str, np.ndarray, float]] = {}
    for line in payload.decode(errors="replace").splitlines():
        if not line.startswith("ATOM") or line[12:16].strip() != "CA":
            continue
        residue_number = int(line[22:26])
        residue_name = line[17:20].strip()
        coords = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        )
        plddt = float(line[60:66])
        residues.setdefault(residue_number, (residue_name, coords, plddt))

    if not residues:
        raise ValueError("No C-alpha atoms found in AlphaFold PDB file")
    numbers = np.array(sorted(residues), dtype=int)
    return (
        numbers,
        [residues[int(n)][0] for n in numbers],
        np.vstack([residues[int(n)][1] for n in numbers]),
        np.array([residues[int(n)][2] for n in numbers], dtype=float),
    )


def load_protein(gene: str, cache_dir: Path) -> Protein:
    entry = fetch_uniprot_entry(gene, cache_dir)
    accession = entry["primaryAccession"]
    sequence = entry["sequence"]["value"]
    tm_ranges = []
    for feature in entry.get("features", []):
        if feature.get("type") != "Transmembrane":
            continue
        location = feature["location"]
        tm_ranges.append(
            (int(location["start"]["value"]), int(location["end"]["value"]))
        )
    tm_ranges.sort()
    if len(tm_ranges) != 2:
        raise ValueError(f"Expected two UniProt TM features for {gene}, found {tm_ranges}")

    prediction = fetch_alphafold_prediction(accession, cache_dir)
    if prediction.get("uniprotSequence") != sequence:
        raise ValueError(
            f"AlphaFold sequence for {accession} does not match current UniProt sequence"
        )
    pdb_payload = fetch_bytes(
        prediction["pdbUrl"],
        cache_dir / "alphafold" / f"{prediction['entryId']}.pdb",
    )
    numbers, names, coords, plddt = parse_alphafold_pdb(pdb_payload)
    model_sequence = "".join(AA3_TO_1.get(name, "X") for name in names)
    if model_sequence != sequence:
        raise ValueError(f"PDB sequence mismatch for {gene} ({accession})")

    return Protein(
        gene=gene,
        accession=accession,
        entry_name=entry["uniProtkbId"],
        sequence=sequence,
        tm_ranges=tm_ranges,
        alphafold_entry=prediction["entryId"],
        alphafold_version=int(prediction["latestVersion"]),
        model_created_date=str(prediction["modelCreatedDate"]),
        global_plddt=float(prediction["globalMetricValue"]),
        pdb_url=prediction["pdbUrl"],
        residue_numbers=numbers,
        residue_names=names,
        ca_coords=coords,
        plddt=plddt,
    )


def region_for_residue(residue: int, tm_ranges: list[tuple[int, int]]) -> str:
    (tm1_start, tm1_end), (tm2_start, tm2_end) = tm_ranges
    if residue < tm1_start:
        return "N-terminal"
    if residue <= tm1_end:
        return "TM1"
    if residue < tm2_start:
        return "Extracellular domain"
    if residue <= tm2_end:
        return "TM2"
    return "C-terminal"


def confidence_band(score: float) -> str:
    if score >= 90:
        return "very_high_>=90"
    if score >= 70:
        return "confident_70_90"
    if score >= 50:
        return "low_50_70"
    return "very_low_<50"


def needleman_wunsch(
    seq_a: str,
    seq_b: str,
    match: int = 2,
    mismatch: int = -1,
    gap: int = -2,
) -> tuple[str, str, int]:
    """Global pairwise alignment with a transparent linear-gap score."""
    n, m = len(seq_a), len(seq_b)
    scores = np.zeros((n + 1, m + 1), dtype=np.int32)
    # 0 = diagonal, 1 = up (gap in B), 2 = left (gap in A)
    traceback = np.zeros((n + 1, m + 1), dtype=np.int8)
    scores[:, 0] = np.arange(n + 1) * gap
    scores[0, :] = np.arange(m + 1) * gap
    traceback[1:, 0] = 1
    traceback[0, 1:] = 2

    for i in range(1, n + 1):
        a = seq_a[i - 1]
        previous = scores[i - 1]
        current = scores[i]
        directions = traceback[i]
        for j in range(1, m + 1):
            diagonal = previous[j - 1] + (match if a == seq_b[j - 1] else mismatch)
            up = previous[j] + gap
            left = current[j - 1] + gap
            if diagonal >= up and diagonal >= left:
                current[j] = diagonal
                directions[j] = 0
            elif up >= left:
                current[j] = up
                directions[j] = 1
            else:
                current[j] = left
                directions[j] = 2

    aligned_a: list[str] = []
    aligned_b: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        direction = traceback[i, j]
        if i > 0 and j > 0 and direction == 0:
            aligned_a.append(seq_a[i - 1])
            aligned_b.append(seq_b[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and (j == 0 or direction == 1):
            aligned_a.append(seq_a[i - 1])
            aligned_b.append("-")
            i -= 1
        else:
            aligned_a.append("-")
            aligned_b.append(seq_b[j - 1])
            j -= 1
    return "".join(reversed(aligned_a)), "".join(reversed(aligned_b)), int(scores[n, m])


def aligned_residue_pairs(aligned_a: str, aligned_b: str) -> list[tuple[int, int]]:
    """Return 1-based residue-number pairs aligned without gaps."""
    pairs = []
    pos_a = pos_b = 0
    for char_a, char_b in zip(aligned_a, aligned_b):
        if char_a != "-":
            pos_a += 1
        if char_b != "-":
            pos_b += 1
        if char_a != "-" and char_b != "-":
            pairs.append((pos_a, pos_b))
    return pairs


def kabsch_rmsd(mobile: np.ndarray, target: np.ndarray) -> float:
    if mobile.shape != target.shape or len(mobile) < 3:
        return float("nan")
    mobile_centred = mobile - mobile.mean(axis=0)
    target_centred = target - target.mean(axis=0)
    covariance = mobile_centred.T @ target_centred
    u, _, vt = np.linalg.svd(covariance)
    correction = np.diag([1.0, 1.0, np.sign(np.linalg.det(vt.T @ u.T))])
    rotation = vt.T @ correction @ u.T
    aligned = mobile_centred @ rotation.T
    return float(np.sqrt(np.mean(np.sum((aligned - target_centred) ** 2, axis=1))))


def pairwise_comparison(a: Protein, b: Protein) -> dict:
    aligned_a, aligned_b, score = needleman_wunsch(a.sequence, b.sequence)
    pairs = aligned_residue_pairs(aligned_a, aligned_b)
    identical = sum(a.sequence[i - 1] == b.sequence[j - 1] for i, j in pairs)
    identity = identical / len(pairs) if pairs else float("nan")
    coverage = len(pairs) / min(a.length, b.length)

    coords_a = np.vstack([a.ca_coords[i - 1] for i, _ in pairs])
    coords_b = np.vstack([b.ca_coords[j - 1] for _, j in pairs])
    plddt_a = np.array([a.plddt[i - 1] for i, _ in pairs])
    plddt_b = np.array([b.plddt[j - 1] for _, j in pairs])

    result = {
        "protein_a": a.gene,
        "protein_b": b.gene,
        "alignment_score": score,
        "alignment_length": len(aligned_a),
        "aligned_residue_pairs": len(pairs),
        "identical_residues": int(identical),
        "sequence_identity_fraction": identity,
        "aligned_coverage_of_shorter": coverage,
        "ca_rmsd_all_aligned_angstrom": kabsch_rmsd(coords_a, coords_b),
    }
    for threshold in (50, 70):
        mask = (plddt_a >= threshold) & (plddt_b >= threshold)
        result[f"core_pairs_plddt_ge_{threshold}"] = int(mask.sum())
        result[f"core_coverage_plddt_ge_{threshold}"] = float(
            mask.sum() / min(a.length, b.length)
        )
        result[f"ca_rmsd_plddt_ge_{threshold}_angstrom"] = (
            kabsch_rmsd(coords_a[mask], coords_b[mask]) if mask.sum() >= 50 else float("nan")
        )

    # Primary structural comparison: the channel core from TM1 start to TM2
    # end in both proteins. This avoids letting confident but differently
    # oriented terminal domains (especially the long P2RX7 C-terminus)
    # dominate a whole-chain RMSD.
    channel_mask = np.array(
        [
            a.tm_ranges[0][0] <= i <= a.tm_ranges[1][1]
            and b.tm_ranges[0][0] <= j <= b.tm_ranges[1][1]
            and a.plddt[i - 1] >= 70
            and b.plddt[j - 1] >= 70
            for i, j in pairs
        ]
    )
    channel_span_a = a.tm_ranges[1][1] - a.tm_ranges[0][0] + 1
    channel_span_b = b.tm_ranges[1][1] - b.tm_ranges[0][0] + 1
    result["channel_core_pairs_plddt_ge_70"] = int(channel_mask.sum())
    result["channel_core_coverage_of_shorter_span"] = float(
        channel_mask.sum() / min(channel_span_a, channel_span_b)
    )
    result["channel_core_ca_rmsd_plddt_ge_70_angstrom"] = (
        kabsch_rmsd(coords_a[channel_mask], coords_b[channel_mask])
        if channel_mask.sum() >= 50
        else float("nan")
    )
    return result


def protein_tables(proteins: list[Protein]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    protein_rows = []
    residue_rows = []
    region_rows = []
    regions = ["N-terminal", "TM1", "Extracellular domain", "TM2", "C-terminal"]

    for protein in proteins:
        bands = [confidence_band(score) for score in protein.plddt]
        protein_rows.append(
            {
                "gene": protein.gene,
                "uniprot_accession": protein.accession,
                "uniprot_entry": protein.entry_name,
                "length": protein.length,
                "tm1_start": protein.tm_ranges[0][0],
                "tm1_end": protein.tm_ranges[0][1],
                "tm2_start": protein.tm_ranges[1][0],
                "tm2_end": protein.tm_ranges[1][1],
                "alphafold_entry": protein.alphafold_entry,
                "alphafold_version": protein.alphafold_version,
                "model_created_date": protein.model_created_date,
                "alphafold_global_plddt": protein.global_plddt,
                "mean_plddt_from_pdb": float(protein.plddt.mean()),
                "median_plddt": float(np.median(protein.plddt)),
                "fraction_plddt_ge_90": float(np.mean(protein.plddt >= 90)),
                "fraction_plddt_ge_70": float(np.mean(protein.plddt >= 70)),
                "fraction_plddt_lt_50": float(np.mean(protein.plddt < 50)),
                "pdb_url": protein.pdb_url,
            }
        )
        residue_regions = [
            region_for_residue(int(n), protein.tm_ranges)
            for n in protein.residue_numbers
        ]
        for number, name, score, region, band in zip(
            protein.residue_numbers,
            protein.residue_names,
            protein.plddt,
            residue_regions,
            bands,
        ):
            residue_rows.append(
                {
                    "gene": protein.gene,
                    "uniprot_accession": protein.accession,
                    "residue": int(number),
                    "residue_name": name,
                    "amino_acid": AA3_TO_1.get(name, "X"),
                    "region": region,
                    "plddt": float(score),
                    "confidence_band": band,
                }
            )
        for region in regions:
            mask = np.array([r == region for r in residue_regions])
            scores = protein.plddt[mask]
            region_rows.append(
                {
                    "gene": protein.gene,
                    "region": region,
                    "residues": int(mask.sum()),
                    "mean_plddt": float(scores.mean()) if len(scores) else np.nan,
                    "median_plddt": float(np.median(scores)) if len(scores) else np.nan,
                    "fraction_plddt_ge_70": float(np.mean(scores >= 70)) if len(scores) else np.nan,
                    "fraction_plddt_lt_50": float(np.mean(scores < 50)) if len(scores) else np.nan,
                }
            )
    return pd.DataFrame(protein_rows), pd.DataFrame(residue_rows), pd.DataFrame(region_rows)


def matrix_from_pairwise(
    pairwise: pd.DataFrame, genes: list[str], column: str, diagonal: float
) -> pd.DataFrame:
    matrix = pd.DataFrame(np.nan, index=genes, columns=genes, dtype=float)
    for gene in genes:
        matrix.loc[gene, gene] = diagonal
    for row in pairwise.itertuples():
        matrix.loc[row.protein_a, row.protein_b] = getattr(row, column)
        matrix.loc[row.protein_b, row.protein_a] = getattr(row, column)
    return matrix


def make_figures(
    proteins: list[Protein],
    region_table: pd.DataFrame,
    identity_matrix: pd.DataFrame,
    rmsd_matrix: pd.DataFrame,
    results_dir: Path,
) -> None:
    fig, axes = plt.subplots(7, 1, figsize=(11, 13), sharex=False)
    for ax, protein in zip(axes, proteins):
        ax.plot(protein.residue_numbers, protein.plddt, color="#24527a", linewidth=1.1)
        ax.axhline(70, color="#c0392b", linestyle="--", linewidth=0.9)
        ax.axhline(90, color="#27864a", linestyle=":", linewidth=0.9)
        for start, end in protein.tm_ranges:
            ax.axvspan(start, end, color="#f39c12", alpha=0.18)
        ax.set_xlim(1, protein.length)
        ax.set_ylim(0, 100)
        ax.set_ylabel("pLDDT")
        ax.set_title(
            f"{protein.gene} ({protein.accession}), {protein.length} aa, "
            f"mean pLDDT {protein.plddt.mean():.1f}",
            loc="left",
            fontsize=10,
        )
    axes[-1].set_xlabel("Residue number (orange spans: UniProt TM1/TM2 annotations)")
    fig.suptitle("Human P2X AlphaFold model confidence by residue", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(results_dir / "plddt_profiles.png", dpi=200)
    plt.close(fig)

    region_order = ["N-terminal", "TM1", "Extracellular domain", "TM2", "C-terminal"]
    region_matrix = region_table.pivot(index="gene", columns="region", values="mean_plddt")
    region_matrix = region_matrix.reindex(index=[p.gene for p in proteins], columns=region_order)
    fig, ax = plt.subplots(figsize=(9, 5.2))
    image = ax.imshow(region_matrix.values, cmap="viridis", vmin=0, vmax=100, aspect="auto")
    ax.set_xticks(range(len(region_order)), region_order, rotation=25, ha="left")
    ax.set_yticks(range(len(region_matrix.index)), region_matrix.index)
    for i in range(region_matrix.shape[0]):
        for j in range(region_matrix.shape[1]):
            value = region_matrix.values[i, j]
            ax.text(j, i, f"{value:.0f}", ha="center", va="center", color="white", fontsize=9)
    ax.set_title("Mean pLDDT by UniProt-annotated region")
    fig.colorbar(image, ax=ax, label="Mean pLDDT")
    fig.tight_layout()
    fig.savefig(results_dir / "region_mean_plddt.png", dpi=200)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))
    identity_percent = identity_matrix * 100
    image0 = axes[0].imshow(identity_percent.values, cmap="viridis", vmin=0, vmax=100)
    axes[0].set_title("Pairwise sequence identity (%)")
    image1 = axes[1].imshow(rmsd_matrix.values, cmap="magma_r", vmin=0)
    axes[1].set_title("Channel-core C-alpha RMSD, pLDDT >= 70 (Angstrom)")
    for ax, matrix, fmt in (
        (axes[0], identity_percent, "{:.0f}"),
        (axes[1], rmsd_matrix, "{:.1f}"),
    ):
        ax.set_xticks(range(len(matrix.columns)), matrix.columns, rotation=35, ha="left")
        ax.set_yticks(range(len(matrix.index)), matrix.index)
        for i in range(matrix.shape[0]):
            for j in range(matrix.shape[1]):
                value = matrix.values[i, j]
                if np.isfinite(value):
                    ax.text(j, i, fmt.format(value), ha="center", va="center", fontsize=8)
    fig.colorbar(image0, ax=axes[0], shrink=0.85)
    fig.colorbar(image1, ax=axes[1], shrink=0.85)
    fig.tight_layout()
    fig.savefig(results_dir / "identity_and_structural_similarity.png", dpi=200)
    plt.close(fig)


def analyse(cache_dir: Path, results_dir: Path) -> dict:
    proteins = [load_protein(gene, cache_dir) for gene in EXPECTED_ACCESSIONS]
    protein_table, residue_table, region_table = protein_tables(proteins)
    pairwise = pd.DataFrame(
        [pairwise_comparison(a, b) for a, b in combinations(proteins, 2)]
    )
    genes = [p.gene for p in proteins]
    identity_matrix = matrix_from_pairwise(
        pairwise, genes, "sequence_identity_fraction", 1.0
    )
    rmsd_matrix = matrix_from_pairwise(
        pairwise, genes, "channel_core_ca_rmsd_plddt_ge_70_angstrom", 0.0
    )

    results_dir.mkdir(parents=True, exist_ok=True)
    protein_table.to_csv(results_dir / "protein_summary.csv", index=False)
    residue_table.to_csv(results_dir / "per_residue_plddt.csv", index=False)
    region_table.to_csv(results_dir / "region_confidence.csv", index=False)
    pairwise.to_csv(results_dir / "pairwise_comparisons.csv", index=False)
    identity_matrix.to_csv(results_dir / "sequence_identity_matrix.csv")
    rmsd_matrix.to_csv(results_dir / "core_ca_rmsd_matrix.csv")
    make_figures(proteins, region_table, identity_matrix, rmsd_matrix, results_dir)

    closest_sequence = pairwise.loc[pairwise["sequence_identity_fraction"].idxmax()]
    most_divergent_sequence = pairwise.loc[pairwise["sequence_identity_fraction"].idxmin()]
    closest_structure = pairwise.loc[pairwise["channel_core_ca_rmsd_plddt_ge_70_angstrom"].idxmin()]
    region_means = (
        region_table.groupby("region")["mean_plddt"].mean().reindex(
            ["N-terminal", "TM1", "Extracellular domain", "TM2", "C-terminal"]
        )
    )
    summary = {
        "analysis_date": date.today().isoformat(),
        "scope": "Canonical reviewed human P2RX1-P2RX7 AlphaFold monomer models",
        "proteins": protein_table.to_dict(orient="records"),
        "key_findings": {
            "highest_mean_plddt": protein_table.loc[
                protein_table["mean_plddt_from_pdb"].idxmax(),
                ["gene", "uniprot_accession", "mean_plddt_from_pdb"],
            ].to_dict(),
            "lowest_mean_plddt": protein_table.loc[
                protein_table["mean_plddt_from_pdb"].idxmin(),
                ["gene", "uniprot_accession", "mean_plddt_from_pdb"],
            ].to_dict(),
            "closest_sequence_pair": {
                "protein_a": closest_sequence["protein_a"],
                "protein_b": closest_sequence["protein_b"],
                "sequence_identity_fraction": float(
                    closest_sequence["sequence_identity_fraction"]
                ),
                "aligned_residue_pairs": int(closest_sequence["aligned_residue_pairs"]),
            },
            "most_divergent_sequence_pair": {
                "protein_a": most_divergent_sequence["protein_a"],
                "protein_b": most_divergent_sequence["protein_b"],
                "sequence_identity_fraction": float(
                    most_divergent_sequence["sequence_identity_fraction"]
                ),
                "aligned_residue_pairs": int(
                    most_divergent_sequence["aligned_residue_pairs"]
                ),
            },
            "closest_high_confidence_core_pair": {
                "protein_a": closest_structure["protein_a"],
                "protein_b": closest_structure["protein_b"],
                "channel_core_ca_rmsd_plddt_ge_70_angstrom": float(
                    closest_structure["channel_core_ca_rmsd_plddt_ge_70_angstrom"]
                ),
                "channel_core_pairs_plddt_ge_70": int(
                    closest_structure["channel_core_pairs_plddt_ge_70"]
                ),
                "channel_core_coverage_of_shorter_span": float(
                    closest_structure["channel_core_coverage_of_shorter_span"]
                ),
            },
            "mean_plddt_by_region_across_family": {
                region: float(value) for region, value in region_means.items()
            },
            "pairwise_identity_range_fraction": [
                float(pairwise["sequence_identity_fraction"].min()),
                float(pairwise["sequence_identity_fraction"].max()),
            ],
            "pairwise_channel_core_rmsd_range_angstrom": [
                float(pairwise["channel_core_ca_rmsd_plddt_ge_70_angstrom"].min()),
                float(pairwise["channel_core_ca_rmsd_plddt_ge_70_angstrom"].max()),
            ],
            "pairwise_full_aligned_core_rmsd_range_angstrom": [
                float(pairwise["ca_rmsd_plddt_ge_70_angstrom"].min()),
                float(pairwise["ca_rmsd_plddt_ge_70_angstrom"].max()),
            ],
        },
        "methods": {
            "uniprot": "Reviewed human exact-gene entries from UniProt REST API",
            "alphafold": "Canonical accession model selected from AlphaFold DB API; pLDDT read from PDB B-factor column",
            "alignment": "Needleman-Wunsch global alignment, match +2, mismatch -1, linear gap -2",
            "identity": "Identical residues divided by aligned non-gap residue pairs",
            "structural_rmsd": "Kabsch C-alpha RMSD on aligned pairs; primary channel core spans TM1 start to TM2 end in both proteins and requires pLDDT >= 70 in both models; whole-chain pLDDT >= 70 and >= 50 analyses are sensitivity checks",
        },
        "limitations": [
            "AlphaFold monomer predictions are not experimental structures.",
            "Models lack the physiological trimer, membrane, ligands, ions and post-translational context.",
            "pLDDT estimates local prediction confidence; it is not a direct measure of accuracy or biological importance.",
            "Pairwise RMSD depends on the sequence alignment and confidence threshold and should be read with core coverage.",
            "UniProt transmembrane annotations define regions; they are annotations, not independently determined membrane boundaries in these models.",
        ],
    }
    (results_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    args = parser.parse_args()
    summary = analyse(args.cache_dir, args.results_dir)
    print(json.dumps(summary["key_findings"], indent=2))
    print(f"\nResults written to {args.results_dir}")


if __name__ == "__main__":
    main()
