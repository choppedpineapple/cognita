import gzip
import hashlib
import json
import logging
import re
import tempfile
import urllib.request
import zipfile
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import Final, Literal

import dnaio
import numpy as np
from numpy.typing import NDArray

from cognita.models import JsonValue

logger: logging.Logger = logging.getLogger(__name__)

type RegionName = Literal["V4", "V3-V4"]

RDP_URL: Final[str] = (
    "https://zenodo.org/api/records/14168771/files/rdp_19_toSpecies_trainset.fa.gz/content"
)
RDP_SHA256: Final[str] = "d079fb13548e03bd52e46a831ff16a5151084d2cacc00d5acd4609f5d913522d"

MISEQ_SOP_URL: Final[str] = "https://mothur.s3.us-east-2.amazonaws.com/wiki/miseqsopdata.zip"
MISEQ_SOP_SHA256: Final[str] = "728f7544824f8ca0223618b18bb60fce6a5dc20ae3d476267dbd5cf5594a35d4"

DRR072279_R1_URL: Final[str] = (
    "http://ftp.sra.ebi.ac.uk/vol1/fastq/DRR072/DRR072279/DRR072279_1.fastq.gz"
)
DRR072279_R1_SHA256: Final[str] = "a4696836f578206feef50b2cdd71d73eb821d1330f85dd41b116912714f83c1d"
DRR072279_R2_URL: Final[str] = (
    "http://ftp.sra.ebi.ac.uk/vol1/fastq/DRR072/DRR072279/DRR072279_2.fastq.gz"
)
DRR072279_R2_SHA256: Final[str] = "4a930b8ba67a5539152b36dc361aca6e8f9f53a6ddcf2435b8e0fa65d490a88b"

_IUPAC_REGEX: Final[dict[str, str]] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "[AG]",
    "Y": "[CT]",
    "S": "[GC]",
    "W": "[AT]",
    "K": "[GT]",
    "M": "[AC]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGT]",
}
_COMPLEMENT_TABLE: Final[dict[int, int]] = str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRSWMKVHDBN")
_BASE_TO_IDX: Final[dict[int, int]] = {ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3}
_ALT_BASES: Final[NDArray[np.uint8]] = np.asarray(
    [
        [ord("C"), ord("G"), ord("T")],
        [ord("A"), ord("G"), ord("T")],
        [ord("A"), ord("C"), ord("T")],
        [ord("A"), ord("C"), ord("G")],
    ],
    dtype=np.uint8,
)
_PHRED_OFFSET: Final[int] = 33
_TRUTH_SELECT_SEED: Final[int] = 20261228
_MIN_PAIRWISE_DIV: Final[float] = 0.03
_N_TRUTH_SEQS: Final[int] = 25
_N_SAMPLES: Final[int] = 4
_PAIRS_PER_SAMPLE: Final[int] = 8000


@dataclass(slots=True, frozen=True)
class RegionSpec:
    name: RegionName
    forward_primer: str
    reverse_primer: str
    read_length: int
    min_amplicon_len: int
    max_amplicon_len: int
    preset_trunc_f: int
    preset_trunc_r: int
    preset_max_ee_f: int
    preset_max_ee_r: int


REGION_SPECS: Final[dict[RegionName, RegionSpec]] = {
    "V4": RegionSpec(
        name="V4",
        forward_primer="GTGYCAGCMGCCGCGGTAA",
        reverse_primer="GGACTACNVGGGTWTCTAAT",
        read_length=250,
        min_amplicon_len=250,
        max_amplicon_len=265,
        preset_trunc_f=240,
        preset_trunc_r=160,
        preset_max_ee_f=2,
        preset_max_ee_r=2,
    ),
    "V3-V4": RegionSpec(
        name="V3-V4",
        forward_primer="CCTACGGGNGGCWGCAG",
        reverse_primer="GACTACHVGGGTATCTAATCC",
        read_length=300,
        min_amplicon_len=395,
        max_amplicon_len=440,
        preset_trunc_f=280,
        preset_trunc_r=220,
        preset_max_ee_f=2,
        preset_max_ee_r=5,
    ),
}


@dataclass(slots=True, frozen=True)
class TruthSequence:
    seq_id: str
    header: str
    sequence: str


@dataclass(slots=True, frozen=True)
class SimulatedDataset:
    region: RegionName
    seed: int
    fastq_dir: Path
    truth_fasta: Path
    true_amplicon_length: int
    median_amplicon_length: int
    min_amplicon_length: int
    max_amplicon_length: int
    min_pairwise_divergence: float
    total_pairs: int


def _revcomp(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT_TABLE)[::-1]


def _primer_regex(primer: str) -> re.Pattern[str]:
    return re.compile("".join(_IUPAC_REGEX[base] for base in primer))


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _download_verified(url: str, dest: Path, expected_sha256: str) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file():
        actual: str = _sha256_file(dest)
        if actual == expected_sha256:
            return dest
        raise ValueError(
            f"SHA-256 mismatch for cached {dest}: expected {expected_sha256}, got {actual}"
        )

    logger.info("Downloading %s -> %s", url, dest)
    with tempfile.NamedTemporaryFile(
        mode="wb",
        dir=dest.parent,
        prefix=f".{dest.name}.",
        suffix=".tmp",
        delete=False,
    ) as tmp:
        tmp_path = Path(tmp.name)
        with urllib.request.urlopen(url, timeout=120) as response:
            while True:
                chunk: bytes = response.read(1 << 20)
                if not chunk:
                    break
                tmp.write(chunk)

    actual_dl: str = _sha256_file(tmp_path)
    if actual_dl != expected_sha256:
        tmp_path.unlink(missing_ok=True)
        raise ValueError(
            f"SHA-256 mismatch for downloaded {url}: expected {expected_sha256}, got {actual_dl}"
        )
    tmp_path.replace(dest)
    return dest


def ensure_raw_data(
    raw_dir: Path, repo_root: Path
) -> tuple[Path, list[tuple[Path, Path]], tuple[Path, Path]]:
    rdp_path: Path = _download_verified(
        RDP_URL,
        raw_dir / "rdp_19_toSpecies_trainset.fa.gz",
        RDP_SHA256,
    )

    local_sop: Path = repo_root / "data" / "dada2_miseq_sop" / "MiSeq_SOP"
    if local_sop.is_dir():
        sop_dir: Path = local_sop
    else:
        sop_zip: Path = _download_verified(
            MISEQ_SOP_URL,
            raw_dir / "miseqsopdata.zip",
            MISEQ_SOP_SHA256,
        )
        sop_dir = raw_dir / "MiSeq_SOP"
        if not sop_dir.is_dir():
            with zipfile.ZipFile(sop_zip, "r") as zf:
                zf.extractall(raw_dir)

    sop_pairs: list[tuple[Path, Path]] = []
    for r1 in sorted(sop_dir.glob("*_R1_001.fastq")):
        r2 = sop_dir / r1.name.replace("_R1_001.fastq", "_R2_001.fastq")
        if r2.is_file():
            sop_pairs.append((r1, r2))
    if not sop_pairs:
        raise ValueError(f"No MiSeq SOP FASTQ pairs found in {sop_dir}")

    drr_r1: Path = _download_verified(
        DRR072279_R1_URL,
        raw_dir / "DRR072279_1.fastq.gz",
        DRR072279_R1_SHA256,
    )
    drr_r2: Path = _download_verified(
        DRR072279_R2_URL,
        raw_dir / "DRR072279_2.fastq.gz",
        DRR072279_R2_SHA256,
    )
    return rdp_path, sop_pairs, (drr_r1, drr_r2)


def _iter_fasta_gz(path: Path) -> Iterable[tuple[str, str]]:
    header: str | None = None
    chunks: list[str] = []
    with gzip.open(path, "rt", encoding="ascii") as handle:
        for raw_line in handle:
            line: str = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None and chunks:
                    yield header, "".join(chunks).upper().replace("U", "T")
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
    if header is not None and chunks:
        yield header, "".join(chunks).upper().replace("U", "T")


def _edit_distance(a: str, b: str) -> int:
    if a == b:
        return 0
    if len(a) < len(b):
        a, b = b, a
    prev: list[int] = list(range(len(b) + 1))
    for i, char_a in enumerate(a, start=1):
        curr: list[int] = [i]
        for j, char_b in enumerate(b, start=1):
            cost: int = 0 if char_a == char_b else 1
            curr.append(min(prev[j] + 1, curr[j - 1] + 1, prev[j - 1] + cost))
        prev = curr
    return prev[-1]


def _pairwise_divergence(a: str, b: str) -> float:
    max_len: int = max(len(a), len(b))
    if max_len == 0:
        return 0.0
    return _edit_distance(a, b) / max_len


def select_truth_sequences(rdp_path: Path, spec: RegionSpec) -> tuple[list[TruthSequence], float]:
    f_pat: re.Pattern[str] = _primer_regex(spec.forward_primer)
    r_pat: re.Pattern[str] = _primer_regex(_revcomp(spec.reverse_primer))
    valid_bases: frozenset[str] = frozenset("ACGT")

    candidates_by_seq: dict[str, str] = {}
    for header, full_seq in _iter_fasta_gz(rdp_path):
        f_match = f_pat.search(full_seq)
        if f_match is None:
            continue
        r_match = r_pat.search(full_seq, f_match.end())
        if r_match is None:
            continue
        amplicon: str = full_seq[f_match.end() : r_match.start()]
        if not (spec.min_amplicon_len <= len(amplicon) <= spec.max_amplicon_len):
            continue
        if not set(amplicon).issubset(valid_bases):
            continue
        if amplicon not in candidates_by_seq:
            candidates_by_seq[amplicon] = header

    ordered: list[tuple[str, str]] = sorted(candidates_by_seq.items(), key=lambda item: item[0])
    rng = np.random.default_rng(_TRUTH_SELECT_SEED + (1 if spec.name == "V4" else 2))
    order_idx: NDArray[np.intp] = rng.permutation(len(ordered))

    selected: list[TruthSequence] = []
    for raw_idx in order_idx:
        seq, header = ordered[int(raw_idx)]
        if all(_pairwise_divergence(seq, kept.sequence) > _MIN_PAIRWISE_DIV for kept in selected):
            selected.append(
                TruthSequence(
                    seq_id=f"{spec.name}_ASV{len(selected) + 1:02d}",
                    header=header,
                    sequence=seq,
                )
            )
            if len(selected) == _N_TRUTH_SEQS:
                break

    if len(selected) < _N_TRUTH_SEQS:
        raise ValueError(
            f"Found only {len(selected)} sequences >{_MIN_PAIRWISE_DIV * 100:.0f}% apart for "
            f"{spec.name}"
        )

    min_div: float = min(
        _pairwise_divergence(selected[i].sequence, selected[j].sequence)
        for i in range(len(selected))
        for j in range(i + 1, len(selected))
    )
    if min_div <= _MIN_PAIRWISE_DIV:
        raise AssertionError(f"Minimum pairwise divergence {min_div:.4f} did not exceed 0.03")
    return selected, min_div


def _sample_quality_reservoir(
    source_pairs: list[tuple[Path, Path]],
    target_len: int,
    n_needed: int,
    rng: np.random.Generator,
) -> list[tuple[bytes, bytes]]:
    reservoir: list[tuple[bytes, bytes]] = []
    seen: int = 0

    for r1_path, r2_path in source_pairs:
        with dnaio.open(r1_path, r2_path, fileformat="fastq", mode="r") as reader:
            for r1_rec, r2_rec in reader:
                q1: bytes | None = r1_rec.qualities_as_bytes()
                q2: bytes | None = r2_rec.qualities_as_bytes()
                if q1 is None or q2 is None:
                    continue
                if len(q1) < target_len or len(q2) < target_len:
                    continue
                pair_q: tuple[bytes, bytes] = (q1[:target_len], q2[:target_len])
                if seen < n_needed:
                    reservoir.append(pair_q)
                else:
                    slot: int = int(rng.integers(0, seen + 1))
                    if slot < n_needed:
                        reservoir[slot] = pair_q
                seen += 1

    if len(reservoir) < n_needed:
        raise ValueError(
            f"Quality source yielded only {len(reservoir)} pairs >= {target_len} bp "
            f"(need {n_needed})"
        )
    perm: NDArray[np.intp] = rng.permutation(n_needed)
    return [reservoir[int(i)] for i in perm]


def _mutate_read(seq: str, qual: bytes, rng: np.random.Generator) -> str:
    seq_len: int = len(seq)
    q_scores: NDArray[np.float64] = (
        np.frombuffer(qual, dtype=np.uint8).astype(np.float64) - _PHRED_OFFSET
    )
    err_probs: NDArray[np.float64] = np.power(10.0, -q_scores / 10.0)
    mut_mask: NDArray[np.bool_] = rng.random(seq_len) < err_probs

    raw_bytes: NDArray[np.uint8] = np.frombuffer(seq.encode("ascii"), dtype=np.uint8).copy()
    if np.any(mut_mask):
        mut_positions: NDArray[np.intp] = np.flatnonzero(mut_mask)
        choices: NDArray[np.intp] = rng.integers(0, 3, size=mut_positions.size)
        for pos, alt_idx in zip(mut_positions, choices, strict=True):
            base_idx: int = _BASE_TO_IDX[int(raw_bytes[int(pos)])]
            raw_bytes[int(pos)] = _ALT_BASES[base_idx, int(alt_idx)]
    return raw_bytes.tobytes().decode("ascii")


def _draw_uneven_counts(
    n_seqs: int, total_pairs: int, rng: np.random.Generator
) -> NDArray[np.int64]:
    # Log-normal weights create ~50-150x dynamic range across the 25 sequences
    # while keeping every truth ASV above DADA2's singleton floor across the 4 samples.
    weights: NDArray[np.float64] = rng.lognormal(mean=0.0, sigma=1.25, size=n_seqs)
    probs: NDArray[np.float64] = weights / weights.sum()
    counts: NDArray[np.int64] = rng.multinomial(total_pairs, probs).astype(np.int64)
    return counts


def _write_gzip_atomic(path: Path, payload: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="wb",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    ) as tmp:
        tmp_path = Path(tmp.name)
        with gzip.GzipFile(fileobj=tmp, mode="wb", mtime=0) as gz:
            gz.write(payload)
    tmp_path.replace(path)


def _write_text_atomic(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    ) as tmp:
        tmp_path = Path(tmp.name)
        tmp.write(text)
    tmp_path.replace(path)


def simulate_dataset(
    spec: RegionSpec,
    truth_seqs: list[TruthSequence],
    min_pairwise_div: float,
    quality_sources: list[tuple[Path, Path]],
    seed: int,
    out_dir: Path,
) -> SimulatedDataset:
    fastq_dir: Path = out_dir / "fastq"
    truth_fasta: Path = out_dir / "truth_amplicons.fasta"
    meta_json: Path = out_dir / "truth_metadata.json"

    lengths: list[int] = [len(t.sequence) for t in truth_seqs]
    min_len: int = min(lengths)
    median_len: int = round(float(np.median(lengths)))
    max_len: int = max(lengths)
    total_pairs: int = _N_SAMPLES * _PAIRS_PER_SAMPLE

    if meta_json.is_file() and truth_fasta.is_file():
        expected_files: list[Path] = [
            fastq_dir / f"S{s}_S{s}_L001_R{d}_001.fastq.gz"
            for s in range(1, _N_SAMPLES + 1)
            for d in (1, 2)
        ]
        if all(p.is_file() for p in expected_files):
            return SimulatedDataset(
                region=spec.name,
                seed=seed,
                fastq_dir=fastq_dir,
                truth_fasta=truth_fasta,
                true_amplicon_length=max_len,
                median_amplicon_length=median_len,
                min_amplicon_length=min_len,
                max_amplicon_length=max_len,
                min_pairwise_divergence=min_pairwise_div,
                total_pairs=total_pairs,
            )

    rng = np.random.default_rng(seed)
    quality_pairs: list[tuple[bytes, bytes]] = _sample_quality_reservoir(
        source_pairs=quality_sources,
        target_len=spec.read_length,
        n_needed=total_pairs,
        rng=rng,
    )

    sample_counts: list[NDArray[np.int64]] = [
        _draw_uneven_counts(len(truth_seqs), _PAIRS_PER_SAMPLE, rng) for _ in range(_N_SAMPLES)
    ]
    combined_counts: NDArray[np.int64] = np.sum(sample_counts, axis=0)
    if int(combined_counts.min()) < 10:
        raise ValueError(
            f"Truth sequence received too few reads ({int(combined_counts.min())}) "
            f"for {spec.name} seed {seed}"
        )

    fasta_lines: list[str] = [f">{t.seq_id} {t.header}\n{t.sequence}\n" for t in truth_seqs]
    _write_text_atomic(truth_fasta, "".join(fasta_lines))

    q_cursor: int = 0
    for sample_idx in range(_N_SAMPLES):
        counts = sample_counts[sample_idx]
        template_indices: NDArray[np.intp] = np.repeat(np.arange(len(truth_seqs)), counts)
        rng.shuffle(template_indices)

        r1_lines: list[str] = []
        r2_lines: list[str] = []
        for read_num, tmpl_idx in enumerate(template_indices, start=1):
            truth = truth_seqs[int(tmpl_idx)]
            q1, q2 = quality_pairs[q_cursor]
            q_cursor += 1

            r1_clean: str = truth.sequence[: spec.read_length]
            r2_clean: str = _revcomp(truth.sequence[-spec.read_length :])
            r1_seq: str = _mutate_read(r1_clean, q1, rng)
            r2_seq: str = _mutate_read(r2_clean, q2, rng)
            q1_str: str = q1.decode("ascii")
            q2_str: str = q2.decode("ascii")
            read_name: str = f"S{sample_idx + 1}_{read_num}_{truth.seq_id}"

            r1_lines.append(f"@{read_name} 1:N:0:1\n{r1_seq}\n+\n{q1_str}\n")
            r2_lines.append(f"@{read_name} 2:N:0:1\n{r2_seq}\n+\n{q2_str}\n")

        s_num: int = sample_idx + 1
        _write_gzip_atomic(
            fastq_dir / f"S{s_num}_S{s_num}_L001_R1_001.fastq.gz",
            "".join(r1_lines).encode("ascii"),
        )
        _write_gzip_atomic(
            fastq_dir / f"S{s_num}_S{s_num}_L001_R2_001.fastq.gz",
            "".join(r2_lines).encode("ascii"),
        )

    metadata: dict[str, JsonValue] = {
        "region": spec.name,
        "seed": seed,
        "n_truth_seqs": len(truth_seqs),
        "n_samples": _N_SAMPLES,
        "pairs_per_sample": _PAIRS_PER_SAMPLE,
        "read_length": spec.read_length,
        "min_amplicon_length": min_len,
        "median_amplicon_length": median_len,
        "max_amplicon_length": max_len,
        "min_pairwise_divergence": round(min_pairwise_div, 5),
        "per_sample_counts": [
            {truth_seqs[i].seq_id: int(sample_counts[s][i]) for i in range(len(truth_seqs))}
            for s in range(_N_SAMPLES)
        ],
    }
    _write_text_atomic(meta_json, json.dumps(metadata, indent=2) + "\n")

    return SimulatedDataset(
        region=spec.name,
        seed=seed,
        fastq_dir=fastq_dir,
        truth_fasta=truth_fasta,
        true_amplicon_length=max_len,
        median_amplicon_length=median_len,
        min_amplicon_length=min_len,
        max_amplicon_length=max_len,
        min_pairwise_divergence=min_pairwise_div,
        total_pairs=total_pairs,
    )
