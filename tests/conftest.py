import gzip
import zipfile
from collections.abc import Sequence
from pathlib import Path

_COMPLEMENT: dict[int, int] = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def write_fastq(
    path: Path,
    records: Sequence[tuple[str, str, str]],
    compress: bool = True,
) -> Path:
    lines: list[str] = []
    for name, seq, qual in records:
        lines.append(f"@{name}\n{seq}\n+\n{qual}\n")
    payload: bytes = "".join(lines).encode("ascii")

    if compress:
        with gzip.open(path, "wb") as handle:
            handle.write(payload)
    else:
        path.write_bytes(payload)
    return path


def build_synthetic_qza(
    path: Path,
    samples: dict[str, tuple[Sequence[tuple[str, str, str]], Sequence[tuple[str, str, str]]]],
) -> Path:
    uuid_root: str = "00000000-0000-0000-0000-000000000001"
    manifest_lines: list[str] = ["sample-id,filename,direction"]

    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_STORED) as zf:
        for sample_id, (r1_recs, r2_recs) in samples.items():
            r1_name: str = f"{sample_id}_L001_R1_001.fastq.gz"
            r2_name: str = f"{sample_id}_L001_R2_001.fastq.gz"
            manifest_lines.append(f"{sample_id},{r1_name},forward")
            manifest_lines.append(f"{sample_id},{r2_name},reverse")

            r1_bytes = gzip.compress(
                "".join(f"@{n}\n{s}\n+\n{q}\n" for n, s, q in r1_recs).encode("ascii")
            )
            r2_bytes = gzip.compress(
                "".join(f"@{n}\n{s}\n+\n{q}\n" for n, s, q in r2_recs).encode("ascii")
            )
            zf.writestr(f"{uuid_root}/data/{r1_name}", r1_bytes)
            zf.writestr(f"{uuid_root}/data/{r2_name}", r2_bytes)

        zf.writestr(f"{uuid_root}/data/MANIFEST", "\n".join(manifest_lines) + "\n")

    return path
