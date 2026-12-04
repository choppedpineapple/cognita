import csv
import gzip
import io
import re
import zipfile
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import IO, BinaryIO, Final, Protocol, cast

import dnaio

from cognita.models import ReadPairBatch

FASTQ_SUFFIXES: Final[tuple[str, ...]] = (".fastq.gz", ".fq.gz", ".fastq", ".fq")

# Matches common paired-end read indicators before the FASTQ extension:
# e.g. Sample_S1_L001_R1_001.fastq.gz, Sample_R1.fq.gz, Sample_1.fastq.gz, Sample.R1.fastq
_READ_TAG_PATTERN: Final[re.Pattern[str]] = re.compile(
    r"^(?P<prefix>.+?)(?P<sep>[._-])(?P<tag>R?[12])(?P<tail>(?:_\d+)?)$"
)


class SampleSource(Protocol):
    @property
    def sample_count(self) -> int: ...

    @property
    def sample_names(self) -> tuple[str, ...]: ...

    @property
    def description(self) -> str: ...

    def iter_batches(self, batch_size: int = 4096) -> Iterator[ReadPairBatch]: ...

    def iter_sample_streams(self, batch_size: int = 4096) -> Iterator[Iterator[ReadPairBatch]]: ...


@dataclass(slots=True, frozen=True)
class FastqPair:
    sample_id: str
    r1: Path
    r2: Path


def _strip_fastq_suffix(filename: str) -> tuple[str, str] | None:
    lower_name: str = filename.lower()
    for suffix in FASTQ_SUFFIXES:
        if lower_name.endswith(suffix):
            return filename[: -len(suffix)], filename[-len(suffix) :]
    return None


def _stream_dnaio_batches(
    reader: dnaio.PairedEndReader,
    batch_size: int,
    label: str,
) -> Iterator[ReadPairBatch]:
    r1_seqs: list[str] = []
    r1_quals: list[bytes] = []
    r2_seqs: list[str] = []
    r2_quals: list[bytes] = []
    for record_index, (r1_rec, r2_rec) in enumerate(reader, start=1):
        q1: bytes | None = r1_rec.qualities_as_bytes()
        q2: bytes | None = r2_rec.qualities_as_bytes()
        if q1 is None or q2 is None:
            raise ValueError(f"Missing quality scores in {label} at record {record_index}")
        if len(q1) != len(r1_rec.sequence) or len(q2) != len(r2_rec.sequence):
            raise ValueError(
                f"Sequence/quality length mismatch in {label} at record {record_index}"
            )

        r1_seqs.append(r1_rec.sequence)
        r1_quals.append(q1)
        r2_seqs.append(r2_rec.sequence)
        r2_quals.append(q2)

        if len(r1_seqs) >= batch_size:
            yield ReadPairBatch(
                r1_seqs=tuple(r1_seqs),
                r1_quals=tuple(r1_quals),
                r2_seqs=tuple(r2_seqs),
                r2_quals=tuple(r2_quals),
            )
            r1_seqs.clear()
            r1_quals.clear()
            r2_seqs.clear()
            r2_quals.clear()

    if r1_seqs:
        yield ReadPairBatch(
            r1_seqs=tuple(r1_seqs),
            r1_quals=tuple(r1_quals),
            r2_seqs=tuple(r2_seqs),
            r2_quals=tuple(r2_quals),
        )


def _pair_fastq_files(paths: list[Path]) -> tuple[FastqPair, ...]:
    grouped: dict[tuple[str, str, str], dict[str, Path]] = {}
    unmatched: list[str] = []

    for path in sorted(paths):
        stripped = _strip_fastq_suffix(path.name)
        if stripped is None:
            continue
        stem, suffix = stripped
        match = _READ_TAG_PATTERN.match(stem)
        if match is None:
            unmatched.append(path.name)
            continue

        tag: str = match.group("tag")
        direction: str = "1" if tag in ("R1", "1") else "2"
        key: tuple[str, str, str] = (
            match.group("prefix"),
            match.group("tail"),
            suffix.lower(),
        )
        bucket = grouped.setdefault(key, {})
        if direction in bucket:
            raise ValueError(
                f"Duplicate R{direction} file for sample '{match.group('prefix')}': {path.name}"
            )
        bucket[direction] = path

    pairs: list[FastqPair] = []
    missing_mates: list[str] = []
    for (prefix, _tail, _suffix), bucket in sorted(grouped.items()):
        if "1" in bucket and "2" in bucket:
            pairs.append(FastqPair(sample_id=prefix, r1=bucket["1"], r2=bucket["2"]))
        else:
            present = next(iter(bucket.values()))
            missing_mates.append(present.name)

    if missing_mates:
        joined = ", ".join(missing_mates[:5])
        raise ValueError(f"Unpaired FASTQ file(s) missing mate: {joined}")
    if not pairs:
        hint = f" (unrecognized names: {', '.join(unmatched[:5])})" if unmatched else ""
        raise ValueError(f"No paired-end FASTQ files found{hint}")

    return tuple(pairs)


class FastqPairSource:
    def __init__(self, r1: Path, r2: Path, sample_id: str | None = None) -> None:
        if not r1.is_file():
            raise FileNotFoundError(f"Forward FASTQ not found: {r1}")
        if not r2.is_file():
            raise FileNotFoundError(f"Reverse FASTQ not found: {r2}")
        self._pair: FastqPair = FastqPair(
            sample_id=sample_id or r1.name,
            r1=r1,
            r2=r2,
        )

    @property
    def sample_count(self) -> int:
        return 1

    @property
    def sample_names(self) -> tuple[str, ...]:
        return (self._pair.sample_id,)

    @property
    def description(self) -> str:
        return f"{self._pair.r1.name}, {self._pair.r2.name}"

    def iter_batches(self, batch_size: int = 4096) -> Iterator[ReadPairBatch]:
        with dnaio.open(
            self._pair.r1,
            self._pair.r2,
            fileformat="fastq",
            mode="r",
        ) as reader:
            yield from _stream_dnaio_batches(reader, batch_size, self._pair.sample_id)

    def iter_sample_streams(self, batch_size: int = 4096) -> Iterator[Iterator[ReadPairBatch]]:
        yield self.iter_batches(batch_size=batch_size)


class DirectorySampleSource:
    def __init__(self, directory: Path) -> None:
        if not directory.is_dir():
            raise NotADirectoryError(f"Input directory not found: {directory}")
        fastq_files: list[Path] = [
            p for p in directory.iterdir() if p.is_file() and _strip_fastq_suffix(p.name)
        ]
        self._directory: Path = directory
        self._pairs: tuple[FastqPair, ...] = _pair_fastq_files(fastq_files)

    @property
    def sample_count(self) -> int:
        return len(self._pairs)

    @property
    def sample_names(self) -> tuple[str, ...]:
        return tuple(pair.sample_id for pair in self._pairs)

    @property
    def description(self) -> str:
        return str(self._directory)

    @property
    def pairs(self) -> tuple[FastqPair, ...]:
        return self._pairs

    def _iter_pair(self, pair: FastqPair, batch_size: int) -> Iterator[ReadPairBatch]:
        with dnaio.open(pair.r1, pair.r2, fileformat="fastq", mode="r") as reader:
            yield from _stream_dnaio_batches(reader, batch_size, pair.sample_id)

    def iter_batches(self, batch_size: int = 4096) -> Iterator[ReadPairBatch]:
        for pair in self._pairs:
            yield from self._iter_pair(pair, batch_size)

    def iter_sample_streams(self, batch_size: int = 4096) -> Iterator[Iterator[ReadPairBatch]]:
        for pair in self._pairs:
            yield self._iter_pair(pair, batch_size)


@dataclass(slots=True, frozen=True)
class _ArchivePair:
    sample_id: str
    r1_member: str
    r2_member: str


def _parse_qiime2_manifest(zf: zipfile.ZipFile) -> tuple[_ArchivePair, ...]:
    manifest_members: list[str] = [
        name for name in zf.namelist() if name.endswith("/data/MANIFEST")
    ]
    if not manifest_members:
        return _pair_qiime2_data_members(zf)

    manifest_path: str = manifest_members[0]
    data_prefix: str = manifest_path.removesuffix("MANIFEST")
    grouped: dict[str, dict[str, str]] = {}

    with zf.open(manifest_path, "r") as raw_handle:
        text_handle = io.TextIOWrapper(raw_handle, encoding="utf-8")
        reader = csv.DictReader(text_handle)
        if reader.fieldnames is None or not {
            "sample-id",
            "filename",
            "direction",
        }.issubset(set(reader.fieldnames)):
            raise ValueError(f"Unexpected QIIME 2 MANIFEST columns in {manifest_path}")

        for row in reader:
            sample_id: str = row["sample-id"].strip()
            filename: str = row["filename"].strip()
            direction: str = row["direction"].strip().lower()
            if direction not in ("forward", "reverse"):
                raise ValueError(
                    f"Unsupported read direction '{direction}' for sample '{sample_id}'"
                )
            member_name: str = f"{data_prefix}{filename}"
            grouped.setdefault(sample_id, {})[direction] = member_name

    pairs: list[_ArchivePair] = []
    for sample_id, dirs in sorted(grouped.items()):
        if "forward" not in dirs or "reverse" not in dirs:
            raise ValueError(
                f"Sample '{sample_id}' in QIIME 2 archive is missing forward or reverse reads"
            )
        pairs.append(
            _ArchivePair(
                sample_id=sample_id,
                r1_member=dirs["forward"],
                r2_member=dirs["reverse"],
            )
        )

    if not pairs:
        raise ValueError("QIIME 2 archive MANIFEST contains no paired-end samples")
    return tuple(pairs)


def _pair_qiime2_data_members(zf: zipfile.ZipFile) -> tuple[_ArchivePair, ...]:
    data_members: dict[str, str] = {}
    for name in zf.namelist():
        if "/data/" not in name or name.endswith("/"):
            continue
        basename: str = Path(name).name
        if _strip_fastq_suffix(basename) is not None:
            data_members[basename] = name

    if not data_members:
        raise ValueError("No FASTQ files found inside QIIME 2 archive")

    synthetic_paths: list[Path] = [Path(basename) for basename in data_members]
    paired: tuple[FastqPair, ...] = _pair_fastq_files(synthetic_paths)
    return tuple(
        _ArchivePair(
            sample_id=pair.sample_id,
            r1_member=data_members[pair.r1.name],
            r2_member=data_members[pair.r2.name],
        )
        for pair in paired
    )


def _open_archive_stream(zf: zipfile.ZipFile, member: str) -> BinaryIO:
    raw: IO[bytes] = zf.open(member, "r")
    if member.lower().endswith(".gz"):
        return cast(BinaryIO, gzip.GzipFile(fileobj=raw, mode="rb"))
    return cast(BinaryIO, raw)


class Qiime2ArchiveSource:
    def __init__(self, archive_path: Path) -> None:
        if not archive_path.is_file():
            raise FileNotFoundError(f"QIIME 2 archive not found: {archive_path}")
        if not zipfile.is_zipfile(archive_path):
            raise ValueError(f"Not a valid QIIME 2 (.qza) zip archive: {archive_path}")
        self._archive_path: Path = archive_path
        with zipfile.ZipFile(archive_path, "r") as zf:
            self._pairs: tuple[_ArchivePair, ...] = _parse_qiime2_manifest(zf)

    @property
    def sample_count(self) -> int:
        return len(self._pairs)

    @property
    def sample_names(self) -> tuple[str, ...]:
        return tuple(pair.sample_id for pair in self._pairs)

    @property
    def description(self) -> str:
        return str(self._archive_path)

    def _iter_archive_pair(
        self,
        zf: zipfile.ZipFile,
        pair: _ArchivePair,
        batch_size: int,
    ) -> Iterator[ReadPairBatch]:
        with (
            _open_archive_stream(zf, pair.r1_member) as r1_stream,
            _open_archive_stream(zf, pair.r2_member) as r2_stream,
            dnaio.open(
                r1_stream,
                r2_stream,
                fileformat="fastq",
                mode="r",
            ) as reader,
        ):
            yield from _stream_dnaio_batches(reader, batch_size, pair.sample_id)

    def iter_batches(self, batch_size: int = 4096) -> Iterator[ReadPairBatch]:
        with zipfile.ZipFile(self._archive_path, "r") as zf:
            for pair in self._pairs:
                yield from self._iter_archive_pair(zf, pair, batch_size)

    def iter_sample_streams(self, batch_size: int = 4096) -> Iterator[Iterator[ReadPairBatch]]:
        with zipfile.ZipFile(self._archive_path, "r") as zf:
            for pair in self._pairs:
                yield self._iter_archive_pair(zf, pair, batch_size)


def open_sample_source(
    input_path: Path | None = None,
    r1_path: Path | None = None,
    r2_path: Path | None = None,
) -> SampleSource:
    if r1_path is not None or r2_path is not None:
        if r1_path is None or r2_path is None:
            raise ValueError("Both --r1 and --r2 must be provided together")
        return FastqPairSource(r1=r1_path, r2=r2_path)

    if input_path is None:
        raise ValueError("Provide either --input (directory or .qza) or --r1 and --r2")

    if input_path.is_dir():
        return DirectorySampleSource(input_path)

    if input_path.is_file() and input_path.suffix.lower() == ".qza":
        return Qiime2ArchiveSource(input_path)

    raise ValueError(
        f"Unsupported input path '{input_path}'. "
        "Provide a directory of paired FASTQ files, a .qza archive, or --r1/--r2."
    )
