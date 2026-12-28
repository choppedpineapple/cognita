import csv
import gzip
import io
import logging
import re
import zipfile
import zlib
from collections.abc import Generator, Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import BinaryIO, Final, Protocol, cast

import dnaio

from cognita.models import ReadPairBatch

logger: logging.Logger = logging.getLogger(__name__)

FASTQ_SUFFIXES: Final[tuple[str, ...]] = (".fastq.gz", ".fq.gz", ".fastq", ".fq")

# Matches R1/R2 or r1/r2 delimited by . _ - with an optional delimited suffix after the tag.
_R_TAG_PATTERN: Final[re.Pattern[str]] = re.compile(
    r"^(?P<prefix>.+)(?P<sep>[._-])(?P<tag>[Rr][12])(?P<tail>(?:[._-].*)?)$"
)
_INDEX_TAG_PATTERN: Final[re.Pattern[str]] = re.compile(
    r"^(?P<prefix>.+)(?P<sep>[._-])I[12](?:[._-].*)?$"
)
_BARE_TAG_PATTERN: Final[re.Pattern[str]] = re.compile(
    r"^(?P<prefix>.+)(?P<sep>[._-])(?P<tag>[12])(?P<tail>(?:_\d+)?)$"
)


def _build_fastq_read_errors() -> tuple[type[Exception], ...]:
    errors: list[type[Exception]] = [
        dnaio.FileFormatError,
        EOFError,
        zlib.error,
        OSError,
    ]
    try:
        from isal import igzip_lib

        # Upstream isal stubs annotate IsalError as Exception instead of type[Exception].
        errors.append(cast(type[Exception], igzip_lib.IsalError))
    except ImportError:
        pass
    try:
        from zlib_ng import zlib_ng

        # Upstream zlib_ng stubs annotate error as Exception instead of type[Exception].
        errors.append(cast(type[Exception], zlib_ng.error))
    except ImportError:
        pass
    return tuple(errors)


_FASTQ_READ_ERRORS: Final[tuple[type[Exception], ...]] = _build_fastq_read_errors()
_ARCHIVE_READ_ERRORS: Final[tuple[type[Exception], ...]] = (
    *_FASTQ_READ_ERRORS,
    zipfile.BadZipFile,
    UnicodeDecodeError,
    csv.Error,
    KeyError,
)


def _clean_error_detail(exc: BaseException) -> str:
    return " ".join(str(exc).splitlines()).strip()


class SampleSource(Protocol):
    @property
    def sample_count(self) -> int: ...

    @property
    def sample_names(self) -> tuple[str, ...]: ...

    @property
    def description(self) -> str: ...

    def iter_batches(self, batch_size: int = 4096) -> Iterator[ReadPairBatch]: ...

    def iter_sample_streams(
        self,
        batch_size: int = 4096,
        max_pairs_per_sample: int | None = None,
    ) -> Iterator[Iterator[ReadPairBatch]]: ...


@dataclass(slots=True, frozen=True)
class FastqPair:
    sample_id: str
    r1: Path
    r2: Path


@dataclass(slots=True, frozen=True)
class _ParsedTag:
    prefix: str
    sep: str
    tag_prefix: str
    direction: str
    tail: str


def _strip_fastq_suffix(filename: str) -> tuple[str, str] | None:
    lower_name: str = filename.lower()
    for suffix in FASTQ_SUFFIXES:
        if lower_name.endswith(suffix):
            return filename[: -len(suffix)], filename[-len(suffix) :]
    return None


def _parse_read_tag(stem: str) -> _ParsedTag | None:
    r_match = _R_TAG_PATTERN.match(stem)
    if r_match is not None:
        tag: str = r_match.group("tag")
        return _ParsedTag(
            prefix=r_match.group("prefix"),
            sep=r_match.group("sep"),
            tag_prefix=tag[0],
            direction=tag[1],
            tail=r_match.group("tail"),
        )

    bare_match = _BARE_TAG_PATTERN.match(stem)
    if bare_match is not None:
        return _ParsedTag(
            prefix=bare_match.group("prefix"),
            sep=bare_match.group("sep"),
            tag_prefix="",
            direction=bare_match.group("tag"),
            tail=bare_match.group("tail"),
        )

    return None


def _stream_dnaio_batches(
    reader: dnaio.PairedEndReader,
    batch_size: int,
    label: str,
    max_pairs: int | None = None,
) -> Iterator[ReadPairBatch]:
    if max_pairs is not None and max_pairs <= 0:
        return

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

        reached_cap: bool = max_pairs is not None and record_index >= max_pairs
        if len(r1_seqs) >= batch_size or reached_cap:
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
            if reached_cap:
                return

    if r1_seqs:
        yield ReadPairBatch(
            r1_seqs=tuple(r1_seqs),
            r1_quals=tuple(r1_quals),
            r2_seqs=tuple(r2_seqs),
            r2_quals=tuple(r2_quals),
        )


def _stream_fastq_pair(
    pair: FastqPair,
    batch_size: int,
    max_pairs: int | None = None,
) -> Iterator[ReadPairBatch]:
    pair_label: str = f"{pair.r1}, {pair.r2}"
    try:
        with dnaio.open(pair.r1, pair.r2, fileformat="fastq", mode="r") as reader:
            yield from _stream_dnaio_batches(
                reader=reader,
                batch_size=batch_size,
                label=pair_label,
                max_pairs=max_pairs,
            )
    except _FASTQ_READ_ERRORS as exc:
        raise ValueError(
            f"Failed to read FASTQ pair ({pair_label}): {_clean_error_detail(exc)}"
        ) from exc


def _pair_fastq_files(paths: list[Path]) -> tuple[FastqPair, ...]:
    grouped: dict[tuple[str, str, str, str, str], dict[str, Path]] = {}
    unmatched: list[str] = []
    skipped_index: list[str] = []

    for path in sorted(paths):
        stripped = _strip_fastq_suffix(path.name)
        if stripped is None:
            continue
        stem, suffix = stripped
        # Check R1/R2 before I1/I2 so sample names containing I1 still pair on R1/R2,
        # and check I1/I2 before bare 1/2 so index files are not misparsed as bare tags.
        r_match = _R_TAG_PATTERN.match(stem)
        if r_match is None and _INDEX_TAG_PATTERN.match(stem) is not None:
            skipped_index.append(path.name)
            continue

        parsed = _parse_read_tag(stem)
        if parsed is None:
            unmatched.append(path.name)
            continue

        key: tuple[str, str, str, str, str] = (
            parsed.prefix,
            parsed.sep,
            parsed.tag_prefix,
            parsed.tail,
            suffix.lower(),
        )
        bucket = grouped.setdefault(key, {})
        if parsed.direction in bucket:
            raise ValueError(
                f"Duplicate R{parsed.direction} file for sample '{parsed.prefix}': "
                f"{bucket[parsed.direction].name}, {path.name}"
            )
        bucket[parsed.direction] = path

    if skipped_index:
        logger.warning("Skipping Illumina index file(s): %s", ", ".join(skipped_index))

    pairs: list[FastqPair] = []
    missing_mates: list[str] = []
    for (prefix, _sep, _tag_prefix, _tail, _suffix), bucket in sorted(grouped.items()):
        if "1" in bucket and "2" in bucket:
            pairs.append(FastqPair(sample_id=prefix, r1=bucket["1"], r2=bucket["2"]))
        else:
            present = next(iter(bucket.values()))
            missing_mates.append(present.name)

    unpaired: list[str] = sorted(unmatched + missing_mates)
    if unpaired:
        raise ValueError(f"Unpaired FASTQ file(s): {', '.join(unpaired)}")

    by_sample: dict[str, list[FastqPair]] = {}
    for pair in pairs:
        by_sample.setdefault(pair.sample_id, []).append(pair)
    duplicate_samples: list[str] = [
        f"{sample_id} ({', '.join(f'{p.r1.name}, {p.r2.name}' for p in sample_pairs)})"
        for sample_id, sample_pairs in sorted(by_sample.items())
        if len(sample_pairs) > 1
    ]
    if duplicate_samples:
        raise ValueError(
            f"Multiple FASTQ pairs found for sample(s): {'; '.join(duplicate_samples)}"
        )

    if not pairs:
        raise ValueError("No paired-end FASTQ files found")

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
        yield from _stream_fastq_pair(self._pair, batch_size=batch_size)

    def iter_sample_streams(
        self,
        batch_size: int = 4096,
        max_pairs_per_sample: int | None = None,
    ) -> Iterator[Iterator[ReadPairBatch]]:
        yield _stream_fastq_pair(
            self._pair,
            batch_size=batch_size,
            max_pairs=max_pairs_per_sample,
        )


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

    def iter_batches(self, batch_size: int = 4096) -> Iterator[ReadPairBatch]:
        for pair in self._pairs:
            yield from _stream_fastq_pair(pair, batch_size=batch_size)

    def iter_sample_streams(
        self,
        batch_size: int = 4096,
        max_pairs_per_sample: int | None = None,
    ) -> Iterator[Iterator[ReadPairBatch]]:
        for pair in self._pairs:
            yield _stream_fastq_pair(
                pair,
                batch_size=batch_size,
                max_pairs=max_pairs_per_sample,
            )


@dataclass(slots=True, frozen=True)
class _ArchivePair:
    sample_id: str
    r1_member: str
    r2_member: str


def _parse_qiime2_manifest(
    zf: zipfile.ZipFile,
    archive_path: Path,
) -> tuple[_ArchivePair, ...]:
    names: list[str] = zf.namelist()
    manifest_members: list[str] = [name for name in names if name.endswith("/data/MANIFEST")]
    if not manifest_members:
        return _pair_qiime2_data_members(zf, archive_path)

    manifest_path: str = manifest_members[0]
    data_prefix: str = manifest_path.removesuffix("MANIFEST")
    member_set: set[str] = set(names)
    grouped: dict[str, dict[str, str]] = {}

    with zf.open(manifest_path, "r") as raw_handle:
        text_handle = io.TextIOWrapper(raw_handle, encoding="utf-8")
        reader = csv.DictReader(text_handle)
        if reader.fieldnames is None or not {
            "sample-id",
            "filename",
            "direction",
        }.issubset(set(reader.fieldnames)):
            raise ValueError(
                f"Unexpected QIIME 2 MANIFEST columns in '{archive_path}' ({manifest_path})"
            )

        for row_num, row in enumerate(reader, start=2):
            raw_sample: str | None = row.get("sample-id")
            raw_filename: str | None = row.get("filename")
            raw_direction: str | None = row.get("direction")
            if raw_sample is None or raw_filename is None or raw_direction is None:
                raise ValueError(f"Malformed QIIME 2 MANIFEST row {row_num} in '{archive_path}'")
            sample_id: str = raw_sample.strip()
            filename: str = raw_filename.strip()
            direction: str = raw_direction.strip().lower()
            if not sample_id or not filename:
                raise ValueError(
                    f"Empty sample-id or filename in MANIFEST row {row_num} of '{archive_path}'"
                )
            if direction not in ("forward", "reverse"):
                raise ValueError(
                    f"Unsupported read direction '{direction}' for sample '{sample_id}' "
                    f"in '{archive_path}'"
                )
            member_name: str = f"{data_prefix}{filename}"
            if member_name not in member_set:
                raise ValueError(
                    f"QIIME 2 archive '{archive_path}' is missing file '{filename}' "
                    "listed in MANIFEST"
                )
            bucket = grouped.setdefault(sample_id, {})
            if direction in bucket:
                raise ValueError(
                    f"Duplicate {direction} entry for sample '{sample_id}' in '{archive_path}'"
                )
            bucket[direction] = member_name

    pairs: list[_ArchivePair] = []
    for sample_id, dirs in sorted(grouped.items()):
        if "forward" not in dirs or "reverse" not in dirs:
            raise ValueError(
                f"Sample '{sample_id}' in QIIME 2 archive '{archive_path}' "
                "is missing forward or reverse reads"
            )
        pairs.append(
            _ArchivePair(
                sample_id=sample_id,
                r1_member=dirs["forward"],
                r2_member=dirs["reverse"],
            )
        )

    if not pairs:
        raise ValueError(
            f"QIIME 2 archive '{archive_path}' MANIFEST contains no paired-end samples"
        )
    return tuple(pairs)


def _pair_qiime2_data_members(
    zf: zipfile.ZipFile,
    archive_path: Path,
) -> tuple[_ArchivePair, ...]:
    data_members: dict[str, str] = {}
    for name in zf.namelist():
        if "/data/" not in name or name.endswith("/"):
            continue
        basename: str = Path(name).name
        if _strip_fastq_suffix(basename) is not None:
            if basename in data_members:
                raise ValueError(
                    f"Duplicate FASTQ filename '{basename}' in QIIME 2 archive '{archive_path}'"
                )
            data_members[basename] = name

    if not data_members:
        raise ValueError(f"No FASTQ files found inside QIIME 2 archive '{archive_path}'")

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


@contextmanager
def _open_archive_stream(zf: zipfile.ZipFile, member: str) -> Generator[BinaryIO]:
    with zf.open(member, "r") as raw:
        if member.lower().endswith(".gz"):
            with gzip.GzipFile(fileobj=raw, mode="rb") as gz:
                yield cast(BinaryIO, gz)
        else:
            yield cast(BinaryIO, raw)


class Qiime2ArchiveSource:
    def __init__(self, archive_path: Path) -> None:
        if not archive_path.is_file():
            raise FileNotFoundError(f"QIIME 2 archive not found: {archive_path}")
        self._archive_path: Path = archive_path
        try:
            with zipfile.ZipFile(archive_path, "r") as zf:
                self._pairs: tuple[_ArchivePair, ...] = _parse_qiime2_manifest(zf, archive_path)
        except _ARCHIVE_READ_ERRORS as exc:
            raise ValueError(
                f"Failed to read QIIME 2 archive '{archive_path}': {_clean_error_detail(exc)}"
            ) from exc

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
        max_pairs: int | None = None,
    ) -> Iterator[ReadPairBatch]:
        r1_name: str = Path(pair.r1_member).name
        r2_name: str = Path(pair.r2_member).name
        label: str = f"{self._archive_path} ({r1_name}, {r2_name})"
        try:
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
                yield from _stream_dnaio_batches(
                    reader=reader,
                    batch_size=batch_size,
                    label=label,
                    max_pairs=max_pairs,
                )
        except _ARCHIVE_READ_ERRORS as exc:
            raise ValueError(
                f"Failed to read QIIME 2 archive {label}: {_clean_error_detail(exc)}"
            ) from exc

    def iter_batches(self, batch_size: int = 4096) -> Iterator[ReadPairBatch]:
        try:
            with zipfile.ZipFile(self._archive_path, "r") as zf:
                for pair in self._pairs:
                    yield from self._iter_archive_pair(zf, pair, batch_size)
        except _ARCHIVE_READ_ERRORS as exc:
            raise ValueError(
                f"Failed to read QIIME 2 archive '{self._archive_path}': {_clean_error_detail(exc)}"
            ) from exc

    def iter_sample_streams(
        self,
        batch_size: int = 4096,
        max_pairs_per_sample: int | None = None,
    ) -> Iterator[Iterator[ReadPairBatch]]:
        try:
            with zipfile.ZipFile(self._archive_path, "r") as zf:
                for pair in self._pairs:
                    yield self._iter_archive_pair(
                        zf,
                        pair,
                        batch_size=batch_size,
                        max_pairs=max_pairs_per_sample,
                    )
        except _ARCHIVE_READ_ERRORS as exc:
            raise ValueError(
                f"Failed to read QIIME 2 archive '{self._archive_path}': {_clean_error_detail(exc)}"
            ) from exc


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
