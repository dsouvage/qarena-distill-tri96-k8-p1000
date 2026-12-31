"""Offline reconstruction of the complete k=8, p=1/1000 certificate."""
from argparse import ArgumentParser
from hashlib import sha256
import os
from pathlib import Path
import shlex
from struct import Struct
from subprocess import run
import sys
from tempfile import TemporaryDirectory
from time import monotonic

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "src"
TABLES = {
    (48, 7): (98, "0ea351e42e5828e36c0d0ad6043900e35268040ede4568b2df24f342f4b5acd8"),
    (52, 7): (188, "cf9eaf07354257fb9260e086a15a7e432c70aab4abd0350e9d1b509c79659eff"),
    (52, 8): (1321156, "9541be761e4a488bacfc6f1c25ba57d5ca2be9ab90fc5f6e73d5313738093305"),
}
HEADER = Struct("<8sBBHQQI")
RECORD = Struct("<BBI32s")


def prepare(work):
    with (work / "projections.bin").open("wb") as out:
        for (n, m), (expected, digest) in TABLES.items():
            raw = (ROOT / "data" / f"c{n}-m{m:02}.utspace").read_bytes()
            assert sha256(raw).hexdigest() == digest
            i = serial = 0
            while i < len(raw):
                magic, codec, dim, size, offset, count, width = HEADER.unpack_from(raw, i)
                assert (magic, codec) == (b"UTSPACE1", 2)
                assert (dim, size, offset, 8 * width) == (m, n, serial, 1 << m)
                i += HEADER.size
                for _ in range(count):
                    out.write(RECORD.pack(n, m, serial, raw[i:i + width]))
                    i += width
                    serial += 1
            assert (i, serial) == (len(raw), expected)
            print(f"Verified c={n}, m={m}, {serial:,} records.", flush=True)


def build(work, names):
    compiler = shlex.split(os.environ.get("CXX", "c++"))
    for name in names:
        run([*compiler, "-std=c++20", "-O3", SOURCES / (name + ".cpp"), "-o", work / name],
            check=True)


def replay(work, stages, compile_now=True):
    compiled = set()
    def step(name, src, dest, *args):
        if compile_now and name not in compiled:
            build(work, [name])
            compiled.add(name)
        start = monotonic()
        with (work / dest).open("wb") as output, (work / (src or "empty")).open("rb") as stream:
            run([work / name, *args], stdin=stream, stdout=output, check=True, cwd=work)
        size = (work / dest).stat().st_size
        print(f"{name} {' '.join(args)} produced {dest} ({size:,} bytes) in {monotonic()-start:.1f} s.", flush=True)

    (work / "empty").write_bytes(b"")
    if "data" in stages:
        prepare(work)
        step("catalogue", None, "catalogue.txt")
        print((work / "catalogue.txt").read_text(), flush=True)
    if "seven" in stages:
        step("cubic7", None, "cubic7.txt")
        step("scout7", "cubic7.txt", "scout7.txt")
        step("center7", "scout7.txt", "center7.txt")
        step("exhaust", "center7.txt", "ties.txt", "--cubic")
    if "nine" in stages:
        step("rank9", None, "rank9.txt")
        step("lift9", None, "lift9.txt")
        assert not (work / "lift9.txt").stat().st_size
        step("triples9", None, "triples9.txt")
        assert not (work / "triples9.txt").stat().st_size
    if "cost" in stages:
        step("triples8", None, "triples8.txt")
        step("triple-lifts", "triples8.txt", "cost.txt")
        assert not (work / "cost.txt").stat().st_size
    for key, pairs, binary, options in [("four", 4, "slices", ["emit"]), ("two", 2, "slices-two", [])]:
        if key in stages:
            step(binary, None, f"slices{pairs}.txt", *options)
            step("direct8", f"slices{pairs}.txt", f"lifts{pairs}.txt", str(pairs))
            step("exhaust", f"lifts{pairs}.txt", f"inside{pairs}.txt", "--projected")
            assert not (work / f"inside{pairs}.txt").stat().st_size
    if "score" in stages:
        run([sys.executable, "-I", "-B", ROOT / "check.py", work / "ties.txt"], check=True)


def main():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    stages = ["data", "seven", "nine", "cost", "four", "two", "score"]
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, help="retain generated tables and binaries in a dedicated work directory")
    parser.add_argument("--stage", nargs="+", choices=stages, default=stages,
                        help="choose stages of a diagnostic replay in an existing work directory")
    args = parser.parse_args()
    if args.work:
        work = args.work.resolve()
        work.mkdir(exist_ok=True, parents=True)
        assert work not in (ROOT, SOURCES, ROOT / "data")
        replay(work, args.stage)
    else:
        assert args.stage == stages
        with TemporaryDirectory(prefix="eight-output-") as folder:
            replay(Path(folder), stages)
    if args.stage == stages:
        print("PASS. The full ordered optimum is attained by witness.json.")


if __name__ == "__main__":
    main()
