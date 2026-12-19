"""Check the printed IGV loci against all requested overview and flank loci."""
import argparse
from pathlib import Path
import re

# These labels were read visually from the saved Dec 16 PNGs after OCR missed them.
MANUAL = {
    "08_mother_11364387-11364782.png": "chr22:11364037-11365323",
    "46_mother_37266311-37266441.png": "chr22:37265228-37266791",
    "58_father_46459425-46460205_right.png": "chr22:46484981-46485981",
}


def verify(batch, headers, use_manual):
    expected = {}
    for command in batch.read_text().splitlines():
        if command.startswith("goto "):
            locus = command.split()[1]
        elif command.startswith("snapshot "):
            name = command.split()[1]
            if name in expected:
                raise ValueError(f"Duplicate snapshot {name}")
            expected[name] = locus
    rendered = dict(row.split("\t", 1) for row in headers.read_text().splitlines())
    if rendered.keys() != expected.keys():
        raise ValueError(f"Unexpected or missing filenames: {rendered.keys() ^ expected.keys()}")
    matched = manually_checked = 0
    for name, text in rendered.items():
        locus = re.search(r"chr22:\d+-\d+", text.replace(",", ""))
        if locus and locus[0] == expected[name]:
            matched += 1
        elif use_manual and MANUAL.get(name) == expected[name]:
            manually_checked += 1
        else:
            raise ValueError(f"{name}: expected {expected[name]}, OCR read {text!r}")
    print(f"{matched} OCR + {manually_checked} manually verified = {len(expected)} matching loci")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", type=Path)
    parser.add_argument("headers", type=Path)
    parser.add_argument("--saved-manual-checks", action="store_true")
    args = parser.parse_args()
    verify(args.batch, args.headers, args.saved_manual_checks)
