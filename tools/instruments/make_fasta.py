#!/usr/bin/env python3
"""Three-species FASTA plus Arabidopsis as entrapment: make_fasta.py OUT.fasta

Tryptic peptides (as uno's defaults: after K/R, not before P, no missed cleavage, 7-30 residues)
or longer that occur in the three species with I and L taken as equal are cut out of the Arabidopsis
proteins. With no missed cleavage the cut makes no new peptide; this is checked. Arabidopsis
proteins left without a searchable peptide are dropped. Prints r, the ratio of distinct
Arabidopsis to distinct three-species peptides of 7-30 residues. crates/uno/examples/
digest_check.rs counts what is left in uno's own digest."""
import re
import sys
from pathlib import Path

THREE = Path.home() / "Data/PXD028735/reference/three_species.fasta"
ARATH = Path.home() / "Data/fasta/arabidopsis_UP000006548_reviewed.fasta"


def read(path):
    head, seq = None, []
    for line in open(path):
        if line[0] == ">":
            if head:
                yield head, "".join(seq)
            head, seq = line.rstrip(), []
        else:
            seq.append(line.strip())
    yield head, "".join(seq)


digest = lambda s: re.findall(r".*?(?:[KR](?!P)|$)", s)[:-1] if s else []  # noqa: E731
fold = lambda p: p.replace("I", "L")  # noqa: E731
used = lambda p: 7 <= len(p) <= 30  # noqa: E731


def main(out):
    three = list(read(THREE))
    shared = {fold(p) for _, s in three for p in digest(s) if len(p) >= 7}
    known = {p for p in shared if used(p)}
    kept, cut, own = [], 0, set()
    for head, seq in read(ARATH):
        assert "_ARATH" in head.split()[0]
        parts = digest(seq)
        assert "".join(parts) == seq
        left = [p for p in parts if fold(p) not in shared]
        new = "".join(left)
        assert digest(new) == left, head
        cut += len(parts) - len(left)
        mine = {fold(p) for p in left if used(p)}
        if mine:
            own |= mine
            kept.append((head, new))
    assert not own & known
    with open(out, "x") as fh:
        for head, seq in [*three, *kept]:
            print(head, *re.findall(".{1,60}", seq), sep="\n", file=fh)
    print(f"{len(three)} proteins of three species, {len(kept)} Arabidopsis; {cut} shared peptides cut out")
    print(f"distinct peptides {len(known)} and {len(own)}, r = {len(own) / len(known):.4f}")


if __name__ == "__main__":
    main(sys.argv[1])
