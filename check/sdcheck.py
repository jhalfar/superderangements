"""sdcheck.py n FILE [--repeats] : checker for superderangement strings.

Reads a string over 1..n (whitespace ignored; the letter 10 is written 0 and the letter 11 A; FILE may be .xz),
counts the occurrences of every derangement of 1..n among its length-n windows, prints the length and how many
derangements are missing / repeated, and OK when every derangement occurs exactly once (OEIS A324145).  With
--repeats a repeated derangement is allowed: OK when none is missing (the "at least once" variant).
Self-contained (Python 3, standard library only).  n = 11 needs a few GB of memory."""
import itertools
import lzma
import sys

LETTERS = "1234567890A"


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    repeats = "--repeats" in sys.argv[1:]
    n = int(args[0])
    if not 1 <= n <= 11:
        print("n must be 1..11")
        sys.exit(1)
    op = lzma.open if args[1].endswith(".xz") else open
    with op(args[1], "rt") as f:
        s = "".join(f.read().split())
    alpha = set(LETTERS[:n])
    bad = set(s) - alpha
    if bad:
        print("letters outside the alphabet of n = %d: %s" % (n, sorted(bad)))
        sys.exit(1)
    target = {"".join(LETTERS[x - 1] for x in p) for p in itertools.permutations(range(1, n + 1))
              if all(p[i] != i + 1 for i in range(n))}
    cnt = {}
    for j in range(len(s) - n + 1):
        w = s[j:j + n]
        if w in target:
            cnt[w] = cnt.get(w, 0) + 1
    missing = len(target) - len(cnt)
    repeated = sum(c - 1 for c in cnt.values())
    ok = missing == 0 and (repeats or repeated == 0)
    print("n = %d  length = %d  derangements = %d  found = %d  missing = %d  repeated occurrences = %d  %s"
          % (n, len(s), len(target), len(cnt), missing, repeated, "OK" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
