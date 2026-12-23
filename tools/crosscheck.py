"""Compare gyrase with Biopython and seqkit on seeded random data.

usage: python crosscheck.py GYRASE SEQKIT [TRIMAL]
"""
import collections, gzip, math, os, random, subprocess, sys, tempfile
from fractions import Fraction
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqUtils.ProtParam import ProteinAnalysis

gyrase, seqkit = (os.path.abspath(p) for p in sys.argv[1:3])
rng = random.Random(20261222)
AA = "ACDEFGHIKLMNPQRSTVWY"
bad = 0


def run(*cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def expect(name, n, wrong):
    global bad
    bad += len(wrong)
    print(f"{'ok  ' if not wrong else 'FAIL'} {name}: {n - len(wrong)}/{n}")
    for w in wrong[:3]:
        print("     ", w)


def fasta(path, records, width=60):
    with open(path, "w") as f:
        for name, s in records:
            f.write(f">{name}\n" + "".join(s[i:i + width] + "\n" for i in range(0, len(s), width)))


def read_fasta(text):
    out = {}
    for block in text.split(">")[1:]:
        head, _, body = block.partition("\n")
        out[head] = body.replace("\n", "")
    return out


def pick(alphabet, n):
    return "".join(rng.choices(alphabet, k=n))


def mutate(s, alphabet):
    out = []
    for c in s:
        r = rng.random()
        if r < .04: continue
        if r < .08: out.append(pick(alphabet, rng.randint(1, 6)))
        out.append(rng.choice(alphabet) if r > .8 else c)
    return "".join(out) or alphabet[0]


def evalue(score, m, n, library):
    """The finite-size correction that BLAST uses: Park, Sheetlin, Ma, Madden and Spouge, 2012, with NCBI's constants."""
    if not m or not n: return 0
    def room(letters):
        left, sd = letters - (1.9 * score - 26.6016), math.sqrt(max(2 * 42.6028 / .267, 42.6028 * score - 903.31536))
        chance = math.erfc(-left / sd / math.sqrt(2)) / 2
        return left * chance + sd * math.exp(-.5 * (left / sd) ** 2) / math.sqrt(2 * math.pi), chance
    (a, p), (b, q) = room(m), room(n)
    return max(0, a * b + max(2 * 43.6362 / .267, 43.6362 * score - 928.11696) * p * q) * .041 * math.exp(-.267 * score) * library / n


def rescore(row, q, t, pair, gap_open, gap_ext):
    """Score a reported alignment from its CIGAR alone."""
    i, j, total, n = int(row[4]), int(row[6]), 0, ""
    for ch in row[8]:
        if ch.isdigit():
            n += ch
            continue
        n = int(n)
        if ch in "=X":
            for _ in range(n):
                assert (q[i] == t[j]) == (ch == "=")
                total += pair(q[i], t[j]); i += 1; j += 1
        else:
            total -= gap_open + gap_ext * n
            if ch == "I": i += n
            else: j += n
        n = ""
    assert (i, j) == (int(row[5]), int(row[7]))
    return total


with tempfile.TemporaryDirectory() as d:
    p = lambda n: os.path.join(d, n)

    # stats against seqkit
    fasta(p("a.fa"), [(f"s{i} d", pick("ACGTacgtN", rng.randint(1, 900))) for i in range(700)])
    with open(p("b.fq"), "w") as f:
        for i in range(3000):
            n = rng.randint(20, 160)
            f.write(f"@r{i}\n{pick('ACGTN', n)}\n+\n{''.join(chr(33 + rng.randint(0, 41)) for _ in range(n))}\n")
    with open(p("b.fq"), "rb") as f, gzip.open(p("c.fq.gz"), "wb") as g:
        g.write(f.read())
    files = [p("a.fa"), p("b.fq"), p("c.fq.gz")]
    with open(p("b.fq")) as f:
        quals = "".join(f.read().splitlines()[3::4])
    table = lambda t: [dict(zip(t.splitlines()[0].split("\t"), l.split("\t"))) for l in t.splitlines()[1:]]
    ours, ref = table(run(gyrase, "stats", *files)), table(run(seqkit, "stats", "-a", "-T", *files))
    cols = ["format", "num_seqs", "sum_len", "min_len", "avg_len", "max_len", "N50", "GC(%)"]
    wrong = [(o["file"][-6:], c, o[c], r[c]) for o, r in zip(ours, ref) for c in cols
             if (o[c] != r[c] if c in ("format",) else abs(float(o[c]) - float(r[c])) > 1e-9)]
    expect("stats vs seqkit", len(files) * len(cols), wrong)
    # seqkit prints Q20/Q30 as whole percents here, so count those directly.
    wrong = [(o["file"][-6:], q, o[f"Q{q}(%)"]) for o in ours[1:] for q in (20, 30)
             if abs(float(o[f"Q{q}(%)"]) - 100 * sum(ord(c) - 33 >= q for c in quals) / len(quals)) > .0051]
    expect("Q20 and Q30 vs direct count", 4, wrong)

    # reverse complement and translation against Biopython
    recs = {f"s{i}": pick("ACGTRYSWKMBDHVNacgt", rng.randint(1, 400)) for i in range(400)}
    fasta(p("n.fa"), recs.items())
    got = read_fasta(run(gyrase, "revcomp", p("n.fa")))
    expect("revcomp vs Biopython", len(recs), [k for k, s in recs.items() if got[k] != str(Seq(s).reverse_complement())])
    got = read_fasta(run(gyrase, "translate", "-f", "6", p("n.fa")))
    wrong = []
    for k, s in recs.items():
        for label, strand in (("", s), ("-", str(Seq(s).reverse_complement()))):
            for f in range(3):
                sub = strand[f:]
                want = str(Seq(sub[:len(sub) // 3 * 3]).translate())
                if got[f"{k}_frame={label}{f + 1}"] != want: wrong.append((k, label, f, got[f"{k}_frame={label}{f + 1}"][:30], want[:30]))
    expect("six-frame translation vs Biopython", 6 * len(recs), wrong)

    codons = "".join(a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG")
    fasta(p("codons.fa"), [("x", codons)] + [(codons[i:i + 3], codons[i:i + 3] + "GCC") for i in range(0, 192, 3)])
    wrong, tables = [], [*range(1, 7), *range(9, 17), *range(21, 34)]
    for number in tables:
        code = CodonTable.unambiguous_dna_by_id[number]
        got = read_fasta(run(gyrase, "translate", "-T", str(number), p("codons.fa")))
        first = read_fasta(run(gyrase, "translate", "-T", str(number), "--genes", p("codons.fa")))
        letter = {x: code.forward_table.get(x, "*") for x in first if x != "x"}
        want = "".join(letter[codons[i:i + 3]] for i in range(0, 192, 3))
        if got["x"] != want or any(first[x] != ("M" if x in code.start_codons else letter[x]) + "A" for x in letter): wrong.append((number, got["x"], want))
    expect("every genetic code of NCBI, with its start codons, vs Biopython", len(tables), wrong)

    # k-mers against a direct count, on mostly clean DNA with repeats and a few Ns
    unit = pick("ACGT", 300)
    recs = {f"k{i}": pick("ACGT", 200) + unit[rng.randint(0, 99):] + pick("ACGTacgtNR", 40) for i in range(300)}
    fasta(p("n.fa"), recs.items())
    for k in (1, 4, 11, 31):
        want = collections.Counter()
        for s in recs.values():
            s = s.upper()
            for i in range(len(s) - k + 1):
                w = s[i:i + k]
                if set(w) <= set("ACGT"): want[min(w, str(Seq(w).reverse_complement()))] += 1
        rows = [l.split("\t") for l in run(gyrase, "kmers", "-k", str(k), p("n.fa")).splitlines()]
        ok = {a: int(b) for a, b in rows} == dict(want) and rows == sorted(rows, key=lambda r: (-int(r[1]), r[0]))
        expect(f"{k}-mers vs direct count ({len(want)} distinct)", 1, [] if ok else [k])

    # alignment against Biopython, and each CIGAR re-scored on its own
    blosum = substitution_matrices.load("BLOSUM62")
    for kind, alphabet, go, ge in (("protein", AA, 11, 1), ("dna", "ACGT", 5, 2)):
        al = PairwiseAligner()
        if kind == "protein":
            al.substitution_matrix = blosum
            pair = lambda a, b: int(blosum[a][b])
        else:
            al.match_score, al.mismatch_score = 2, -3
            pair = lambda a, b: 2 if a == b else -3
        al.open_gap_score, al.extend_gap_score = -(go + ge), -ge
        for mode in ("local", "global"):
            al.mode, wrong, n = mode, [], 0
            for case in range(5):
                q = pick(alphabet, rng.randint(1, 250))
                ts = {f"t{i}": mutate(q, alphabet) if i % 3 else pick(alphabet, rng.randint(1, 250)) for i in range(60)}
                fasta(p("q.fa"), [("q", q)]); fasta(p("t.fa"), ts.items())
                flags = (["--global"] if mode == "global" else []) + (["--dna"] if kind == "dna" else [])
                for line in run(gyrase, "align", *flags, p("q.fa"), p("t.fa")).splitlines()[1:]:
                    row = line.split("\t"); n += 1
                    want = round(al.score(q, ts[row[1]]))
                    mine = rescore(row, q, ts[row[1]], pair, go, ge)
                    if not int(row[2]) == want == mine: wrong.append((q, ts[row[1]], row[2], want, mine))
            expect(f"{mode} {kind} alignment vs Biopython", n, wrong)

    # library search against Biopython: unrelated, related, repeated, odd and very long sequences
    al = PairwiseAligner()
    al.substitution_matrix, al.mode, al.open_gap_score, al.extend_gap_score = blosum, "local", -12, -1
    qs = {f"q{i}": pick(AA, n) for i, n in enumerate((1, 2, 15, 16, 17, 60, 350, 900))}
    qs["odd"], qs["w"] = "MKBZXUO*jwWCHK-LL", "W" * 6000
    ts = {}
    for i in range(700):
        k = rng.choice(list(qs)[:9])
        s = qs[k]
        for _ in range(rng.randint(0, 12)): s = mutate(s, AA)
        ts[f"t{i}"] = pick(AA + "BZXU*", rng.randint(1, 500)) if i % 2 else pick(AA, rng.randint(0, 40)) + s
    ts.update({f"w{n}": "W" * n for n in (1, 22, 23, 24, 25, 2978, 2979, 5957, 5958, 6000)}, empty="")
    fasta(p("q.fa"), qs.items()); fasta(p("t.fa"), ts.items())
    clean = lambda s: "".join(c if c in blosum.alphabet else "X" for c in s.upper())
    total, order, wrong = sum(map(len, ts.values())), {k: i for i, k in enumerate(ts)}, []
    out = run(gyrase, "search", "-n", "0", p("q.fa"), p("t.fa"))
    rows = [l.split("\t") for l in out.splitlines()[1:]]
    for q, t, score, bits, e in rows:
        want = round(al.score(clean(qs[q]), clean(ts[t]))) if ts[t] else 0
        if int(score) != want: wrong.append((q, t, score, want)); continue
        if abs(float(bits) - (.267 * want - math.log(.041)) / math.log(2)) > .051: wrong.append((q, t, bits))
        chance = evalue(want, len(qs[q]), len(ts[t]), total)
        unit = next(u for top, u in ((9e-4, chance * .01), (.1, .001), (1, .01), (10, .1), (math.inf, 1)) if chance < top)   # the last digit printed
        if abs(float(e) - chance) > .51 * unit and chance > 1e-180: wrong.append((q, t, e, chance))
    expect(f"search vs Biopython ({sum(int(r[2]) > 254 for r in rows)} over 254, {sum(int(r[2]) > 65534 for r in rows)} over 65,534)", len(qs) * len(ts), wrong)
    ranked = sorted(rows, key=lambda r: (list(qs).index(r[0]), -int(r[2]), order[r[1]]))
    top = [r for q in qs for r in [r for r in ranked if r[0] == q][:7]]
    same = [run(gyrase, "search", "-n", "0", "-t", t, p("q.fa"), p("t.fa")) == out for t in ("1", "3", "16")]
    few = [l.split("\t") for l in run(gyrase, "search", "-n", "7", p("q.fa"), p("t.fa")).splitlines()[1:]]
    expect("search order, ties, -n and thread counts", 5, [n for n, ok in enumerate([ranked == rows, few == top, *same]) if not ok])

    run(gyrase, "index", p("t.fa"), p("t.gyr"))
    forms = ([], ["-n", "3"], ["-a"], ["-b", "-n", "0"], ["--view", "-e", "1e-5"], ["--cpu", "-a", "-n", "25"])
    expect("search in a prepared library vs in FASTA", len(forms),
           [f for f in forms if run(gyrase, "search", *f, p("q.fa"), p("t.gyr")) != run(gyrase, "search", *f, p("q.fa"), p("t.fa"))])
    # Every alignment that is printed has to be worth its score.
    wrong, hits = [], [l.split("\t") for l in run(gyrase, "search", "-a", "-n", "40", p("q.fa"), p("t.fa")).splitlines()[1:]]
    for q, t, score, _, _, _, _, a, b, c, d2, cigar in hits:
        if int(score) == 0: continue
        row = [0, 0, 0, 0, int(a) - 1, b, int(c) - 1, d2, cigar]
        if rescore(row, clean(qs[q]), clean(ts[t]), lambda a, b: int(blosum[a][b]), 11, 1) != int(score): wrong.append((q, t, score, cigar))
    expect("search alignments, each scored again from its CIGAR", len(hits), wrong)

    if sys.platform == "darwin":
        same = [run(gyrase, "search", "--gpu", "-n", n, p("q.fa"), p("t.fa")) for n in ("0", "7")]
        expect("search on the GPU vs the processor", 2, [n for n, ok in enumerate([same[0] == out, few == [l.split("\t") for l in same[1].splitlines()[1:]]]) if not ok])

    # a file big enough to be read in pieces, against the same bytes through a pipe, which is read in order
    fasta(p("few.fa"), [("q", pick(AA, 40))])
    with open(p("big.fa"), "w", newline="") as f:
        for i in range(9000):
            seq = pick(AA, 6_000_000 if i == 4000 else rng.choice((0, 1, 60, 61, 1500)))
            width, end = rng.choice((60, 80, 10**9)), rng.choice(("\n", "\r\n", "\n\n"))
            f.write(f">b{i} >not a record{end}" + "".join(seq[k:k + width] + end for k in range(0, len(seq), width)))
    piped = subprocess.run([gyrase, "search", "-n", "0", p("few.fa"), "-"], stdin=open(p("big.fa")), check=True, capture_output=True, text=True).stdout
    expect(f"a {os.path.getsize(p('big.fa')) >> 20} MB library read in pieces vs in order", 9000, [] if piped == run(gyrase, "search", "-n", "0", p("few.fa"), p("big.fa")) and piped.count("\n") == 9001 else ["output differs"])

    # the alignment filter against its definition in exact fractions, and against trimAl if there is one
    trimal, wrong, other, n, ties = sys.argv[3] if len(sys.argv) > 3 else None, [], [], 0, 0
    for case in range(300):
        letters, unknown = ("ACGT", "N") if case % 2 else (AA, "X")
        rows, width = rng.choice((1, 2, 3, 9, 26, 60, 300)), rng.choice((1, 15, 16, 17, 80, 250))
        full = [rng.random() for _ in range(width)]
        seqs = ["".join("-" if rng.random() < f * (.2 + 1.1 * i / rows) else unknown if rng.random() < .08 else rng.choice(letters)
                        for f in full) for i in range(rows)]
        share, percent = rng.choice(("0", "0.3", "0.55", "0.6", "0.75", "1")), rng.choice(("0", "25", "50", "60", "80", "100"))
        fasta(p("a.fa"), [(f"s{i}", s) for i, s in enumerate(seqs)])
        got = read_fasta(run(gyrase, "prune", "-r", share, "-s", percent, "-t", rng.choice("0137"), p("a.fa")))
        # trimAl guesses DNA or protein its own way; so does gyrase, by the share of A, C, G, T, U and N
        text = "".join(seqs).replace("-", "")
        what = "N" if sum(map(text.count, "ACGTUN")) * 10 > len(text) * 7 else "X"
        kinds = [["-" if c == "-" else "?" if c == what else "A" for c in s] for s in seqs]
        counts = [collections.Counter(col) for col in zip(*kinds)]
        stay = [i for i, k in enumerate(kinds) if set(k) != {"-"} and
                sum(counts[j][c] - 1 >= Fraction(share) * (rows - 1) for j, c in enumerate(k)) * 100 >= int(percent) * width]
        cols = [j for j in range(width) if any(seqs[i][j] != "-" for i in stay)]
        want = {f"s{i}": "".join(seqs[i][j] for j in cols) for i in stay}
        if got != want: wrong.append((case, rows, width, share, percent))
        # trimAl keeps the share as a 32-bit number, so it can miss by one where the share is met exactly
        if (Fraction(share) * (rows - 1)).denominator == 1 and share not in ("0", "0.75", "1"): ties += 1
        elif trimal:
            n += 1
            if read_fasta(run(trimal, "-in", p("a.fa"), "-resoverlap", share, "-seqoverlap", percent, "-fasta")) != want: other.append((case, rows, width, share, percent))
    expect("alignment filter vs its definition", 300, wrong)
    if trimal: expect(f"alignment filter vs trimAl ({ties} exact ties left out)", n, other)

    # protein properties against Biopython
    prots = {f"p{i}": pick(AA, rng.randint(2, 600)) for i in range(500)}
    fasta(p("p.fa"), prots.items())
    wrong = []
    for r in table(run(gyrase, "protein", p("p.fa"))):
        a = ProteinAnalysis(prots[r["id"]])
        e = a.molar_extinction_coefficient()
        # Biopython never reports a pI below 4.05, so test the definition: no net charge at the pI.
        ph = float(r["pI"])
        if not a.charge_at_pH(ph - .001) > 0 > a.charge_at_pH(ph + .001): wrong.append((r["id"], "pI", ph))
        for col, want, tol in (("mass", a.molecular_weight(), .0051),
                               ("charge_pH7", a.charge_at_pH(7.0), .00051), ("gravy", a.gravy(), .000051),
                               ("e280_reduced", e[0], 0), ("e280_disulfide", e[1], 0)):
            if abs(float(r[col]) - want) > tol: wrong.append((r["id"], len(prots[r["id"]]), col, r[col], want))
    expect("protein properties vs Biopython", 6 * len(prots), wrong)

sys.exit(1 if bad else 0)
