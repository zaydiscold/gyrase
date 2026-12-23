"""Compare all-pairs, trim, the alignment formats, antibody and dedup with the tools that people use today.

usage: python rivals.py GYRASE [TRIMAL]

Without the trimAl program, pytrimal stands in for it in the methods that look at gaps alone. Its measure of
similarity is not the one of trimAl 1.5.1: of 120 alignments, 52 lost other columns at the same threshold.

Needs Python 3.12 with biopython, pytrimal (trimAl), clipkit, umi_tools and pysam.
"""
import contextlib, io, logging, os, random, subprocess, sys, tempfile, warnings
from types import SimpleNamespace

import pysam, pytrimal
from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment, PairwiseAligner, substitution_matrices
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from clipkit.cli import main as clipkit
from umi_tools import network, sam_methods

gyrase = os.path.abspath(sys.argv[1])
trimal = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else None
warnings.simplefilter("ignore")   # pytrimal warns when nothing is left
logging.getLogger("clipkit").setLevel(logging.ERROR)   # ClipKIT warns about rows of gaps
rng = random.Random(20261222)
AA = "ACDEFGHIKLMNPQRSTVWY"
bad = 0


def run(*cmd, text=None):
    r = subprocess.run([gyrase, *map(str, cmd)], input=text, capture_output=True, text=True)
    return r.stdout if r.returncode == 0 else sys.exit(f"{cmd}: {r.stderr}")


def expect(name, n, wrong):
    global bad
    bad += len(wrong)
    print(f"{'ok  ' if not wrong else 'FAIL'} {name}: {n - len(wrong)}/{n}", flush=True)
    for w in wrong[:3]: print("     ", str(w)[:400])


def pick(alphabet, n): return "".join(rng.choices(alphabet, k=n))


def fasta(rows): return "".join(f">{name}\n{s}\n" for name, s in rows)


def rows_of(text):
    return [(b.partition("\n")[0], b.partition("\n")[2].replace("\n", "")) for b in text.split(">")[1:]]


def related(alphabet, rows, width, gaps, change):
    """Rows of one alignment. How often a letter is missing or differs varies from column to column."""
    first, miss, differ = pick(alphabet, width), [rng.random() * gaps for _ in range(width)], [rng.random() * change for _ in range(width)]
    out = [["-" if rng.random() < miss[c] else rng.choice(alphabet) if rng.random() < differ[c] else first[c] for c in range(width)] for _ in range(rows)]
    for r in out: r[rng.randrange(width)] = rng.choice(alphabet)   # no row of gaps only
    return ["".join(r) for r in out]


def all_pairs():
    for kind, alphabet, matrix in (("protein", AA, "BLOSUM62"), ("DNA", "ACGT", "NUC.4.4")):
        al = PairwiseAligner()
        al.substitution_matrix = substitution_matrices.load(matrix)
        al.open_gap_score, al.extend_gap_score, al.end_gap_score = -10, -.5, 0
        base, wrong, n = pick(alphabet, 60), [], 0
        seqs = [pick(alphabet, rng.choice((1, 2, 15, 16, 17, 40, 130))) for _ in range(35)]
        seqs += ["".join(rng.choice(alphabet) if rng.random() < .3 else c for c in base[rng.randrange(20):]) for _ in range(30)]
        table = run("all-pairs", *(["--dna"] if kind == "DNA" else []), "-", text=fasta((i, s) for i, s in enumerate(seqs)))
        for line in table.splitlines()[1:]:
            a, b, score, same, columns, percent = line.split("\t")
            x = al.align(seqs[int(a)], seqs[int(b)])
            n += 1
            # Equally good alignments can differ in identity, so ours has to be one of them.
            if x.score != float(score) or abs(100 * int(same) / int(columns) - float(percent)) > 1e-6: wrong.append((a, b, score, x.score))
            elif not any((y.counts().identities, y.length) == (int(same), int(columns)) for _, y in zip(range(20000), x)): wrong.append((a, b, same, columns))
        assert n == 65 * 64 // 2
        expect(f"all-pairs, {kind}, vs Biopython", n, wrong)


def formats():
    wrong, n = [], 0
    for case in range(40):
        dna, width = case % 2, rng.choice((1, 5, 49, 50, 51, 60, 61, 200))
        want = [(f"{rng.choice(('s', 'name_', 'A|b.', 'q-'))}{i}", s) for i, s in enumerate(related("ACGT" if dna else AA, rng.randint(2, 9), width, .4, .5))]
        want = [(k, "".join(s[c] for c in range(width) if any(q[c] != "-" for _, q in want))) for k, s in want]
        records = [SeqRecord(Seq(s), id=k, description="", annotations={"molecule_type": "DNA" if dna else "protein"}) for k, s in want]
        for theirs in ("fasta", "phylip", "phylip-relaxed", "phylip-sequential", "clustal", "nexus", "stockholm"):
            f = io.StringIO()
            AlignIO.write(MultipleSeqAlignment(records), f, theirs)
            n += 1
            if rows_of(run("trim", "-m", "none", "-", text=f.getvalue())) != want: wrong.append(("read", theirs, want))
        for theirs, ours in (("fasta",) * 2, ("phylip-relaxed", "phylip"), ("clustal",) * 2, ("nexus",) * 2, ("stockholm",) * 2):
            back = AlignIO.read(io.StringIO(run("trim", "-m", "none", "--to", ours, "-", text=fasta(want))), theirs)
            n += 1
            if [(r.id, str(r.seq)) for r in back] != want: wrong.append(("write", ours, want))
    expect("alignment files read and written vs Biopython", n, wrong)


def trim(d):
    kept = lambda *flags: [line.endswith("keep") for line in (run("trim", *flags, "--report", f"{d}/report", f"{d}/a.fa") and open(f"{d}/report").read().splitlines()[1:])]
    methods = [(("-m", "gappyout"), ["-gappyout"], lambda: pytrimal.AutomaticTrimmer("gappyout")), (("-m", "nogaps"), ["-nogaps"], lambda: pytrimal.AutomaticTrimmer("nogaps")),
               (("-p", "0.613"), ["-gt", "0.613"], lambda: pytrimal.ManualTrimmer(gap_threshold=.613))]
    if trimal: methods += [(("-m", m), [f"-{m}"], None) for m in ("strict", "strictplus", "automated1")] + [(("-a", "0.0317"), ["-st", "0.0317"], None)]
    wrong, n = [], 0
    for case in range(120):
        rows = related(AA, rng.randint(3, 40), rng.randint(20, 300), rng.choice((.3, 1)), rng.choice((.4, 1)))
        names = [f"r{i}" for i in range(len(rows))]
        open(f"{d}/a.fa", "w").write(fasta(zip(names, rows)))
        for flags, theirs, port in methods:
            if trimal:
                r = subprocess.run([trimal, "-in", f"{d}/a.fa", *theirs, "-colnumbering"], capture_output=True, text=True)
                left = {int(c) for c in r.stdout.split("#ColumnsMap")[1].replace(",", " ").split()}
                if "It is empty" in r.stdout + r.stderr: left = set()   # it numbers column 0 when nothing is left
                want = [c in left for c in range(len(rows[0]))]
            else: want = list(port().trim(pytrimal.Alignment(names=[n.encode() for n in names], sequences=rows)).residues_mask)
            n += 1
            if kept("--letters", "protein", *flags) != want: wrong.append((case, flags, rows))
    expect(f"trim vs {'trimAl' if trimal else 'pytrimal'}", n, wrong)
    wrong, n = [], 0
    for case in range(160):
        mode = ("smart-gap", "gappy", "kpi", "kpic", "kpi-gappy", "kpic-gappy", "kpi-smart-gap", "kpic-smart-gap")[case % 8]
        alphabet, kind = rng.choice((("ACGT", "dna"), ("ACGTRYN", "dna"), ("ACGU", "dna"), (AA, "protein"), (AA + "BZXJ*", "protein")))
        rows = related(alphabet, rng.randint(4, 14), rng.randint(10, 80), rng.choice((.3, 1)), 1)
        open(f"{d}/a.fa", "w").write(fasta((f"r{i}", s) for i, s in enumerate(rows)))
        if os.path.exists(f"{d}/c.log"): os.remove(f"{d}/c.log")
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()): clipkit([f"{d}/a.fa", "-q", "-l", "-s", "aa" if kind == "protein" else "nt", "-m", mode, "-o", f"{d}/c"])
        want = [line.split()[1] == "keep" for line in open(f"{d}/c.log")]
        n += 1
        if kept("--letters", kind, "-m", mode) != want: wrong.append((mode, rows))
    expect("trim vs ClipKIT", n, wrong)


def antibody():
    known = [line.rstrip("\n").split("\t") for line in open(os.path.join(os.path.dirname(__file__), "anarci.tsv")) if line[0] != "#"]
    got = {name: [] for name, *_ in known}
    for line in run("antibody", "-", text=fasta((k[0], k[1]) for k in known)).splitlines()[1:]:
        c = line.split("\t")
        if c[1] != "-": got[c[0]].append(f"{c[1]} {c[2]} {c[3]} {c[9]}")
    expect("antibody domains and numbering vs ANARCI", len(known), [k[0] for k in known if got[k[0]] != k[2:]])


def dedup(d):
    wrong, n = [], 0
    methods = ("directional", "unique", "percentile", "adjacency", "cluster")
    for case in range(300):
        method, length = methods[case % 5], rng.choice((1, 4, 10, 21))
        # One barcode or two, written as UMI-tools, bcl2fastq and fastp do. The mark between two is never misread.
        before, mark = rng.choice(("_ ", "_+", ": ", ":_", ":+", ":-"))
        half = length // 2 if mark != " " and length > 1 else None
        with pysam.AlignmentFile(f"{d}/in.bam", "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c", "LN": 10**6}]}) as f:
            for group in range(rng.randint(1, 7)):
                codes = [pick("ACGNT", length)]
                if half: codes = [codes[0][:half] + mark + codes[0][half + 1:]]
                for k in range(rng.randint(1, rng.choice((45, 45, 45, 400)))):
                    code, at = rng.choice(codes), rng.randrange(length)
                    codes.append(code if at == half else code[:at] + rng.choice("ACGNT") + code[at + 1:])
                    r = pysam.AlignedSegment()
                    r.query_name, r.flag, r.reference_id, r.reference_start = f"{group}:{k}{before}{codes[-1]}", 16 * (group % 2), 0, 1000 * group + 20
                    r.mapping_quality, r.cigarstring, r.query_sequence = rng.choice((1, 10, 10, 60, 60)), "12M", "A" * 12
                    f.write(r)
        options = SimpleNamespace(
            method=method, get_umi_method="read_id", umi_sep=before, soft_clip_threshold=4, mapping_quality=0, subset=None, detection_method=None,
            **dict.fromkeys(("per_cell", "paired", "ignore_umi", "per_gene", "whole_contig", "read_length", "spliced", "ignore_tlen", "filter_umi"), False))
        random.seed(case + 1)
        choose, want = network.ReadDeduplicator(options), []
        with pysam.AlignmentFile(f"{d}/in.bam") as f:
            for bundle, _, _ in sam_methods.get_bundles(options)(f): want += [r.to_string() for r in choose(bundle, 1)[0]]
        run("dedup", "-I", f"{d}/in.bam", "-S", f"{d}/out.bam", "--random-seed", case + 1, "--method", method, "--umi-separator", before)
        with pysam.AlignmentFile(f"{d}/out.bam") as f: got = [r.to_string() for r in f]
        n += 1
        if got != want: wrong.append((case, method, before, mark, len(got), len(want)))
    expect("dedup, read by read and in order, vs UMI-tools", n, wrong)


with tempfile.TemporaryDirectory() as d:
    all_pairs()
    formats()
    trim(d)
    antibody()
    dedup(d)
sys.exit(1 if bad else 0)
