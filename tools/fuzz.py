"""Give every command broken, empty, odd and hostile files. It has to answer or refuse with a message, never crash or hang.

usage: python fuzz.py GYRASE [ROUNDS] [SEED]

Half of what goes in is a well-formed file with a few bytes changed, cut out, doubled or added. Needs no packages.
"""
import collections, gzip, os, random, struct, subprocess, sys, tempfile, zlib
from concurrent.futures import ThreadPoolExecutor

gyrase = os.path.abspath(sys.argv[1])
rounds = int(sys.argv[2]) if len(sys.argv) > 2 else 1500
rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
AA = "ACDEFGHIKLMNPQRSTVWY"
HEAVY = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
SCRAPS = [b">", b"\n", b"\r", b"\0", b" ", b"-", b"*", b"@", b"\xff\xfe", b"\n\n\n", b";", b"'", b"[", b"//", b"9" * 25]
WORDS = [b"\xff" * 4, b"\0" * 4, b"\xff\xff\xff\x7f", b"\0\0\0\x80"]


def pick(*of): return rng.choice(of)
def letters(alphabet, n): return "".join(rng.choices(alphabet, k=n))
def maybe(data): return damage(data) if rng.random() < .35 else data


def damage(data):
    data = bytearray(data)
    for _ in range(pick(1, 1, 2, 5, 30)):
        if not data: break
        i = rng.randrange(len(data))
        match rng.randrange(7):
            case 0: data[i] = rng.randrange(256)
            case 1: del data[i:i + pick(1, 5, 200)]
            case 2: data[i:i] = pick(*SCRAPS)
            case 3: del data[i:]
            case 4: j = rng.randrange(len(data)); data[i:i] = data[j:j + 50]
            case 5: data[i] ^= 1 << rng.randrange(8)
            case 6: data[i:i + 4] = pick(*WORDS)
    return bytes(data)


def fasta(rows): return "".join(f">{n}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n" for n, s in rows).encode()


def fastq(n):
    reads = [letters("ACGTN", rng.randrange(60)) for _ in range(n)]
    return "".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(reads)).encode()


def aligned(rows, width):
    base = letters(AA, width)
    return [(f"s{i}", "".join("-" if rng.random() < .2 else c if rng.random() < .7 else rng.choice(AA) for c in base)) for i in range(rows)]


def layout(rows, kind):
    width = len(rows[0][1])
    plain = "".join(f"{n}  {s}\n" for n, s in rows)
    if kind == "phylip": return f"{len(rows)} {width}\n{plain}".encode()
    if kind == "stockholm": return f"# STOCKHOLM 1.0\n{plain}//\n".encode()
    if kind == "clustal": return ("CLUSTAL W\n\n" + "\n".join("".join(f"{n}  {s[i:i + 60]}\n" for n, s in rows) + "    ** :.\n" for i in range(0, width, 60))).encode()
    if kind == "nexus": return f"#NEXUS\nbegin data;\ndimensions ntax={len(rows)} nchar={width};\nformat datatype=protein gap=-;\nmatrix\n{plain};\nend;\n".encode()
    return fasta(rows)


def bam(reads, paired, umi, before, mark):
    """A small BAM file, before compression."""
    head = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100000\n@SQ\tSN:c2\tLN:100000\n"
    out = b"BAM\1" + struct.pack("<I", len(head)) + head + struct.pack("<I", 2) + b"".join(struct.pack("<I", 3) + c + struct.pack("<I", 100000) for c in (b"c1\0", b"c2\0"))
    records = []
    for k in range(reads):
        chromosome, place, code = rng.randint(0, 1), rng.randint(0, 40) * 7, letters("ACGT", umi)
        if mark: code = code[:umi // 2] + mark + code[umi // 2 + 1:]
        name = f"r{k}{before}{code}".encode() + b"\0"
        cigar = pick([(20, 0)], [(3, 4), (17, 0)], [(16, 0), (4, 4)], [(5, 0), (2, 1), (9, 0), (100, 3), (4, 0)])
        flag, mate, there, length = pick(0, 16), -1, -1, 0
        if paired: flag, mate, there, length = flag | pick(65, 129, 73), chromosome, place + 30, pick(50, 60)
        body = struct.pack("<iiBBHHHIiii", chromosome, place, len(name), pick(0, 30, 60), 4680, len(cigar), flag, 20, mate, there, length)
        body += name + b"".join(struct.pack("<I", n << 4 | op) for n, op in cigar) + bytes(10) + bytes([30] * 20)
        records.append((chromosome, place, struct.pack("<I", len(body)) + body))
    return out + b"".join(r[2] for r in sorted(records, key=lambda r: r[:2]))


def bgzf(data, whole):
    """The compression of BAM files: gzip in blocks that say how long they are."""
    out = b""
    for i in [*range(0, len(data), 60000)] + ([len(data)] if whole else []):
        part, z = data[i:i + 60000], zlib.compressobj(1, zlib.DEFLATED, -15)
        body = z.compress(part) + z.flush()
        out += b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(body) + 25) + body + struct.pack("<II", zlib.crc32(part), len(part))
    return out


def job(folder):
    """Writes the files of one run and gives its arguments."""
    def put(name, data):
        if rng.random() < .1: data = maybe(gzip.compress(data, 1))
        with open(f"{folder}/{name}", "wb") as f: f.write(data)
        return f"{folder}/{name}"
    dna = [(f"d{i} x", letters(pick("ACGT", "ACGTNRYacgtu", "ACGU"), pick(0, 1, 2, 3, 50, 400))) for i in range(rng.randint(0, 6))]
    proteins = [(f"p{i}", letters(pick(AA, AA + "BZX*UOJ", AA.lower(), "W"), pick(0, 1, 5, 31, 150, 600))) for i in range(rng.randint(0, 20))]
    threads = pick([], ["-t", pick("0", "1", "3", "100000")])
    missing = f"{folder}/no/such/folder"
    command = pick("stats", "revcomp", "translate", "kmers", "align", "search", "index", "all-pairs", "protein", "antibody", "dedup", "prune", "trim", "trim")
    match command:
        case "stats": rest = [put("a", maybe(fastq(9))), put("b", maybe(fasta(dna)))]
        case "revcomp": rest = ["-w", pick("0", "1", "60", str(2**63)), put("a", maybe(pick(fastq(9), fasta(dna))))]
        case "translate": rest = [*pick(["-f", pick("0", "1", "2", "3", "6", "7")], ["-T", pick("0", "2", "7", "11", "33", "34")], ["--genes"]), put("a", maybe(pick(fastq(9), fasta(dna))))]
        case "kmers": rest = ["-k", pick("0", "1", "2", "21", "31", "32"), "-n", pick("0", "3"), put("a", maybe(fasta(dna)))]
        case "align": rest = [*pick([], ["--global"], ["--dna"]), put("a", maybe(fasta(proteins))), put("b", maybe(fasta(proteins)))]
        case "protein": rest = [put("a", maybe(fasta(proteins)))]
        case "all-pairs": rest = [*threads, *pick([], ["--matrix"], ["--dna"], ["--at-least", pick("0", "50", "100", "100.0000001", "-1", "nan", "")]), put("a", maybe(fasta(pick(proteins, dna))))]
        case "index": rest = [put("a", maybe(fasta(proteins))), pick(f"{folder}/out.gyr", missing, folder, "-", "/dev/null")]
        case "search":
            library = put("library", maybe(fasta(proteins)))
            if rng.random() < .5 and not subprocess.run([gyrase, "index", library, f"{folder}/whole"], capture_output=True).returncode:
                with open(f"{folder}/whole", "rb") as f: library = put("prepared", maybe(f.read()))
            limits = pick([], ["--cpu"], ["--gpu"], ["-e", pick("0", "1e-300", "inf", "nan", "-1")], ["--view"], ["-a"], ["-b"])
            rest = [*threads, "-n", pick("0", "1", "5", str(2**63)), *limits, put("query", maybe(fasta(proteins[:3]))), library]
        case "antibody":
            chain = pick(HEAVY, HEAVY * 3, "M" + HEAVY[:rng.randrange(1, 120)], HEAVY[rng.randrange(100):], HEAVY.lower(), "X" * 50 + HEAVY + "X" * 600, letters(AA, rng.randrange(200)))
            rest = [*threads, "-s", pick("imgt", "chothia", "kabat", "martin", "aho", "all"), *pick([], ["-l"], ["--germline"]), put("a", maybe(fasta([("a", chain), ("b", letters(AA, 40) + chain)])))]
        case "dedup":
            paired, before = rng.random() < .5, pick("_", "_", ":")
            data = maybe(bam(rng.randint(0, 300), paired, pick(1, 6, 12, 21, 22), before, pick("", "", "+", "_")))
            with open(f"{folder}/a.bam", "wb") as f: f.write(maybe(bgzf(data, rng.random() < .9)))
            out = pick(*[f"{folder}/out.bam"] * 12, f"{folder}/a.bam", f"{missing}/out.bam", "-", "/dev/null")
            method = pick("directional", "unique", "percentile", "adjacency", "cluster")
            rest = ["-I", f"{folder}/a.bam", "-S", out, *threads, "--umi-separator", before, "--method", method, *(pick(["--paired"], ["--paired", "--ignore-tlen"]) if paired else []), *pick([], ["--output-stats", f"{folder}/tables"])]
        case _:
            rows = aligned(rng.randint(1, 12), pick(1, 2, 7, 64, 65, 130))
            file = put("a", maybe(layout(rows, pick("fasta", "phylip", "stockholm", "clustal", "nexus"))))
            to = pick([], ["--to", pick("fasta", "phylip", "clustal", "nexus", "stockholm")])
            if command == "prune": rest = [*threads, *to, "-r", pick("0", ".5", "1", "nan", "2"), "-s", pick("0", "50", "100", "-1"), file]
            else:
                genes = fasta([(n, "".join("ATG" for c in s if c != "-")) for n, s in rows])
                how = pick([], ["-m", pick("smart-gap", "gappy", "gappyout", "strict", "strictplus", "automated1", "nogaps", "none", "kpi", "kpic-gappy")], ["-p", pick("0", ".5", "1")], ["-a", pick("0", ".01", "1")])
                more = pick([], ["-k", pick("0", "50", "100")], ["--run", pick("0", "1", "3", str(2**63))], ["--ends"], ["--report", pick(f"{folder}/report", file, folder)], ["--cds", put("genes", maybe(genes))], ["--letters", pick("dna", "protein")])
                rest = [*threads, *to, *how, *more, file]
    return [command, *rest]


def verdict(arguments):
    try: p = subprocess.run([gyrase, *arguments], capture_output=True, timeout=60, stdin=subprocess.DEVNULL)
    except subprocess.TimeoutExpired: return "hangs", ""
    said = p.stderr.decode("utf-8", "replace").strip()
    if p.returncode == 0: return "answered", said
    if p.returncode == 1 and said.startswith("gyrase: ") or p.returncode == 2 and said.startswith("error: "): return "refused", said
    return f"exit {p.returncode}", said


with tempfile.TemporaryDirectory() as scratch:
    jobs = []
    for k in range(rounds):
        os.mkdir(f"{scratch}/{k}")
        jobs.append(job(f"{scratch}/{k}"))
    with ThreadPoolExecutor(4) as pool: results = list(pool.map(verdict, jobs))
    count = collections.Counter(what for what, _ in results)
    wrong = [(j, *r) for j, r in zip(jobs, results) if r[0] not in ("answered", "refused")]
print(f"{'FAIL' if wrong else 'ok  '} {rounds} odd inputs: " + ", ".join(f"{n} {what}" for what, n in count.most_common()))
for w in wrong[:5]: print("     ", *w)
sys.exit(1 if wrong else 0)
