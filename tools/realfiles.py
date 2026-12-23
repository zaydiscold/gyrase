"""Run gyrase on files that researchers really use, and compare with what the people who published them say.

usage: python realfiles.py GYRASE [FOLDER]

Downloads about 15 MB from UniProt, NCBI, the PDB, Pfam, Rfam, Biopython and UMI-tools into FOLDER (kept, and used again
next time) or into a temporary one. Needs curl, and Python 3.12 with requirements.txt.
"""
import gzip, io, os, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from Bio import AlignIO, SeqIO
import pysam

gyrase = os.path.abspath(sys.argv[1])
NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db="
ECOLI = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_"
SELENO = "https://rest.uniprot.org/uniprotkb/stream?query=(organism_id:9606)+AND+(keyword:KW-0712)+AND+(reviewed:true)&format="
PFAM = "https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/%s/?annotation=alignment:seed"
BIOPYTHON = "https://raw.githubusercontent.com/biopython/biopython/master/Tests/"
UMI = "https://raw.githubusercontent.com/CGATOxford/UMI-tools/master/tests/"
FILES = {
    "seleno.fa": SELENO + "fasta", "seleno.tsv": SELENO + "tsv&fields=accession,mass",
    "ecoli_genes.fna.gz": ECOLI + "cds_from_genomic.fna.gz", "ecoli.faa.gz": ECOLI + "protein.faa.gz",
    "mito_genes.fna": NCBI + "nuccore&id=NC_012920.1&rettype=fasta_cds_na", "mito.faa": NCBI + "nuccore&id=NC_012920.1&rettype=fasta_cds_aa",
    "covid_genes.fna": NCBI + "nuccore&id=NC_045512.2&rettype=fasta_cds_na", "covid.faa": NCBI + "nuccore&id=NC_045512.2&rettype=fasta_cds_aa",
    "hemoglobin.gp": NCBI + "protein&id=NP_000508.1&rettype=gp",
    "globin.sto": PFAM % "PF00042", "kinase.sto": PFAM % "PF00069", "trna.sto": "https://rfam.org/family/RF00005/alignment/stockholm",
    **{f"{x}.fa": f"https://www.rcsb.org/fasta/entry/{x}" for x in ("1N8Z", "6WAQ", "7K8M", "1AO7")},
    **{x.split("/")[1]: BIOPYTHON + x for x in (
        "Phylip/horses.phy", "Phylip/reference_dna.phy", "Phylip/interlaced.phy", "Nexus/test_Nexus_input.nex", "Clustalw/protein.aln",
        "Clustalw/opuntia.aln", "Clustalw/hedgehog.aln", "Clustalw/promals3d.aln", "Stockholm/rfam1.seed.txt", "Stockholm/simple.sth")},
    **{x: UMI + x for x in (
        "chr19.bam", "chr19_sep.bam", "paired.bam", "paired_ignore_tlen_tag.sam", "single_unique_py3.sam", "single_perc_py3.sam",
        "single_cluster_py3.sam", "single_adj_py3.sam", "single_dir_py3.sam", "single_sep_py3.sam")},
}
bad = 0


def fetch(item):
    path = f"{folder}/{item[0]}"
    if os.path.exists(path): return
    p = subprocess.run(["curl", "-fsSL", "--globoff", "--retry", "4", "--retry-all-errors", "--max-time", "90", "-o", path + ".part", item[1]], capture_output=True, text=True)
    if p.returncode: sys.exit(f"cannot download {item[1]}: {p.stderr.strip()}")
    os.replace(path + ".part", path)


def run(*cmd, given=None):
    p = subprocess.run([gyrase, *map(str, cmd)], input=given, capture_output=True, text=True)
    if p.returncode: print("     ", " ".join(map(str, cmd)), p.stderr.strip())
    return p.stdout


def expect(name, n, wrong):
    global bad
    bad += bool(wrong) or not n
    print(f"{'ok  ' if n and not wrong else 'FAIL'} {name}: {n - len(wrong)}/{n}")
    for w in wrong[:3]: print("     ", w)


def records(text): return [(h, s.replace("\n", "")) for h, _, s in (x.partition("\n") for x in text.split(">")[1:])]


def at(name): return f"{folder}/{name}"


def text(name):
    with open(at(name), "rb") as f: data = f.read()
    return (gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data).decode()


def genes(name, dna, protein, table):
    """The proteins that NCBI lists next to the genes. A U (selenocysteine) is written as a stop in the DNA."""
    named = re.compile(r"protein_id=([^\]]+)")
    want = {(m[1] if (m := named.search(h)) else h.split()[0]): s for h, s in records(text(protein))}
    wrong, n = [], 0
    for head, got in records(run("translate", "--genes", "--table", table, at(dna))):
        key = named.search(head)
        if not key or key[1] not in want: continue
        n += 1
        if got.removesuffix("*") != want[key[1]].replace("U", "*"): wrong.append((key[1], got[:30], want[key[1]][:30]))
    expect(name, n, wrong)


def selenoproteins():
    mass = dict(line.split("\t") for line in text("seleno.tsv").splitlines()[1:])
    rows = [(x[0], float(x[2]), float(mass[x[0].split("|")[1]].replace(",", ""))) for x in (x.split("\t") for x in run("protein", at("seleno.fa")).splitlines()[1:])]
    # UniProt rounds to whole numbers, and its masses of the amino acids differ from Biopython's in the fifth digit.
    expect("human selenoproteins, mass vs UniProt", len(rows), [r for r in rows if abs(r[1] - r[2]) > .5 + r[1] / 50000])
    hits = [x.split("\t") for x in run("search", "--top", 1, "--align", at("seleno.fa"), at("seleno.fa")).splitlines()[1:]]
    expect("human selenoproteins, each finds itself, 100% identical", len(hits), [h[:6] for h in hits if h[0] != h[1] or float(h[5]) != 100])


def pasted():
    letters = text("hemoglobin.gp").partition("ORIGIN")[2].partition("//")[0].partition("\n")[2]
    want = str(SeqIO.read(at("hemoglobin.gp"), "genbank").seq)
    got = run("trim", "--method", "none", "--width", 0, "-", given=">x\n" + letters).split("\n")[1]
    row = run("protein", "-", given=">x\n" + letters).splitlines()[1].split("\t")
    expect("letters pasted from a GenBank page, with its position numbers", 1, [] if got.upper() == want and int(row[1]) == len(want) else [(got, want, row)])


def alignments():
    kinds = {"phy": "phylip", "nex": "nexus", "aln": "clustal", "sth": "stockholm", "sto": "stockholm", "txt": "stockholm"}
    wrong, names = [], [x for x in FILES if x.split(".")[-1] in kinds]
    for name in names:
        rows = [str(r.seq).upper().replace(".", "-") for r in next(AlignIO.parse(io.StringIO(text(name)), kinds[name.split(".")[-1]]))]
        keep = [i for i, column in enumerate(zip(*rows)) if set(column) != {"-"}]
        got = [s.upper().replace(".", "-") for _, s in records(run("trim", "--method", "none", "--width", 0, at(name)))]
        if got != ["".join(r[i] for i in keep) for r in rows]: wrong.append((name, len(got), len(rows)))
    expect("alignments in four formats, read as Biopython reads them", len(names), wrong)


def antibodies():
    """Herceptin, a llama nanobody, an antibody against SARS-CoV-2 and a T cell receptor: the chains and their third loops."""
    want = {
        "1N8Z": {("H", "SRWGGDGFYAMDY"), ("K", "QQHYTTPPT")}, "6WAQ": {("H", "AAAGLGTVVSEWDYDYDY")},
        "7K8M": {("H", "ARDYGDYYFDY"), ("K", "QQYGSSPRT")}, "1AO7": {("A", "AVTTDSWGKLQ"), ("B", "ASRPGLAGGRPEQY")}}
    rows = {x: [row.split("\t") for row in run("antibody", at(x + ".fa")).splitlines()[1:]] for x in want}
    got = {x: {(r[1], r[7]) for r in rows[x] if r[1] != "-"} for x in want}
    expect("antibodies and a T cell receptor from the PDB", len(want), [(x, got[x], want[x]) for x in want if got[x] != want[x]])


def barcodes():
    """The mouse reads that UMI-tools tests itself with, and the answers it keeps with them."""
    wrong = []
    cases = [("chr19.bam", "unique", "single_unique"), ("chr19.bam", "percentile", "single_perc"), ("chr19.bam", "cluster", "single_cluster"),
        ("chr19.bam", "adjacency", "single_adj"), ("chr19.bam", "directional", "single_dir"), ("chr19_sep.bam", "directional", "single_sep"), ("paired.bam", "directional", "")]
    for file, method, name in cases:
        extra = ["--umi-separator", ":"] if "sep" in file else ["--paired", "--ignore-tlen"] if file == "paired.bam" else []
        out = f"{scratch}/out.bam"
        run("dedup", "-I", at(file), "-S", out, "--method", method, "--random-seed", 123456789, *extra)
        with pysam.AlignmentFile(out) as f: got = sorted(r.to_string() for r in f)
        with open(at(f"{name}_py3.sam" if name else "paired_ignore_tlen_tag.sam")) as f: want = sorted(x.rstrip("\n") for x in f if x[0] != "@")
        if got != want: wrong.append((file, method, len(got), len(want), [x[:80] for x in set(got) ^ set(want)][:2]))
    expect("mouse reads of UMI-tools, the same reads kept", len(cases), wrong)


with tempfile.TemporaryDirectory() as scratch:
    folder = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else scratch
    os.makedirs(folder, exist_ok=True)
    with ThreadPoolExecutor(4) as pool: list(pool.map(fetch, FILES.items()))
    genes("E. coli genes vs NCBI's proteins", "ecoli_genes.fna.gz", "ecoli.faa.gz", 11)
    genes("human mitochondrial genes vs NCBI's proteins", "mito_genes.fna", "mito.faa", 2)
    genes("SARS-CoV-2 genes vs NCBI's proteins", "covid_genes.fna", "covid.faa", 1)
    selenoproteins()
    pasted()
    alignments()
    antibodies()
    barcodes()
sys.exit(1 if bad else 0)
