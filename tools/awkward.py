"""Run awkward files through gyrase, seqkit and Biopython, and show where they differ.

usage: python awkward.py GYRASE SEQKIT
"""
import gzip, os, subprocess, sys, tempfile, zlib, struct
from io import StringIO
from Bio import SeqIO
G, K = sys.argv[1:3]
G, K = os.path.abspath(G), os.path.abspath(K)
temp = tempfile.TemporaryDirectory()
d = temp.name
def bgzf(data, eof=True):
    out = b""
    for i in list(range(0, len(data), 60000)):
        c = zlib.compressobj(6, zlib.DEFLATED, -15); b = c.compress(data[i:i+60000]) + c.flush()
        out += b"\x1f\x8b\x08\x04" + b"\0"*4 + b"\0\xff" + struct.pack("<HBBHH", 6, 66, 67, 2, len(b)+25) + b + struct.pack("<II", zlib.crc32(data[i:i+60000]), len(data[i:i+60000]))
    return out + (bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000") if eof else b"")
fq = b"".join(b"@r%d\nACGTN\n+\nIII#!\n" % i for i in range(20000))
C = {
 "crlf.fa": b">a x\r\nACGT\r\nGG\r\n>b\r\nTT\r\n", "crlf.fq": b"@a\r\nACGT\r\n+\r\nIIII\r\n",
 "old_mac_cr.fa": b">a\rACGT\r>b\rTT\r",
 "no_newline.fa": b">a\nACGT", "no_newline.fq": b"@a\nACGT\n+\nIIII",
 "empty_file.fa": b"", "only_blank.fa": b"\n\n\n",
 "empty_seq.fa": b">a\n>b\nAC\n>c\n", "empty_read.fq": b"@a\n\n+\n\n@b\nAC\n+\nII\n",
 "blank_lines.fa": b"\n\n>a\nAC\n\nGT\n\n>b\nTT\n\n", "blank_end.fq": b"@a\nAC\n+\nII\n\n\n",
 "bom.fa": b"\xef\xbb\xbf>a\nACGT\n", "spaces.fa": b">a\nAC GT\nA A\n", "trailing_space.fa": b">a\nACGT  \nAA\t\n",
 "multiline.fq": b"@a\nACGT\nACGT\n+\nIIII\n@III\n@b\nAC\n+b\n+@\n", "at_quality.fq": b"@a\nACGT\n+\n@III\n@b\nAC\n+\n@@\n",
 "plus_quality.fq": b"@a\nACGT\n+\n+III\n@b\nAC\n+\n++\n",
 "short_quality.fq": b"@a\nACGT\n+\nIII\n@b\nAC\n+\nII\n", "long_quality.fq": b"@a\nACGT\n+\nIIIII\n@b\nAC\n+\nII\n",
 "cut_short.fq": b"@a\nACGT\n+\nIIII\n@b\nAC\n", "wrong_plus_name.fq": b"@a\nAC\n+b\nII\n",
 "gaps.fa": b">a\nAC--GT.\n", "stop.fa": b">p\nMKV*\n", "lower.fa": b">a\nacgtnn\n", "rna.fa": b">a\nACGU\n", "iupac.fa": b">a\nACGTRYSWKMBDHVN\n",
 "text_first.fa": b"hello\n>a\nACGT\n", "gt_in_name.fa": b">a >b c\nAC\n", "semicolon.fa": b";c\n>a\nAC\n",
 "nul.fa": b">a\nAC\0GT\n", "no_name.fa": b">\nACGT\n",
 "bgzip.fq.gz": bgzf(fq), "two_member.fa.gz": gzip.compress(b">a\nAC")+gzip.compress(b"GT\n>b\nA\n"),
 "cut.fq.gz": gzip.compress(fq)[:-3000], "cut_trailer.fq.gz": gzip.compress(fq)[:-4], "bad_crc.fq.gz": gzip.compress(fq)[:-8]+b"\0\0\0\0"+gzip.compress(fq)[-4:],
 "bgzip_cut.fq.gz": bgzf(fq, False), "zero_pad.fa.gz": gzip.compress(b">a\nAC\n")+b"\0"*512, "junk_tail.fa.gz": gzip.compress(b">a\nAC\n")+b"junk",
 "empty.fa.gz": gzip.compress(b""), "gz_wrong_ext.fa": gzip.compress(b">a\nACGT\n"),
 "mixed.fa": b">a\nACGT\n@b\nAC\n+\nII\n", "long_line.fa": b">a\n"+b"ACGT"*2_000_000+b"\n>b\nA\n",
 "bad_quality.fq": b"@a\nAC\n+\nI\x07\n", "phred64.fq": b"@a\nACGT\n+\nhhhh\n",
}
def cli(cmd, cols):
    r = subprocess.run(cmd, capture_output=True, timeout=30)
    L = r.stdout.decode(errors="replace").splitlines()
    e = (r.stderr.decode(errors="replace").strip().splitlines() or [""])[-1].replace(d+"/", "")[:88]
    if len(L) < 2: return f"exit {r.returncode}: {e}"
    h, v = L[0].split("\t"), L[1].split("\t"); m = dict(zip(h, v))
    return " ".join(str(m[c]) for c in cols) + (f" (exit {r.returncode}: {e})" if r.returncode else "") + (f" [{e}]" if e and not r.returncode else "")
def bio(p, kind):
    try:
        raw = open(p, "rb").read(); raw = gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw
        L = [len(x) for x in SeqIO.parse(StringIO(raw.decode("utf-8", "replace"), newline=None), kind)]
        return f"{len(L)} {sum(L)}"
    except Exception as e: return f"error: {str(e)[:70]}"
for n, b in C.items():
    p = os.path.join(d, n); open(p, "wb").write(b)
    g = cli([G, "stats", p], ["num_seqs", "sum_len"]); s = cli([K, "stats", "-a", "-T", p], ["num_seqs", "sum_len"]); x = bio(p, "fastq" if ".fq" in n else "fasta")
    print(f"{'  ' if g == s == x else '* '}{n:20} gyrase: {g}\n{'':23}seqkit: {s}\n{'':23}biopy:  {x}" if not g == s == x else f"  {n:20} all agree: {g}")
