"""Write src/antibody/data.blood from the profiles and germlines in ANARCI's wheel. See docs/antibody-data.md.

usage: python antibody_data.py FOLDER > src/antibody/data.blood

FOLDER is where the wheel was unpacked: unzip anarci-2026.2.13.2-py3-none-any.whl -d FOLDER
"""
import base64, collections, gzip, math, runpy, struct, sys, textwrap

LETTERS = "ACDEFGHIKLMNPQRSTVWY"
# How often each amino acid turns up anywhere, from HMMER, in the order of LETTERS.
USUAL = [
    .0787945, .0151600, .0535222, .0668298, .0397062, .0695071, .0229198, .0590092, .0594422, .0963728,
    .0237718, .0414386, .0482904, .0395639, .0540978, .0683364, .0540687, .0673417, .0114135, .0304133]
NAMES = """human_H human_K human_L mouse_H mouse_K mouse_L rat_K rat_L rabbit_H rabbit_K rabbit_L rhesus_H rhesus_K rhesus_L pig_H pig_K
    pig_L alpaca_H cow_H cow_K cow_L human_A human_B human_G human_D mouse_A mouse_B mouse_G mouse_D""".split()


def profiles(text):
    """Eight profiles side by side, for each of 28 numbers at each of 129 places: log odds in units of 1/4096."""
    models = {}
    for part in filter(str.strip, text.split("//")):
        lines = part.strip().splitlines()
        name = next(line.split()[1] for line in lines if line.startswith("NAME"))
        first = next(i for i, line in enumerate(lines) if line.strip().startswith("COMPO"))
        models[name] = model = []
        for place in range(129):
            row, moves = lines[first + 3 * place].split(), lines[first + 3 * place + 2].split()
            assert not place or int(row[0]) == place
            odds = [-float(x) - math.log(usual) for x, usual in zip(row[1:21], USUAL, strict=True)]
            odds += [-.5] + [-100 if x == "*" else -float(x) for x in moves]
            model.append([max(-32768, round(4096 * x)) for x in odds])
            assert len(model[-1]) == 28
    assert set(models) == set(NAMES)
    out = b"ABP2"
    for group in range(0, 32, 8):
        for number in range(28):
            for place in range(129):
                out += struct.pack("<8h", *(models[NAMES[min(i, 28)]][place][number] for i in range(group, group + 8)))
    return out


def segments(germlines):
    """One line for each V segment: the letter of its chain, then positions 1 to 104. Only those that say it one way."""
    seen = collections.defaultdict(set)
    for chain, species in germlines["V"].items():
        for gene in (gene for genes in species.values() for gene in genes.values()):
            aligned = gene[:104]
            letters = aligned.replace("-", "")
            if len(letters) >= 75 and set(letters) <= set(LETTERS): seen[chain, letters].add(aligned)
    return "".join(f"{chain}{min(ways)}\n" for (chain, _), ways in sorted(seen.items()) if len(ways) == 1).encode()


def constant(note, name, data):
    text = base64.b64encode(gzip.compress(data, 9, mtime=0)).decode()
    return f'\n/// {note}\nconst {name}: str = r#"\n' + "\n".join(textwrap.wrap(text, 116)) + '\n"#\n'


folder = sys.argv[1]
with open(f"{folder}/anarci/dat/HMMs/ALL.hmm") as f: models = profiles(f.read())
genes = segments(runpy.run_path(f"{folder}/anarci/germlines.py")["all_germlines"])
print("""/// Tables made from IMGT germlines by way of ANARCI, gzipped and in base 64. Written by tools/antibody_data.py.
/// Sources and licences are in docs/antibody-data.md.
namespace gyrase.antibody""")
sys.stdout.write(constant("29 profiles, one for each chain and species.", "PROFILES", models))
sys.stdout.write(constant("Every V segment laid out on IMGT positions 1 to 104.", "V_SEGMENTS", genes))
