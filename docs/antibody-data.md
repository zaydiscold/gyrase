# Where the antibody tables come from

`gyrase antibody` recognises a chain by comparing it with 29 profiles: heavy, kappa and lambda chains and the four chains of T cell receptors, each for several species. It did not learn those itself.

- **The sequences** are germline genes from [IMGT, the international ImMunoGeneTics information system](https://www.imgt.org), founded by Marie-Paule Lefranc, University of Montpellier and CNRS. Since 1 July 2026 its data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) ([terms](https://www.imgt.org/about/termsofuse.php), read on 22 December 2026).
- **The profiles and the numbering rules** are those of [ANARCI](https://github.com/oxpig/ANARCI) by James Dunbar and Charlotte Deane ([Bioinformatics, 2016](https://doi.org/10.1093/bioinformatics/btv552)), release 2026.2.13.2, under the BSD licence below.
- **What was changed:** probabilities became whole-number scores, unknown residues got a score, the profiles were packed eight at a time, and the numbering rules were written again in Blood. None of the people above had a part in that, or endorse it.

`tools/antibody_data.py` makes `src/antibody/data.blood` again from ANARCI's published wheel, byte for byte:

```sh
pip download anarci==2026.2.13.2 --no-deps -d wheel
unzip -d refs wheel/anarci-2026.2.13.2-py3-none-any.whl
python tools/antibody_data.py refs > src/antibody/data.blood
```

SHA-256 of the wheel: `8f88d49857abc2c5427c6cc903ebdac7b35e6636635eaa9d60bd8f0d4e7d14b7`

## Read the species with care

The species is that of the closest profile, not of the animal. A human antibody against SARS-CoV-2 (7K8M) comes out nearest to alpaca, and camels come out as alpacas because there is no camel among the profiles. ANARCI says the same.

## ANARCI's licence

> Copyright (c) 2016 Oxford Protein Informatics Group (OPIG)  
> Copyright 2019 Charlotte Deane, James Dunbar, Alexsandr Kovaltsuk, Claire Marks
>
> Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
>
> 1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
>
> 2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.
>
> 3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.
>
> THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
