# Choptuik's critical solution in five dimensions: computer-assisted existence proof

Code and small data for the preprint

> E. A. Gonçalves, *A computer-assisted existence proof for the critical solution of scalar-field collapse in five dimensions*,
> Zenodo, 2026, [doi:10.5281/zenodo.25582424](https://doi.org/10.5281/zenodo.25582424) (English, with a Portuguese translation).

It proves the existence, in spacetime dimension D = 5, of a discretely self-similar solution of the Einstein–massless scalar field
equations with SO(4) symmetry, with echoing period Δ = 3.2217019446 ± 4.7·10⁻⁸. The proof carries the method and the C program of
M. Reiterer and E. Trubowitz (*Choptuik's critical spacetime exists*, Comm. Math. Phys. 368 (2019) 143,
[arXiv:1203.3766](https://arxiv.org/abs/1203.3766); "RT" below), written for D = 4, to D = n + 2 with n = 3.

What is proved, and under which conditions, is stated in the paper. It does not include the number of unstable modes, the critical
exponent γ, nor that this solution is the attractor seen at the threshold of black hole formation. **The proof has not been
reviewed by independent experts.**

Data (the printed bounds of all the columns, the sample with its vectors, run records, audits): [doi:10.5281/zenodo.25582422](https://doi.org/10.5281/zenodo.25582422).

## RT's files are not here

arXiv distributes RT's package under a licence that does not let others redistribute it. So this repository has none of
its files or lines. `fetch_rt.sh` downloads the package from arXiv and checks its SHA-256; `build_n3.sh` applies our
changes, kept as `ed` scripts with line numbers and our own lines only, and checks that every resulting source file is
identical to the one that ran in production.

## Quick check (minutes)

    bash fetch_rt.sh                 # needs curl
    bash build_n3.sh --no-compile    # needs ed; without the option, also gcc and GMP
    python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
    PYTHON=.venv/bin/python bash run_checks.sh

This recomputes the final chain of inequalities, in exact fractions, from the bounds printed by the C program. It does not
recompute those bounds: that took about one year of CPU time.

With the data deposit downloaded to a folder,

    PYTHON=.venv/bin/python bash check_deposit.sh FOLDER

reads every printed line, finds again the largest values that enter the chain, and checks the sample of 33 columns in ball
arithmetic without the C program.

A single column can be recomputed with the compiled program; the sectors and the commands are in `run_records.csv` of the deposit.

The non-rigorous table of Δ and γ: `python d_caixas/compara.py` prints it from the stored results;
`python continua_caixas.py 5 20x76,20x88,28x88` recomputes one dimension (about 2 minutes on one core, 1 GB of memory);
`bash d_caixas/roda_tabela.sh` recomputes all of them.

## Contents

| path | what it is |
|---|---|
| `fetch_rt.sh`, `build_n3.sh`, `run_checks.sh`, `check_deposit.sh` | download of RT's package, reconstruction of our three source trees, and the checks above |
| `rt_dim_geral.py`, `rt_dim_geral_n.py`, `restricoes_dim_geral.py` | the system in dimension n + 2, checked against the Ricci tensor in D = 4 to 7 and with symbolic n; propagation of the constraints with symbolic n |
| `preprint/confere_formulas.py` | every formula of the paper on the system, the constraints and the constants, typed as printed and checked with sympy |
| `preprint/estatisticas.py`, `preprint/estatisticas.json` | columns, largest values and where they occur, read from all the printed bounds |
| `proof/ed/`, `proof/SOURCES.sha256` | the changes to RT's C code for each of the three source trees, and the hashes of the results |
| `proof/RefA_n3.dat`, `rt_n/refb_n3/B2.dat` | the reference fields refA and refA + refB for n = 3 |
| `rt_n/gera_rt_n.py`, `constantes_rt_n.py`, `rt_n/constante_gamma2.py` | generation of the n-dependent tables; the constants read back from the C macros |
| `rt_n/derivacoes/` | derivation of the constants that depend on n (in Portuguese) |
| `rt_n/cadeia_s5.py`, `rt_n/gothicA_n3/` | the chain of inequalities of RT's Section 5 for n = 3; largest printed norm (`final_22dez/M.json`) |
| `rt_n/confere_2dpre_rigoroso.py` | the condition 2Dpre with δ = 2⁻²⁰, with integers only |
| `rt_n/amostra_indep/` | sample of columns recomputed in ball arithmetic without the C program |
| `labs/` | the scripts that ran the queues and validated each output file by its content |
| `rt_num.py`, `continua_n.py`, `continua_caixas.py`, `d_caixas/`, `d_grande/`, `*_20x48.*` | **not rigorous**: numerical continuation in D, table of Δ and γ |
| `AI_USE.md` | dated account of the use of AI assistants |

Comments and most script names are in Portuguese; "LEIAME" in them refers to private working notes.

## Licence

Code: MIT (`LICENSE`). Text and data: CC BY 4.0 (`LICENSE-DATA.md`). Neither covers RT's package.
