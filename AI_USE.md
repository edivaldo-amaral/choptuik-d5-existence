# Use of AI assistants: dated account

Supplementary to the statement "Use of AI tools" of the paper. The mathematical arguments and the computations have not
undergone independent expert review. Dates are in 2026. For Claude Code, Codex and DeepSeek the models are those recorded in
the session logs; for the web interface of Claude they are as stated by the author.

| dates | tool | models | what was done |
|---|---|---|---|
| throughout | Claude (claude.ai web interface) | Claude Fable 5.2 until 17 Nov, Claude Opus 5.5 afterwards | choice of the research route; derivation of the system in dimension n + 2 and of the constraint identities (`rt_dim_geral.py`, `restricoes_dim_geral.py`); drafting of the instructions for Claude Code and review of its output |
| 17 Nov – 22 Dec | Claude Code | `claude-opus-5-5` | main assistant: numerical continuation, port of RT's C code to n = 3, constants, reference fields, chain of inequalities, operation of the machines, documentation |
| 10 Dec | DeepSeek | V4.1 Flash | audit of the chain of inequalities; it found that two constants of the case n = 2 had been kept for n = 3 (they are 6 and 5, not 3), corrected before use |
| 14 Dec | OpenAI Codex | `gpt-6.2-sol` | comparison of the exact and approximate routines for n = 3; independent implementation of the operator of the constraint system |
| 22 Dec | OpenAI Codex | `gpt-6.2-sol` | three isolated read-only audits; six problems in scripts and texts, corrected, none affecting the result |
| 22 Dec | DeepSeek | V4.1 Flash | second reading of the departures from RT and of the coverage of the columns |
| since 22 Dec | Claude Code | `claude-opus-5-6` | corrections after the audits, independent sample of columns, numerical table, reproduction package, manuscript and its Portuguese translation, literature search |

No other AI tool was used in this project.

The author posed the problem, directed the work, chose among the approaches, provided the machines, and is responsible for
all of the content. The audits by AI agents do not replace peer review.
