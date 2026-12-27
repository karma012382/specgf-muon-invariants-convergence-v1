# Polynomial invariants and convergence of spectral gradient flow in matrix factorization

Kangsu Kim | ORCID 0009-0003-3133-8151 | KΛRMA Research | KARMA082@proton.me

Factor a matrix Y as AB and train both factors by spectral gradient flow, a continuous-time model of Muon-type updates in which every singular value s of each factor's gradient becomes s/√(s²+β). For fixed β > 0 we prove that the flow stays bounded and converges to a single critical point from every initialization, and to a global minimizer from almost every one. Kang, Yun, Shin, Cho and Yun (arXiv:2602.06385v2, p. 7) had left boundedness for arbitrary initializations unresolved. We also prove their conjecture that the flow has only constant polynomial invariants: with Y of size m by n and hidden width r, this holds for every r < m + n, and for r ≥ m + n the maximal minors of the stacked matrix (A; Bᵀ) generate all of them. The proofs are in MANUSCRIPT.pdf; MANUSCRIPT.tex and MANUSCRIPT.md have the same text.

## Reproduce the finite checks

From this directory, using Python 3.10 or later with only its standard library, run

```sh
python -I -B -X utf8 verify.py
python -I -B -X utf8 verify.py --force-fail
```

The first run should print BAD=0 and exit 0. The second must detect a discrepancy in every section and exit 1. A missed section in this diagnostic mode gives exit 2. Work on an unchanged extraction. The verifier checks the exact file set and every SHA-256 entry except the manifest itself. Its PDF check covers the header, cross-reference location, end marker, digest and JavaScript names in raw and Flate data. This is a check of the supplied PDF, not a general PDF validator.

The calculations use integers and exact rational arithmetic. FloatOps counts floating-point literals and true division in the script. The dimension test uses elementary row operations on polynomials and the low-width test uses the Euler and weighted-degree operators. See Section 7 for degrees and samples. The theorems are proved by hand, with finite exact checks. No Lean formalization is claimed, and discrete Muon or global continuation across compact polar rank changes remain outside the conclusions.

The PDF was typeset with Tectonic 0.17.0 and SOURCE_DATE_EPOCH=1798329600. Rebuild a separate copy of the TeX file with that environment variable set using `tectonic -X compile MANUSCRIPT.tex`.

## Primary sources

- https://arxiv.org/abs/2602.06385v2
- https://doi.org/10.5281/zenodo.25036065
- https://github.com/studyhub-lab/Theory-Notes/tree/6018b062f6920ea230e30ceadfa95ab662847618/specgf-scalar-input-width/lean/SpecGFAudit
- https://arxiv.org/abs/2606.30509v2
- https://arxiv.org/abs/2307.00144
- https://arxiv.org/abs/2405.12888
- https://arxiv.org/abs/2608.01911
- https://doi.org/10.1093/imaiai/iaaa039
- https://arxiv.org/abs/2601.13474

Large language models (Claude Opus, Gemini, and GPT/Codex) were used in proof search, exact-integer verification, and drafting. I directed the research, set the verification standards, reviewed all results, and take full responsibility for the content.
